"""Compute nodes on small synthetic networks.

    10 (1000 m) -+
                 +-> 20 (650 m) -> 30 (299 m) -> outlet
    40 (900 m)  -+

With 300 m nodes, 10 and 40 become 3 nodes, 20 becomes 2 and 30 stays whole.
Flowline ids end at 0; flowpath ids end at a nexus number with no flowpath.
"""

import numpy as np
import pandas as pd
import pytest

from troute.HYFeaturesNetwork import (
    HYFeaturesNetwork,
    fill_node_states,
    redistribute_forcing_values,
    split_river_segments,
)

OUTLET = {"flowline": 0, "flowpath": 99}


@pytest.fixture(params=sorted(OUTLET))
def segments(request):
    return pd.DataFrame({
        "key": [10, 20, 30, 40],
        "downstream": [20, 30, OUTLET[request.param], 20],
        "dx": [1000.0, 650.0, 299.0, 900.0],
        "n": [0.05, 0.04, 0.03, 0.06],
    })


def test_segments_are_split_with_their_id_on_the_last_node(segments):
    nodes, cw = split_river_segments(segments, 300.0)
    assert cw.groupby("original_key").size().to_dict() == {10: 3, 20: 2, 30: 1, 40: 3}
    seg_of = cw["original_key"].to_numpy()
    np.testing.assert_allclose(nodes.groupby(seg_of)["dx"].sum().to_numpy(), [1000.0, 650.0, 299.0, 900.0])
    np.testing.assert_array_equal(nodes["n"].to_numpy(), segments.set_index("key")["n"].loc[seg_of].to_numpy())

    last = cw[cw["is_furthest_downstream"]]
    assert (last["key"] == last["original_key"]).all() and nodes["key"].is_unique
    ds = dict(zip(nodes["key"], nodes["downstream"]))
    path = [nodes["key"].iloc[0]]
    while path[-1] in ds:
        path.append(ds[path[-1]])
    assert [dict(zip(cw["key"], seg_of)).get(k) for k in path[:-1]] == [10, 10, 10, 20, 20, 30]
    assert path[2] == 10 and path[4] == 20 and path[-1] == segments["downstream"].iloc[2]
    assert ds[10] == ds[40] == path[3]  # both enter the first node of 20


def test_keep_whole_and_bad_lengths(segments):
    _, cw = split_river_segments(segments, 300.0, keep_whole={20})
    assert cw.groupby("original_key").size().to_dict() == {10: 3, 20: 1, 30: 1, 40: 3}
    for bad in (None, 0.0, -1.0, float("nan")):
        with pytest.raises(ValueError, match="compute_node_target_length"):
            split_river_segments(segments, bad)


def test_lateral_inflow_is_split_evenly(segments):
    _, cw = split_river_segments(segments, 300.0)
    qlat = pd.DataFrame({"t0": [3.0, 2.0, 1.0, 6.0]}, index=pd.Index([10, 20, 30, 40], name="feature_id"))
    out = redistribute_forcing_values(qlat, cw)
    assert out.index.name == "feature_id" and sorted(out.index) == sorted(cw["key"])
    assert out["t0"].sum() == pytest.approx(12.0)
    assert out.loc[10, "t0"] == pytest.approx(1.0)


def test_restart_without_nodes_fills_them(segments, caplog):
    _, cw = split_river_segments(segments, 300.0)
    q0 = pd.DataFrame({"qu0": [1.0, 2.0, 3.0], "qd0": [1.0, 2.0, 3.0], "h0": 0.5},
                      index=[10, 20, 30], dtype="float32")
    with caplog.at_level("WARNING"):
        out = fill_node_states(q0, cw)
    seg = cw.set_index("key")["original_key"]
    filled = out.loc[seg.index[seg.isin([10, 20, 30])], "qd0"]
    np.testing.assert_array_equal(filled.to_numpy(), seg.loc[filled.index].map({10: 1.0, 20: 2.0, 30: 3.0}))
    assert (out.loc[seg.index[seg == 40]] == 0).all().all() and "3 compute node(s)" in caplog.text
    full = fill_node_states(out, cw)
    assert full is out


def test_outputs_leave_compute_nodes_out(segments, tmp_path):
    output = pytest.importorskip("nwm_routing.output")
    nodes, cw = split_river_segments(segments, 300.0)
    ids = nodes["key"].to_numpy()
    fvd = np.arange(ids.size * 3, dtype=np.float32).reshape(ids.size, 3)
    path = tmp_path / "fvd.pkl"
    output.nwm_output_generator(
        {"dt": 300, "nts": 1, "t0": None}, [(ids, fvd)], {}, {"test_output": str(path)}, {}, {}, {}, 1, False, 1,
        pd.DataFrame(), pd.DataFrame(), pd.DataFrame(), exclude_ids=ids[~cw["is_furthest_downstream"].to_numpy()],
    )
    out = pd.read_pickle(path)
    assert sorted(out.index) == [10, 20, 30, 40]
    np.testing.assert_array_equal(out.loc[20].to_numpy(), fvd[list(ids).index(20)])


def test_preprocessed_network_must_match_compute_nodes(segments, tmp_path):
    _, cw = split_river_segments(segments, 300.0)
    path = tmp_path / "pre.npy"
    np.save(path, {"compute_node_crosswalk_df": cw})
    net = HYFeaturesNetwork.__new__(HYFeaturesNetwork)
    net.preprocessing_parameters = {"preprocess_source_file": path}
    net.compute_parameters = {"compute_nodes": True}
    net.read_preprocessed_data()
    net.compute_parameters = {"compute_nodes": False}
    with pytest.raises(ValueError, match="built with compute_nodes on"):
        net.read_preprocessed_data()


# 6 -> 1 -> 2 -> 3 -> 4 (tailwater); 8 -> 7 (lake) -> 5 -> 3; every segment 1000 m
DIFF_DS = {6: 1, 1: 2, 2: 3, 3: 4, 4: 0, 8: 7, 7: 5, 5: 3}


@pytest.mark.parametrize("heads, expected", [([2], {2, 3, 4}), ([999999, 2], {2, 3, 4, 5, 7})])
def test_diffusive_domains_stay_whole(tmp_path, heads, expected):
    yaml = pytest.importorskip("yaml")
    from troute.nhd_network import reachable, reverse_network

    domain = tmp_path / "domain.yaml"
    domain.write_text(yaml.safe_dump({4: {"headwater": heads, "rfc": [], "rpu": []}}))
    keys = sorted(DIFF_DS)
    net = HYFeaturesNetwork.__new__(HYFeaturesNetwork)
    net.hybrid_parameters = {"run_hybrid_routing": True, "diffusive_domain": str(domain)}
    net._dataframe = pd.DataFrame({"key": keys, "downstream": [DIFF_DS[k] for k in keys], "dx": 1000.0,
                                   "waterbody": [7.0 if k == 7 else np.nan for k in keys]})
    keep = net.diffusive_domain_segments()
    assert keep == expected

    # after splitting, the routing scheme's upstream walk finds the same segments
    nodes, cw = split_river_segments(net._dataframe, 300.0, keep_whole=keep)
    assert set(cw.loc[~cw["is_furthest_downstream"], "original_key"]) == set(DIFF_DS) - keep
    ds = dict(zip(nodes["key"], nodes["downstream"]))
    rconn = reverse_network({k: ([d] if d else []) for k, d in ds.items()})
    if 999999 in heads:
        found = reachable(rconn, sources=[4], targets={2, 7})[4]
    else:
        found = {2, ds[2], ds[ds[2]]}
    assert found == expected
    assert set(rconn[3]) == {2, 5}  # tributaries enter from their outlet nodes
