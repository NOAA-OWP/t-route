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
    node_attributes,
    redistribute_forcing_values,
    split_river_segments,
)

OUTLET = {"flowline": 0, "flowpath": 99}


@pytest.fixture(params=sorted(OUTLET))
def segments(request):
    """The four-segment network above, in flowline or flowpath id convention."""
    return pd.DataFrame({
        "key": [10, 20, 30, 40],
        "downstream": [20, 30, OUTLET[request.param], 20],
        "dx": [1000.0, 650.0, 299.0, 900.0],
        "n": [0.05, 0.04, 0.03, 0.06],
    })


def test_segments_are_split_with_their_id_on_the_last_node(segments):
    """Node counts, lengths and parameters, and topology from top node to outlet."""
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


def test_new_ids_are_unique_and_row_order_does_not_matter(segments):
    """New ids never reuse an existing id, and shuffling the input rows gives the same network."""

    def labelled_topology(nodes, crosswalk):
        # name each node by (segment, position from the top) so runs can be compared
        position = crosswalk.groupby("original_key", sort=False).cumcount()
        label = dict(zip(crosswalk["key"], zip(crosswalk["original_key"], position)))
        return {label[k]: label.get(d, d) for k, d in zip(nodes["key"], nodes["downstream"])}

    nodes, crosswalk = split_river_segments(segments, 300.0)
    new_ids = set(crosswalk.loc[~crosswalk["is_furthest_downstream"], "key"])
    assert nodes["key"].is_unique
    assert not new_ids & (set(segments["key"]) | set(segments["downstream"]))

    shuffled = segments.sample(frac=1.0, random_state=7).reset_index(drop=True)
    assert not shuffled["key"].equals(segments["key"])
    nodes_s, crosswalk_s = split_river_segments(shuffled, 300.0)
    assert labelled_topology(nodes_s, crosswalk_s) == labelled_topology(nodes, crosswalk)


def test_new_ids_start_above_lake_ids(segments):
    """New ids skip lake ids, so lakes keep their ids (and lake restarts their match) with nodes on."""
    with_lake = segments.assign(waterbody=[np.nan, np.nan, np.nan, 1000.0])  # 40 drains a lake 1000
    _, crosswalk = split_river_segments(with_lake, 300.0)
    assert crosswalk.loc[~crosswalk["is_furthest_downstream"], "key"].min() == 1001


def test_keep_whole_and_bad_lengths(segments):
    """Segments in keep_whole stay whole; a missing, zero, negative or NaN length is rejected."""
    _, cw = split_river_segments(segments, 300.0, keep_whole={20})
    assert cw.groupby("original_key").size().to_dict() == {10: 3, 20: 1, 30: 1, 40: 3}
    for bad in (None, 0.0, -1.0, float("nan")):
        with pytest.raises(ValueError, match="compute_node_target_length"):
            split_river_segments(segments, bad)


def test_lateral_inflow_is_split_evenly(segments):
    """Each node gets its segment's lateral inflow divided by the node count."""
    _, cw = split_river_segments(segments, 300.0)
    qlat = pd.DataFrame({"t0": [3.0, 2.0, 1.0, 6.0]}, index=pd.Index([10, 20, 30, 40], name="feature_id"))
    out = redistribute_forcing_values(qlat, cw)
    assert out.index.name == "feature_id" and sorted(out.index) == sorted(cw["key"])
    assert out["t0"].sum() == pytest.approx(12.0)
    assert out.loc[10, "t0"] == pytest.approx(1.0)


def test_restart_fills_nodes_from_their_segment(segments):
    """Every inner node takes its segment's state; segment states stay as they are."""
    _, cw = split_river_segments(segments, 300.0)
    restart = pd.DataFrame({"qu0": [1.0, 2.0, 3.0, 4.0], "qd0": [10.0, 20.0, 30.0, 40.0], "h0": 0.5},
                           index=[10, 20, 30, 40], dtype="float32")
    filled = fill_node_states(restart, cw, routed_ids=cw["key"])
    segment_of_node = cw.set_index("key")["original_key"]
    np.testing.assert_array_equal(filled.loc[segment_of_node.index, "qd0"].to_numpy(),
                                  segment_of_node.to_numpy(dtype=np.float32))
    pd.testing.assert_frame_equal(filled.loc[restart.index], restart)


def test_restart_rows_under_node_ids_are_replaced(segments):
    """A restart row whose id is one of this run's node ids (another domain's feature) is not used."""
    _, cw = split_river_segments(segments, 300.0)
    node_id = int(cw.loc[cw["original_key"] == 10, "key"].iloc[0])
    restart = pd.DataFrame({"qu0": 1.0, "qd0": [10.0, 20.0, 30.0, 40.0, 999.0], "h0": 0.5},
                           index=[10, 20, 30, 40, node_id], dtype="float32")
    filled = fill_node_states(restart, cw, routed_ids=cw["key"])
    assert filled.index.is_unique
    assert filled.loc[node_id, "qd0"] == 10.0


def test_restart_missing_a_routed_segment_is_an_error(segments):
    """A restart without a routed segment doesn't fit the network; unrouted ones are ignored."""
    _, cw = split_river_segments(segments, 300.0)
    restart = pd.DataFrame({"qu0": 1.0, "qd0": 1.0, "h0": 0.5}, index=[10, 20, 30], dtype="float32")
    with pytest.raises(ValueError, match=r"1 routed segment\(s\), e.g. \[40\]"):
        fill_node_states(restart, cw, routed_ids=cw["key"])
    routed = cw.loc[cw["original_key"] != 40, "key"]  # e.g. 40 is a lake member
    assert set(fill_node_states(restart, cw, routed_ids=routed).index) == set(routed)


def test_outputs_report_only_included_ids(segments, tmp_path):
    """The legacy output keeps only the ids it is given, each with its outlet node's flow."""
    output = pytest.importorskip("nwm_routing.output")
    nodes, cw = split_river_segments(segments, 300.0)
    ids = nodes["key"].to_numpy()
    fvd = np.arange(ids.size * 3, dtype=np.float32).reshape(ids.size, 3)
    path = tmp_path / "fvd.pkl"
    output.nwm_output_generator(
        {"dt": 300, "nts": 1, "t0": None}, [(ids, fvd)], {}, {"test_output": str(path)}, {}, {}, {}, 1, False, 1,
        pd.DataFrame(), pd.DataFrame(), pd.DataFrame(), include_ids={10, 20, 30, 40},
    )
    out = pd.read_pickle(path)
    assert sorted(out.index) == [10, 20, 30, 40]
    np.testing.assert_array_equal(out.loc[20].to_numpy(), fvd[list(ids).index(20)])


def test_preprocessed_network_must_match_compute_nodes(segments, tmp_path):
    """A preprocessed network built with the other compute_nodes setting is rejected."""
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


@pytest.mark.parametrize("heads, expected", [([2], {2, 3, 4}), (["upstream", 2], {2, 3, 4, 5, 7})])
def test_diffusive_domains_stay_whole(tmp_path, heads, expected):
    """Domain segments aren't split, and the routing walk finds the same domain after splitting."""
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
    if "upstream" in heads:
        found = reachable(rconn, sources=[4], targets={2, 7})[4]
    else:
        found = {2, ds[2], ds[ds[2]]}
    assert found == expected
    assert set(rconn[3]) == {2, 5}  # tributaries enter from their outlet nodes


@pytest.mark.parametrize("headwaters, expected", [
    ([2], [2, 3, 4]),                    # mainstem from a headwater to the tailwater
    ([8], [8, 7, 5, 3, 4]),              # a mainstem walk does not stop at lakes
    (["upstream", 2], {2, 3, 4, 5, 7}),  # upstream walk, stopping at 2 and at lake member 7
    ([99], None),                        # headwater not in the network
])
def test_diffusive_domain_links(headwaters, expected):
    """The walk shared by the routing scheme and compute nodes."""
    from troute.AbstractRouting import diffusive_domain_links

    connections = {k: [d] for k, d in DIFF_DS.items()}
    links = diffusive_domain_links(4, headwaters, connections, stop_ids=[7])
    assert (set(links) if isinstance(expected, set) else links) == expected


def test_diffusive_domain_links_stops_on_a_loop():
    """A mainstem walk that loops never reaches the tailwater and returns None."""
    from troute.AbstractRouting import diffusive_domain_links

    assert diffusive_domain_links(4, [1], {1: [2], 2: [1], 3: [4]}) is None


def test_999999_is_an_ordinary_headwater_id(tmp_path):
    """999999 is a real flowline id in HFv4.0, not a marker."""
    yaml = pytest.importorskip("yaml")
    domain = tmp_path / "domain.yaml"
    domain.write_text(yaml.safe_dump({4: {"headwater": [999999], "rfc": [], "rpu": []}}))
    net = HYFeaturesNetwork.__new__(HYFeaturesNetwork)
    net.hybrid_parameters = {"run_hybrid_routing": True, "diffusive_domain": str(domain)}
    net._dataframe = pd.DataFrame({"key": [1, 999999, 3, 4], "downstream": [999999, 3, 4, 0], "dx": 1000.0})
    assert net.diffusive_domain_segments() == {999999, 3, 4}


# Drainage areas (km2): 10 and 40 are headwaters (30, 20); 20 adds 10, 30 adds 5.
AREAS = pd.DataFrame({"total_dasqkm": [30.0, 60.0, 65.0, 20.0], "incremental_areasqkm": [30.0, 10.0, 5.0, 20.0],
                      "vpuid": "01"}, index=[10, 20, 30, 40])


@pytest.mark.parametrize("incremental", [True, False])
def test_node_areas_grow_along_the_segment(segments, incremental):
    """Node areas interpolate from the inflow area to total_dasqkm, with or without incremental areas."""
    _, cw = split_river_segments(segments, 300.0)
    attrs = AREAS if incremental else AREAS.drop(columns="incremental_areasqkm")
    nodes = node_attributes(attrs, cw, segments)
    assert list(nodes.columns) == ["total_dasqkm", "vpuid"] and nodes.index.tolist() == cw["key"].tolist()
    area = nodes["total_dasqkm"].groupby(cw["original_key"].to_numpy()).agg(list)
    np.testing.assert_allclose(area[10], [10.0, 20.0, 30.0])
    np.testing.assert_allclose(area[20], [55.0, 60.0])  # 50 km2 enters 20
    assert area[30] == [65.0]


def test_node_area_fallbacks_and_clipping(segments):
    """An unusable incremental area falls back to the network; one larger than the total is clipped."""
    _, cw = split_river_segments(segments, 300.0)
    attrs = AREAS.copy()
    attrs.loc[10, "incremental_areasqkm"] = np.nan  # unusable: from the network (headwater, 0)
    attrs.loc[20, "incremental_areasqkm"] = 500.0  # larger than the total: A_in clipped to 0
    area = node_attributes(attrs, cw, segments)["total_dasqkm"].groupby(cw["original_key"].to_numpy()).agg(list)
    np.testing.assert_allclose(area[10], [10.0, 20.0, 30.0])
    np.testing.assert_allclose(area[20], [30.0, 60.0])


def test_scaling_da_spreads_over_nodes(segments):
    """The gage on 20 corrects 20's first node by the area ratio, then splits at the confluence."""
    from types import SimpleNamespace
    from troute.nhd_network import reverse_network
    from troute.scaling_da.runtime import ScalingDA

    nodes, cw = split_river_segments(segments, 300.0)
    nodes = nodes.set_index("key")
    network = SimpleNamespace(
        reverse_network=reverse_network({k: [d] if d in nodes.index else [] for k, d in nodes["downstream"].items()}),
        segment_attributes=node_attributes(AREAS, cw, segments), dataframe=nodes[["dx"]],
        gages={"gages": {20: "01000020"}}, waterbody_connections={}, diffusive_network_data={},
    )
    da = {"streamflow_da": {"streamflow_nudging": True, "streamflow_scaling": True,
                            "streamflow_scaling_parameters": {"theta": {"default": 0.5}}}}
    rt = ScalingDA.build(network, da, observed={"01000020"})
    first_of = cw.groupby("original_key")["key"].first()
    ids = nodes.index.to_numpy(dtype=np.int64)
    flow = pd.Series(5.0, index=ids)
    flow[[10, 40]] = [3.0, 1.0]
    fvd = np.zeros((ids.size, 3), dtype=np.float32)
    fvd[:, 0], fvd[:, 2] = flow.to_numpy(), 1.0
    fvd[ids == 20, 0] += 2.0  # published gage flow includes the nudge
    res = [[ids, fvd, None, (np.array([20]),), None, None, None, None, np.array([[0.0, 2.0]], dtype=np.float32)]]
    rt.apply(res, dt=300.0, final=False)
    q = pd.Series(res[0][1][:, 0], index=ids)
    m = (55.0 / 60.0) ** 0.5
    assert q[first_of[20]] == pytest.approx(5.0 + 2.0 * m, rel=1e-6)
    assert q[10] == pytest.approx(3.0 + 2.0 * m * 3.0 / 5.0, rel=1e-6)  # flow split at the confluence
    assert q[first_of[10]] == pytest.approx(5.0 + 2.0 * m * 0.6 * (10.0 / 30.0) ** 0.5, rel=1e-6)
    assert q[30] == 5.0


# A whole HYFeaturesNetwork from in-memory tables (read_geo_file replaced), with a
# lake, two gages and a diffusive domain from 3 down to 4:
#   1 -> 2 (gage) -> 3 (650 m) -> 4 -> outlet;  8 -> [6 -> 7] (lake 900) -> 5 (900 m, gage) -> 3
NET_DS = {1: 2, 2: 3, 3: 4, 4: 0, 8: 6, 6: 7, 7: 5, 5: 3}
NET_DX = {1: 1000.0, 2: 1000.0, 3: 650.0, 4: 1000.0, 8: 1000.0, 6: 1000.0, 7: 1000.0, 5: 900.0}
NET_AREA = {1: 10.0, 2: 20.0, 3: 35.0, 4: 40.0, 5: 12.0, 6: 8.0, 7: 9.0, 8: 5.0}
NET_INC = {1: 10.0, 2: 10.0, 3: 3.0, 4: 5.0, 5: 3.0, 6: 3.0, 7: 1.0, 8: 5.0}


def build_whole_network(monkeypatch, tmp_path, mode, heads=(3,), restart=None, row_order=None, length=300.0):
    """HYFeaturesNetwork with compute nodes on the network above; restart is a lite restart file or None."""
    yaml = pytest.importorskip("yaml")
    import troute.HYFeaturesNetwork as hyf

    keys = list(row_order) if row_order is not None else sorted(NET_DS)
    flowpaths = pd.DataFrame({
        "key": keys, "downstream": [NET_DS[k] for k in keys], "dx": [NET_DX[k] for k in keys], "n": 0.05,
        "ncc": 0.1, "s0": 0.001, "bw": 10.0, "tw": 15.0, "twcc": 40.0, "musk": 3600.0, "musx": 0.2, "cs": 2.0,
        "alt": 1.0, "waterbody": [900 if k in (6, 7) else np.nan for k in keys],
    })
    lakes = pd.DataFrame({"lake_id": ["900"], "ifd": [0.9], "LkArea": [1.0], "LkMxE": [10.0], "OrificeA": [1.0],
                          "OrificeC": [0.6], "OrificeE": [1.0], "WeirC": [0.4], "WeirE": [9.0], "WeirL": [10.0]})
    gages = pd.DataFrame({"hl_class": "gage", "flowpath_id": ["fp-2", "fp-5"],
                          "hl_reference": ["nwis-01000002", "nwis-01000005"]})
    outlets = (pd.DataFrame({"flowpath_id": ["fp-2", "fp-5"], "flowline_id": [2, 5], "flowline_toid": [3, 3],
                             "flowpath_toid": ["nex-3", "nex-3"]})
               if mode == "flowline" else pd.DataFrame())
    attrs = pd.DataFrame({"total_dasqkm": NET_AREA, "incremental_areasqkm": NET_INC, "vpuid": "01"})
    tables = (flowpaths, lakes, gages, pd.DataFrame(), pd.DataFrame(), pd.DataFrame(columns=["id", "toid"]),
              outlets, attrs)
    monkeypatch.setattr(hyf, "read_geo_file", lambda *a, **k: tables)
    domain = tmp_path / "domain.yaml"
    domain.write_text(yaml.safe_dump({4: {"headwater": list(heads), "rfc": [], "rpu": []}}))
    restart_parameters = ({"lite_channel_restart_file": restart} if restart is not None
                          else {"start_datetime": pd.Timestamp("2019-10-28").to_pydatetime()})
    no_res = {"reservoir_persistence_da": {"reservoir_persistence_usgs": False, "reservoir_persistence_usace": False},
              "reservoir_rfc_da": {"reservoir_rfc_forecasts": False}}
    return hyf.HYFeaturesNetwork(
        supernetwork_parameters={"geo_file_path": "unused.gpkg", "columns": {"key": f"{mode}_id"}},
        waterbody_parameters={"break_network_at_waterbodies": True},
        data_assimilation_parameters={"streamflow_da": {"streamflow_nudging": True}, "reservoir_da": no_res},
        restart_parameters=restart_parameters,
        compute_parameters={"compute_nodes": True, "compute_node_target_length": length},
        forcing_parameters={}, hybrid_parameters={"run_hybrid_routing": True, "diffusive_domain": domain},
        preprocessing_parameters={}, output_parameters={},
    )


def write_restart(path, q0):
    """Write q0 as a lite channel restart (pickle) at the test start time."""
    q0.assign(time=pd.Timestamp("2019-10-28")).to_pickle(path)
    return path


@pytest.mark.parametrize("heads", [[3], ["upstream", 3]])
@pytest.mark.parametrize("mode", ["flowpath", "flowline"])
def test_whole_network(monkeypatch, tmp_path, mode, heads):
    """A HYFeaturesNetwork built with compute nodes: ids, lake, gages, domain, restart, outputs, trees, qlat."""
    from troute.scaling_da.runtime import ScalingDA

    keys = sorted(NET_DS)
    restart = pd.DataFrame({"qu0": 1.0, "qd0": [float(k) for k in keys], "h0": 0.5}, index=keys)
    net = build_whole_network(monkeypatch, tmp_path, mode, heads, write_restart(tmp_path / "restart.pkl", restart))
    cw = net._compute_node_crosswalk_df
    assert cw.groupby("original_key").size().to_dict() == {1: 3, 2: 3, 3: 1, 4: 1, 5: 3, 6: 3, 7: 3, 8: 3}
    assert net.gages == {"gages": {2: "01000002", 5: "01000005"}}
    assert net.link_lake_crosswalk == {900: 7}
    assert net.output_ids == set(NET_DS) | {900}  # hydrofabric segments and the lake
    # the walk from headwater 3 leaves 3 to MC as the upstream boundary; the upstream walk keeps it
    assert sorted(net.diffusive_network_data[4]["mainstem_segs"]) == ([4] if heads == [3] else [3, 4])
    # MC tributaries enter the domain from their outlet nodes, which keep the segment ids
    assert sorted(net.diffusive_network_data[4]["tributary_segments"]) == ([3] if heads == [3] else [2, 5])
    seg = cw.set_index("key")["original_key"]
    routed = seg[seg.index.isin(list(net.connections))]  # lake members are collapsed, not routed
    np.testing.assert_array_equal(net.q0.loc[routed.index, "qd0"].to_numpy(), routed.to_numpy(dtype=np.float32))

    rt = ScalingDA.build(net, {"streamflow_da": {"streamflow_nudging": True, "streamflow_scaling": True}},
                         observed={"01000002", "01000005"})
    trees = {site: sorted(seg.loc[rt.trees.seg[rt.trees.tree == i]]) for i, site in enumerate(rt.trees.sites)}
    assert trees == {"01000002": [1, 1, 1, 2, 2, 2], "01000005": [5, 5, 5]}

    net.build_qlateral_array({"qlat_const": 3.0, "nts": 12, "qts_subdivisions": 12})
    assert net.qlateral.iloc[:, 0].groupby(seg.reindex(net.qlateral.index).to_numpy()).sum().loc[5] == 3.0


@pytest.mark.parametrize("mode", ["flowpath", "flowline"])
def test_restart_round_trip_ignores_row_order_and_node_length(monkeypatch, tmp_path, mode):
    """A restart holds hydrofabric ids only, so a run with other row order and node length reads it right."""
    first = build_whole_network(monkeypatch, tmp_path, mode)
    first_nodes = first._compute_node_crosswalk_df.set_index("key")["original_key"]
    # give every routed node a state that names its segment and position
    states = first.q0.copy()
    states["qd0"] = [float(first_nodes.get(k, k)) for k in states.index]
    first._q0 = states
    restart = first.restart_q0
    assert set(restart.index) <= first.output_ids
    assert not set(restart.index) & set(first_nodes.index[first_nodes.index != first_nodes.to_numpy()])

    shuffled = [5, 8, 3, 1, 7, 4, 2, 6]
    second = build_whole_network(monkeypatch, tmp_path, mode, row_order=shuffled, length=450.0,
                                 restart=write_restart(tmp_path / "restart.pkl", restart))
    second_nodes = second._compute_node_crosswalk_df.set_index("key")["original_key"]
    assert not second_nodes.sort_index().equals(first_nodes.sort_index())  # different node ids
    routed = second_nodes[second_nodes.index.isin(list(second.connections))]
    np.testing.assert_array_equal(second.q0.loc[routed.index, "qd0"].to_numpy(),
                                  routed.to_numpy(dtype=np.float32))
