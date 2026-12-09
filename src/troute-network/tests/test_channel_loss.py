"""
Tests of the channel evaporation loss built from CFE ET files (HYFeaturesNetwork.build_channel_loss).
"""
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from troute.HYFeaturesNetwork import HYFeaturesNetwork

_lower_colorado = Path(__file__).parents[3].joinpath("test", "LowerColorado_TX_v4")
HOURS = pd.date_range("2023-04-01 00:00", periods=4, freq="h")
LABELS = HOURS.strftime("%Y%m%d%H%M")
RUN = {"dt": 300, "qts_subdivisions": 12}  # forcing interval 3600 s


def write_et(folder, catchment, values, times=HOURS):
    pd.DataFrame(
        {"Time Step": range(len(times)), "Time": times.strftime("%Y-%m-%d %H:%M:%S"),
         "POTENTIAL_ET": 1.0, "ACTUAL_ET": values}
    ).to_csv(Path(folder, f"cat-{catchment}.csv"), index=False)


def stub_network(et_folder, params, peadj=1.0, flowline_area_ratio=None, crosswalk=None):
    """A network with only what build_channel_loss reads; params has tw and dx per segment."""
    net = HYFeaturesNetwork.__new__(HYFeaturesNetwork)
    net.forcing_parameters = {"et_input_folder": et_folder, "et_file_pattern_filter": "cat-*", "peadj": peadj}
    net._et_depth = None
    net._dataframe = params
    net._qlateral = pd.DataFrame(0.0, index=params.index, columns=LABELS)
    net._flowline_area_ratio = pd.DataFrame() if flowline_area_ratio is None else flowline_area_ratio
    net._compute_node_crosswalk_df = pd.DataFrame() if crosswalk is None else crosswalk
    return net


def test_off_returns_none():
    net = stub_network(None, pd.DataFrame({"tw": [10.0], "dx": [1000.0]}, index=[1]))
    assert net.build_channel_loss(RUN) is None


def test_units_peadj_and_unmatched_files(tmp_path):
    write_et(tmp_path, 1, 0.001)
    write_et(tmp_path, 99, 0.5)  # no segment 99: ignored
    params = pd.DataFrame({"tw": [10.0, 10.0], "dx": [1000.0, 1000.0]}, index=[1, 2])
    eloss = stub_network(tmp_path, params, peadj=2.0).build_channel_loss(RUN)
    # 0.001 m/h x 10 m x 1000 m / 3600 s x 2
    assert (eloss.dtypes == np.float32).all()
    np.testing.assert_allclose(eloss.loc[1], 2 * 0.001 * 10 * 1000 / 3600, rtol=1e-6)
    assert (eloss.loc[2] == 0).all()
    assert list(eloss.columns) == list(LABELS)


def test_nan_and_missing_hours_give_no_loss(tmp_path):
    write_et(tmp_path, 1, [0.001, np.nan, 0.001], times=HOURS[:3])
    params = pd.DataFrame({"tw": [10.0], "dx": [1000.0]}, index=[1])
    eloss = stub_network(tmp_path, params).build_channel_loss(RUN)
    assert eloss.loc[1].tolist()[1:] == [0.0, pytest.approx(0.002778, rel=1e-3), 0.0]


def test_no_time_overlap_raises(tmp_path):
    write_et(tmp_path, 1, 0.001, times=HOURS + pd.Timedelta(days=10))
    params = pd.DataFrame({"tw": [10.0], "dx": [1000.0]}, index=[1])
    with pytest.raises(ValueError, match="No ET time"):
        stub_network(tmp_path, params).build_channel_loss(RUN)


def test_shorter_et_step_is_summed_over_the_interval(tmp_path):
    # 30 min ET rows into 1 h forcing intervals; the 01:30 row is missing (no loss)
    times = pd.DatetimeIndex(["2023-04-01 00:00", "2023-04-01 00:30", "2023-04-01 01:00"])
    write_et(tmp_path, 1, [0.001, 0.003, 0.002], times=times)
    params = pd.DataFrame({"tw": [10.0], "dx": [1000.0]}, index=[1])
    eloss = stub_network(tmp_path, params).build_channel_loss(RUN)
    area = 10 * 1000
    np.testing.assert_allclose(eloss.loc[1].iloc[:2], [0.004 * area / 3600, 0.002 * area / 3600], rtol=1e-6)
    assert (eloss.loc[1].iloc[2:] == 0).all()


def test_longer_et_step_is_spread_over_the_intervals(tmp_path):
    # 2 h ET rows over 1 h forcing intervals: each hour gets half of its row's depth
    times = pd.DatetimeIndex(["2023-04-01 00:00", "2023-04-01 02:00"])
    write_et(tmp_path, 1, [0.002, 0.004], times=times)
    params = pd.DataFrame({"tw": [10.0], "dx": [1000.0]}, index=[1])
    eloss = stub_network(tmp_path, params).build_channel_loss(RUN)
    area = 10 * 1000
    np.testing.assert_allclose(eloss.loc[1], np.array([0.002, 0.002, 0.004, 0.004]) * area / 7200, rtol=1e-6)


@pytest.mark.parametrize("times,match", [
    (pd.date_range("2023-04-01", periods=4, freq="45min"), "divide one another"),
    (pd.date_range("2023-04-01", periods=1, freq="h"), "single timestep"),
    (pd.DatetimeIndex(["2023-04-01 00:00", "2023-04-01 01:00", "2023-04-01 03:00"]), "single timestep"),
], ids=["not_dividing", "single_row", "uneven"])
def test_unusable_et_timestep_raises(tmp_path, times, match):
    write_et(tmp_path, 1, 0.001, times=times)
    params = pd.DataFrame({"tw": [10.0], "dx": [1000.0]}, index=[1])
    with pytest.raises(ValueError, match=match):
        stub_network(tmp_path, params).build_channel_loss(RUN)


def test_files_with_different_timesteps_raise(tmp_path):
    write_et(tmp_path, 1, 0.001)
    write_et(tmp_path, 2, 0.001, times=pd.date_range("2023-04-01", periods=4, freq="30min"))
    params = pd.DataFrame({"tw": [10.0, 10.0], "dx": [1000.0, 1000.0]}, index=[1, 2])
    with pytest.raises(ValueError, match="different timesteps"):
        stub_network(tmp_path, params).build_channel_loss(RUN)


def test_flowline_mode_spreads_over_flowlines_of_the_flowpath(tmp_path):
    write_et(tmp_path, 7, 0.001)
    params = pd.DataFrame({"tw": [10.0, 20.0, 10.0], "dx": [1000.0, 500.0, 1000.0]}, index=[101, 102, 201])
    area_ratio = pd.DataFrame({
        "flowline_id": [101, 102, 201, 103],  # 103 is not routed
        "flowpath_id": ["fp-7", "fp-7", "fp-8", "fp-7"],
    })
    eloss = stub_network(tmp_path, params, flowline_area_ratio=area_ratio).build_channel_loss(RUN)
    unit = 0.001 / 3600
    np.testing.assert_allclose(eloss.loc[101], unit * 10 * 1000, rtol=1e-6)
    np.testing.assert_allclose(eloss.loc[102], unit * 20 * 500, rtol=1e-6)
    assert (eloss.loc[201] == 0).all()


def test_flowline_mode_needs_flowpath_id(tmp_path):
    write_et(tmp_path, 7, 0.001)
    params = pd.DataFrame({"tw": [10.0], "dx": [1000.0]}, index=[101])
    old = pd.DataFrame({"flowline_id": [101], "flowpath_toid": ["nex-8"]})
    with pytest.raises(ValueError, match="Re-run preprocessing"):
        stub_network(tmp_path, params, flowline_area_ratio=old).build_channel_loss(RUN)


def test_compute_nodes_sum_to_unsplit_segment(tmp_path):
    write_et(tmp_path, 5, 0.001)
    whole = pd.DataFrame({"tw": [10.0], "dx": [900.0]}, index=[5])
    nodes = pd.DataFrame({"tw": [10.0] * 3, "dx": [300.0] * 3}, index=[5, 50, 51])
    crosswalk = pd.DataFrame({"key": [5, 50, 51], "original_key": [5, 5, 5]})
    e_whole = stub_network(tmp_path, whole).build_channel_loss(RUN)
    e_nodes = stub_network(tmp_path, nodes, crosswalk=crosswalk).build_channel_loss(RUN)
    np.testing.assert_allclose(e_nodes.sum(axis=0), e_whole.loc[5], rtol=1e-6)


@pytest.mark.parametrize("key", ["flowpath", "flowline"])
def test_lower_colorado_mapping(tmp_path, key):
    """On the HFv4.0 test domain, cat-N feeds flowpath N or the routed flowlines of fp-N."""
    catchments = [598108, 598754]
    for n in catchments:
        write_et(tmp_path, n, 0.0002, times=pd.date_range("2023-04-01", periods=30, freq="h"))
    columns = {"key": f"{key}_id", "downstream": f"{key}_toid", "dx": "lengthm", "n": "n",
               "ncc": "nCC", "s0": "So", "bw": "BtmWdth", "waterbody": "lake_id", "tw": "TopWdth",
               "twcc": "TopWdthCC", "musk": "MusK", "musx": "MusX", "cs": "ChSlp", "alt": "alt"}
    forcing = {
        "qlat_input_folder": _lower_colorado.joinpath("channel_forcing"),
        "qlat_input_file": "LowerColorado_forcing_20230401.nc",
        "qlat_file_pattern_filter": "*NEXOUT",
        "dt": 300, "nts": 24, "qts_subdivisions": 12, "max_loop_size": 24,
        "et_input_folder": tmp_path, "et_file_pattern_filter": "cat-*", "peadj": 1.0,
    }
    da = {"streamflow_da": {"streamflow_nudging": False},
          "reservoir_da": {"reservoir_persistence_da": {}, "reservoir_rfc_da": {}}}
    network = HYFeaturesNetwork(
        {"geo_file_path": _lower_colorado.joinpath("domain", "LowerColorado_HFv4.gpkg"),
         "columns": columns, "terminal_code": 0},
        {}, da, {"start_datetime": datetime(2023, 4, 1)}, {"cpu_pool": 1}, forcing,
        hybrid_parameters={}, preprocessing_parameters={}, output_parameters={},
    )
    network.assemble_forcings(network.build_forcing_sets()[0])
    eloss = network.eloss
    assert eloss.index.equals(network.qlateral.index)
    assert eloss.columns.equals(network.qlateral.columns)

    lossy = eloss.index[(eloss > 0).any(axis=1)]
    assert len(lossy) > 0
    if key == "flowpath":
        assert set(lossy) == set(catchments)
    else:
        import geopandas as gpd
        flowlines = gpd.read_file(_lower_colorado.joinpath("domain", "LowerColorado_HFv4.gpkg"),
                                  layer="flowlines", ignore_geometry=True)
        members = flowlines.loc[flowlines["flowpath_id"].isin([f"fp-{n}" for n in catchments]), "flowline_id"]
        assert set(lossy) == set(members.astype(int)) & set(network.dataframe.index)
    expected = 0.0002 * network.dataframe.loc[lossy, "tw"] * network.dataframe.loc[lossy, "dx"] / 3600
    np.testing.assert_allclose(eloss.loc[lossy].iloc[:, 0], expected, rtol=1e-5)
