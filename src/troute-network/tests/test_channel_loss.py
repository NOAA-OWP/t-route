"""
Tests of the channel loss: reading ET from a netCDF file of catchment output, mapping
catchments to segments, averaging ET over forcing intervals and computing the loss.
"""
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from troute.HYFeaturesNetwork import (
    HYFeaturesNetwork,
    channel_evaporation_loss,
    et_rate_per_interval,
    length_proportional_loss,
    read_et_netcdf,
    segment_catchments,
)
from troute.config.compute_parameters import ForcingParameters

_lower_colorado = Path(__file__).parents[3].joinpath("test", "LowerColorado_TX_v4")
HOURS = pd.date_range("2023-04-01 00:00", periods=4, freq="h")
HOUR = 3600


def write_et(folder, columns, times=HOURS, units="m", variable="ACTUAL_ET"):
    """
    Write a catchment output file et.nc in ngen's layout, catchment_ids(catchment_idx)
    and one ET variable (time, catchment_idx), and return its path. columns maps a catchment number to its values over times; units
    None leaves out the units attribute.
    """
    ids = [f"cat-{n}" for n in columns]
    data = np.column_stack([np.broadcast_to(np.asarray(v, dtype="float32"), len(times))
                            for v in columns.values()])
    attrs = {} if units is None else {"units": units}
    ds = xr.Dataset({variable: (("time", "catchment_idx"), data, attrs),
                     "catchment_ids": ("catchment_idx", ids)},
                    coords={"time": times})
    path = Path(folder, "et.nc")
    ds.to_netcdf(path)
    return path


def hourly_rate(path, times=HOURS, variable="ACTUAL_ET"):
    """Read the ET file and return its mean rate (m/s) per hour of times."""
    depth, step = read_et_netcdf(path, variable, times[0], times[-1] + pd.Timedelta(hours=1))
    return et_rate_per_interval(depth, step, times, HOUR)


def test_loss_units_and_peadj(tmp_path):
    """The loss is ET rate x peadj x top width x length, in m3/s."""
    path = write_et(tmp_path, {1: 0.001})
    catchments = pd.Series([1], index=[1])
    loss = channel_evaporation_loss(
        hourly_rate(path), catchments, pd.Series([10.0], index=[1]),
        pd.Series([1000.0], index=[1]), peadj=2.0,
    )
    expected = 2.0 * 0.001 / HOUR * 10.0 * 1000.0
    assert (loss.dtypes == np.float32).all(), "loss should be float32, like lateral inflow"
    np.testing.assert_allclose(loss.loc[1], expected, rtol=1e-6,
                               err_msg="0.001 m/h over 10 m x 1000 m, doubled by peadj")


def test_unmatched_catchments_and_segments(tmp_path):
    """ET for catchments without a segment is ignored; segments without ET get no loss."""
    path = write_et(tmp_path, {1: 0.001, 99: 0.5})
    catchments = pd.Series([1, 2], index=[1, 2])
    width = pd.Series([10.0, 10.0], index=[1, 2])
    length = pd.Series([1000.0, 1000.0], index=[1, 2])
    loss = channel_evaporation_loss(hourly_rate(path), catchments, width, length, 1.0)
    assert list(loss.index) == [1, 2], "the loss should have one row per segment, nothing for cat-99"
    assert (loss.loc[2] == 0).all(), "a segment without ET should get no loss"


def test_nan_and_missing_hours_give_no_loss(tmp_path):
    """NaN ET and hours missing from the file give zero loss, not NaN."""
    path = write_et(tmp_path, {1: [0.001, np.nan, 0.001]}, times=HOURS[:3])
    loss = channel_evaporation_loss(
        hourly_rate(path), pd.Series([1], index=[1]),
        pd.Series([10.0], index=[1]), pd.Series([1000.0], index=[1]), 1.0,
    )
    expected = [0.001 / HOUR * 1e4, 0.0, 0.001 / HOUR * 1e4, 0.0]
    np.testing.assert_allclose(loss.loc[1], expected, rtol=1e-6,
                               err_msg="the NaN hour and the missing last hour should be zero")


def test_no_time_overlap_raises(tmp_path):
    """ET that covers none of the forcing times is an error, not a silent zero loss."""
    path = write_et(tmp_path, {1: 0.001}, times=HOURS + pd.Timedelta(days=10))
    with pytest.raises(ValueError, match="No ET time"):
        hourly_rate(path)


def test_shorter_et_step_is_summed_over_the_interval(tmp_path):
    """30 min ET rows are summed into 1 h intervals; a missing row counts as no loss."""
    times = pd.DatetimeIndex(["2023-04-01 00:00", "2023-04-01 00:30", "2023-04-01 01:00"])
    path = write_et(tmp_path, {1: [0.001, 0.003, 0.002]}, times=times)
    rate = hourly_rate(path)[1]
    np.testing.assert_allclose(rate.iloc[:2], [0.004 / HOUR, 0.002 / HOUR], rtol=1e-6,
                               err_msg="hour 0 sums two rows; hour 1 has one row, the 01:30 row is missing")
    assert (rate.iloc[2:] == 0).all(), "hours without ET rows should have zero rate"


def test_longer_et_step_is_spread_over_the_intervals(tmp_path):
    """A 2 h ET row is spread evenly over the two 1 h intervals it covers."""
    path = write_et(tmp_path, {1: [0.002, 0.004]},
                    times=pd.DatetimeIndex(["2023-04-01 00:00", "2023-04-01 02:00"]))
    rate = hourly_rate(path)[1]
    np.testing.assert_allclose(rate, np.array([0.002, 0.002, 0.004, 0.004]) / (2 * HOUR), rtol=1e-6,
                               err_msg="each hour should get the rate of the 2 h row that covers it")


@pytest.mark.parametrize("times,match", [
    (pd.date_range("2023-04-01", periods=4, freq="45min"), "divide one another"),
    (pd.date_range("2023-04-01", periods=1, freq="h"), "single timestep"),
    (pd.DatetimeIndex(["2023-04-01 00:00", "2023-04-01 01:00", "2023-04-01 03:00"]), "single timestep"),
], ids=["not_dividing", "single_row", "uneven"])
def test_unusable_et_timestep_raises(tmp_path, times, match):
    """ET steps that can't be found, or don't divide the forcing interval, are errors."""
    path = write_et(tmp_path, {1: 0.001}, times=times)
    with pytest.raises(ValueError, match=match):
        hourly_rate(path)


@pytest.mark.parametrize("units,values,expected", [
    ("mm", 1.0, 0.001 / HOUR),
    ("m s-1", 0.001 / HOUR, 0.001 / HOUR),
    ("mm h-1", 1.0, 0.001 / HOUR),
], ids=["mm_per_step", "metres_per_second", "mm_per_hour"])
def test_et_units_are_converted(tmp_path, units, values, expected):
    """Depths per output step and rates are both turned into the same rate (m/s)."""
    path = write_et(tmp_path, {1: values}, units=units)
    np.testing.assert_allclose(hourly_rate(path)[1], expected, rtol=1e-6,
                               err_msg=f"1 mm per hour given in '{units}' should be 0.001 m per hour")


@pytest.mark.parametrize("units,match", [
    (None, "no units attribute"),
    ("kg m-2", "supported are"),
], ids=["missing", "unsupported"])
def test_unusable_et_units_raise(tmp_path, units, match):
    """Missing or unknown units are an error, never a guess."""
    path = write_et(tmp_path, {1: 0.001}, units=units)
    with pytest.raises(ValueError, match=match):
        hourly_rate(path)


def test_et_variable_name_is_configurable(tmp_path):
    """The ET variable is found by name, and a missing name is a clear error."""
    path = write_et(tmp_path, {1: 0.001}, variable="evap")
    assert hourly_rate(path, variable="evap")[1].iloc[0] > 0, "the named variable should be read"
    with pytest.raises(ValueError, match="et_variable"):
        hourly_rate(path, variable="ACTUAL_ET")


def test_et_layout_must_be_time_by_catchment(tmp_path):
    """An ET variable without a datetime dimension and a catchment dimension is rejected."""
    ds = xr.Dataset({"ACTUAL_ET": (("step", "catchment"), np.zeros((2, 1), "float32"), {"units": "m"})},
                    coords={"step": [0, 1], "catchment": ["cat-1"]})
    path = Path(tmp_path, "bad.nc")
    ds.to_netcdf(path)
    with pytest.raises(ValueError, match="two dimensions"):
        hourly_rate(path)


@pytest.mark.parametrize("ids", [
    ["cat-30", "cat-7", "cat-12"],
    np.array([b"cat-30", b"cat-7", b"cat-12"]),
    np.array([30, 7, 12]),
], ids=["text", "bytes", "integers"])
def test_ids_come_from_catchment_ids(tmp_path, ids):
    """catchment_ids names each ET column; the catchment_idx values 0..N-1 are only positions."""
    data = np.tile(np.array([0.001, 0.002, 0.003], dtype="float32"), (len(HOURS), 1))
    ds = xr.Dataset({"ACTUAL_ET": (("time", "catchment_idx"), data, {"units": "m"}),
                     "catchment_ids": ("catchment_idx", ids)},
                    coords={"time": HOURS, "catchment_idx": [0, 1, 2]})
    path = Path(tmp_path, "et.nc")
    ds.to_netcdf(path)
    rate = hourly_rate(path)
    assert list(rate.columns) == [30, 7, 12], "columns should be catchment numbers, not positions"
    np.testing.assert_allclose(rate.iloc[0], np.array([0.001, 0.002, 0.003]) / HOUR, rtol=1e-6,
                               err_msg="each catchment should keep the ET stored at its position")


def test_missing_catchment_ids_raises(tmp_path):
    """A file without catchment_ids is an error, never read by position."""
    path = write_et(tmp_path, {1: 0.001})
    without_ids = Path(tmp_path, "no_ids.nc")
    with xr.open_dataset(path) as ds:
        ds.drop_vars("catchment_ids").to_netcdf(without_ids)
    with pytest.raises(ValueError, match="catchment_ids"):
        hourly_rate(without_ids)


def test_only_the_window_is_read(tmp_path):
    """Only ET times overlapping the requested window are read."""
    path = write_et(tmp_path, {1: 0.001}, times=pd.date_range("2023-04-01", periods=48, freq="h"))
    depth, _ = read_et_netcdf(path, "ACTUAL_ET", pd.Timestamp("2023-04-01 10:00"),
                              pd.Timestamp("2023-04-01 13:00"))
    assert depth.index.min() >= pd.Timestamp("2023-04-01 09:00"), "nothing before the window's first step"
    assert depth.index.max() <= pd.Timestamp("2023-04-01 13:00"), "nothing after the window"


def test_flowline_mode_maps_catchment_to_its_flowlines():
    """In flowline mode, cat-N feeds every routed flowline of fp-N."""
    flowline_flowpaths = pd.DataFrame({
        "flowline_id": [101, 102, 201, 103],
        "flowpath_id": ["fp-7", "fp-7", "fp-8", "fp-7"],
    })
    catchments = segment_catchments(pd.Index([101, 102, 201]), None, flowline_flowpaths)
    assert catchments.to_dict() == {101: 7, 102: 7, 201: 8}, \
        "each routed flowline should map to its flowpath's catchment"


def test_flowline_mode_needs_flowpath_id():
    """Preprocessed data written before flowpath_id was kept gives a clear error."""
    old_layout = pd.DataFrame({"flowline_id": [101], "flowpath_toid": ["nex-8"]})
    with pytest.raises(ValueError, match="Re-run preprocessing"):
        segment_catchments(pd.Index([101]), None, old_layout)


def test_compute_nodes_sum_to_unsplit_segment(tmp_path):
    """Nodes take their parent's ET rate and their own size, so they add up to the parent."""
    path = write_et(tmp_path, {5: 0.001})
    rate = hourly_rate(path)
    whole = channel_evaporation_loss(
        rate, segment_catchments(pd.Index([5]), None, None),
        pd.Series([10.0], index=[5]), pd.Series([900.0], index=[5]), 1.0,
    )
    crosswalk = pd.DataFrame({"key": [5, 50, 51], "original_key": [5, 5, 5]})
    node_ids = pd.Index([5, 50, 51])
    nodes = channel_evaporation_loss(
        rate, segment_catchments(node_ids, crosswalk, None),
        pd.Series(10.0, index=node_ids), pd.Series(300.0, index=node_ids), 1.0,
    )
    np.testing.assert_allclose(nodes.sum(axis=0), whole.loc[5], rtol=1e-6,
                               err_msg="three 300 m nodes should lose what the 900 m segment loses")


def lower_colorado_network(key, et_file, ssout_per_km=0.0):
    """Build the HFv4.0 LowerColorado test network in flowpath or flowline mode."""
    columns = {"key": f"{key}_id", "downstream": f"{key}_toid", "dx": "lengthm", "n": "n",
               "ncc": "nCC", "s0": "So", "bw": "BtmWdth", "waterbody": "lake_id", "tw": "TopWdth",
               "twcc": "TopWdthCC", "musk": "MusK", "musx": "MusX", "cs": "ChSlp", "alt": "alt"}
    forcing = {
        "qlat_input_folder": _lower_colorado.joinpath("channel_forcing"),
        "qlat_input_file": "LowerColorado_forcing_20230401.nc",
        "qlat_file_pattern_filter": "*NEXOUT",
        "dt": 300, "nts": 24, "qts_subdivisions": 12, "max_loop_size": 24,
        "et_input_file": et_file, "peadj": 1.0,
        "ssout_per_km": ssout_per_km,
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
    return network


def test_length_proportional_loss_is_discretization_invariant():
    """ssout_per_km x length: one 900 m segment loses what three 300 m segments lose."""
    whole = length_proportional_loss(pd.Series([900.0]), rate_per_km=0.01)
    parts = length_proportional_loss(pd.Series([300.0, 300.0, 300.0]), rate_per_km=0.01)
    assert whole.sum() == pytest.approx(0.009), "0.01 m3/s per km over 0.9 km is 0.009 m3/s"
    assert parts.sum() == pytest.approx(whole.sum()), "splitting a segment should not change the total"


@pytest.mark.parametrize("key,replacement", [
    ("ssout", "ssout_per_km"),
    ("et_input_folder", "et_input_file"),
    ("et_file_pattern_filter", "et_input_file"),
])
def test_config_rejects_replaced_keys(key, replacement):
    """Replaced channel loss keys raise, naming the replacement, instead of being ignored."""
    with pytest.raises(ValueError, match=replacement):
        ForcingParameters(**{key: 1})


def test_lower_colorado_ssout_per_km_only():
    """With only ssout_per_km, each segment loses the rate x its length at every interval."""
    network = lower_colorado_network("flowpath", None, ssout_per_km=0.01)
    loss = network.channel_loss
    expected = (0.01 * network.dataframe.reindex(loss.index)["dx"] / 1000.0).fillna(0.0)
    np.testing.assert_allclose(loss.iloc[:, 0], expected, rtol=1e-5,
                               err_msg="loss should be ssout_per_km x length in km")
    assert (loss.nunique(axis=1) == 1).all(), "a constant loss should not vary in time"


def test_lower_colorado_loss_off():
    """Without et_input_file or ssout_per_km the network holds no loss."""
    network = lower_colorado_network("flowpath", None)
    assert network.channel_loss is None, "no ET input configured, so no loss should be built"


@pytest.mark.parametrize("key", ["flowpath", "flowline"])
def test_lower_colorado_mapping(tmp_path, key):
    """On the HFv4.0 test domain, cat-N feeds flowpath N or the routed flowlines of fp-N."""
    catchments = [598108, 598754]
    path = write_et(tmp_path, {n: 0.0002 for n in catchments},
                    times=pd.date_range("2023-04-01", periods=30, freq="h"))
    network = lower_colorado_network(key, path)
    loss = network.channel_loss
    assert loss.index.equals(network.qlateral.index), "loss rows should match lateral inflow rows"
    assert loss.columns.equals(network.qlateral.columns), "loss columns should match lateral inflow times"

    lossy = loss.index[(loss > 0).any(axis=1)]
    assert len(lossy) > 0, "the two catchments should put loss on some segments"
    if key == "flowpath":
        assert set(lossy) == set(catchments), "cat-N should feed exactly flowpath N"
    else:
        import geopandas as gpd
        flowlines = gpd.read_file(_lower_colorado.joinpath("domain", "LowerColorado_HFv4.gpkg"),
                                  layer="flowlines", ignore_geometry=True)
        members = flowlines.loc[flowlines["flowpath_id"].isin([f"fp-{n}" for n in catchments]), "flowline_id"]
        assert set(lossy) == set(members.astype(int)) & set(network.dataframe.index), \
            "cat-N should feed the routed flowlines of fp-N"
    expected = 0.0002 * network.dataframe.loc[lossy, "tw"] * network.dataframe.loc[lossy, "dx"] / HOUR
    np.testing.assert_allclose(loss.loc[lossy].iloc[:, 0], expected, rtol=1e-5,
                               err_msg="loss should be ET rate x top width x length")
