"""
Tests for diversion DA: reading the diversion file, reach breaks at receivers, the
observation hold, the donor sink, routing a small network with a diversion, and the
DataAssimilation wiring on the LowerColorado HFv4 test domain.
"""
import logging
from datetime import datetime, timedelta
from pathlib import Path

import geopandas as gpd
import netCDF4
import numpy as np
import pandas as pd
import pytest

from troute.AbstractNetwork import DIVERSION_DONOR_ID, DIVERSION_FILE_KEY, DIVERSION_GAGE_ID, DIVERSION_RECEIVER_ID
from troute.DataAssimilation import (DataAssimilation, add_lastobs_rows, diversion_sink, dry_donors,
                                     hold_last_observation, kernel_columns, place_receiver_rows, receiver_rows)
from troute.HYFeaturesNetwork import HYFeaturesNetwork, read_diversion_file
from troute.hyfeature_network_utilities import build_da_sets
from troute.nhd_network_utilities_v02 import organize_independent_networks
from troute.routing.compute import compute_nhd_routing_v02

LOWER_COLORADO = Path(__file__).parents[3].joinpath("test", "LowerColorado_TX_v4")
GPKG = LOWER_COLORADO.joinpath("domain", "LowerColorado_HFv4.gpkg")
T0 = pd.Timestamp("2023-04-02")
DT = 300                 # routing step, s
STEPS_PER_COLUMN = 12    # qts_subdivisions: hourly lateral inflow, 5-minute routing
HEADER = f"{DIVERSION_DONOR_ID},{DIVERSION_RECEIVER_ID},{DIVERSION_GAGE_ID}\n"
NO_RESERVOIR_DA = {"reservoir_persistence_da": {"reservoir_persistence_usgs": False,
                                                "reservoir_persistence_usace": False},
                   "reservoir_rfc_da": {"reservoir_rfc_forecasts": False}}


# ---------------------------------------------------------------------------
# Reading the diversion file
# ---------------------------------------------------------------------------
def lower_colorado_network(flow_type, diversion_file=None, data_assimilation_parameters=None):
    """HYFeaturesNetwork of the LowerColorado HFv4 test domain, optionally with a diversion file."""
    columns = {
        "key": f"{flow_type}_id", "downstream": f"{flow_type}_toid", "dx": "lengthm",
        "n": "n", "ncc": "nCC", "s0": "So", "bw": "BtmWdth", "waterbody": "lake_id",
        "tw": "TopWdth", "twcc": "TopWdthCC", "musk": "MusK", "musx": "MusX", "cs": "ChSlp", "alt": "alt",
    }
    da = data_assimilation_parameters or {"streamflow_da": {"streamflow_nudging": False},
                                          "reservoir_da": NO_RESERVOIR_DA}
    if diversion_file:
        da = {**da, "diversion_da": {"diversion_file": diversion_file, "diversion_persist_days": 11}}
    return HYFeaturesNetwork(
        {"geo_file_path": GPKG, "columns": columns},
        {"break_network_at_waterbodies": True},
        da,
        {"start_datetime": datetime(2023, 4, 1)},
        {"cpu_pool": 1},
        {"dt": DT, "nts": 24, "qts_subdivisions": STEPS_PER_COLUMN, "max_loop_size": 24,
         "qlat_input_folder": LOWER_COLORADO.joinpath("channel_forcing"),
         "qlat_input_file": "LowerColorado_forcing_20230401.nc", "qlat_file_pattern_filter": "*.nc"},
        hybrid_parameters={}, preprocessing_parameters={}, output_parameters={},
    )


@pytest.fixture(scope="module")
def flowpath_network():
    """The LowerColorado HFv4 network in flowpath mode, built once per module."""
    return lower_colorado_network("flowpath")


def test_read_diversion_file_flowpath(tmp_path, flowpath_network, caplog):
    """Flowpath ids and bare integers map to segments; unknown and lake ids are skipped with a warning naming the key."""
    lake_member = next(iter(flowpath_network.waterbody_connections))
    diversion_file = tmp_path / "diversions.csv"
    diversion_file.write_text(
        HEADER
        + "fp-598163,fp-600703,08159200\n"   # usable
        + "598163,600712,08130700\n"         # bare integers, same donor again
        + "fp-1,fp-600995,08128000\n"        # donor not in the network
        + f"fp-{lake_member},fp-601065,08134250\n"  # donor in a lake
    )
    with caplog.at_level(logging.WARNING):
        diversions = read_diversion_file(diversion_file, flowpath_network.dataframe.index,
                                         flowpath_network.waterbody_connections, pd.DataFrame())
    expected = pd.DataFrame({DIVERSION_DONOR_ID: [598163, 598163], DIVERSION_GAGE_ID: ["08159200", "08130700"]},
                            index=pd.Index([600703, 600712], name=diversions.index.name))
    pd.testing.assert_frame_equal(diversions, expected, check_dtype=False)
    assert "not in the routed network" in caplog.text, "an unknown donor should be reported"
    assert "part of a waterbody" in caplog.text, "a lake donor should be reported"
    assert DIVERSION_FILE_KEY in caplog.text, "warnings should name the config key"


def test_read_diversion_file_row_order(tmp_path, flowpath_network):
    """The diversion table is keyed by receiver id, so the order of the file's rows doesn't matter."""
    rows = ["fp-598163,fp-600703,08159200\n", "fp-598164,fp-600712,08130700\n", "fp-598165,fp-604677,08162000\n"]
    tables = []
    for order in (rows, rows[::-1]):
        diversion_file = tmp_path / "diversions.csv"
        diversion_file.write_text(HEADER + "".join(order))
        tables.append(read_diversion_file(diversion_file, flowpath_network.dataframe.index,
                                          flowpath_network.waterbody_connections, pd.DataFrame()))
    pd.testing.assert_frame_equal(tables[0], tables[1])


@pytest.mark.parametrize("rows, message", [
    ("fp-1,fp-1,01\n", "own receiver"),
    ("fp-1,fp-2,01\nfp-3,fp-2,02\n", "only once"),
    ("fp-1,fp-2,01\nfp-3,fp-4,01\n", "only once"),
])
def test_read_diversion_file_errors(tmp_path, rows, message):
    """A donor equal to its receiver, or a receiver or gage used twice, is an error naming the key."""
    diversion_file = tmp_path / "diversions.csv"
    diversion_file.write_text(HEADER + rows)
    with pytest.raises(ValueError, match=message) as error:
        read_diversion_file(diversion_file, pd.Index([1, 2, 3, 4]), {}, pd.DataFrame())
    assert DIVERSION_FILE_KEY in str(error.value), "the error should name the config key"


def test_read_diversion_file_missing_column_and_no_rows(tmp_path, caplog):
    """A missing column is an error; a file with no usable rows turns the feature off with a warning."""
    diversion_file = tmp_path / "diversions.csv"
    diversion_file.write_text("donor,receiver_id,gage_id\nfp-1,fp-2,01\n")
    with pytest.raises(ValueError, match=DIVERSION_DONOR_ID):
        read_diversion_file(diversion_file, pd.Index([1, 2]), {}, pd.DataFrame())
    diversion_file.write_text(HEADER + "fp-1,fp-2,01\n")
    with caplog.at_level(logging.WARNING):
        diversions = read_diversion_file(diversion_file, pd.Index([5]), {}, pd.DataFrame())
    assert diversions.empty, "no routed donor or receiver should leave no diversions"
    assert "no usable rows" in caplog.text and DIVERSION_FILE_KEY in caplog.text, \
        "the warning should say the file has no usable rows and name the config key"


def test_flowline_mode_uses_outlet_flowline(tmp_path):
    """In flowline mode a flowpath id maps to the flowpath's outlet flowline."""
    diversion_file = tmp_path / "diversions.csv"
    diversion_file.write_text(HEADER + "fp-598163,fp-600703,08159200\n")
    network = lower_colorado_network("flowline", diversion_file)
    receiver = network.diversions.index[0]
    donor = network.diversions.loc[receiver, DIVERSION_DONOR_ID]
    flowlines = gpd.read_file(GPKG, layer="flowlines", ignore_geometry=True)
    flowlines["flowline_id"] = flowlines["flowline_id"].astype(float).astype(int)
    flowpath_of = dict(zip(flowlines["flowline_id"], flowlines["flowpath_id"]))
    toid = dict(zip(flowlines["flowline_id"], flowlines["flowline_toid"].astype(float).astype(int)))
    for segment, flowpath in ((donor, "fp-598163"), (receiver, "fp-600703")):
        assert flowpath_of[segment] == flowpath, f"{segment} should be a flowline of {flowpath}"
        assert flowpath_of.get(toid[segment]) != flowpath, f"{segment} should be the outlet flowline of {flowpath}"


def test_receiver_ends_its_reach(tmp_path, flowpath_network):
    """With a diversion file the receiver is alone in its reach, so segments below see the inserted flow."""
    def reach_of(network, segment):
        """The reach (list of segment ids) that contains segment."""
        return next(r for reaches in network.reaches_by_tailwater.values() for r in reaches if segment in r)
    assert reach_of(flowpath_network, 600703) == [600703, 600702], "without diversions 600703 starts a 2-segment reach"
    diversion_file = tmp_path / "diversions.csv"
    diversion_file.write_text(HEADER + "fp-598163,fp-600703,08159200\n")
    network = lower_colorado_network("flowpath", diversion_file)
    assert reach_of(network, 600703) == [600703], "the receiver should end its reach"
    assert reach_of(network, 600702)[0] == 600702, "the segment below the receiver should start a new reach"


# ---------------------------------------------------------------------------
# Hold and receiver rows
# ---------------------------------------------------------------------------
def test_hold_last_observation():
    """Each time gets the latest observation at or before it, held for less than the horizon; 0 holds nothing."""
    observations = pd.Series([10.0, 20.0], index=pd.DatetimeIndex([T0, T0 + timedelta(hours=1)]))
    times = pd.date_range(T0 - timedelta(minutes=15), T0 + timedelta(hours=4), freq="15min")
    held = hold_last_observation(observations, times, pd.Timedelta(hours=2))
    expected = pd.Series(np.nan, index=times)
    expected[T0:T0 + timedelta(minutes=45)] = 10.0
    expected[T0 + timedelta(hours=1):T0 + timedelta(hours=2, minutes=45)] = 20.0
    np.testing.assert_array_equal(held, expected.to_numpy(), err_msg="hold should end 2 h after each observation")
    held = hold_last_observation(observations, times, pd.Timedelta(0))
    assert np.count_nonzero(~np.isnan(held)) == 2, "with no hold only the observation times have values"


def test_receiver_rows_hold_across_run_sets():
    """The seed carries the last observation into the next run set; the hold ends at the horizon."""
    columns = pd.date_range(T0, periods=25, freq="5min")
    observations = pd.DataFrame({T0 - timedelta(minutes=30): [100.0]}, index=[10])
    rows, seeds = receiver_rows(observations, [10], columns, pd.Timedelta(hours=3), {})
    assert (rows.loc[10] == 100.0).all(), "the value seen 30 min before t0 should be held through the run set"
    assert seeds == {10: (T0 - timedelta(minutes=30), 100.0)}, "the seed should be the latest observation"

    later = pd.date_range(T0 + timedelta(hours=2), periods=25, freq="5min")
    rows, _ = receiver_rows(pd.DataFrame(), [10], later, pd.Timedelta(hours=3), seeds)
    held_until = T0 - timedelta(minutes=30) + timedelta(hours=3)
    assert (rows.loc[10, :held_until - timedelta(minutes=5)] == 100.0).all(), "held from the seed"
    assert rows.loc[10, held_until:].isna().all(), "expired at the horizon"


def test_receiver_rows_restart_matches_carried_seed():
    """Starting fresh from observations that include the last report gives the same row as a carried seed."""
    columns = pd.date_range(T0, periods=25, freq="5min")
    last_report = pd.DataFrame({T0 - timedelta(hours=3): [42.0]}, index=[10])
    carried, _ = receiver_rows(pd.DataFrame(), [10], columns, pd.Timedelta(days=1),
                               {10: (T0 - timedelta(hours=3), 42.0)})
    fresh, _ = receiver_rows(last_report, [10], columns, pd.Timedelta(days=1), {})
    pd.testing.assert_frame_equal(fresh, carried)


def test_receiver_rows_keyed_by_id():
    """Rows come out by receiver id, whatever the order of the observations or receivers."""
    columns = pd.date_range(T0, periods=3, freq="5min")
    observations = pd.DataFrame({T0: [1.0, 2.0]}, index=[10, 20])
    rows, _ = receiver_rows(observations, [10, 20], columns, pd.Timedelta(hours=1), {})
    shuffled, _ = receiver_rows(observations.iloc[::-1], [20, 10], columns, pd.Timedelta(hours=1), {})
    pd.testing.assert_frame_equal(rows, shuffled.loc[rows.index])
    assert rows.loc[20].iloc[0] == 2.0, "receiver 20 should carry its own gage's value"


def test_kernel_columns_and_placement():
    """Receiver rows go into usgs_df by id, extending it to the kernel's columns; other rows are unchanged."""
    nudging = pd.DataFrame([[5.0, 6.0]], index=[30], columns=pd.date_range(T0, periods=2, freq="5min"),
                           dtype="float32")
    columns = kernel_columns(nudging, T0, 4, DT)
    assert list(columns) == list(pd.date_range(T0, periods=5, freq="5min")), "steps 0..4 should exist"
    assert list(kernel_columns(pd.DataFrame(), T0, 4, DT)) == list(columns), "an empty usgs_df starts at t0"
    rows = pd.DataFrame(7.0, index=pd.Index([10], name="link"), columns=columns)
    placed = place_receiver_rows(nudging, rows)
    assert list(placed.index) == [10, 30], "both the receiver and the nudging gage should be present"
    np.testing.assert_array_equal(placed.loc[30].to_numpy()[:2], [5.0, 6.0], err_msg="nudging row unchanged")
    assert placed.loc[30].iloc[2:].isna().all(), "the nudging row is NaN beyond its own data"
    assert placed.dtypes.iloc[0] == np.float32, "the nudging frame's dtype is kept"


def test_add_lastobs_rows():
    """A receiver missing from a lastobs table gets an empty row; an empty table stays empty."""
    lastobs = pd.DataFrame({"time_since_lastobs": [0.0], "lastobs_discharge": [40.0]}, index=[20])
    with_receiver = add_lastobs_rows(lastobs, [10, 20])
    assert list(with_receiver.index) == [20, 10], "receiver 10 should be added"
    assert with_receiver.loc[10].isna().all(), "the added row has no last observation"
    assert add_lastobs_rows(pd.DataFrame(), [10]).empty, "with nudging off there is no lastobs table"


# ---------------------------------------------------------------------------
# Donor sink
# ---------------------------------------------------------------------------
def test_diversion_sink():
    """Each donor column loses the mean of the values its steps insert; shared donors add; others are unchanged."""
    rng = np.random.default_rng(0)
    n_columns = 24
    columns = pd.date_range(T0, periods=n_columns * STEPS_PER_COLUMN + 1, freq="5min")
    rows = pd.DataFrame(rng.uniform(50, 150, (2, len(columns))), index=[10, 11], columns=columns)
    rows.iloc[0, 5] = np.nan   # a missing observation counts as zero
    donor_of_receiver = pd.Series({10: 2, 11: 2})
    qlats = pd.DataFrame(3.0, index=[1, 2, 3, 10, 11], columns=range(n_columns), dtype="float32")
    diverted = diversion_sink(qlats, rows, donor_of_receiver, STEPS_PER_COLUMN)

    inserted = rows.fillna(0.0).to_numpy()
    for column in range(n_columns):
        steps = slice(column * STEPS_PER_COLUMN + 1, (column + 1) * STEPS_PER_COLUMN + 1)
        expected = 3.0 - inserted[:, steps].mean(axis=1).sum()
        assert diverted.loc[2, column] == pytest.approx(expected, abs=1e-3), f"column {column} of the donor"
    removed = (3.0 - diverted.loc[2].astype(float)).sum() * STEPS_PER_COLUMN * DT
    assert removed == pytest.approx(inserted[:, 1:].sum() * DT, rel=1e-6), "volume removed equals volume inserted"
    pd.testing.assert_frame_equal(diverted.drop(index=2), qlats.drop(index=2))
    assert diverted.dtypes.iloc[0] == np.float32, "the lateral inflow dtype is kept"
    assert qlats.loc[2, 0] == 3.0, "the input frame is not modified"


def test_diversion_sink_keyed_by_id():
    """Shuffling the rows of the lateral inflow or of the receiver rows doesn't change any segment's result."""
    columns = pd.date_range(T0, periods=2 * STEPS_PER_COLUMN + 1, freq="5min")
    rows = pd.DataFrame({c: [1.0, 2.0] for c in columns}, index=[10, 11])
    donor_of_receiver = pd.Series({10: 2, 11: 3})
    qlats = pd.DataFrame(5.0, index=[1, 2, 3], columns=range(2))
    diverted = diversion_sink(qlats, rows, donor_of_receiver, STEPS_PER_COLUMN)
    shuffled = diversion_sink(qlats.iloc[::-1], rows.iloc[::-1], donor_of_receiver.iloc[::-1], STEPS_PER_COLUMN)
    pd.testing.assert_frame_equal(diverted, shuffled.loc[diverted.index])
    assert diverted.loc[2, 0] == 4.0 and diverted.loc[3, 0] == 3.0, "each donor loses its own receiver's flow"


# ---------------------------------------------------------------------------
# Routing a three-branch network: donor branch 1-2-3, receiver branch 10-11, other 20-21
# ---------------------------------------------------------------------------
CONNECTIONS = {1: [2], 2: [3], 3: [], 10: [11], 11: [], 20: [21], 21: []}
STEADY = {1: 500.0, 2: 505.0, 3: 510.0, 10: 5.0, 11: 10.0, 20: 5.0, 21: 10.0}


def base_qlats(n_columns=24):
    """500 m3/s enters at the head of the donor branch, 5 m3/s runoff on every other segment."""
    qlats = pd.DataFrame(5.0, index=sorted(CONNECTIONS), columns=range(n_columns), dtype="float32")
    qlats.loc[1] = 500.0
    return qlats


def route(qlats, usgs_df, lastobs_df, method, nts):
    """Route the three-branch network from steady state; return results and flows by segment and step."""
    segments = sorted(CONNECTIONS)
    breaks = set(usgs_df.index)
    independent_networks, reaches_bytw, rconn = organize_independent_networks(CONNECTIONS, set(), breaks)
    param_df = pd.DataFrame(
        {"dt": DT, "bw": 50.0, "tw": 80.0, "twcc": 200.0, "dx": 2000.0, "n": 0.03, "ncc": 0.06,
         "cs": 0.5, "s0": 0.0005, "alt": 0.0}, index=segments)
    q0 = pd.DataFrame({"qu0": STEADY, "qd0": STEADY, "h0": 0.0}).loc[segments]
    results, _ = compute_nhd_routing_v02(
        CONNECTIONS, rconn, {}, reaches_bytw, "V02-structured", method, 1, 1, T0, DT, nts, STEPS_PER_COLUMN,
        independent_networks, param_df, q0, qlats, usgs_df, lastobs_df,
        *[pd.DataFrame()] * 9,
        {"da_decay_coefficient": 120, "diffusive_streamflow_nudging": False},
        True, False, pd.DataFrame(), {}, pd.DataFrame(), False, [None, None, None],
    )
    flows = {segment: r[1][i, 0::3] for r in results for i, segment in enumerate(r[0])}
    return results, pd.DataFrame(flows).T


def diversion_inputs(observed, nts):
    """Receiver rows for receiver 10 (donor 2) from a constant or time-indexed observation series."""
    columns = kernel_columns(pd.DataFrame(), T0, nts, DT)
    observations = pd.DataFrame([observed.reindex(columns).to_numpy()], index=[10], columns=columns)
    rows, _ = receiver_rows(observations, [10], columns, pd.Timedelta(days=11), {})
    return rows, pd.Series({10: 2})


@pytest.mark.parametrize("method", ["serial", "by-network"])
def test_routing_with_nudging_off(method):
    """
    With only the receiver row in usgs_df (nudging off), the receiver carries the
    observation every step, the donor branch settles at Q + r - d, both branch outlets
    change by d, the donor's sink equals the inserted volume, and the third branch is
    unchanged.
    """
    diversion = 100.0
    nts = 24 * STEPS_PER_COLUMN
    rows, donor_of_receiver = diversion_inputs(pd.Series(diversion, index=pd.date_range(T0, periods=nts + 1, freq="5min")), nts)
    diverted_qlats = diversion_sink(base_qlats(), rows, donor_of_receiver, STEPS_PER_COLUMN)
    _, open_loop = route(base_qlats(), pd.DataFrame(), pd.DataFrame(), method, nts)
    results, diverted = route(diverted_qlats, place_receiver_rows(pd.DataFrame(), rows), pd.DataFrame(), method, nts)

    np.testing.assert_allclose(diverted.loc[10], diversion, rtol=1e-6, err_msg="receiver should equal the observation")
    assert diverted.loc[2].iloc[-1] == pytest.approx(500 + 5 - diversion, rel=1e-3), "donor settles at Q + r - d"
    removed = (open_loop.loc[3] - diverted.loc[3]).astype(float)
    gained = (diverted.loc[11] - open_loop.loc[11] + open_loop.loc[10]).astype(float)   # insertion replaces 10's runoff
    np.testing.assert_allclose(removed.iloc[12 * STEPS_PER_COLUMN:], diversion, rtol=1e-3,
                               err_msg="after spin-up the donor branch outlet loses d")
    np.testing.assert_allclose(gained.iloc[12 * STEPS_PER_COLUMN:], diversion, rtol=1e-3,
                               err_msg="after spin-up the receiver branch outlet gains d")
    sink = (base_qlats() - diverted_qlats).loc[2].astype(float).sum() * STEPS_PER_COLUMN * DT
    assert sink == pytest.approx(diversion * nts * DT, rel=1e-6), "the donor's sink equals the inserted volume"
    np.testing.assert_array_equal(diverted.loc[[20, 21]].to_numpy(), open_loop.loc[[20, 21]].to_numpy(),
                                  err_msg="the third branch should be untouched")
    assert dry_donors(results, rows, donor_of_receiver, DT) == [], "the donor never runs dry"


def test_dry_donor_is_reported():
    """A diversion larger than the donor's flow floors the donor at zero and is reported."""
    nts = 2 * STEPS_PER_COLUMN
    rows, donor_of_receiver = diversion_inputs(pd.Series(2000.0, index=pd.date_range(T0, periods=nts + 1, freq="5min")), nts)
    results, diverted = route(diversion_sink(base_qlats(2), rows, donor_of_receiver, STEPS_PER_COLUMN),
                              place_receiver_rows(pd.DataFrame(), rows), pd.DataFrame(), "serial", nts)
    assert (diverted.loc[2] >= 0).all(), "the kernel floors the donor at zero"
    found = dry_donors(results, rows, donor_of_receiver, DT)
    assert len(found) == 1 and found[0][0] == 2 and found[0][1] > 0, "donor 2 should be reported dry"


def test_routing_with_nudging_on():
    """
    With nudging on, the receiver's nudging row is replaced by the held row and added
    to the lastobs table: through a 3-hour gage outage the receiver stays at the held
    value while plain nudging decays, and another gage's branch is unchanged.
    """
    nts = 24 * STEPS_PER_COLUMN
    times = pd.date_range(T0, periods=nts + 1, freq="5min")
    gage_01 = pd.Series(100.0, index=times)
    gage_01[T0 + timedelta(hours=6):T0 + timedelta(hours=9) - timedelta(minutes=5)] = np.nan
    nudging = pd.DataFrame([gage_01.to_numpy(), np.full(len(times), 40.0)], index=[10, 20], columns=times,
                           dtype="float32")
    lastobs = pd.DataFrame({"time_since_lastobs": [0.0], "lastobs_discharge": [40.0]}, index=[20])

    rows, donor_of_receiver = diversion_inputs(gage_01, nts)
    usgs_df = place_receiver_rows(nudging, rows)
    lastobs_df = add_lastobs_rows(lastobs, rows.index)
    _, plain = route(base_qlats(), nudging, lastobs, "by-network", nts)
    _, diverted = route(diversion_sink(base_qlats(), rows, donor_of_receiver, STEPS_PER_COLUMN),
                        usgs_df, lastobs_df, "by-network", nts)

    np.testing.assert_array_equal(diverted.loc[[20, 21]].to_numpy(), plain.loc[[20, 21]].to_numpy(),
                                  err_msg="the other gage's branch should be unchanged")
    np.testing.assert_allclose(diverted.loc[10], 100.0, rtol=1e-6, err_msg="the receiver is held through the outage")
    assert plain.loc[10].min() < 99.0, "without the hold, nudging decays during the outage"


# ---------------------------------------------------------------------------
# DataAssimilation wiring on the LowerColorado domain
# ---------------------------------------------------------------------------
def write_timeslice(folder, time, reports):
    """Write a USGS TimeSlice file at time with reports {gage: discharge in m3/s}, quality 100."""
    name = time.strftime('%Y-%m-%d_%H:%M:%S')
    with netCDF4.Dataset(folder / f"{name}.15min.usgsTimeSlice.ncdf", "w") as ds:
        ds.createDimension("stationIdInd", None)
        ds.createDimension("stationIdStrLen", 15)
        ds.createDimension("timeStrLen", 19)
        station = ds.createVariable("stationId", "S1", ("stationIdInd", "stationIdStrLen"))
        stamp = ds.createVariable("time", "S1", ("stationIdInd", "timeStrLen"))
        discharge = ds.createVariable("discharge", "f4", ("stationIdInd",))
        quality = ds.createVariable("discharge_quality", "i2", ("stationIdInd",))
        for i, (gage, value) in enumerate(reports.items()):
            station[i] = np.array(list(gage.ljust(15)), "S1")
            stamp[i] = np.array(list(name), "S1")
            discharge[i] = value
            quality[i] = 100


def test_data_assimilation_wiring(tmp_path, caplog):
    """
    A real DataAssimilation on the LowerColorado network with nudging off: the receiver
    row comes from the TimeSlice files, divert_qlateral takes it from the donor, and
    without a diversion file divert_qlateral returns its input unchanged.
    """
    diversion = 5.0
    for time in pd.date_range("2023-03-31T23:00", "2023-04-01T03:00", freq="15min"):
        write_timeslice(tmp_path, time, {"08159200": diversion})
    diversion_file = tmp_path / "diversions.csv"
    diversion_file.write_text(HEADER + "fp-598163,fp-600703,08159200\n")
    da_parameters = {"usgs_timeslices_folder": str(tmp_path), "qc_threshold": 1, "interpolation_limit_min": 59,
                     "streamflow_da": {"streamflow_nudging": False}, "reservoir_da": NO_RESERVOIR_DA,
                     "diversion_da": {"diversion_file": diversion_file, "diversion_persist_days": 11}}
    run_parameters = {"dt": DT, "cpu_pool": 1}

    def build(parameters):
        """Network, forcing and a real DataAssimilation object for the first run set."""
        network = lower_colorado_network("flowpath", data_assimilation_parameters=parameters)
        run = network.build_forcing_sets()[0]
        network.assemble_forcings(run)
        da_run = build_da_sets(parameters, [run], network.t0)[0]
        return network, DataAssimilation(network, parameters, run_parameters, {}, True, {}, da_run)

    network, data_assimilation = build(da_parameters)
    assert list(data_assimilation.usgs_df.index) == [600703], "only the receiver row reaches the kernel"
    np.testing.assert_allclose(data_assimilation.usgs_df.loc[600703], diversion, err_msg="receiver row from the files")
    qlats = network.qlateral
    diverted = data_assimilation.divert_qlateral(qlats, STEPS_PER_COLUMN)
    np.testing.assert_allclose(qlats.loc[598163] - diverted.loc[598163], diversion, rtol=1e-5,
                               err_msg="the donor loses the diversion in every column")
    pd.testing.assert_frame_equal(diverted.drop(index=598163), qlats.drop(index=598163))

    off = {key: value for key, value in da_parameters.items() if key != "diversion_da"}
    network, data_assimilation = build(off)
    assert data_assimilation.divert_qlateral(network.qlateral, STEPS_PER_COLUMN) is network.qlateral, \
        "without a diversion file the lateral inflow is passed through"
    assert data_assimilation.usgs_df.empty, "without a diversion file nothing is inserted"

    no_file = {**off, "diversion_da": {"diversion_file": None, "diversion_persist_days": 11}}
    with caplog.at_level(logging.WARNING):
        network, data_assimilation = build(no_file)
    assert DIVERSION_FILE_KEY in caplog.text and "is not set" in caplog.text, \
        "a diversion_da section without a file should warn and name the key"
    assert data_assimilation.divert_qlateral(network.qlateral, STEPS_PER_COLUMN) is network.qlateral, \
        "a diversion_da section without a file leaves lateral inflow unchanged"
