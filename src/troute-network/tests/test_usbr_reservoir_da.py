"""Tests for USBR reservoir persistence DA (reservoir type 7).

The HFv4.0 test domain has no usbr- hydrolocations. The fixtures copy its geopackage
to a temporary folder and add gage hydrolocations there, and the reader tests write
synthetic USBR TimeSlice files.
"""
import logging
import shutil
from datetime import datetime
from pathlib import Path

import netCDF4
import numpy as np
import pandas as pd
import pyogrio
import pytest

from troute import nhd_io
from troute.DataAssimilation import _create_reservoir_df
from troute.HYFeaturesNetwork import HYFeaturesNetwork
from troute.hyfeature_network_utilities import build_da_sets
from troute.routing.compute import compute_nhd_routing_v02

LOWER_COLORADO = Path(__file__).parents[3].joinpath("test", "LowerColorado_TX_v4")
GEOPACKAGE = LOWER_COLORADO.joinpath("domain", "LowerColorado_HFv4.gpkg")
T0 = datetime(2023, 4, 1)

USBR_TYPE = 7
USGS_TYPE = 2
USACE_TYPE = 3
RFC_TYPE = 4

USBR_LAKE = 5654592       # no gage in the test domain; outlet fp-599500
USBR_LAKE_FP = "fp-599500"
SHARED_LAKE = 5655274     # no gage in the test domain; outlet fp-600556
SHARED_LAKE_FP = "fp-600556"
RFC_LAKE = 120053389      # has rfc-SAGT2 on its outlet fp-601060
RFC_LAKE_FP = "fp-601060"

# Every case the crosswalk tests need, in one geopackage: a USBR-only lake, a USBR gage
# on an RFC lake, and a lake with a USGS gage and two USBR gages.
ALL_CASES_GAGES = [
    (USBR_LAKE_FP, "usbr-491"),
    (RFC_LAKE_FP, "usbr-100"),
    (SHARED_LAKE_FP, "nwis-08150000|usbr-300|usbr-200"),
]
SINGLE_USBR_GAGE = [(USBR_LAKE_FP, "usbr-491")]

CFS_TO_CMS = 0.028316846592
TIMESLICE_SUFFIX = ".15min.usbrTimeSlice.ncdf"
TIME_FORMAT = "%Y-%m-%d_%H:%M:%S"


def _geopackage_with_gages(folder, gages):
    """Copy the test geopackage and add gage hydrolocations (flowpath_id, hl_reference)."""
    path = Path(folder, "LowerColorado_HFv4.gpkg")
    shutil.copy(GEOPACKAGE, path)
    hydrolocations = pyogrio.read_dataframe(path, layer="hydrolocations")
    added = hydrolocations.iloc[[0] * len(gages)].copy()
    added["flowpath_id"] = [flowpath for flowpath, _ in gages]
    added["hl_reference"] = [reference for _, reference in gages]
    added["hl_class"] = "gage"
    hydrolocations = pd.concat([hydrolocations, added], ignore_index=True)
    pyogrio.write_dataframe(hydrolocations, path, layer="hydrolocations",
                            layer_options={"OVERWRITE": "YES"})
    return path


@pytest.fixture(scope="module")
def all_cases_gpkg(tmp_path_factory):
    return _geopackage_with_gages(tmp_path_factory.mktemp("all_cases"), ALL_CASES_GAGES)


@pytest.fixture(scope="module")
def single_usbr_gpkg(tmp_path_factory):
    return _geopackage_with_gages(tmp_path_factory.mktemp("single_usbr"), SINGLE_USBR_GAGE)


def _da_parameters(usgs=False, usbr=False, rfc=False):
    return {
        "streamflow_da": {"streamflow_nudging": False},
        "reservoir_da": {
            "reservoir_persistence_da": {
                "reservoir_persistence_usgs": usgs,
                "reservoir_persistence_usace": False,
                "reservoir_persistence_usbr": usbr,
            },
            "reservoir_rfc_da": {"reservoir_rfc_forecasts": rfc},
        },
    }


def _build_network(geo_file, da_parameters, mode="flowpath"):
    """Build an HYFeatures network on the LowerColorado forcing, in flowpath or flowline mode."""
    columns = {
        "key": f"{mode}_id", "downstream": f"{mode}_toid", "dx": "lengthm", "n": "n",
        "ncc": "nCC", "s0": "So", "bw": "BtmWdth", "waterbody": "lake_id", "tw": "TopWdth",
        "twcc": "TopWdthCC", "musk": "MusK", "musx": "MusX", "cs": "ChSlp", "alt": "alt",
    }
    network = HYFeaturesNetwork(
        {"geo_file_path": geo_file, "columns": columns,
         "waterbody_null_code": -9999, "terminal_code": 0},
        {"break_network_at_waterbodies": True},
        da_parameters,
        {"start_datetime": T0},
        {"cpu_pool": 1, "data_assimilation_parameters": da_parameters},
        {"qlat_input_folder": LOWER_COLORADO.joinpath("channel_forcing"),
         "qlat_input_file": "LowerColorado_forcing_20230401.nc", "qlat_file_pattern_filter": "*NEXOUT",
         "dt": 300, "nts": 40, "qts_subdivisions": 12, "max_loop_size": 24},
        hybrid_parameters={}, preprocessing_parameters={}, output_parameters={},
        verbose=False, showtiming=False,
    )
    run_sets = network.build_forcing_sets()
    network.assemble_forcings(run_sets[0])
    return network


def _lakes_of_type(network, reservoir_type):
    types = network.waterbody_types_dataframe["reservoir_type"]
    return set(types.index[types == reservoir_type])


def _write_timeslice(folder, stamp, stations, discharge, units="m^3/s", dtype="f4"):
    """Write one TimeSlice file in the USGS layout and return its name."""
    name = stamp.strftime(TIME_FORMAT) + TIMESLICE_SUFFIX
    with netCDF4.Dataset(Path(folder, name), "w") as ds:
        ds.createDimension("stationIdInd", None)
        ds.createDimension("stationIdStrLen", 15)
        ds.createDimension("timeStrLen", 19)
        station_ids = ds.createVariable("stationId", "S1", ("stationIdInd", "stationIdStrLen"))
        times = ds.createVariable("time", "S1", ("stationIdInd", "timeStrLen"))
        flow = ds.createVariable("discharge", dtype, ("stationIdInd",))
        if units is not None:
            flow.units = units
        quality = ds.createVariable("discharge_quality", "i2", ("stationIdInd",))
        # Character arrays built directly; netCDF4.stringtochar output fails to assign
        # in some netCDF4 versions (1.7.4).
        station_ids[:] = np.array([list(station.ljust(15)) for station in stations], dtype="S1")
        times[:] = np.array([list(stamp.strftime(TIME_FORMAT))] * len(stations), dtype="S1")
        flow[:] = np.asarray(discharge)
        quality[:] = 100
    return name


# Crosswalk and type assignment

@pytest.mark.parametrize("mode", ["flowpath", "flowline"])
def test_usbr_gages_make_type_7(all_cases_gpkg, mode):
    """With only USBR DA on, every lake with a usbr- gage becomes type 7 and gets one crosswalk row."""
    network = _build_network(all_cases_gpkg, _da_parameters(usbr=True), mode)
    usbr_lakes = _lakes_of_type(network, USBR_TYPE)
    assert usbr_lakes == {USBR_LAKE, SHARED_LAKE, RFC_LAKE}, f"type 7 lakes: {usbr_lakes}"
    crosswalk = network.usbr_lake_gage_crosswalk
    assert set(crosswalk.index) == usbr_lakes, "the USBR crosswalk should list exactly the type 7 lakes"
    assert crosswalk.loc[USBR_LAKE, "usbr_gage_id"] == "491", "the gage id is the part after usbr-"
    nudging_gages = set(network.gages.get("gages", {}).values())
    assert "491" not in nudging_gages, "usbr gages must stay out of the nudging crosswalk"


def test_two_usbr_gages_on_one_lake(all_cases_gpkg, caplog):
    """A lake with two usbr- gages uses the first by gage id and the warning names the other."""
    with caplog.at_level(logging.WARNING):
        network = _build_network(all_cases_gpkg, _da_parameters(usbr=True))
    used = network.usbr_lake_gage_crosswalk.loc[SHARED_LAKE, "usbr_gage_id"]
    assert used == "200", f"expected the lower gage id 200, got {used}"
    assert "more than one USBR gage" in caplog.text, "a warning should report the extra gage"
    assert "300" in caplog.text, "the warning should name the unused gage"


def test_rfc_and_usgs_take_priority(all_cases_gpkg):
    """With RFC, USGS and USBR DA all on, RFC and USGS lakes keep their types."""
    network = _build_network(all_cases_gpkg, _da_parameters(usgs=True, usbr=True, rfc=True))
    types = network.waterbody_types_dataframe["reservoir_type"]
    assert types[RFC_LAKE] == RFC_TYPE, "RFC outranks USBR"
    assert types[SHARED_LAKE] == USGS_TYPE, "USGS outranks USBR"
    assert types[USBR_LAKE] == USBR_TYPE, "a lake with only a usbr- gage is type 7"


def test_usbr_used_when_usgs_off(all_cases_gpkg):
    """A lake with nwis- and usbr- gages runs USBR DA when USGS persistence is off."""
    network = _build_network(all_cases_gpkg, _da_parameters(usbr=True, rfc=True))
    types = network.waterbody_types_dataframe["reservoir_type"]
    assert types[SHARED_LAKE] == USBR_TYPE, "only enabled sources compete for a lake"
    assert types[RFC_LAKE] == RFC_TYPE, "RFC still outranks USBR"


def test_flag_on_without_usbr_gages_warns(caplog):
    """On a hydrofabric without usbr- gages, the flag logs a warning and assigns no type 7."""
    with caplog.at_level(logging.WARNING):
        network = _build_network(GEOPACKAGE, _da_parameters(usbr=True))
    assert "no usbr gages on lakes" in caplog.text, "the flag must not silently do nothing"
    assert not _lakes_of_type(network, USBR_TYPE), "no lake should become type 7"
    assert network.usbr_lake_gage_crosswalk.empty, "the USBR crosswalk should be empty"


def test_flag_off_ignores_usbr_gages(all_cases_gpkg):
    """With the flag off, usbr- gages change nothing."""
    network = _build_network(all_cases_gpkg, _da_parameters())
    assert not _lakes_of_type(network, USBR_TYPE), "no lake should become type 7 with the flag off"


# Routing

@pytest.fixture(scope="module")
def usbr_network(single_usbr_gpkg):
    return _build_network(single_usbr_gpkg, _da_parameters(usbr=True))


def _observations(values):
    """Observations for USBR_LAKE on the 15-minute grid from T0."""
    columns = pd.date_range(T0, periods=len(values), freq="15min")
    return pd.DataFrame([values], index=[USBR_LAKE], columns=columns, dtype="float64")


def _route(network, types, observations, as_usace=False):
    """Route the test window with the observations given to the USBR (or USACE) inputs."""
    state = pd.DataFrame(
        {"update_time": 0.0, "prev_persisted_outflow": np.nan,
         "persistence_update_time": 0.0, "persistence_index": 0.0},
        index=observations.index)
    empty = pd.DataFrame()
    if as_usace:
        usace_obs = observations
        usace_state = state
        usbr_obs = empty
        usbr_state = empty
    else:
        usace_obs = empty
        usace_state = empty
        usbr_obs = observations
        usbr_state = state
    results, _ = compute_nhd_routing_v02(
        network.connections, network.reverse_network, network.waterbody_connections,
        network.reaches_by_tailwater, "V02-structured", "by-network", 1, None,
        network.t0, 300, 40, 12, network.independent_networks, network.dataframe,
        network.q0, network.qlateral,
        empty, empty,               # usgs_df, lastobs_df
        empty, empty,               # reservoir_usgs_df, param
        usace_obs, usace_state,     # reservoir_usace_df, param
        empty, empty,               # reservoir_rfc_df, param
        empty, empty, empty,        # great lakes
        {}, True, False,
        network.waterbody_dataframe, _da_parameters(usbr=True), types,
        network.waterbody_type_specified, {},
        reservoir_usbr_df=usbr_obs, reservoir_usbr_param_df=usbr_state,
    )
    return results


def _lake_result(results, lake):
    """Return the network result holding the lake and the lake's outflow series."""
    for result in results:
        rows = np.flatnonzero(result[0] == lake)
        if rows.size:
            return result, result[1][rows[0], 0::3]
    raise KeyError(lake)


def _first_segment(result):
    return int(result[0].min())


def test_usbr_matches_usace(usbr_network):
    """The same lake and observations give identical results as type 7 (USBR) and type 3 (USACE)."""
    observations = _observations([3.0] * 4 + [np.nan] * 10)
    types = usbr_network.waterbody_types_dataframe.copy()
    as_usbr = _route(usbr_network, types.copy(), observations)
    types.loc[USBR_LAKE, "reservoir_type"] = USACE_TYPE
    as_usace = _route(usbr_network, types, observations, as_usace=True)

    pairs = zip(sorted(as_usbr, key=_first_segment), sorted(as_usace, key=_first_segment))
    for usbr_result, usace_result in pairs:
        np.testing.assert_array_equal(usbr_result[0], usace_result[0], err_msg="segment ids differ")
        np.testing.assert_array_equal(usbr_result[1], usace_result[1],
                                      err_msg="flow, velocity or depth differ between USBR and USACE")
        for usbr_state, usace_state in zip(usbr_result[10], usace_result[5]):
            np.testing.assert_array_equal(usbr_state, usace_state,
                                          err_msg="USBR state (item 10) should equal USACE state (item 5)")
    result, _ = _lake_result(as_usbr, USBR_LAKE)
    assert list(result[10][0]) == [USBR_LAKE], "the USBR state should list the USBR lake"
    assert len(result[5][0]) == 0, "the USACE state should be empty in the USBR run"


def test_usbr_outflow_persists(usbr_network):
    """One observation at T0 and none after it is held as the lake outflow for the whole window."""
    types = usbr_network.waterbody_types_dataframe
    _, open_loop = _lake_result(_route(usbr_network, types.copy(), _observations([np.nan] * 14)), USBR_LAKE)
    result, outflow = _lake_result(
        _route(usbr_network, types.copy(), _observations([3.0] + [np.nan] * 13)), USBR_LAKE)
    np.testing.assert_allclose(outflow, 3.0, rtol=1e-6, err_msg="the observed release should persist")
    assert not np.allclose(open_loop, 3.0), "without observations the lake should run level pool"
    assert result[10][2][0] == pytest.approx(3.0), "the persisted release should be returned as state"


# Run sets, reader and units

def test_build_da_sets_usbr_only(tmp_path):
    """A USBR-only config lists the USBR files of each run set, including a sparse folder."""
    _write_timeslice(tmp_path, datetime(2023, 4, 1), ["491"], [5.0])
    _write_timeslice(tmp_path, datetime(2023, 4, 2), ["491"], [6.0])
    params = _da_parameters(usbr=True)
    params["usbr_timeslices_folder"] = tmp_path
    run_sets = [{"timestamps": (datetime(2023, 4, 1, 1), datetime(2023, 4, 1, 12))},
                {"timestamps": (datetime(2023, 4, 1, 13), datetime(2023, 4, 2, 0))}]
    da_sets = build_da_sets(params, run_sets, T0)
    first_day = "2023-04-01_00:00:00" + TIMESLICE_SUFFIX
    second_day = "2023-04-02_00:00:00" + TIMESLICE_SUFFIX
    assert da_sets[0]["usbr_timeslice_files"] == [first_day], "run set 0 should see the first daily file"
    assert da_sets[1]["usbr_timeslice_files"] == [second_day], "run set 1 should see the second daily file"

    params["reservoir_da"]["reservoir_persistence_da"]["reservoir_persistence_usbr"] = False
    flag_off = build_da_sets(params, run_sets, T0)
    assert all("usbr_timeslice_files" not in da_set for da_set in flag_off), \
        "with the flag off no USBR files should be listed"


@pytest.mark.parametrize("units, expected", [
    ("ft^3/s", 100 * CFS_TO_CMS),
    ("ft3 s-1", 100 * CFS_TO_CMS),
    ("cfs", 100 * CFS_TO_CMS),
    ("m^3/s", 100.0),
    (None, 100.0),
])
def test_read_timeslice_units(tmp_path, units, expected):
    """Discharge labeled in cubic feet per second is converted; any other label or none is not."""
    name = _write_timeslice(tmp_path, T0, ["491"], [100], units=units, dtype="i8")
    observations, _ = nhd_io._read_timeslice_file(tmp_path / name)
    value = observations.loc["491"].iloc[0]
    assert value == pytest.approx(expected, rel=1e-12), f"units {units!r}: read {value}, expected {expected}"


def test_create_reservoir_df_usbr(usbr_network, tmp_path):
    """USBR observations are read by lake id onto the 15-minute grid, in m3/s."""
    files = [_write_timeslice(tmp_path, T0, ["491", "999"], [100, 50], units="ft^3/s", dtype="i8")]
    observations, state = _create_reservoir_df(
        {"usbr_timeslices_folder": tmp_path}, {}, {}, {"cpu_pool": 1},
        usbr_network, {"usbr_timeslice_files": files},
        usbr_network.usbr_lake_gage_crosswalk, "usbr")
    assert list(observations.index) == [USBR_LAKE], "only the crosswalked station should be kept"
    assert observations.columns[0] == pd.Timestamp(T0), "the grid should start at t0"
    assert observations.iloc[0, 0] == pytest.approx(100 * CFS_TO_CMS), "the value should be in m3/s"
    assert list(state.index) == [USBR_LAKE], "the initial state should list the same lake"


def test_create_reservoir_df_without_usbr_lakes(usbr_network, tmp_path):
    """With no USBR lakes, files are not read and both frames are empty."""
    files = [_write_timeslice(tmp_path, T0, ["491"], [100], units="ft^3/s", dtype="i8")]
    observations, state = _create_reservoir_df(
        {"usbr_timeslices_folder": tmp_path}, {}, {}, {"cpu_pool": 1},
        usbr_network, {"usbr_timeslice_files": files}, pd.DataFrame(), "usbr")
    assert observations.empty, "no observations should be read without USBR lakes"
    assert state.empty, "no state should be created without USBR lakes"
