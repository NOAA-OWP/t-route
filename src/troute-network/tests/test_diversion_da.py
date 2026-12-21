"""
Tests for diversion DA: reading the diversion file and reach breaks at receivers, on
the LowerColorado HFv4 test domain.
"""
import logging
from datetime import datetime
from pathlib import Path

import geopandas as gpd
import pandas as pd
import pytest

from troute.AbstractNetwork import DIVERSION_DONOR_ID, DIVERSION_FILE_KEY, DIVERSION_GAGE_ID, DIVERSION_RECEIVER_ID
from troute.HYFeaturesNetwork import HYFeaturesNetwork, read_diversion_file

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
