"""Tests for reading NEXOUT lateral-inflow (qlat) files into a HYFeaturesNetwork.

The NEXOUT csv/netcdf inputs are generated in a temporary directory from the
checked-in LowerColorado_TX_v4 channel forcing, and the network is built from
the checked-in LowerColorado_TX_v4 hydrofabric (HFv4.0).
"""
from datetime import datetime
import pathlib

import pandas as pd
import pytest
import xarray as xr

from troute.HYFeaturesNetwork import HYFeaturesNetwork

# Resolve test data relative to this file, not the cwd.
_REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
_LOWER_COLORADO = _REPO_ROOT / "test" / "LowerColorado_TX_v4"
_GEO_FILE = _LOWER_COLORADO / "domain" / "LowerColorado_HFv4.gpkg"
_FORCING_FILE = _LOWER_COLORADO / "channel_forcing" / "LowerColorado_forcing_20230401.nc"

# Column map from test/LowerColorado_TX_v4/test_AnA_V4_HYFeature.yaml
_COLUMNS = {
    "key": "flowpath_id",
    "downstream": "flowpath_toid",
    "dx": "lengthm",
    "n": "n",
    "ncc": "nCC",
    "s0": "So",
    "bw": "BtmWdth",
    "waterbody": "lake_id",
    "tw": "TopWdth",
    "twcc": "TopWdthCC",
    "musk": "MusK",
    "musx": "MusX",
    "cs": "ChSlp",
    "alt": "alt",
}

# Data assimilation disabled, with the structure troute-config's defaults provide.
_NO_DA_PARAMETERS = {
    "streamflow_da": {"streamflow_nudging": False},
    "reservoir_da": {
        "reservoir_persistence_da": {
            "reservoir_persistence_usgs": False,
            "reservoir_persistence_usace": False,
            "reservoir_persistence_canada": False,
        },
        "reservoir_rfc_da": {"reservoir_rfc_forecasts": False},
    },
}

_N_HOURLY_FILES = 2


@pytest.fixture(scope="module")
def qlat_input_folder(tmp_path_factory):
    """Write hourly NEXOUT csv and netcdf qlat files for the first two forcing hours.

    Both formats hold the same values, keyed by nex-<id> nexus ids: a csv with
    columns feature_id,<YYYYmmddHHMM> and a netcdf with a feature_id coordinate,
    a q_lateral variable and a scalar time string, matching what
    HYFeaturesNetwork.read_file expects.
    """
    folder = tmp_path_factory.mktemp("qlat")
    with xr.open_dataset(_FORCING_FILE) as ds:
        ids = [x.decode() if isinstance(x, bytes) else str(x) for x in ds["feature_id"].values]
        for k in range(_N_HOURLY_FILES):
            timestamp = pd.Timestamp(ds["time"].values[k]).strftime("%Y%m%d%H%M")
            values = ds["runoff_rate"].isel(time=k).values
            df = pd.DataFrame({"feature_id": ids, timestamp: values})
            df.to_csv(folder / f"{timestamp}NEXOUT.csv", index=False)
            xr.Dataset(
                {"q_lateral": ("feature_id", values), "time": timestamp},
                coords={"feature_id": ids},
            ).to_netcdf(folder / f"{timestamp}NEXOUT.nc")
    return folder


@pytest.fixture
def network(qlat_input_folder):
    return HYFeaturesNetwork(
        supernetwork_parameters={
            "geo_file_path": _GEO_FILE,
            "columns": _COLUMNS,
        },
        waterbody_parameters={"break_network_at_waterbodies": False},
        data_assimilation_parameters=_NO_DA_PARAMETERS,
        restart_parameters={"start_datetime": datetime(2023, 4, 1)},
        compute_parameters={
            "parallel_compute_method": "serial",
            "compute_kernel": "V02-structured",
            "assume_short_ts": True,
            "cpu_pool": 1,
        },
        forcing_parameters={
            "qlat_input_folder": qlat_input_folder,
            "qts_subdivisions": 12,
            "dt": 300,
            "nts": 12 * _N_HOURLY_FILES,
        },
        hybrid_parameters={},
        preprocessing_parameters={},
        output_parameters={},
        verbose=True,
    )


def _assemble(network):
    qlat_input_folder = pathlib.Path(network.forcing_parameters['qlat_input_folder'])
    all_files = sorted(qlat_input_folder.glob(network.forcing_parameters['qlat_file_pattern_filter']))
    assert(len(all_files) > 0)

    run_sets = network.build_forcing_sets()
    assert(len(run_sets) > 0)
    assert(len(run_sets[0]['qlat_files']) > 0)

    network.assemble_forcings(run_sets[0], )
    assert(network.qlateral.shape[0] > 0)
    # qlateral is zero-padded to every segment, so check that nexus inflows were mapped
    assert((network.qlateral.to_numpy() != 0).any())
    return network.qlateral


def test_read_csv(network):
    network.forcing_parameters['qlat_file_pattern_filter'] = "*NEXOUT.csv"
    _assemble(network)


def test_read_netcdf(network):
    network.forcing_parameters['qlat_file_pattern_filter'] = "*NEXOUT.nc"
    _assemble(network)


def test_csv_and_netcdf_agree(network):
    network.forcing_parameters['qlat_file_pattern_filter'] = "*NEXOUT.csv"
    from_csv = _assemble(network).copy()
    network.forcing_parameters['qlat_file_pattern_filter'] = "*NEXOUT.nc"
    from_netcdf = _assemble(network)

    assert from_csv.shape == (len(network.segment_index), _N_HOURLY_FILES)
    pd.testing.assert_frame_equal(from_csv, from_netcdf)
