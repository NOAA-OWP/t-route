import pytest
from datetime import datetime
from pathlib import Path
import geopandas as gpd
import pandas as pd
from troute.HYFeaturesNetwork import HYFeaturesNetwork
from troute.routing.compute import compute_nhd_routing_v02
#set the workdir relative to this test config
#and use that to look for test data
_workdir=Path(__file__).parent

"""
Fixtures for setting up various components for testing
"""

#read_geo_file only assigns `nexus` for .gpkg files, so reading .json raises
#UnboundLocalError. strict: once that is fixed these cases fail as XPASS and
#this marker should be removed.
_json_read_bug = pytest.mark.xfail(
    raises=UnboundLocalError,
    strict=True,
    reason="HYFeaturesNetwork.read_geo_file does not define `nexus` for .json geo files",
)
_network_types = ["gpkg", pytest.param("json", marks=_json_read_bug)]

#With the hydrofabric v1 layout (data/hy_network.gpkg as checked in) the flowpaths
#layer pattern matches 'flowpath_edge_list', so dx and s0 are lost and routing
#raises KeyError. strict: remove this case's marker once layer matching handles it.
_v1_layer_match_bug = pytest.mark.xfail(
    raises=KeyError,
    strict=True,
    reason="HYFeaturesNetwork reads the v1 'flowpath_edge_list' layer as flowpaths",
)
_routable_types = _network_types + [pytest.param("gpkg-v1", marks=_v1_layer_match_bug)]

def current_layout_geopackage(directory):
    """
    Copy the test network into a geopackage with the current hydrofabric layout.

    data/hy_network.gpkg was written by make_test_network.py from a hydrofabric v1
    geopackage, which also has a 'flowpath_edge_list' layer. HYFeaturesNetwork finds
    layers with an unanchored regex search in stored layer order, and its flowpaths
    pattern also matches 'flowpath_edge_list' (and 'flowpath_attributes'). So only the
    'flowpaths' and 'flowpath_attributes' layers are copied, with 'flowpaths' written
    first, as in the current hydrofabric (e.g. test/LowerColorado_TX_v4).
    The checked-in v1 layout itself is covered by the 'gpkg-v1' routable case.
    """
    source = _workdir.joinpath("data/hy_network.gpkg")
    geo_file = Path(directory).joinpath("hy_network.gpkg")
    for layer in ("flowpaths", "flowpath_attributes"):
        gpd.read_file(source, layer=layer).to_file(geo_file, layer=layer, driver="GPKG")
    return geo_file

def supernetwork_parameters(type, tmp_path):
    if( type == 'gpkg'):
       geo_file =  current_layout_geopackage(tmp_path)
       edge_list = None
    elif( type == 'gpkg-v1'):
       geo_file =  _workdir.joinpath("data/hy_network.gpkg")
       edge_list = None
    elif( type == 'json'):
        geo_file =  _workdir.joinpath("data/flowpath_attributes.json")
        edge_list = _workdir.joinpath("data/flowpath_edge_list.json")
    params = {
        "title_string":"HY_Features Test",
        "geo_file_path":geo_file,
        "flowpath_edge_list":edge_list,
        "columns": {
            #link????
            "key": "id",
            "downstream": "toid",
            "dx": "lengthkm",
            "n": "n",  # TODO: rename to `manningn`
            "ncc": "nCC",  # TODO: rename to `mannningncc`
            "s0": "slope_percent",  # TODO: rename to `bedslope`
            "bw": "BtmWdth",  # TODO: rename to `bottomwidth`
            "waterbody": "NHDWaterbodyComID",
            "tw": "TopWdth",  # TODO: rename to `topwidth`
            "twcc": "TopWdthCC",  # TODO: rename to `topwidthcc`
            #alt: "alt",
            "musk": "MusK",
            "musx": "MusX",
            "cs": "ChSlp"  # TODO: rename to `sideslope`
        },
        "waterbody_null_code": -9999,
        "terminal_code": 0,
        "waterbody_null_code": -9999,
        "driver_string": "NetCDF",
        "layer_string": 0
    }
    return params

@pytest.fixture
def waterbody_parameters():
    return {}

@pytest.fixture
def data_assimilation_parameters():
    #data assimilation off, with the structure troute-config's defaults provide
    return {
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

@pytest.fixture
def compute_parameters():
    return {"cpu_pool": 1}

@pytest.fixture
def forcing_parameters():
    return {
        "qlat_input_folder": _workdir.joinpath("data"),
        "qlat_file_pattern_filter": "nex-*",
        "dt": 300,
        "nts": 40,
        "qts_subdivisions": 12,
    }

@pytest.fixture
def restart_parameters():
    #first timestamp in data/nex-*_output.csv
    return {"start_datetime": datetime(2015, 12, 1)}

@pytest.fixture
def network(request, tmp_path, waterbody_parameters, data_assimilation_parameters, restart_parameters,
            compute_parameters, forcing_parameters):
    type = request.param
    network = HYFeaturesNetwork(
        supernetwork_parameters(type, tmp_path),
        waterbody_parameters,
        data_assimilation_parameters,
        restart_parameters,
        compute_parameters,
        forcing_parameters,
        hybrid_parameters={},
        preprocessing_parameters={},
        output_parameters={},
        verbose=True,
        showtiming=False,
    )
    run_sets = network.build_forcing_sets()
    network.assemble_forcings(run_sets[0])
    return network

@pytest.mark.parametrize("network", _network_types, indirect=True)
def test_init(network):
    #This isn't really nessicary since init is done by the fixture
    #errors in init will be caught and shown in the test
    #this test just gives a clear indication that inititalization
    #is working, instead of infering it from non failure of the fixture creation
    pass

@pytest.mark.parametrize("network", _routable_types, indirect=True)
def test_routable(network, data_assimilation_parameters):
        #This is really more of an integration test
        #but it is here to ensure that the data structure works as intended
        #when passed off to the router
        compute_func = "V02-structured"

        results, _ = compute_nhd_routing_v02(
        network.connections,
        network.reverse_network,
        network.waterbody_connections,
        network.reaches_by_tailwater,
        compute_func,
        "by-network",
        1,
        # The default here might be the whole network or some percentage...
        None,
        network.t0,
        300, #dt
        40, #nts
        12, #qts_subs
        network.independent_networks,
        network.dataframe,
        network.q0,
        network.qlateral,
        pd.DataFrame(), #usgs_df
        pd.DataFrame(), #lastobs_df
        pd.DataFrame(), #reservoir_usgs_df
        pd.DataFrame(), #reservoir_usgs_param_df
        pd.DataFrame(), #reservoir_usace_df
        pd.DataFrame(), #reservoir_usace_param_df
        pd.DataFrame(), #reservoir_rfc_df
        pd.DataFrame(), #reservoir_rfc_param_df
        pd.DataFrame(), #great_lakes_df
        pd.DataFrame(), #great_lakes_param_df
        pd.DataFrame(), #great_lakes_climatology_df
        {}, #da_parameter_dict
        True, #assume_short_ts
        False, #return_courant
        network.waterbody_dataframe,
        data_assimilation_parameters,
        network.waterbody_types_dataframe,
        network.waterbody_type_specified,
        {}, #subnetwork_list
    )

        routed_segments = set().union(*(result[0] for result in results))
        assert routed_segments == set(network.dataframe.index)
