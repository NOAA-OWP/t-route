import pytest
from datetime import datetime
from pathlib import Path
import numpy as np
import pandas as pd
from troute.HYFeaturesNetwork import HYFeaturesNetwork
from troute.routing.compute import compute_nhd_routing_v02
#set the workdir relative to this test config
#and use that to look for test data
_workdir=Path(__file__).parent
_lower_colorado = _workdir.parents[2].joinpath("test", "LowerColorado_TX_v4")

"""
Fixtures for setting up various components for testing
"""

#route the checked-in HFv4.0 LowerColorado domain on flowpaths and on flowlines
_network_types = ["flowpath", "flowline"]

def supernetwork_parameters(type):
    params = {
        "title_string":"HY_Features Test",
        "geo_file_path":_lower_colorado.joinpath("domain", "LowerColorado_HFv4.gpkg"),
        "columns": {
            "key": f"{type}_id",
            "downstream": f"{type}_toid",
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
        },
        "waterbody_null_code": -9999,
        "terminal_code": 0,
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
        "qlat_input_folder": _lower_colorado.joinpath("channel_forcing"),
        "qlat_input_file": "LowerColorado_forcing_20230401.nc",
        "qlat_file_pattern_filter": "*NEXOUT",
        "dt": 300,
        "nts": 40,
        "qts_subdivisions": 12,
        "max_loop_size": 24,
    }

@pytest.fixture
def restart_parameters():
    #first timestamp in the channel forcing file
    return {"start_datetime": datetime(2023, 4, 1)}

@pytest.fixture
def network(request, waterbody_parameters, data_assimilation_parameters, restart_parameters,
            compute_parameters, forcing_parameters):
    type = request.param
    network = HYFeaturesNetwork(
        supernetwork_parameters(type),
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
    #every nexus maps to segments that exist in the network
    assert network.nexus_dict
    segments = set(network.dataframe.index)
    assert all(int(s) in segments for ids in network.nexus_dict.values() for s in ids)

def _route(network, data_assimilation_parameters):
    """Route the network for 40 steps of 300 s and return the results per tailwater."""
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
    return results

@pytest.mark.parametrize("network", _network_types, indirect=True)
def test_routable(network, data_assimilation_parameters):
        #This is really more of an integration test
        #but it is here to ensure that the data structure works as intended
        #when passed off to the router
        results = _route(network, data_assimilation_parameters)

        routed_segments = set().union(*(result[0] for result in results))
        assert routed_segments == set(network.dataframe.index)

@pytest.mark.parametrize("waterbody_parameters", [{"break_network_at_waterbodies": True}])
@pytest.mark.parametrize("network", _network_types, indirect=True)
def test_lake_below_lake_is_routed(network, data_assimilation_parameters):
    """
    Lake 5655330 has one inflow, lake 5655274. It should receive that lake's
    outflow and release water of its own.
    """
    upper_lake = 5655274
    lower_lake = 5655330
    assert network.reverse_network[lower_lake] == [upper_lake], (
        "the test needs a lake whose only inflow is another lake"
    )

    outflow = {}
    inflow = {}
    for result in _route(network, data_assimilation_parameters):
        ids = result[0]
        flow_velocity_depth = result[1]
        reservoir_inflow = result[6]
        for lake in (upper_lake, lower_lake):
            for row in np.flatnonzero(ids == lake):
                outflow[lake] = flow_velocity_depth[row, ::3]
                inflow[lake] = reservoir_inflow[row]

    assert (outflow[lower_lake] > 0).all(), "the lower lake should release water"
    # assume_short_ts is on, so inflow is the upstream flow of the previous step
    np.testing.assert_array_equal(
        inflow[lower_lake][1:],
        outflow[upper_lake][:-1],
        err_msg="the lower lake should receive the upper lake's outflow",
    )
