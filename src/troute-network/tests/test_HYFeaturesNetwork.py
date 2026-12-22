import pytest
from datetime import datetime
from itertools import chain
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

@pytest.mark.parametrize("network", _network_types, indirect=True)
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

#positions in each result tuple returned by compute_nhd_routing_v02
RESULT_SEGMENT_IDS = 0
RESULT_FLOWVELDEPTH = 1

#small enough to split the fixture network into several orders of clusters
CLUSTER_TARGET_SIZE = 1000

def _route_jit_clustered(network, data_assimilation_parameters, subnetwork_list):
    """
    Route the network once with by-subnetwork-jit-clustered on one core.

    Returns the routing results and the subnetwork list to pass to the next call.
    """
    return compute_nhd_routing_v02(
        network.connections,
        network.reverse_network,
        network.waterbody_connections,
        network.reaches_by_tailwater,
        "V02-structured",
        "by-subnetwork-jit-clustered",
        CLUSTER_TARGET_SIZE,
        1, #cpu_pool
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
        subnetwork_list,
    )

def _flowveldepth_by_segment(results):
    """
    Collect the routed segment ids and their flow, velocity and depth from all clusters, sorted by id.
    """
    segment_ids = np.concatenate([result[RESULT_SEGMENT_IDS] for result in results])
    flowveldepth = np.concatenate([result[RESULT_FLOWVELDEPTH] for result in results])
    by_id = np.argsort(segment_ids)
    return segment_ids[by_id], flowveldepth[by_id]

def _cluster_segments(subnetwork_list):
    """
    Copy the segment list of every cached cluster, keyed by (order, cluster).
    """
    return {
        (order, cluster): list(clustered_subns["segs"])
        for order, clusters in subnetwork_list[1].items()
        for cluster, clustered_subns in clusters.items()
    }

@pytest.mark.parametrize("network", ["flowline"], indirect=True)
def test_jit_clustered_reuses_subnetwork_list(network, data_assimilation_parameters):
    """
    Routing with the subnetwork list returned by an earlier call gives the same results as a fresh build.

    by-subnetwork-jit-clustered returns its cluster structure so that later loops reuse it. Each
    cluster is routed together with the upstream segments just outside it. If those were added to
    the cached cluster, the next loop would route them as part of the cluster, without their
    upstream inflow, and get different flows.
    """
    _, subnetwork_list = _route_jit_clustered(network, data_assimilation_parameters, [None, None, None])

    reverse_network = network.reverse_network
    upstreams_outside = 0
    for order, clusters in subnetwork_list[1].items():
        for cluster, clustered_subns in clusters.items():
            cluster_segments = set(clustered_subns["segs"])
            reach_segments = set(chain.from_iterable(clustered_subns["subn_reach_list"]))
            assert cluster_segments == reach_segments, (
                f"cached cluster {cluster} of order {order} should hold only the segments of its reaches after routing"
            )
            upstreams_outside += sum(
                upstream not in cluster_segments
                for segment in cluster_segments
                for upstream in reverse_network[segment]
            )
    assert upstreams_outside > 0, "the test needs clusters with upstream segments outside them"

    cached_segments = _cluster_segments(subnetwork_list)
    results_reused, _ = _route_jit_clustered(network, data_assimilation_parameters, subnetwork_list)
    results_fresh, _ = _route_jit_clustered(network, data_assimilation_parameters, [None, None, None])

    assert _cluster_segments(subnetwork_list) == cached_segments, (
        "routing with a reused subnetwork list should leave its cluster segments unchanged"
    )
    ids_reused, flowveldepth_reused = _flowveldepth_by_segment(results_reused)
    ids_fresh, flowveldepth_fresh = _flowveldepth_by_segment(results_fresh)
    np.testing.assert_array_equal(
        ids_reused, ids_fresh, err_msg="a reused and a fresh subnetwork list should route the same segments"
    )
    np.testing.assert_array_equal(
        flowveldepth_reused, flowveldepth_fresh,
        err_msg="a reused and a fresh subnetwork list should give identical flow, velocity and depth",
    )
