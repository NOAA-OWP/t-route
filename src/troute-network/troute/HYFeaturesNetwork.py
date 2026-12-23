from .AbstractNetwork import AbstractNetwork
import pandas as pd
import numpy as np
import geopandas as gpd
import time
import json
from pathlib import Path
import pyarrow.parquet as pq
from itertools import chain
from joblib import delayed, Parallel
from collections import defaultdict
import xarray as xr
from datetime import datetime
from pprint import pformat
import os
import fiona
import troute.nhd_io as nhd_io #FIXME
from troute.nhd_network import reverse_dict, extract_connections, reverse_network, reachable
from .rfc_lake_gage_crosswalk import get_rfc_lake_gage_crosswalk, get_great_lakes_climatology
import re
import logging

LOG = logging.getLogger('')

DEFAULT_ET_VARIABLE = "ACTUAL_ET"
CATCHMENT_IDS_VARIABLE = "catchment_ids"
CATCHMENT_PREFIX = "cat-"
FLOWPATH_PREFIX = "fp-"
SECONDS_PER_HOUR = 3600.0
ET_DEPTH_UNITS = {"m": 1.0, "mm": 1.0e-3}
"""Depth per output step: factor to metres."""
ET_RATE_UNITS = {
    "m s-1": 1.0,
    "m/s": 1.0,
    "mm s-1": 1.0e-3,
    "mm/s": 1.0e-3,
    "m h-1": 1.0 / SECONDS_PER_HOUR,
    "m/h": 1.0 / SECONDS_PER_HOUR,
    "mm h-1": 1.0e-3 / SECONDS_PER_HOUR,
    "mm/h": 1.0e-3 / SECONDS_PER_HOUR,
}
"""Rate: factor to metres per second."""
METERS_PER_KM = 1000.0
__verbose__ = False
__showtiming__ = False

def find_layer_name(layers, pattern):
    """
    Find a layer name in the list of layers that fully matches the regex pattern.
    A full match is required so, e.g., 'flowpaths' does not match 'flowpath-attributes'.
    """
    for layer in layers:
        if re.fullmatch(pattern, layer, re.IGNORECASE):
            return layer
    return None

def read_geopkg(file_path, compute_parameters, waterbody_parameters, supernetwork_parameters, cpu_pool):
    # Retrieve available layers from the GeoPackage
    available_layers = fiona.listlayers(file_path)

    # patterns for the layers we want to find
    # Read either flowpath or flowline tables depending on user input:
    flow_type = supernetwork_parameters.get('columns').get('key')
    if "line" in flow_type:
        layer_patterns = {
            'flowpaths': r'flow[-_]?lines?|flow[-_]?lines?',
            'flowpath_attributes': r'flow[-_]?line[-_]?attributes?',
            'lakes': r'lakes?',
            'nexus': r'nexus?',
            'network': r'network',
            'hydrolocations': r'hydrolocations'
        }
    else: # Default to flowpaths
        layer_patterns = {
            'flowpaths': r'flow[-_]?paths?',
            'flowpath_attributes': r'flow[-_]?path[-_]?attributes?',
            'lakes': r'lakes?',
            'nexus': r'nexus?',
            'network': r'network',
            'hydrolocations': r'hydrolocations'
        }

    # Match available layers to the patterns
    matched_layers = {key: find_layer_name(available_layers, pattern) 
                      for key, pattern in layer_patterns.items()}
    
    layers_to_read = ['flowpaths', 'flowpath_attributes']
    
    if waterbody_parameters.get('break_network_at_waterbodies', False):
        layers_to_read.extend(['lakes', 'nexus']) #NOTE: 'network' layer for hfv3 beta testing, might need to remove later...

    data_assimilation_parameters = compute_parameters.get('data_assimilation_parameters', {})
    da = False
    if any([
        data_assimilation_parameters.get('streamflow_da', {}).get('streamflow_nudging', False),
        data_assimilation_parameters.get('reservoir_da', {}).get('reservoir_persistence_usgs', False),
        data_assimilation_parameters.get('reservoir_da', {}).get('reservoir_persistence_usace', False),
        data_assimilation_parameters.get('reservoir_da', {}).get('reservoir_rfc_da', {}).get('reservoir_rfc_forecasts', False)
    ]):
        layers_to_read.append('hydrolocations')
        da = True

    hybrid_parameters = compute_parameters.get('hybrid_parameters', {})
    if hybrid_parameters.get('run_hybrid_routing', False):
        layers_to_read.append('nexus')

    # Filter out any repeat layers:
    layers_to_read = list(set(layers_to_read))
    
    # Function that read a layer from the geopackage
    def read_layer(layer_name):
        if layer_name:
            try:
                return gpd.read_file(file_path, layer=layer_name)
            except Exception as e:
                print(f"Error reading {layer_name}: {e}")
                return pd.DataFrame()
        return pd.DataFrame()
       
    # Retrieve geopackage information using matched layer names
    if cpu_pool > 1:
        with Parallel(n_jobs=min(cpu_pool, len(layers_to_read))) as parallel:
            gpkg_list = parallel(delayed(read_layer)(matched_layers[layer]) for layer in layers_to_read)
        
        table_dict = {layers_to_read[i]: gpkg_list[i] for i in range(len(layers_to_read))}
    else:
        table_dict = {layer: read_layer(matched_layers[layer]) for layer in layers_to_read}
    
    # Handle different key column names between flowpaths and flowpath_attributes
    flowpaths_df = table_dict.get('flowpaths', pd.DataFrame())
    flowpath_attributes_df = table_dict.get('flowpath_attributes', pd.DataFrame())
    lakes = table_dict.get('lakes', pd.DataFrame())
    hydrolocations = table_dict.get('hydrolocations', pd.DataFrame())
    nexus = table_dict.get('nexus', pd.DataFrame())
    
    flowline_area_ratio = pd.DataFrame()
    if "line" in flow_type:
        # Change any "non-routed" flowlines to "routed" flowlines if that have "routed" flowlines upstream of them.
        flowpaths_df = promote_connecting_flowlines(flowpaths_df, id_col="flowline_id",toid_col="flowline_toid",flag_col="routeable")
        
        flowpaths_df['area_ratio'] = (
            flowpaths_df['incremental_areasqkm'] / 
            flowpaths_df.groupby('flowpath_toid')['incremental_areasqkm'].transform('sum')
            )
        flowline_area_ratio = flowpaths_df[['flowline_id','flowpath_id','flowpath_toid','area_ratio', 'routeable']].drop_duplicates()
        # flowline_area_ratio['flowpath_toid'] = flowline_area_ratio['flowpath_toid'].str.replace(r'^.*-', '', regex=True).astype(float).astype(int)
        flowline_area_ratio['flowline_id'] = flowline_area_ratio['flowline_id'].astype(int)
        
        # Create distribute_to column where to distribute nexus flows to. Upstream for routable
        # segments, downstream for non-routable segments.
        topology = dict(zip(flowpaths_df['flowline_id'], flowpaths_df['flowline_toid']))
        coincident_set = set(flowline_area_ratio.loc[flowline_area_ratio['routeable'], 'flowline_id'])
        distribute_map = {fid: fid for fid in coincident_set}

        def find_distribute_target(start_fid):
            """Traces downstream to find the next coincident flowline, caching results."""
            path = []
            curr = start_fid
            
            while curr is not None and curr not in distribute_map:
                if curr in path:
                    # Cycle detected; break to prevent infinite loop
                    curr = None 
                    break
                
                path.append(curr)
                curr = topology.get(curr)
                
                # Stop condition: terminal outlets (0 or >1e9) and missing data
                if pd.isna(curr) or curr == 0 or curr > 1e9:
                    curr = None
                    break

            target = distribute_map.get(curr, curr)
            for p in path:
                distribute_map[p] = target
                
            return target

        flowline_area_ratio['distribute_to'] = [
            find_distribute_target(fid) for fid in flowline_area_ratio['flowline_id']
        ]
        
        # 'ids' in the 'flowline_attribtues' table are strings, so convert them to integers
        flowpath_attributes_df['flowline_id'] = flowpath_attributes_df['flowline_id'].astype(float).astype(int)
        
        # Drop the non-routable segment IDs from our flowpath/flowpath_attributes dataframes
        flowpaths_df = flowpaths_df[flowpaths_df['routeable']]
        flowpath_attributes_df = flowpath_attributes_df[flowpath_attributes_df[flow_type].isin(flowpaths_df[flow_type])]
    
    tnx_upstream_connections = (
        flowpaths_df[flowpaths_df['flowpath_toid']
                    .str.startswith("tnx")][['flowpath_id', 'flowpath_toid']]
        .rename(columns={'flowpath_id': 'id', 'flowpath_toid': 'toid'})
    )
    # Replace any 'tnx-*' entries with 'tnx-0' to ensure terminal code masking works later.
    flowpaths_df['flowpath_toid'] = flowpaths_df['flowpath_toid'].str.replace(r'^tnx-\d+', 'tnx-0', regex=True)

    if "line" in flow_type:
        def get_outlet_flowline_per_flowpath(df):
            # Create a lookup mapping every flowline_id to its parent flowpath_id
            id_to_path = df.set_index('flowline_id')['flowpath_id']
            
            # Look up the flowpath_id for the downstream segment (the 'toid')
            # If the toid is an outlet or not in the dataset, this returns NaN
            downstream_flowpath = df['flowline_toid'].map(id_to_path)
            
            # A flowline is the furthest downstream for its flowpath if it exits that flowpath
            is_terminal = df['flowpath_id'] != downstream_flowpath
            
            # Filter and return the results
            return df[is_terminal][['flowpath_id', 'flowline_id', 'flowline_toid', 'flowpath_toid']]

        fp_outlet_fl_df = get_outlet_flowline_per_flowpath(flowpaths_df)
    else:
        fp_outlet_fl_df = pd.DataFrame()

    cols = supernetwork_parameters.get('columns', None)
    if cols:
        fp_col_idx = list(set(cols.values()).intersection(set(flowpaths_df.columns)))
        flowpaths_df = flowpaths_df[fp_col_idx]
        fp_attr_col_idx = list(set(cols.values()).intersection(set(flowpath_attributes_df.columns)))
        flowpath_attributes_df = flowpath_attributes_df[fp_attr_col_idx]
    
    # Merge flowpaths and flowpath_attributes
    flowpaths = pd.merge(
        flowpaths_df, 
        flowpath_attributes_df, 
        on=flow_type, 
        how='inner',
        suffixes=("", "_flowpath_attributes"),
    )
    
    flowpaths = flowpaths.rename(columns=reverse_dict(cols))
    
    # Drop str prefixes from flowpath segment IDs. Make flowpaths/flowlines integers
    if "line" not in flow_type:
        flowpaths['key'] = flowpaths['key'].str.replace(r'^.*-', '', regex=True).astype(float).astype(int)
        flowpaths['downstream'] = flowpaths['downstream'].str.replace(r'^.*-', '', regex=True).astype(float).astype(int)
    else: 
        flowpaths['key'] = flowpaths['key'].astype(float).astype(int)
        flowpaths['downstream'] = flowpaths['downstream'].astype(float).astype(int)
    
    return flowpaths, lakes, hydrolocations, nexus, flowline_area_ratio, tnx_upstream_connections, fp_outlet_fl_df

def numeric_id(flowpath):
    if isinstance(flowpath['key'], str):
        id = flowpath['key'].split('-')[-1]
        toid = flowpath['downstream'].split('-')[-1]
    else:
        flowpath = flowpath.astype(object)
        id = flowpath['key']
        toid = flowpath['downstream']
    flowpath['key'] = int(float(id))
    flowpath['downstream'] = int(float(toid))
    return flowpath

def read_ngen_waterbody_df(parm_file, lake_index_field="wb-id", lake_id_mask=None):
    """
    Reads .gpkg or lake.json file and prepares a dataframe, filtered
    to the relevant reservoirs, to provide the parameters
    for level-pool reservoir computation.
    """
    def node_key_func(x):
        return int( x.split('-')[-1] )
    if Path(parm_file).suffix=='.gpkg':
        df = gpd.read_file(parm_file, layer='lakes')

        df = (
            df.drop(['id','toid','hl_id','hl_reference','hl_uri','geometry'], axis=1)
            .rename(columns={'hl_link': 'lake_id'})
            )
        df['lake_id'] = df.lake_id.astype(float).astype(int)
        df = df.set_index('lake_id').drop_duplicates().sort_index()
    elif Path(parm_file).suffix=='.json':
        df = pd.read_json(parm_file, orient="index")
        df.index = df.index.map(node_key_func)
        df.index.name = lake_index_field

    if lake_id_mask:
        df = df.loc[lake_id_mask]
    return df

def read_ngen_waterbody_type_df(parm_file, lake_index_field="wb-id", lake_id_mask=None):
    """
    """
    #FIXME: this function is likely not correct. Unclear how we will get 
    # reservoir type from the gpkg files. Information should be in 'crosswalk'
    # layer, but as of now (Nov 22, 2022) there doesn't seem to be a differentiation
    # between USGS reservoirs, USACE reservoirs, or RFC reservoirs...
    def node_key_func(x):
        return int( x.split('-')[-1] )
    
    if Path(parm_file).suffix=='.gpkg':
        df = gpd.read_file(parm_file, layer="crosswalk").set_index('id')
    elif Path(parm_file).suffix=='.json':
        df = pd.read_json(parm_file, orient="index")

    df.index = df.index.map(node_key_func)
    df.index.name = lake_index_field
    if lake_id_mask:
        df = df.loc[lake_id_mask]
        
    return df

def read_geo_file(supernetwork_parameters, waterbody_parameters, compute_parameters, cpu_pool):
    geo_file_path = supernetwork_parameters["geo_file_path"]
    if Path(geo_file_path).suffix != '.gpkg':
        raise RuntimeError(
            f"Unsupported hydrofabric file {geo_file_path}: HYFeatures networks need an "
            "HFv4.0 or later GeoPackage (.gpkg). Use t-route v2.4.1 for older hydrofabrics."
        )
    return read_geopkg(
        geo_file_path,
        compute_parameters,
        waterbody_parameters,
        supernetwork_parameters,
        cpu_pool)

def load_bmi_data(value_dict, bmi_parameters,): 
    # Get the column names that we need from each table of the geopackage
    flowpath_columns = bmi_parameters.get('flowpath_columns')
    attributes_columns = bmi_parameters.get('attributes_columns')
    lakes_columns = bmi_parameters.get('waterbody_columns')
    network_columns = bmi_parameters.get('network_columns')

    # Create dataframes with the relevent columns
    flowpaths = pd.DataFrame(data=None, columns=flowpath_columns)
    for col in flowpath_columns:
        flowpaths[col] = value_dict[col]

    flowpath_attributes = pd.DataFrame(data=None, columns=attributes_columns)
    for col in attributes_columns:
        flowpath_attributes[col] = value_dict[col]
    flowpath_attributes = flowpath_attributes.rename(columns={'attributes_id': 'id'})

    lakes = pd.DataFrame(data=None, columns=lakes_columns)
    for col in lakes_columns:
        lakes[col] = value_dict[col]

    network = pd.DataFrame(data=None, columns=network_columns)
    for col in network_columns:
        network[col] = value_dict[col]
    network = network.rename(columns={'network_id': 'id'})

    # Merge the two flowpath tables into one
    flowpaths = pd.merge(flowpaths, flowpath_attributes, on='id')

    return flowpaths, lakes, network


class HYFeaturesNetwork(AbstractNetwork):
    """
    
    """
    __slots__ = ["_upstream_terminal", "_nexus_latlon", "_duplicate_ids_df", "_ds", "_flowline_area_ratio",
                 "_upstream_flowpath_dict", "_downstream_flowpath_dict", "_compute_node_crosswalk_df",
                 "_tnx_upstream_connections", "_rfc_gage_crosswalk", "_channel_loss"]

    def __init__(self, 
                 supernetwork_parameters, 
                 waterbody_parameters,
                 data_assimilation_parameters,
                 restart_parameters, 
                 compute_parameters,
                 forcing_parameters,
                 hybrid_parameters, 
                 preprocessing_parameters,
                 output_parameters,
                 verbose=False, 
                 showtiming=False,
                 from_files=True,
                 value_dict={},
                 bmi_parameters={},):
        """
        
        """
        self.supernetwork_parameters = supernetwork_parameters
        self.waterbody_parameters = waterbody_parameters
        self.data_assimilation_parameters = data_assimilation_parameters
        self.restart_parameters = restart_parameters
        self.compute_parameters = compute_parameters
        self.forcing_parameters = forcing_parameters
        self.hybrid_parameters = hybrid_parameters
        self.preprocessing_parameters = preprocessing_parameters
        self.output_parameters = output_parameters
        self.verbose = verbose
        self.showtiming = showtiming

        #TODO: Is this the best way to do this? And the best place to do this? -shorvath, Apr 3, 2026
        self._flowline_area_ratio = pd.DataFrame()
        self._channel_loss = None
        
        if self.verbose:
            print("creating supernetwork connections set")
        if self.showtiming:
            start_time = time.time()
        
        #------------------------------------------------
        # Load hydrofabric information
        #------------------------------------------------
        if self.preprocessing_parameters.get('use_preprocessed_data', False):
            self.read_preprocessed_data()
        else:
            #FIXME: Temporary solution, from_files should only be from command line.
            # Update this once ngen framework is capable of providing this info via BMI.
            from_files_copy = from_files
            if not from_files_copy:
                from_files=True
            if from_files:
                flowpaths, lakes, hydrolocations, nexus, flowline_area_ratio, tnx_upstream_connections, fp_outlet_fl_df = read_geo_file(
                    self.supernetwork_parameters,
                    self.waterbody_parameters,
                    self.compute_parameters,
                    self.compute_parameters.get('cpu_pool', 1)
                )
                self._flowline_area_ratio = flowline_area_ratio
            else:
                flowpaths, lakes, hydrolocations = load_bmi_data(
                    value_dict, 
                    bmi_parameters,
                    )
            #FIXME: See FIXME above.
            if not from_files_copy:
                from_files=False
            
            # Record terminal nexus upstream connections for distributng qlat later
            self._tnx_upstream_connections = tnx_upstream_connections
            
            # Preprocess network objects
            self.preprocess_network(flowpaths, nexus)
            
            self.crosswalk_nex_flowpath_poi(flowpaths, nexus, fp_outlet_fl_df)

            # Preprocess waterbody objects
            self.preprocess_waterbodies(lakes, nexus)

            # Preprocess data assimilation objects #TODO: Move to DataAssimilation.py?
            self.preprocess_data_assimilation(hydrolocations, fp_outlet_fl_df)
        
            if self.preprocessing_parameters.get('preprocess_output_folder', None):
                self.write_preprocessed_data()

                if self.preprocessing_parameters.get('preprocess_only', False):
                    #TODO: Add LOG message here...
                    quit()

        if self.verbose:
            print("supernetwork connections set complete")
        if self.showtiming:
            print("... in %s seconds." % (time.time() - start_time))
            

        super().__init__(from_files, value_dict)   
            
        # Create empty dataframe for coastal_boundary_depth_df. This way we can check if
        # it exists, and only read in SCHISM data during 'assemble_forcings' if it doesn't
        self._coastal_boundary_depth_df = pd.DataFrame()

    def extract_waterbody_connections(rows, target_col, waterbody_null=-9999):
        """Extract waterbody mapping from dataframe.
        TODO deprecate in favor of waterbody_connections property"""
        return (
            rows.loc[rows[target_col] != waterbody_null, target_col].astype("int").to_dict()
        )

    @property
    def downstream_flowpath_dict(self):
        return self._downstream_flowpath_dict
    
    @property
    def upstream_flowpath_dict(self):
        return self._upstream_flowpath_dict
    
    @property
    def waterbody_connections(self):
        """
            A dictionary where the keys are the reach/segment id, and the
            value is the id to look up waterbody parameters
        """
        return self._waterbody_connections
    
    @property
    def channel_loss(self):
        """Channel loss (m3/s), shaped like qlateral, or None when off."""
        return self._channel_loss

    @property
    def rfc_gage_crosswalk(self):
        """RFC gages on stream segments (not on lakes): DataFrame indexed by link with column
        rfc_gage_id. Read from the hydrofabric; not used by any DA method yet."""
        return self._rfc_gage_crosswalk

    @property
    def gages(self):
        """
        FIXME
        """
        return self._gages
    
    @property
    def waterbody_null(self):
        return np.nan #pd.NA
    
    
    def preprocess_network(self, flowpaths, nexus):
        self._dataframe = flowpaths
        
        # Split the network into "compute" nodes
        self._compute_node_crosswalk_df = pd.DataFrame()
        if self.compute_parameters.get("compute_nodes", False):
            (
                self._dataframe, 
                self._compute_node_crosswalk_df
                )= split_river_segments(
                    self.dataframe, 
                    self.compute_parameters.get("compute_node_target_length", 270.0)
                    )
        
        # make the flowpath linkage, ignore the terminal nexus
        self._upstream_flowpath_dict = dict(zip(self.dataframe.downstream, self.dataframe.key))
        self._downstream_flowpath_dict = dict(zip(self.dataframe.key, self.dataframe.downstream))
        
        self._dataframe.set_index("key", inplace=True)
        self._dataframe = self.dataframe.sort_index()
        
        # **********  need to be included in flowpath_attributes  *************
        if 'alt' not in self.dataframe.columns:
            self._dataframe['alt'] = 1.0 #FIXME get the right value for this... 

        # Drop 'gages' column if it is present
        if 'gages' in self.dataframe:
            self._dataframe = self.dataframe.drop('gages', axis=1)
        
        '''
        # Remove headwater flowpaths from our dataframe and network. Flow will be transferred from
        # nexus points to downstream flowpaths, so headwaters will never have water enter them. We 
        # therefore don't need to route them.
        headwater_fps = self.dataframe[~self.dataframe.index.isin(self.dataframe["downstream"])].index.values
        self._dataframe = self.dataframe.drop(headwater_fps)
        '''
        
        # numeric code used to indicate network terminal segments
        terminal_code = self.supernetwork_parameters.get("terminal_code", 0)

        # There can be an externally determined terminal code -- that's this first value
        self._terminal_codes = set()
        self._terminal_codes.add(terminal_code)
        # ... but there may also be off-domain nodes that are not explicitly identified
        # but which are terminal (i.e., off-domain) as a result of a mask or some other
        # an interior domain truncation that results in a
        # otherwise valid node value being pointed to, but which is masked out or
        # being intentionally separated into another domain.
        self._terminal_codes = self.terminal_codes | set(
            self.dataframe[~self.dataframe["downstream"].isin(self.dataframe.index)]["downstream"].values
        )
        
        #This is NEARLY redundant to the self.terminal_codes property, but in this case
        #we actually need the mapping of what is upstream of that terminal node as well.
        #we also only want terminals that actually exist based on definition, not user input
        terminal_mask = ~self._dataframe["downstream"].isin(self._dataframe.index)
        terminal = self._dataframe.loc[ terminal_mask ]["downstream"]
        self._upstream_terminal = dict()
        for key, value in terminal.items():
            self._upstream_terminal.setdefault(value, set()).add(key)

        # build connections dictionary
        self._connections = extract_connections(
            self.dataframe, "downstream", terminal_codes=self.terminal_codes
        )
        
        # Store a dataframe containing info about nexus points. This will be reprojected to lat/lon
        # and filtered for only diffusive domain tailwaters in AbstractNetwork.py.
        # Location information will be used to advertise tailwater locations of diffusive domains 
        # to the model engine/coastal models
        self._nexus_latlon = nexus

    def crosswalk_nex_flowpath_poi(self, flowpaths, nexus, fp_outlet_fl_df):
        """
        Map each nexus ('nex-<id>') to the ids of the segments that flow into it,
        for nexus output. On flowlines these are the outlet flowlines of the
        flowpaths draining to the nexus. Terminal nexuses are left out.
        """
        self._poi_nex_dict = None
        if not fp_outlet_fl_df.empty:
            df = fp_outlet_fl_df[fp_outlet_fl_df['flowpath_toid'].str.startswith('nex-')]
            segments = df['flowline_id'].astype(float).astype(int).astype(str)
            self._nexus_dict = segments.groupby(df['flowpath_toid']).apply(list).to_dict()
        elif not flowpaths.empty:
            # On flowpaths, 'downstream' holds the nexus number; terminal nexuses are 0.
            # preprocess_network may already have moved 'key' into the index.
            df = flowpaths if 'key' in flowpaths.columns else flowpaths.reset_index()
            df = df[df['downstream'] != 0]
            nexus_ids = 'nex-' + df['downstream'].astype(str)
            self._nexus_dict = df['key'].astype(str).groupby(nexus_ids).apply(list).to_dict()
        else:
            self._nexus_dict = {}

    def preprocess_waterbodies(self, lakes, nexus):
        # If waterbodies are being simulated, create waterbody dataframes and dictionaries
        if not lakes.empty:
            self._waterbody_df = (
                lakes[['lake_id','ifd','LkArea','LkMxE','OrificeA',
                       'OrificeC','OrificeE','WeirC','WeirE','WeirL']]
                )
            
            # id = self.waterbody_dataframe['id'].str.split('-', expand=True).iloc[:,1]
            # self._waterbody_df['id'] = id
            # self._waterbody_df['id'] = self._waterbody_df.id.astype(float).astype(int)
            self._waterbody_df = self._waterbody_df.copy()
            self._waterbody_df['lake_id'] = self.waterbody_dataframe.lake_id.astype(float).astype(int)
            self._waterbody_df = self.waterbody_dataframe.set_index('lake_id').drop_duplicates().sort_index()
            
            # Drop any waterbodies that do not have parameters
            self._waterbody_df = self.waterbody_dataframe.dropna()
            
            # Check if there are any lake_ids that are also segment_ids. If so, add a large value
            # to the lake_ids:
            duplicate_ids = list(set(self.waterbody_dataframe.index).intersection(set(self.dataframe.index)))
            self._duplicate_ids_df = pd.DataFrame({
                'lake_id': duplicate_ids,
                'synthetic_ids': [int(id + 9.99e11) for id in duplicate_ids]
            })
            update_dict = dict(self._duplicate_ids_df[['lake_id','synthetic_ids']].values)
            
            # tmp_wbody_conn = self.dataframe[['waterbody']].dropna()
            # tmp_wbody_conn = (
            #     tmp_wbody_conn['waterbody']
            #     .str.split(',',expand=True)
            #     .reset_index()
            #     .melt(id_vars='key')
            #     .drop('variable', axis=1)
            #     .dropna()
            #     .astype(int)
            #     )
            # tmp_wbody_conn = tmp_wbody_conn[tmp_wbody_conn['value'].isin(self.waterbody_dataframe.index)]
            # import pdb; pdb.set_trace()
            # self._dataframe = (
            #     self.dataframe
            #     .reset_index()
            #     .merge(tmp_wbody_conn, how='left', on='key')
            #     .drop('waterbody', axis=1)
            #     .rename(columns={'value': 'waterbody'})
            #     .set_index('key')
            # )
            
            self._waterbody_df = self.waterbody_dataframe.rename(index=update_dict).sort_index()
            self._dataframe['waterbody'] = self.dataframe.waterbody.astype(pd.Int64Dtype())
            self._dataframe = self.dataframe.replace({'waterbody': update_dict})
            
            #FIXME temp solution for missing waterbody info in hydrofabric
            # self.bandaid()
            
            wbody_conn = self.dataframe[['waterbody']].dropna().astype(int).reset_index()
            
            self._waterbody_connections = (
                wbody_conn[wbody_conn['waterbody'].isin(self.waterbody_dataframe.index)]
                .set_index('key')['waterbody']
                .to_dict()
                )
            
            # if waterbodies are being simulated, adjust the connections graph so that 
            # waterbodies are collapsed to single nodes. Also, build a mapping between 
            # waterbody outlet segments and lake ids
            break_network_at_waterbodies = self.waterbody_parameters.get("break_network_at_waterbodies", False)
            if break_network_at_waterbodies:
                self._connections, self._link_lake_crosswalk = replace_waterbodies_connections(
                    self.connections, self.waterbody_connections
                )
            else:
                self._link_lake_crosswalk = None
            
            # Add lat, lon, and crs columns for LAKEOUT files:
            lakeout = self.output_parameters.get("lakeout_output", None)
            if lakeout:
                lat_lon_crs = lakes[['lake_id','geometry']]
                lat_lon_crs['lake_id'] = lat_lon_crs.lake_id.astype(float).astype(int)
                lat_lon_crs = lat_lon_crs.set_index('lake_id').drop_duplicates().sort_index()
                lat_lon_crs = lat_lon_crs[lat_lon_crs.index.isin(self.waterbody_dataframe.index)]
                lat_lon_crs = lat_lon_crs.to_crs(crs=4326)
                lat_lon_crs['lon'] = lat_lon_crs.geometry.x
                lat_lon_crs['lat'] = lat_lon_crs.geometry.y
                lat_lon_crs['crs'] = str(lat_lon_crs.crs)
                lat_lon_crs = lat_lon_crs[['lon','lat','crs']]

                self._waterbody_df = self.waterbody_dataframe.join(lat_lon_crs)
            else:
                self._waterbody_df['lon'] = np.nan
                self._waterbody_df['lat'] = np.nan
                self._waterbody_df['crs'] = np.nan
                
            # Add the Great Lakes to the connections dictionary and waterbody dataframe
            # nexus['WBOut_id'] = nexus['hl_uri'].str.extract(r'WBOut-(\d+)').astype(float)
            # great_lakes_df = nexus[nexus['WBOut_id'].isin([4800002,4800004,4800006,4800007])][['WBOut_id','toid']]
            
            #NOTE: Great Lakes seem to not be available in v4.0 of hydrofabric...
            great_lakes_df = pd.DataFrame()
            if (self.data_assimilation_parameters.get('reservoir_da', {})
                    .get('reservoir_persistence_da', {})
                    .get('reservoir_persistence_greatLake', False)):
                LOG.warning(
                    "reservoir_persistence_greatLake is on, but Great Lakes outlets are not "
                    "read from HYFeatures hydrofabrics yet. Great Lakes DA is skipped."
                )
            
            if not great_lakes_df.empty:
                great_lakes_df['toid'] = great_lakes_df['toid'].str.extract(r'wb-(\d+)').astype(float)
                great_lakes_df = great_lakes_df.astype(int)
                great_lakes_df['toid'] = great_lakes_df["toid"].apply(lambda x: [x])
                gl_dict = great_lakes_df.set_index('WBOut_id')['toid'].to_dict()
                self._connections.update(gl_dict)
                
                gl_wbody_df = pd.DataFrame(
                    data=np.ones([len(gl_dict), self.waterbody_dataframe.shape[1]]),
                    index=gl_dict.keys(), 
                    columns=self.waterbody_dataframe.columns
                    )
                gl_wbody_df.index.name = self.waterbody_dataframe.index.name
                
                self._waterbody_df = pd.concat(
                    [
                        self.waterbody_dataframe,
                        gl_wbody_df
                    ]
                ).sort_index()
                
                self._gl_climatology_df = get_great_lakes_climatology()
                
            else:
                gl_dict = {}
                self._gl_climatology_df = pd.DataFrame()
            
            self._waterbody_types_df = pd.DataFrame(
                data = 1, 
                index = self.waterbody_dataframe.index, 
                columns = ['reservoir_type']).sort_index()
            
            # Add Great Lakes waterbody type (6)
            self._waterbody_types_df.loc[gl_dict.keys(),'reservoir_type'] = 6
              
            self._waterbody_type_specified = True
            
        else:

            self.data_assimilation_parameters['reservoir_da']['reservoir_persistence_da']['reservoir_persistence_usgs'] = False
            self.data_assimilation_parameters['reservoir_da']['reservoir_persistence_da']['reservoir_persistence_usace'] = False
            self.data_assimilation_parameters['reservoir_da']['reservoir_persistence_da']['reservoir_persistence_canada'] = False
            self.data_assimilation_parameters['reservoir_da']['reservoir_rfc_da']['reservoir_rfc_forecasts'] = False
            self.waterbody_parameters['break_network_at_waterbodies'] = False

            self._waterbody_df = pd.DataFrame()
            self._waterbody_types_df = pd.DataFrame()
            self._waterbody_connections = {}
            self._waterbody_type_specified = False
            self._link_lake_crosswalk = None
            self._duplicate_ids_df = pd.DataFrame()
            self._gl_climatology_df = pd.DataFrame()

        self._dataframe = self.dataframe.drop('waterbody', axis=1, errors='ignore').drop_duplicates()

    def preprocess_data_assimilation(self, hydrolocations, fp_outlet_fl_df):
        if not hydrolocations.empty:
            gages_df = hydrolocations[hydrolocations['hl_class']=='gage'][['flowpath_id','hl_reference']].drop_duplicates().dropna(subset='flowpath_id')
            # Split the strings by '|' into lists, then expand them into separate rows
            gages_df['hl_reference'] = gages_df['hl_reference'].str.split('|')
            exploded_gages = gages_df.explode('hl_reference')
            # Strip any leading/trailing whitespace
            exploded_gages['hl_reference'] = exploded_gages['hl_reference'].str.strip()
            # Merge with outlet flowlines (per flowpath) dataframe
            if not fp_outlet_fl_df.empty:
                mapped_gages = pd.merge(
                    exploded_gages,
                    fp_outlet_fl_df[['flowpath_id', 'flowline_id']],
                    on='flowpath_id',
                    how='inner'
                )
                # Drop the old flowpath_id and reorder columns
                gages_df = mapped_gages[['flowline_id', 'hl_reference']].reset_index(drop=True)
            else:
                gages_df = exploded_gages
            # Split hl_reference on '-'
            gages_df[['type', 'gage_id']] = gages_df['hl_reference'].str.split('-', n=1, expand=True)
            # Strip leading and trailing whitespace from the new columns
            gages_df['type'] = gages_df['type'].str.strip()
            gages_df['gage_id'] = gages_df['gage_id'].str.strip()
            gages_df = gages_df[gages_df['type'].isin(['nwis','rfc'])].drop(columns=['hl_reference'])
            
            if 'flowline_id' in gages_df.columns:
                gages_df['flowline_id'] = gages_df.flowline_id.astype(int)
                gages_df.rename(columns={'flowline_id': 'feature_id'}, inplace=True)
            else:
                gages_df['flowpath_id'] = gages_df['flowpath_id'].str.replace(r'^.*-', '', regex=True).astype(float).astype(int)
                gages_df.rename(columns={'flowpath_id': 'feature_id'}, inplace=True)
            
            # Streamflow nudging reads USGS TimeSlices only, so its crosswalk holds nwis gages.
            # One gage per segment and one segment per gage, chosen deterministically.
            nwis_df = (
                gages_df[gages_df['type']=='nwis']
                .sort_values(['gage_id', 'feature_id'])
                .drop_duplicates(['gage_id'], keep='first')
            )
            # Select by position, not index label: rows exploded from one hydrolocation
            # share a label, so dropping by label would also drop the gage we keep.
            shared = nwis_df.duplicated(['feature_id'], keep='first')
            dropped = nwis_df[shared]
            if not dropped.empty:
                LOG.warning(
                    "%d USGS gage(s) share a segment with another USGS gage and are not used "
                    "for nudging: %s", len(dropped), ', '.join(dropped['gage_id'].astype(str))
                )
            nwis_df = nwis_df[~shared]
            self._gages = {'gages': dict(zip(nwis_df['feature_id'], nwis_df['gage_id']))}
            
            #FIXME: temporary solution, add canadian gage crosswalk dataframe. This should come from
            # the hydrofabric.
            self._canadian_gage_link_df = pd.DataFrame(columns=['gages','link']).set_index('link')
            
            wbody_conn_df = pd.DataFrame.from_dict(self._waterbody_connections, orient='index', columns=['lake_id'])
            lake_gage_df = pd.merge(wbody_conn_df, gages_df.set_index('feature_id'), left_index=True, right_index=True, how='inner')

            # RFC gages from the hydrofabric. Gages on lake segments make the RFC reservoir
            # crosswalk (one gage per lake). Gages on other segments make a stream crosswalk
            # (one gage per segment), kept for a future RFC streamflow DA method.
            rfc_df = gages_df[gages_df['type']=='rfc']
            rfc_lake_df = lake_gage_df[lake_gage_df['type']=='rfc'].sort_values(['lake_id', 'gage_id'])
            extra_mask = rfc_lake_df.duplicated(['lake_id'], keep='first')
            extra = rfc_lake_df[extra_mask]
            if not extra.empty:
                LOG.warning(
                    "%d lake(s) have more than one RFC gage; using the first by gage id. Not used: %s",
                    extra['lake_id'].nunique(), ', '.join(extra['gage_id'].astype(str))
                )
            rfc_lake_crosswalk = (
                rfc_lake_df[~extra_mask]
                .rename(columns={'lake_id': 'rfc_lake_id', 'gage_id': 'rfc_gage_id'})
                .set_index('rfc_lake_id')[['rfc_gage_id']]
            )
            rfc_stream_df = (
                rfc_df[~rfc_df['feature_id'].isin(wbody_conn_df.index)]
                .sort_values(['gage_id', 'feature_id'])
                .drop_duplicates(['gage_id'], keep='first')
                .drop_duplicates(['feature_id'], keep='first')
            )
            self._rfc_gage_crosswalk = (
                rfc_stream_df.rename(columns={'feature_id': 'link', 'gage_id': 'rfc_gage_id'})
                .set_index('link')[['rfc_gage_id']]
            )
            
            
            # Find furthest downstream gage and create our lake_gage_df to make crosswalk dataframes.
            # lake_gage_hydroseq_df = gages_df[~gages_df['lake_id'].isnull()][['lake_id', 'value', 'hydroseq']].rename(columns={'value': 'gages'})
            # lake_gage_hydroseq_df['lake_id'] = lake_gage_hydroseq_df['lake_id'].astype(int)
            # lake_gage_df = lake_gage_hydroseq_df[['lake_id','gages']].drop_duplicates()
            # lake_gage_hydroseq_df = lake_gage_hydroseq_df.groupby(['lake_id','gages']).max('hydroseq').reset_index().set_index('lake_id')

            #FIXME: temporary solution, handles USGS and USACE reservoirs. Need to update for
            # RFC reservoirs...
            #NOTE: In the event a lake ID has multiple gages, this also finds the gage furthest 
            # downstream (based on hydroseq) separately for USGS and USACE crosswalks. 
            # usgs_ind = lake_gage_df.gages.str.isnumeric()
            self._usgs_lake_gage_crosswalk = (
                lake_gage_df[lake_gage_df['type']=='nwis'].rename(columns={'lake_id': 'usgs_lake_id', 'gage_id': 'usgs_gage_id'})
                .set_index('usgs_lake_id')
                .drop('type', axis=1)
                # merge(lake_gage_hydroseq_df.
                #       rename_axis('usgs_lake_id').
                #       rename(columns={'gages': 'usgs_gage_id'}), on=['usgs_lake_id','usgs_gage_id']).
                # sort_values(['usgs_gage_id','hydroseq']).groupby('usgs_lake_id').
                # last().
                # drop('hydroseq', axis=1)
            )

            #TODO: Verify that there are no USACE reservoirs in HFv4.0...
            self._usace_lake_gage_crosswalk = pd.DataFrame()
            # self._usace_lake_gage_crosswalk =  (
            #     lake_gage_df.loc[~usgs_ind].rename(columns={'lake_id': 'usace_lake_id', 'gages': 'usace_gage_id'}).
            #     set_index('usace_lake_id').
            #     merge(lake_gage_hydroseq_df.
            #           rename_axis('usace_lake_id').
            #           rename(columns={'gages': 'usace_gage_id'}), on=['usace_lake_id','usace_gage_id']).
            #     sort_values(['usace_gage_id','hydroseq']).groupby('usace_lake_id').
            #     last().
            #     drop('hydroseq', axis=1)
            # )
            
            # Set waterbody types if DA is turned on:
            usgs_da = self.data_assimilation_parameters.get('reservoir_da',{}).get('reservoir_persistence_da',{}).get('reservoir_persistence_usgs',False)
            usace_da = self.data_assimilation_parameters.get('reservoir_da',{}).get('reservoir_persistence_da',{}).get('reservoir_persistence_usace',False)
            rfc_da = self.data_assimilation_parameters.get('reservoir_da',{}).get('reservoir_rfc_da',{}).get('reservoir_rfc_forecasts',False)
            #NOTE: The order here matters. Some waterbody IDs have both a USGS gage designation and
            # a NID ID used for USACE gages. It seems the USGS gages should take precedent (based on
            # gages in timeslice files), so setting type 2 reservoirs second should overwrite type 3 
            # designations
            #FIXME: Related to FIXME above, but we should re-think how to handle waterbody_types...
            if usace_da:
                LOG.warning(
                    "reservoir_persistence_usace is on, but HYFeatures hydrofabrics provide no "
                    "USACE gage ids yet. USACE reservoir DA is skipped."
                )
                self._waterbody_types_df.loc[self._usace_lake_gage_crosswalk.index,'reservoir_type'] = 3
            if usgs_da:
                self._waterbody_types_df.loc[self._usgs_lake_gage_crosswalk.index,'reservoir_type'] = 2
            if rfc_da:
                # Older hydrofabrics carry no rfc gages; only then use the built-in crosswalk
                # (taken from an NWM RouteLink file).
                if rfc_df.empty:
                    LOG.warning(
                        "The hydrofabric has no rfc gages; using the built-in RFC lake-gage crosswalk."
                    )
                    rfc_lake_crosswalk = get_rfc_lake_gage_crosswalk()
                self._rfc_lake_gage_crosswalk = rfc_lake_crosswalk[rfc_lake_crosswalk.index.isin(self.waterbody_dataframe.index)]
                LOG.info("RFC reservoir DA: %d lakes with an RFC gage", len(self._rfc_lake_gage_crosswalk))
                # Set after USGS (type 2), so an RFC gage takes priority at a lake with both.
                self._waterbody_types_df.loc[self._rfc_lake_gage_crosswalk.index,'reservoir_type'] = 4
            else:
                self._rfc_lake_gage_crosswalk = pd.DataFrame()
            
        else:
            self._gages = {}
            self._usgs_lake_gage_crosswalk = pd.DataFrame()
            self._usace_lake_gage_crosswalk = pd.DataFrame()
            self._rfc_lake_gage_crosswalk = pd.DataFrame()
            self._rfc_gage_crosswalk = pd.DataFrame()
    
    def _nexus_qlats_to_segments(self, nexuses_lateralflows_df):
        """
        Map lateral inflow keyed by nexus id ('nex-<id>' or 'tnx-<id>') onto routing segments.

        On flowlines, inflow at each nexus is spread over the flowlines draining to it by
        incremental area. On flowpaths, inflow enters the flowpath downstream of each nexus,
        and inflow at a terminal nexus is added to the nexus just upstream of it.
        """
        # If running on flowlines, we need to redistribute the lateral flow from nexus points to all contributing
        # flowlines in that catchment (by incremental area ratios).
        if not self._flowline_area_ratio.empty:
            time_cols = nexuses_lateralflows_df.columns
            merged_nexuses_lateralflows_df = nexuses_lateralflows_df.merge(
                self._flowline_area_ratio,
                left_index=True, 
                right_on='flowpath_toid',
                how='inner'
            )
            
            merged_nexuses_lateralflows_df[time_cols] = merged_nexuses_lateralflows_df[time_cols].multiply(merged_nexuses_lateralflows_df['area_ratio'], axis=0)
            nexuses_lateralflows_df = merged_nexuses_lateralflows_df.set_index('distribute_to')[time_cols]
            nexuses_lateralflows_df.index.name = 'feature_id'
            
            qlats_df = nexuses_lateralflows_df.groupby(level=0).sum()   
        else:
            # Transfer q_lat from nexus to upstream flowpath
            # qlats_df = nexuses_lateralflows_df.rename(index=self.downstream_flowpath_dict)
            
            # Because nexus points share an integer value with the immediate downstream flowpath,
            # we don't need to do a nexus-to-flowpath transfer if we want nexus q_lateral to enter the
            # network at the downstream flowpath.
            
            # add terminal nexus values to the next upstream nexus point
            upstream_tnx_connections = self._tnx_upstream_connections.copy()
            upstream_tnx_connections['dest_id'] = upstream_tnx_connections['id'].str.replace('fp-', 'nex-')

            # Ensure the source 'tnx-' IDs actually exist in the dataframe
            valid_conns = upstream_tnx_connections[upstream_tnx_connections['toid'].isin(nexuses_lateralflows_df.index)]

            # Extract the 'tnx-' rows that need to be added
            additions = nexuses_lateralflows_df.loc[valid_conns['toid']].copy()

            # Swap the index of these extracted rows to their new destination 'nex-' IDs
            additions.index = valid_conns['dest_id']

            # Group by the new index and sum
            additions = additions.groupby(level=0).sum()

            # Add additions to the main df, creating new 'nex-' rows if they don't already exist
            nexuses_lateralflows_df = nexuses_lateralflows_df.add(additions, fill_value=0)

            # Drop the tnx- rows now
            qlats_df = nexuses_lateralflows_df[~nexuses_lateralflows_df.index.str.startswith('tnx-')].copy()

            # Drop "nex-" prefixes and convert to integer
            qlats_df.index = qlats_df.index.str.replace('nex-', '').astype(int)
            qlats_df.index.name = 'feature_id'
        return qlats_df

    @staticmethod
    def _nexus_key(feature_id):
        """Return a nexus id as 'nex-<id>' or 'tnx-<id>'; bare numbers are taken as 'nex-'."""
        key = feature_id.decode() if isinstance(feature_id, bytes) else str(feature_id)
        return key if key.startswith(('nex-', 'tnx-')) else f"nex-{int(float(key))}"

    def build_qlateral_array(self, run,):
        
        # TODO: set default/optional arguments
        qts_subdivisions = run.get("qts_subdivisions", 1)
        nts = run.get("nts", 1)
        qlat_input_folder = run.get("qlat_input_folder", None)
        qlat_input_file = run.get("qlat_input_file", None)
        
        if qlat_input_file:
            _, ql_file_extension = os.path.splitext(qlat_input_file)
        
        if qlat_input_folder:
            if qlat_input_file and ql_file_extension=='.nc':
                start_dt, end_dt = run.get('timestamps')
                
                # Open the file
                ds = xr.open_dataset(os.path.join(qlat_input_folder, Path(qlat_input_file)))
                ds_slice = ds.sel({'time': slice(start_dt, end_dt)})
                ds.close()
                
                nexuses_lateralflows_df = ds_slice['runoff_rate'].transpose("feature_id", "time").to_pandas()
                nexuses_lateralflows_df.columns = nexuses_lateralflows_df.columns.strftime('%Y%m%d%H%M')

                # ngen writes feature_id as an NC_CHAR array, which zarray reads back as bytes. Decode to str
                # so the flowpath_toid merge and 'tnx-'/'nex-' prefix handling below work.
                if nexuses_lateralflows_df.index.inferred_type == 'bytes':
                    nexuses_lateralflows_df.index = nexuses_lateralflows_df.index.str.decode('utf-8')
                
                qlats_df = self._nexus_qlats_to_segments(nexuses_lateralflows_df)
                
                qlats_df = qlats_df[qlats_df.index.isin(self.segment_index)]
                
                all_df = pd.DataFrame( np.zeros( (len(self.segment_index), len(qlats_df.columns)) ), index=self.segment_index,
                    columns=qlats_df.columns )
                all_df.loc[ qlats_df.index ] = qlats_df
                
                qlats_df = all_df.sort_index()
            else:
                qlat_input_folder = Path(qlat_input_folder)
                if "qlat_files" in run:
                    qlat_files = run.get("qlat_files")
                    qlat_files = [qlat_input_folder.joinpath(f) for f in qlat_files]
                elif "qlat_file_pattern_filter" in run:
                    qlat_file_pattern_filter = run.get(
                        "qlat_file_pattern_filter", "*CHRT_OUT*"
                    )
                    qlat_files = sorted(qlat_input_folder.glob(qlat_file_pattern_filter))
                
                dfs=[]
                
                qlat_file_pattern_filter = self.forcing_parameters.get("qlat_file_pattern_filter", None)
                if qlat_file_pattern_filter=="*.NHDOUT.csv":
                    for f in qlat_files:
                        df = pd.read_csv(f)
                        df = df.set_index('feature_id')
                        dfs.append(df)
                    
                    qlats_df = pd.concat(dfs, axis=1) 
                    qlats_df = qlats_df[qlats_df.index.isin(self.segment_index)]
                #FIXME Temporary solution to allow t-route to use ngen nex-* output files as forcing files
                # This capability should be here, but we need to think through how to handle all of this 
                # data in memory for large domains and many timesteps... - shorvath, Feb 28, 2024
                elif qlat_file_pattern_filter=="nex-*":
                    for f in qlat_files:
                        df = pd.read_csv(f, names=['timestamp', 'qlat'], index_col=[0])
                        df['timestamp'] = pd.to_datetime(df['timestamp']).dt.strftime('%Y%m%d%H%M')
                        df = df.set_index('timestamp')
                        df = df.T
                        # df.index = [int(os.path.basename(f).split('-')[1].split('_')[0])]
                        df.index = [os.path.basename(f).split('_')[0]]
                        df = df.rename_axis(None, axis=1)
                        df.index.name = 'feature_id'
                        dfs.append(df)
                    
                    # lateral flows [m^3/s] are stored at NEXUS points with NEXUS ids
                    nexuses_lateralflows_df = pd.concat(dfs, axis=0) 
                    
                    qlats_df = self._nexus_qlats_to_segments(nexuses_lateralflows_df)
                else:
                    for f in qlat_files:
                        df = read_file(f)
                        df['feature_id'] = df['feature_id'].map(self._nexus_key)
                        assert df[
                            "feature_id"
                        ].is_unique, f"'feature_id's must be unique. '{f!s}' contains duplicate 'feature_id's: {pformat(df.loc[df['feature_id'].duplicated(), 'feature_id'].to_list())}"
                        df = df.set_index('feature_id')
                        dfs.append(df)
                
                    nexuses_lateralflows_df = pd.concat(dfs, axis=1)
                    qlats_df = self._nexus_qlats_to_segments(nexuses_lateralflows_df)
                
                # Take flowpath ids entering nexus and replace nexus ids by the upstream flowpath ids
                # qlats_df = nexuses_lateralflows_df.rename(index=self.downstream_flowpath_dict)
                qlats_df = qlats_df[qlats_df.index.isin(self.segment_index)]
                
                '''
                #For a terminal nexus, we want to include the lateral flow from the catchment contributing to that nexus
                #one way to do that is to cheat and put that lateral flow at the upstream...this is probably the simplest way
                #right now.  The other is to create a virtual channel segment downstream to "route" i.e accumulate into
                #but it isn't clear right now how to do that with flow/velocity/depth requirements
                #find the terminal nodes
                for tnx, test_up in self._upstream_terminal.items():
                    #first need to ensure there is an upstream location to dump to
                    pdb.set_trace()
                    for nex in test_up:
                        try:
                            #FIXME if multiple upstreams exist in this case then a choice is to be made as to which it goes into
                            #some cases the choice is easy cause the upstream doesn't exist, but in others, it may not be so simple
                            #in such cases where multiple valid upstream nexuses exist, perhaps the mainstem should be used?
                            pdb.set_trace()
                            qlats_df.loc[up] += nexuses_lateralflows_df.loc[tnx]
                            break #flow added, don't add it again!
                        except KeyError:
                            #this upstream doesn't actually exist on the network (maybe it is a headwater?)
                            #or perhaps the output file doesnt exist?  If this is the case, this isn't a good trap
                            #but for now, add the flow to a known good nexus upstream of the terminal
                            continue
                        #TODO what happens if can't put the qlat anywhere?  Right now this silently ignores the issue...
                    qlats_df.drop(tnx, inplace=True)
                '''

                # The segment_index has the full network set of segments/flowpaths. 
                # Whereas the set of flowpaths that are downstream of nexuses is a 
                # subset of the segment_index. Therefore, all of the segments/flowpaths
                # that are not accounted for in the set of flowpaths downstream of
                # nexuses need to be added to the qlateral dataframe and padded with
                # zeros.
                all_df = pd.DataFrame( np.zeros( (len(self.segment_index), len(qlats_df.columns)) ), index=self.segment_index,
                    columns=qlats_df.columns )
                all_df.loc[ qlats_df.index ] = qlats_df
                qlats_df = all_df.sort_index()
                   
        elif qlat_input_file:
            qlats_df = nhd_io.get_ql_from_csv(qlat_input_file)
        else:
            qlat_const = run.get("qlat_const", 0)
            qlats_df = pd.DataFrame(
                qlat_const,
                index=self.segment_index,
                columns=range(nts // qts_subdivisions),
                dtype="float32",
            )

        # TODO: Make a more sophisticated date-based filter
        max_col = 1 + nts // qts_subdivisions
        if len(qlats_df.columns) > max_col:
            qlats_df.drop(qlats_df.columns[max_col:], axis=1, inplace=True)

        if not self.segment_index.empty:
            qlats_df = qlats_df[qlats_df.index.isin(self.segment_index)]

        # Redistribute forcing to compute nodes of they are being used
        if self.compute_parameters.get("compute_nodes", False):
            qlats_df = redistribute_forcing_values(
                qlats_df, 
                self._compute_node_crosswalk_df
                )
        
        self._qlateral = qlats_df
        self._channel_loss = self.build_channel_loss(run)

    def build_channel_loss(self, run):
        """
        Channel loss (m3/s) per segment and forcing interval: the evaporation loss from
        et_input_file plus ssout_per_km x segment length. None when both are off. See
        segment_catchments, channel_evaporation_loss and length_proportional_loss.
        """
        et_file = self.forcing_parameters.get("et_input_file")
        ssout_per_km = self.forcing_parameters.get("ssout_per_km", 0.0)
        if not et_file and not ssout_per_km:
            return None

        qlats = self._qlateral
        params = self.dataframe.reindex(qlats.index)
        loss = pd.DataFrame(0.0, index=qlats.index, columns=qlats.columns, dtype="float32")
        if et_file:
            interval = run["dt"] * run["qts_subdivisions"]
            times = forcing_column_times(qlats.columns)
            if times.isna().all():
                raise ValueError(
                    "Channel evaporation loss needs lateral inflow columns labelled by time."
                )
            et_depth, et_step = read_et_netcdf(
                et_file,
                self.forcing_parameters.get("et_variable", DEFAULT_ET_VARIABLE),
                times.min(),
                times.max() + pd.Timedelta(seconds=interval),
            )
            et_rate = et_rate_per_interval(et_depth, et_step, times, interval)
            catchments = segment_catchments(
                qlats.index, self._compute_node_crosswalk_df, self._flowline_area_ratio
            )
            matched = et_depth.columns.isin(catchments.values)
            LOG.info(
                f"Channel loss: {matched.sum()} of {len(matched)} ET catchments match network segments."
            )
            evaporation = channel_evaporation_loss(
                et_rate, catchments, params["tw"], params["dx"],
                self.forcing_parameters.get("peadj", 1.0),
            )
            loss += evaporation.to_numpy()
        if ssout_per_km:
            loss = loss.add(length_proportional_loss(params["dx"], ssout_per_km), axis=0)
        return loss

    ######################################################################
    #FIXME Temporary solution to hydrofabric issues.
    def bandaid(self,):
        
        # Identify waterbody IDs that have problematic data. There are underlying stream 
        # segments that should be referenced to the waterbody ID, but are not. This causes
        # our connections dictionary to have multiple downstream segments for waterbodies which
        # is not allowed:
        conn_df = self.dataframe.reset_index()[['key', 'downstream']]
        lake_id = self.waterbody_dataframe.index.unique()

        wbody_conn_df = self.dataframe['waterbody'].dropna().astype(int).reset_index()
        wbody_conn_df = wbody_conn_df[wbody_conn_df['waterbody'].isin(lake_id)]
        
        conn_df2 = (
            conn_df
            .merge(wbody_conn_df, on='key', how='left')
            .assign(key=lambda x: x['waterbody'].fillna(x['key']))
            .drop('waterbody', axis=1)
            .merge(wbody_conn_df.rename(columns={'key': 'downstream'}),
                   on='downstream', how='left')
            .assign(downstream=lambda x: x['waterbody'].fillna(x['downstream']))
            .drop('waterbody', axis=1)
            .drop_duplicates()
            .query('key != downstream')
            .astype(int)
        )
        
        # Find missing segments
        bad_lake_ids = conn_df2.loc[conn_df2.duplicated(subset=['key'])].key.unique()
        # Drop waterbodies that are problematic. Instead t-route will simply treat them as
        # flowpaths and run MC routing.
        self._waterbody_df = self.waterbody_dataframe.drop(bad_lake_ids)

        #This chunk replaces waterbody_id 1711354 with 1710676. I don't know where the 
        #former came from, but the latter is listed in the flowpath_attributes table
        #and exists in NWMv2.1 LAKEPARM file. See hydrofabric github issue 16:
        #https://github.com/NOAA-OWP/hydrofabric/issues/16
        self._dataframe['waterbody'] = self._dataframe['waterbody'].replace('1711354','1710676')
        self._waterbody_df.rename(index={1711354: 1710676}, inplace=True)
    #######################################################################

    def write_preprocessed_data(self,):
        #LOG.debug("saving preprocessed network data to disk for future use")
        # todo: consider a better default than None
        destination_folder = self.preprocessing_parameters.get('preprocess_output_folder', None)
        if destination_folder:

            output_filename = self.preprocessing_parameters.get(
                'preprocess_output_filename', 
                'preprocess_output'
            )

        outputs = {
            'dataframe': self.dataframe,
            'upstream_flowpath_dict': self._upstream_flowpath_dict,
            'downstream_flowpath_dict': self._downstream_flowpath_dict,
            'terminal_codes': self._terminal_codes,
            'upstream_termincal': self._upstream_terminal,
            'connections': self._connections,
            'waterbody_df': self._waterbody_df,
            'waterbody_types_df': self._waterbody_types_df,
            'waterbody_connections': self._waterbody_connections,
            'waterbody_type_specified': self._waterbody_type_specified,
            'link_lake_crosswalk': self._link_lake_crosswalk,
            'gages': self._gages,
            'usgs_lake_gage_crosswalk': self._usgs_lake_gage_crosswalk,
            'usace_lake_gage_crosswalk': self._usace_lake_gage_crosswalk,
            'rfc_lake_gage_crosswalk': self._rfc_lake_gage_crosswalk,
            'rfc_gage_crosswalk': self._rfc_gage_crosswalk,
            'duplicate_ids_df': self._duplicate_ids_df,
            'gl_climatology_df': self._gl_climatology_df,
            'poi_nex_dict': self._poi_nex_dict,
            'nexus_dict': self._nexus_dict,
            "flowline_area_ratio": self._flowline_area_ratio,
            "upstream_flowpath_dict": self._upstream_flowpath_dict, 
            "downstream_flowpath_dict": self._downstream_flowpath_dict, 
            "compute_node_crosswalk_df": self._compute_node_crosswalk_df,
            "tnx_upstream_connections": self._tnx_upstream_connections,
        }
        np.save(
            Path(destination_folder).joinpath(output_filename),
            outputs
            )
    
    def read_preprocessed_data(self,):
        preprocess_filepath = self.preprocessing_parameters.get('preprocess_source_file',None)
        if preprocess_filepath:
            try:
                inputs = np.load(Path(preprocess_filepath),allow_pickle='TRUE').item()
            except:
                #LOG.critical('Canonot find %s' % Path(preprocess_filepath))
                quit()
                
            self._dataframe = inputs.get('dataframe',None)
            self._upstream_flowpath_dict = inputs.get('upstream_flowpath_dict',None)
            self._downstream_flowpath_dict = inputs.get('downstream_flowpath_dict',None)
            self._terminal_codes = inputs.get('terminal_codes',None)
            self._upstream_terminal = inputs.get('upstream_termincal',None)
            self._connections = inputs.get('connections',None)
            self._waterbody_df = inputs.get('waterbody_df',None)
            self._waterbody_types_df = inputs.get('waterbody_types_df',None)
            self._waterbody_connections = inputs.get('waterbody_connections',None)
            self._waterbody_type_specified = inputs.get('waterbody_type_specified',None)
            self._link_lake_crosswalk = inputs.get('link_lake_crosswalk',None)
            self._gages = inputs.get('gages',None)
            self._usgs_lake_gage_crosswalk = inputs.get('usgs_lake_gage_crosswalk',None)
            self._usace_lake_gage_crosswalk = inputs.get('usace_lake_gage_crosswalk',None)
            self._rfc_lake_gage_crosswalk = inputs.get('rfc_lake_gage_crosswalk',None)
            self._rfc_gage_crosswalk = inputs.get('rfc_gage_crosswalk',pd.DataFrame())
            self._duplicate_ids_df = inputs.get('duplicate_ids_df',None)
            self._gl_climatology_df = inputs.get('gl_climatology_df',None)
            self._poi_nex_dict = inputs.get('poi_nex_dict',None)
            self._nexus_dict = inputs.get('nexus_dict',None)
            self._flowline_area_ratio = inputs.get("flowline_area_ratio",None)
            self._upstream_flowpath_dict = inputs.get("upstream_flowpath_dict",None)
            self._downstream_flowpath_dict = inputs.get("downstream_flowpath_dict",None)
            self._compute_node_crosswalk_df = inputs.get("compute_node_crosswalk_df",None)
            self._tnx_upstream_connections = inputs.get("tnx_upstream_connections",None)


def read_file(file_name):
    extension = file_name.suffix
    if extension=='.csv':
        df = pd.read_csv(file_name)
    elif extension=='.parquet':
        df = pq.read_table(file_name).to_pandas().reset_index()
        df.index.name = None
    elif extension=='.nc':
        nc = xr.open_dataset(file_name)
        ts = str(nc.get('time').values)
        df = nc.to_pandas().reset_index()[['feature_id', 'q_lateral']]
        df.rename(columns={'q_lateral': f'{ts}'}, inplace=True)
        df.index.name = None

    return df

def read_et_netcdf(path, variable, start, end):
    """
    Read ET from a netCDF file of ngen catchment output, as depth (m) per output step,
    for the output steps that overlap [start, end).

    The variable has one time dimension (a datetime coordinate; ngen stamps each step
    with its start) and one catchment dimension. The file's catchment_ids variable gives
    the id, such as 'cat-12' or 12, at each position along the catchment dimension. The
    ET variable's units attribute is a depth per output step (m, mm) or a rate (m s-1,
    mm s-1, m h-1, mm h-1).

    Returns
    -------
    (depth, step): DataFrame of ET depth, float32, indexed by time, one column per
    catchment number; and the output step in seconds
    """
    with xr.open_dataset(path) as ds:
        if variable not in ds.variables:
            raise ValueError(
                f"{path} has no variable '{variable}'; set forcing_parameters.et_variable."
            )
        et = ds[variable]
        time_dim, catchment_dim = _et_dimensions(et, path)
        if (CATCHMENT_IDS_VARIABLE not in ds.variables
                or ds[CATCHMENT_IDS_VARIABLE].dims != (catchment_dim,)):
            raise ValueError(
                f"{path} needs a variable {CATCHMENT_IDS_VARIABLE}({catchment_dim}) with the "
                f"catchment id of each position in '{variable}'."
            )
        times = pd.DatetimeIndex(et[time_dim].values)
        spacing = np.unique(np.diff(times.values).astype("timedelta64[s]").astype(int))
        if len(spacing) != 1 or spacing[0] <= 0:
            raise ValueError(
                f"Cannot find a single timestep in the {time_dim} coordinate of {path}; "
                "ET needs two or more evenly spaced times."
            )
        step = int(spacing[0])
        to_metres = _et_depth_factor(et.attrs.get("units"), variable, step)
        if step > SECONDS_PER_HOUR:
            LOG.warning(
                f"{path} has a {step} s output step. CFE updates hourly, and with a longer "
                "ngen output step its ACTUAL_ET holds only the last hour, so the channel "
                "loss would be too small."
            )
        window = et.sel({time_dim: slice(start - pd.Timedelta(seconds=step), end)})
        window = window.transpose(time_dim, catchment_dim)
        values = (window.values * to_metres).astype("float32")
        window_times = pd.DatetimeIndex(window[time_dim].values)
        ids = pd.Index(ds[CATCHMENT_IDS_VARIABLE].values)
    if ids.dtype == object:
        ids = ids.map(lambda i: i.decode() if isinstance(i, bytes) else str(i))
    numbers = pd.to_numeric(
        pd.Index(ids.astype(str)).str.replace(CATCHMENT_PREFIX, "", regex=False), errors="coerce"
    )
    keep = ~np.isnan(numbers)
    return (
        pd.DataFrame(values[:, keep], index=window_times, columns=numbers[keep].astype(int)),
        step,
    )

def _et_dimensions(et, path):
    """Time and catchment dimension names of the ET variable, or a clear error."""
    time_dims = [
        dim for dim in et.dims
        if dim in et.coords and np.issubdtype(et[dim].dtype, np.datetime64)
    ]
    other_dims = [dim for dim in et.dims if dim not in time_dims]
    if et.ndim != 2 or len(time_dims) != 1:
        raise ValueError(
            f"ET variable '{et.name}' in {path} must have two dimensions: time, with a "
            f"datetime coordinate, and catchment. Found {et.dims}."
        )
    return time_dims[0], other_dims[0]

def _et_depth_factor(units, variable, step):
    """Factor that turns the ET variable's values into depth (m) per output step."""
    if units is None:
        raise ValueError(f"ET variable '{variable}' has no units attribute.")
    units = units.strip()
    if units in ET_DEPTH_UNITS:
        return ET_DEPTH_UNITS[units]
    if units in ET_RATE_UNITS:
        return ET_RATE_UNITS[units] * step
    raise ValueError(
        f"ET variable '{variable}' has units '{units}'; supported are "
        f"{sorted(ET_DEPTH_UNITS)} per output step and rates {sorted(ET_RATE_UNITS)}."
    )

def et_rate_per_interval(depth, step, times, interval):
    """
    Mean ET rate (m/s) in each forcing interval [t, t + interval) for t in times.

    The ET step and the forcing interval must divide one another. With a shorter ET
    step, the ET depths inside each interval are summed; with a longer one, each
    interval takes the rate of the ET row that covers it. Missing ET counts as no loss.
    """
    if interval % step == 0:
        n = int(interval // step)
        offsets = [pd.Timedelta(seconds=step * i) for i in range(n)]
        total = sum(depth.reindex(times + o).fillna(0.0).to_numpy(dtype="float64") for o in offsets)
        found = sum(depth.index.isin(times + o).sum() for o in offsets)
        rate = total / interval
    elif step % interval == 0:
        covering = depth.reindex(
            times, method="ffill", tolerance=pd.Timedelta(seconds=step - interval)
        )
        found = covering.notna().any(axis=1).sum()
        rate = covering.fillna(0.0).to_numpy(dtype="float64") / step
    else:
        raise ValueError(
            f"The ET timestep ({step} s) and the forcing interval (dt x qts_subdivisions = "
            f"{interval} s) must divide one another."
        )
    if not found:
        raise ValueError(
            f"No ET time matches the lateral inflow times ({times[0]} to {times[-1]})."
        )
    return pd.DataFrame(rate, index=times, columns=depth.columns)

def segment_catchments(segment_ids, compute_node_crosswalk, flowline_flowpaths):
    """
    Catchment number N (of cat-N) that feeds each routed segment.

    Catchment cat-N feeds flowpath N. In flowline mode it feeds every flowline whose
    flowpath_id is fp-N. A compute node takes the catchment of its original segment.

    Parameters
    ----------
    segment_ids : ids of the routed segments or compute nodes
    compute_node_crosswalk : DataFrame with key and original_key columns, or empty or
        None without compute nodes
    flowline_flowpaths : DataFrame with flowline_id and flowpath_id columns in flowline
        mode, or empty or None in flowpath mode

    Returns
    -------
    Series indexed by segment_ids; NaN where no catchment is known
    """
    if compute_node_crosswalk is not None and not compute_node_crosswalk.empty:
        original = compute_node_crosswalk.set_index("key")["original_key"].reindex(segment_ids)
    else:
        original = pd.Series(segment_ids, index=segment_ids)

    if flowline_flowpaths is None or flowline_flowpaths.empty:
        return original
    if "flowpath_id" not in flowline_flowpaths.columns:
        raise ValueError(
            "Channel loss in flowline mode needs flowpath_id in the preprocessed "
            "network data. Re-run preprocessing."
        )
    flowpath_number = pd.to_numeric(
        flowline_flowpaths["flowpath_id"].str.replace(FLOWPATH_PREFIX, "", regex=False),
        errors="coerce",
    )
    catchment_of_flowline = pd.Series(
        flowpath_number.to_numpy(), index=flowline_flowpaths["flowline_id"].to_numpy()
    )
    return original.map(catchment_of_flowline)

def channel_evaporation_loss(et_rate, catchments, top_width, length, peadj):
    """
    Channel evaporation loss (m3/s): ET rate x peadj x top width x length.

    Parameters
    ----------
    et_rate : DataFrame of ET rate (m/s), one row per forcing interval, one column per
        catchment number
    catchments : Series of the catchment number of each segment (see segment_catchments)
    top_width, length : Series of segment top width and length (m), indexed like catchments
    peadj : scale factor

    Returns
    -------
    DataFrame, float32, one row per segment and one column per forcing interval.
    Segments or intervals without ET, and NaN, get no loss.
    """
    rate = et_rate.reindex(columns=catchments.to_numpy()).to_numpy(dtype="float64").T
    area = (top_width * length).to_numpy(dtype="float64")
    loss = np.nan_to_num(rate * (area * peadj)[:, None], nan=0.0)
    return pd.DataFrame(loss.astype("float32"), index=catchments.index, columns=et_rate.index)

def length_proportional_loss(length, rate_per_km):
    """
    Constant channel loss (m3/s) of each segment: rate_per_km (m3/s per km) x length (m).
    Segments without a length get no loss.
    """
    return (length * (rate_per_km / METERS_PER_KM)).fillna(0.0).astype("float32")

def forcing_column_times(columns):
    """Times of lateral inflow columns, labelled like 202304010000 or as date strings."""
    labels = pd.Index(columns).astype(str)
    try:
        return pd.to_datetime(labels, format="%Y%m%d%H%M")
    except ValueError:
        return pd.to_datetime(labels, errors="coerce")

def tailwaters(N):
    '''
    Find network tailwaters
    
    Arguments
    ---------
    N (dict, int: [int]): Network connections graph
    
    Returns
    -------
    (iterable): tailwater segments
    
    Notes
    -----
    - If reverse connections graph is handed as input, then function
      will return network headwaters.
      
    '''
    tw = chain.from_iterable(N.values()) - N.keys()
    for m, n in N.items():
        if not n:
            tw.add(m)
    return tw

def reservoir_shore(connections, waterbody_nodes):
    wbody_set = set(waterbody_nodes)
    not_in = lambda x: x not in wbody_set

    shore = set()
    for node in wbody_set:
        shore.update(filter(not_in, connections[node]))
    return list(shore)

def reservoir_boundary(connections, waterbodies, n):
    if n not in waterbodies and n in connections:
        return any(x in waterbodies for x in connections[n])
    return False

def reverse_surjective_mapping(d):
    rd = defaultdict(list)
    for src, dst in d.items():
        rd[dst].append(src)
    rd.default_factory = None
    return rd

def separate_waterbodies(connections, waterbodies):
    waterbody_nodes = {}
    for wb, nodes in reverse_surjective_mapping(waterbodies).items():
        waterbody_nodes[wb] = net = {}
        for n in nodes:
            if n in connections:
                net[n] = list(filter(waterbodies.__contains__, connections[n]))
    return waterbody_nodes

def replace_waterbodies_connections(connections, waterbodies):
    """
    Use a single node to represent waterbodies. The node id is the
    waterbody id. Create a cross walk dictionary that relates lake_ids
    to the terminal segments within the waterbody footprint.
    
    Arguments
    ---------
    - connections (dict):
    - waterbodies (dict): dictionary relating segment linkIDs to the
                          waterbody lake_id that they lie in

    Returns
    -------
    - new_conn  (dict): connections dictionary with waterbodies represented by single nodes. 
                        Waterbody node ids are lake_ids
    - link_lake (dict): cross walk dictionary where keys area lake_ids and values are lists
                        of waterbody tailwater nodes (i.e. the nodes connected to the 
                        waterbody outlet). 
    """
    new_conn = {}
    link_lake = {}
    waterbody_nets = separate_waterbodies(connections, waterbodies)
    rconn = reverse_network(connections)

    for n in connections:
        if n in waterbodies:
            wbody_code = waterbodies[n]
            if wbody_code in new_conn:
                continue

            # get all nodes from waterbody
            wbody_nodes = [k for k, v in waterbodies.items() if v == wbody_code]
            outgoing = reservoir_shore(connections, wbody_nodes)
            new_conn[wbody_code] = outgoing
            
            if len(outgoing)>=1:
                if outgoing[0] in waterbodies:
                    new_conn[wbody_code] = [waterbodies.get(outgoing[0])]
                link_lake[wbody_code] = list(set(rconn[outgoing[0]]).intersection(set(wbody_nodes)))[0]
            else:
                subset_dict = {key: value for key, value in connections.items() if key in wbody_nodes}
                link_lake[wbody_code] = list(tailwaters(subset_dict))[0]

        elif reservoir_boundary(connections, waterbodies, n):
            # one of the children of n is a member of a waterbody
            # replace that child with waterbody code.
            new_conn[n] = []

            for child in connections[n]:
                if child in waterbodies:
                    new_conn[n].append(waterbodies[child])
                else:
                    new_conn[n].append(child)
        else:
            # copy to new network unchanged
            new_conn[n] = connections[n]
    
    return new_conn, link_lake

def split_river_segments(
    param_df: pd.DataFrame, 
    min_length: float = 270.0
    ) -> tuple[pd.DataFrame, pd.DataFrame]:
    
    if min_length < 270.0:
        raise ValueError(f"min_length must be >= 270.0")
    
    dx_vals = param_df['dx'].values
    repeats = np.maximum((dx_vals // min_length).astype(np.int32), 1)
    max_existing_id = max(param_df['key'].max(), param_df['downstream'].max())
    
    # Expand the dataframe
    df_expanded = {col: np.repeat(param_df[col].values, repeats) for col in param_df.columns}
    n_total_rows = repeats.sum()
    
    # Apply the newly sliced dx values
    df_expanded['dx'] = np.repeat(dx_vals / repeats, repeats)
    
    seq = np.arange(n_total_rows)
    group_starts = np.insert(np.cumsum(repeats)[:-1], 0, 0)
    repeated_starts = np.repeat(group_starts, repeats)
    
    sub_seq = seq - repeated_starts + 1
    total_segs = np.repeat(repeats, repeats)
    
    # Generate new IDs
    mask_new_ids = sub_seq > 1
    num_new_ids_needed = mask_new_ids.sum()
    
    original_key = df_expanded['key'].copy() 
    new_key = original_key.copy()
    
    if num_new_ids_needed > 0:
        new_ids = np.arange(max_existing_id + 1, max_existing_id + 1 + num_new_ids_needed)
        new_key[mask_new_ids] = new_ids
        
    df_expanded['key'] = new_key
    
    new_downstream = np.empty(n_total_rows, dtype=original_key.dtype)
    new_downstream[:-1] = new_key[1:]
    
    # The last segment of each group keeps the original downstream connection
    is_last = sub_seq == total_segs
    new_downstream[is_last] = df_expanded['downstream'][is_last]
    
    df_expanded['downstream'] = new_downstream
    
    new_param_df = pd.DataFrame(df_expanded)
    
    crosswalk_df = pd.DataFrame({
        'key': new_key,
        'original_key': original_key,
        'is_furthest_downstream': is_last
    })
    
    return new_param_df, crosswalk_df

def redistribute_forcing_values(
    qlats_df: pd.DataFrame, 
    crosswalk_df: pd.DataFrame
    ) -> pd.DataFrame:
    """
    Redistributes forcing values evenly across new sub-segments.
    """
    # Filter crosswalk df to only those needed for joining with qlats_df
    crosswalk_df = crosswalk_df[crosswalk_df['original_key'].isin(qlats_df.index)]
    
    # Count how many sub-segments each original segment was split into
    split_counts = crosswalk_df['original_key'].value_counts()
    
    # Divide the original forcing values by the number of sub-segments
    qlats_divided = qlats_df.div(split_counts, axis='index')
    
    # Reindex and finalize new qlats_df
    new_qlats_df = qlats_divided.reindex(crosswalk_df['original_key'].values)
    new_qlats_df.index = crosswalk_df['key'].values
    new_qlats_df.index.name = 'flowline_id'
    
    return new_qlats_df

def promote_connecting_flowlines(
    flowlines_df,
    id_col="flowline_id",
    toid_col="flowline_toid",
    flag_col="routeable",
):
    if flag_col not in flowlines_df.columns:
        return flowlines_df
 
    df = flowlines_df.copy()
    df[flag_col] = df[flag_col].fillna(False).astype(bool)
 
    next_id = dict(zip(df[id_col], df[toid_col]))
    is_routed = dict(zip(df[id_col], df[flag_col]))
 
    promoted = set()
    for flowline_id, routed in is_routed.items():
        if not routed:
            continue
        current = next_id.get(flowline_id)
        while (
            current is not None
            and current in is_routed
            and not is_routed[current]
            and current not in promoted
        ):
            promoted.add(current)
            current = next_id.get(current)
 
    if promoted:
        df.loc[df[id_col].isin(promoted), flag_col] = True
 
    return df