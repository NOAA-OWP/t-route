import numpy as np
import pandas as pd
# from compute import _prep_da_positions_byreach
# from compute import _prep_da_dataframes
import pytest
from troute.routing.fast_reach.mc_reach import compute_network_structured
from troute.routing.fast_reach.simple_da import simple_da_with_decay_py
from troute.routing.compute import _prep_da_positions_byreach


obs_nogap = [ 10, 11, 14, 18, 30, 32, 26, 20, 14, 12, 11, 10, 10, 10, 10]
obs_gap1 = [ None, None, None, 18, 30, 32, 26, 20, 14, 12, 11, 10, 10, 10, 10]
obs_gap2 = [ 10, None, None, 18, 30, 32, 26, 20, 14, 12, 11, 10, 10, 10, 10]
obs_gap3 = [ 10, 11, 14, None, None, None, 26, 20, 14, 12, 11, 10, 10, 10, 10]
obs_gap4 = [ 10, 11, 14, 18, 30, 32, 26, None, None, None, 11, 10, 10, 10, 10]
obs_gap5 = [ 10, 11, 14, 18, 30, 32, 26, 20, 14, 12, 11, None, None, None, None]
all_obs = [obs_nogap, obs_gap1, obs_gap2, obs_gap3, obs_gap4, obs_gap5] 
modeled_low = [ 8, 9, 12, 16, 28, 30, 24, 18, 12, 10, 9, 8, 8, 8, 8]
modeled_high = [ 12, 13, 16, 20, 32, 34, 28, 22, 16, 14, 13, 12, 12, 12, 12]
modeled_shift_late = [ 10, 10, 10, 11, 14, 18, 30, 32, 26, 20, 14, 12, 11, 10, 10]
modeled_shift_early = [ 11, 14, 18, 30, 32, 26, 20, 14, 12, 11, 10, 10, 10, 10, 10]
all_modeled = [modeled_low, modeled_high, modeled_shift_late, modeled_shift_early]
lastobs = {"obs":9.5, "time":0}  # Most recent observation at simulation start
lastobs_old = {"obs":9.5, "time":60}  # Most recent observation 1 hour ago
lastobs_wrongtime = {"obs":9.5, "time":-60}  # Most recent observation 1 hour in the future (not really possible)
lastobs_NaN = {"obs":np.nan, "time":np.datetime64("NaT")}  # No valid recent observation
all_lastobs = [lastobs, lastobs_old, lastobs_NaN]

decay_coeff = 120

def test_simple_da():
    o_i = m_i = 2
    o = obs_gap1[o_i]
    lo = lastobs_old["obs"]
    lt = lastobs_old["time"]
    m = modeled_low[m_i]
            
    expected = 10.483673095703125
    adjusted = simple_da_with_decay_py(lo, m, lt, decay_coeff)
    assert adjusted == pytest.approx(expected, 2.3e-06)


#segment ids of three reaches; the first holds two gages
REACHES = [[10, 11, 12], [20, 21], [30]]

def test_prep_da_positions_byreach_without_gages():
    """
    Without gages, no reach is marked and the gage positions are an empty integer array.

    This is the case on every call when streamflow DA is off, where the gage index comes
    from an empty DataFrame.
    """
    gage_index = pd.DataFrame().index
    reach_key, gage_positions = _prep_da_positions_byreach(REACHES, gage_index)
    assert reach_key == [], "no reach should be marked when there are no gages"
    assert isinstance(gage_positions, np.ndarray), "gage positions should be a numpy array"
    assert gage_positions.size == 0, "there should be no gage positions when there are no gages"
    assert gage_positions.dtype == gage_index.get_indexer([]).dtype, "gage positions should keep the indexer dtype"

@pytest.mark.parametrize("segment_type", [int, np.int64])
@pytest.mark.parametrize(
    "gage_ids, expected_positions",
    [
        ([10, 12, 21, 99], [0, 1, 2]),
        ([99, 21, 12, 10], [3, 2, 1]),
    ],
)
def test_prep_da_positions_byreach_with_gages(gage_ids, expected_positions, segment_type):
    """
    Gages are reported in reach order, with their positions in the gage index.

    Segments 10 and 12 share the first reach, 21 is in the second, and 99 is in no reach.
    The gage positions follow the order of the gage index, whatever the order of the reaches.
    Segment ids may be Python or numpy integers.
    """
    reach_list = [[segment_type(segment) for segment in reach] for reach in REACHES]
    gage_index = pd.Index(gage_ids, dtype="int64")
    reach_key, gage_positions = _prep_da_positions_byreach(reach_list, gage_index)
    assert reach_key == [0, 0, 1], "the first reach should be marked once per gage and the second once"
    np.testing.assert_array_equal(
        gage_positions, expected_positions,
        err_msg="gage positions should point into the gage index, in reach order",
    )
