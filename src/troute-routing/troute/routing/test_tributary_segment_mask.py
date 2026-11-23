"""
Unit tests for the tributary-segment membership step of diffusive routing
(troute.routing.compute._tributary_segment_mask).

This step previously used np.in1d, which numpy 2.4 removed; these tests must
pass on numpy 1.26 and numpy 2.x.
"""
import numpy as np
import pytest

from troute.routing.compute import _tributary_segment_mask


def test_mask_flags_tributary_segments():
    segment_ids = np.array([101, 102, 103, 104, 105], dtype=np.int64)
    tributary_segments = [104, 101]

    mask = _tributary_segment_mask(segment_ids, tributary_segments)

    assert isinstance(mask, np.ndarray)
    assert mask.dtype == np.bool_
    assert mask.shape == segment_ids.shape
    np.testing.assert_array_equal(mask, [True, False, False, True, False])


@pytest.mark.parametrize(
    "tributary_segments",
    [[], [999, 1000]],
    ids=["no_tributaries", "no_matching_tributaries"],
)
def test_mask_all_false_without_matches(tributary_segments):
    segment_ids = np.array([1, 2, 3], dtype=np.int64)

    mask = _tributary_segment_mask(segment_ids, tributary_segments)

    np.testing.assert_array_equal(mask, [False, False, False])


def test_mask_empty_candidates():
    mask = _tributary_segment_mask(np.array([], dtype=np.int64), [1, 2])

    assert mask.dtype == np.bool_
    assert mask.shape == (0,)


def test_mask_all_true_when_every_segment_is_tributary():
    segment_ids = np.array([7, 8, 9], dtype=np.int64)

    mask = _tributary_segment_mask(segment_ids, [9, 8, 7, 6])

    np.testing.assert_array_equal(mask, [True, True, True])


@pytest.mark.parametrize(
    "tributary_segments",
    [[20, 40], np.array([20, 40], dtype=np.int64), np.array([20.0, 40.0])],
    ids=["list", "int_array", "float_array"],
)
def test_mask_accepts_list_or_array_tributaries(tributary_segments):
    segment_ids = np.array([10, 20, 30, 40], dtype=np.int64)

    mask = _tributary_segment_mask(segment_ids, tributary_segments)

    np.testing.assert_array_equal(mask, [False, True, False, True])


def test_mask_selects_and_excludes_rows_like_diffusive_routing():
    # Mirrors how compute_diffusive_routing uses the mask: select tributary
    # segments and their flows from MC results, and drop tributary segments
    # from the diffusive results.
    segment_ids = np.array([11, 12, 13, 14], dtype=np.int64)
    data = np.arange(4 * 6, dtype=np.float64).reshape(4, 6)
    tributary_segments = [12, 14]

    mask = _tributary_segment_mask(segment_ids, tributary_segments)

    np.testing.assert_array_equal(segment_ids[mask], [12, 14])
    np.testing.assert_array_equal(data[mask, ::3], data[[1, 3]][:, ::3])
    np.testing.assert_array_equal(segment_ids[~mask], [11, 13])
    np.testing.assert_array_equal(data[~mask, 3:], data[[0, 2]][:, 3:])
