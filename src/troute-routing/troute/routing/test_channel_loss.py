"""
Tests of the channel loss in the Muskingum-Cunge network loop (compute_network_structured):
one reach on a 10 km trapezoidal channel, fed at its top segment through lateral inflow.
"""
import numpy as np
import pandas as pd
import pytest

from troute.routing.compute import _channel_loss_kwargs
from troute.routing.fast_reach.mc_reach import compute_network_structured

DT = 300.0
NSTEPS = 576  # two days, enough to reach steady state
COLUMNS = np.array(["dt", "bw", "tw", "twcc", "dx", "n", "ncc", "cs", "s0", "alt"], dtype=object)


def run_reach(nseg, inflow, loss_per_m=None, ssout=None, assume_short_ts=False, length=10000.0):
    """Route a steady inflow through nseg equal segments; return outflow (nseg x nsteps).

    loss_per_m is the ET loss per metre of channel (m3/s/m); None leaves channel_loss out.
    ssout is passed only when not None.
    """
    ids = np.arange(1, nseg + 1, dtype=np.int64)
    dx = length / nseg
    params = np.array(
        [[DT, 20.0, 30.0, 60.0, dx, 0.04, 0.08, 1.0, 0.001, 1.0]] * nseg, dtype=np.float32
    )
    q0 = np.zeros((nseg, 3), dtype=np.float32)
    nforcing = NSTEPS  # one forcing interval per routing step
    qlat = np.zeros((nseg, nforcing), dtype=np.float32)
    qlat[0, :] = inflow
    kwargs = {}
    if loss_per_m is not None:
        kwargs["channel_loss"] = np.full((nseg, nforcing), loss_per_m * dx, dtype=np.float32)
    if ssout is not None:
        kwargs["ssout"] = ssout

    f32, i32 = np.float32, np.int32
    none_f = np.zeros(0, dtype=f32)
    none_i = np.zeros(0, dtype=i32)
    none_f2 = np.zeros((0, 0), dtype=f32)
    result = compute_network_structured(
        NSTEPS, DT, 1,
        [(list(ids), 0)], {1: []},
        ids, COLUMNS, params, q0, qlat,
        [], np.zeros((0, 1), dtype=np.float64), {},
        np.zeros((0, 1), dtype=i32), False, "2023-04-02_00:00:00",
        none_f2, none_i, none_i, none_i, none_f, none_f, 0.0,
        none_f2, none_i, none_f, none_f, none_f, none_f, none_f,
        none_f2, none_i, none_f, none_f, none_f, none_f, none_f,
        none_f2, none_i, none_i, [], none_i, none_i, none_f, none_i, none_i,
        none_i, none_i, none_f, none_i, none_f, none_i, none_i, none_f2,
        {},
        assume_short_ts,
        **kwargs,
    )
    return result[1][:, 0::3]


def test_off_is_bit_identical():
    base = run_reach(5, 10.0)
    explicit = run_reach(5, 10.0, loss_per_m=None, ssout=0.0)
    zero_loss = run_reach(5, 10.0, loss_per_m=0.0, ssout=0.0)
    assert base.tobytes() == explicit.tobytes()
    assert base.tobytes() == zero_loss.tobytes()


@pytest.mark.parametrize("assume_short_ts", [False, True])
def test_steady_outflow_loses_requested_loss(assume_short_ts):
    # 1.0 m3/s spread over 10 km: steady outflow must be inflow - 1.0
    out = run_reach(5, 10.0, loss_per_m=1.0e-4, assume_short_ts=assume_short_ts)
    assert out[-1, -1] == pytest.approx(9.0, abs=1e-3)


def test_removed_loss_independent_of_segment_count():
    removed = [10.0 - run_reach(n, 10.0, loss_per_m=1.0e-4)[-1, -1] for n in (1, 5)]
    assert removed[0] == pytest.approx(1.0, abs=1e-3)
    assert removed[1] == pytest.approx(1.0, abs=1e-3)


def test_ssout_only():
    out = run_reach(5, 10.0, ssout=0.1)
    assert out[-1, -1] == pytest.approx(10.0 - 5 * 0.1, abs=1e-3)


def test_loss_larger_than_flow_gives_zero_flow():
    out = run_reach(5, 1.0, loss_per_m=1.0e-3)
    assert np.all(np.isfinite(out))
    assert np.all(out >= 0.0)
    assert out[-1, -1] == 0.0


def test_channel_loss_kwargs_align_to_subnetwork():
    assert _channel_loss_kwargs(None, 0.0, pd.DataFrame()) == {}
    assert _channel_loss_kwargs(None, 0.5, pd.DataFrame()) == {"ssout": 0.5}

    eloss = pd.DataFrame([[1.0, 2.0], [3.0, 4.0]], index=[10, 20], columns=["t0", "t1"])
    qlat_sub = pd.DataFrame(0.0, index=[20, 30], columns=["t0", "t1"])
    kwargs = _channel_loss_kwargs(eloss, 0.0, qlat_sub)
    assert kwargs["channel_loss"].dtype == np.float32
    np.testing.assert_array_equal(kwargs["channel_loss"], [[3.0, 4.0], [0.0, 0.0]])
