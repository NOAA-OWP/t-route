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


def run_reach(nseg, inflow, loss_per_m=None, assume_short_ts=False, length=10000.0):
    """
    Route a steady inflow through nseg equal segments and return the outflow
    (nseg x nsteps). loss_per_m is the channel loss per metre of channel (m3/s per m),
    given to each segment as loss_per_m x its length; None leaves channel_loss out.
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

    no_f = np.zeros(0, dtype=np.float32)
    no_i = np.zeros(0, dtype=np.int32)
    no_f2 = np.zeros((0, 0), dtype=np.float32)
    result = compute_network_structured(
        NSTEPS, DT, 1,
        [(list(ids), 0)], {1: []},
        ids, COLUMNS, params, q0, qlat,
        [], np.zeros((0, 1), dtype=np.float64), {},
        np.zeros((0, 1), dtype=np.int32), False, "2023-04-02_00:00:00",
        no_f2, no_i, no_i, no_i, no_f, no_f, 0.0,
        no_f2, no_i, no_f, no_f, no_f, no_f, no_f,
        no_f2, no_i, no_f, no_f, no_f, no_f, no_f,
        no_f2, no_i, no_i, [], no_i, no_i, no_f, no_i, no_i,
        no_i, no_i, no_f, no_i, no_f, no_i, no_i, no_f2,
        {},
        assume_short_ts,
        **kwargs,
    )
    return result[1][:, 0::3]


def test_off_is_bit_identical():
    """No loss argument, None, and an all-zero loss give exactly the same flows."""
    base = run_reach(5, 10.0)
    explicit_none = run_reach(5, 10.0, loss_per_m=None)
    zero_loss = run_reach(5, 10.0, loss_per_m=0.0)
    assert base.tobytes() == explicit_none.tobytes(), "channel_loss=None should change nothing"
    assert base.tobytes() == zero_loss.tobytes(), "a zero loss should change nothing"


@pytest.mark.parametrize("assume_short_ts", [False, True])
def test_steady_outflow_loses_requested_loss(assume_short_ts):
    """At steady state the loss is removed exactly, because it enters as lateral inflow."""
    out = run_reach(5, 10.0, loss_per_m=1.0e-4, assume_short_ts=assume_short_ts)
    assert out[-1, -1] == pytest.approx(9.0, abs=1e-3), \
        "1.0 m3/s lost over 10 km should leave 9.0 of 10.0 m3/s"


def test_removed_loss_independent_of_segment_count():
    """The same channel cut into 1 or 5 segments loses the same amount."""
    removed = {n: 10.0 - run_reach(n, 10.0, loss_per_m=1.0e-4)[-1, -1] for n in (1, 5)}
    assert removed[1] == pytest.approx(1.0, abs=1e-3), "1 segment should lose 1.0 m3/s"
    assert removed[5] == pytest.approx(1.0, abs=1e-3), "5 segments should lose 1.0 m3/s"


def test_loss_larger_than_flow_gives_zero_flow():
    """A loss larger than the flow dries the channel without negative flow or NaN."""
    out = run_reach(5, 1.0, loss_per_m=1.0e-3)
    assert np.all(np.isfinite(out)), "flows should stay finite"
    assert np.all(out >= 0.0), "flows should never go negative"
    assert out[-1, -1] == 0.0, "10 m3/s of loss on 1 m3/s of inflow should dry the outlet"


def test_channel_loss_kwargs_align_to_subnetwork():
    """The loss is passed only when on, as float32, aligned to the subnetwork's rows."""
    assert _channel_loss_kwargs(None, pd.DataFrame()) == {}, "no loss should add no argument"

    loss = pd.DataFrame([[1.0, 2.0], [3.0, 4.0]], index=[10, 20], columns=["t0", "t1"])
    qlat_sub = pd.DataFrame(0.0, index=[20, 30], columns=["t0", "t1"])
    aligned = _channel_loss_kwargs(loss, qlat_sub)["channel_loss"]
    assert aligned.dtype == np.float32, "the kernel takes float32"
    np.testing.assert_array_equal(aligned, [[3.0, 4.0], [0.0, 0.0]],
                                  err_msg="rows should follow qlat_sub; segment 30 has no loss")
