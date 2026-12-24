"""
Tests of the Muskingum-Cunge kernel when a loss (negative lateral inflow) takes
all of the water in a segment. The kernel limits the loss to the water available,
so the outflow is zero; the depth and velocity have to describe that dry channel.
"""
import pytest

from troute.routing.fast_reach.reach import compute_reach_kernel

INFLOW = 10.0  # m3/s, steady
CHANNEL = dict(
    dt=300.0, dx=2000.0, bw=20.0, tw=30.0, twcc=60.0,
    n=0.04, ncc=0.08, cs=1.0, s0=0.001,
)
STEADY = dict(qdc=INFLOW, velc=0.6318, depthc=0.7624)  # steady state without a loss


def march(laterals, state=STEADY):
    """Step one segment through a series of lateral inflows; return the result of each step."""
    results = []
    for ql in laterals:
        state = compute_reach_kernel(
            qup=INFLOW, quc=INFLOW, qdp=state["qdc"], ql=ql,
            velp=state["velc"], depthp=state["depthc"], **CHANNEL,
        )
        results.append(state)
    return results


def test_loss_larger_than_inflow_stops_flow():
    """The loss is limited to the water available: flow falls to zero, never below."""
    flows = [r["qdc"] for r in march([-2.0 * INFLOW] * 48)]
    assert min(flows) == 0.0, "a loss of twice the inflow should stop the flow"
    assert flows[-1] == 0.0, "the flow should stay at zero while the loss lasts"


def test_no_depth_or_velocity_without_flow():
    """Once a loss has stopped the flow, the channel has no depth or velocity."""
    dry = [r for r in march([-2.0 * INFLOW] * 48) if r["qdc"] == 0.0]
    assert dry, "the loss should stop the flow"
    assert [r["depthc"] for r in dry] == [0.0] * len(dry)
    assert [r["velc"] for r in dry] == [0.0] * len(dry)


@pytest.mark.parametrize("steps_dry", [12, 13, 24, 48])
def test_recovery_matches_channel_that_starts_dry(steps_dry):
    """After the loss ends, the channel refills like one that was dry to begin with."""
    after_loss = march([-2.0 * INFLOW] * steps_dry + [0.0] * 24)[steps_dry:]
    from_dry = march([0.0] * 24, state=dict(qdc=0.0, velc=0.0, depthc=0.0))
    assert [r["qdc"] for r in after_loss] == [r["qdc"] for r in from_dry]


def test_draining_matches_wrf_hydro():
    """
    While a loss drains the channel, flow, velocity and depth match WRF-Hydro.
    Expected values: SUBMUSKINGCUNGE of WRF-Hydro main (e84df703), with ChannK = 0.
    """
    expected = [
        (6.0785, 0.51373, 0.54945),
        (3.345, 0.41206, 0.38944),
        (1.514, 0.3051, 0.24505),
        (0.47432, 0.19186, 0.12087),
        (0.087827, 0.083505, 0.034437),
    ]
    actual = [(r["qdc"], r["velc"], r["depthc"]) for r in march([-2.0 * INFLOW] * len(expected))]
    for step, (got, want) in enumerate(zip(actual, expected), start=1):
        assert got == pytest.approx(want, rel=1e-3), f"step {step}"


def test_flow_recovers_after_loss_ends():
    """The channel returns to its steady state once the loss ends."""
    last = march([-2.0 * INFLOW] * 48 + [0.0] * 96)[-1]
    assert last["qdc"] == pytest.approx(STEADY["qdc"], rel=1e-3)
    assert last["depthc"] == pytest.approx(STEADY["depthc"], rel=1e-3)
    assert last["velc"] == pytest.approx(STEADY["velc"], rel=1e-3)


def test_partial_loss_keeps_flowing():
    """A loss smaller than the inflow leaves the difference, with a depth and a velocity."""
    last = march([-0.5 * INFLOW] * 288)[-1]
    assert last["qdc"] == pytest.approx(0.5 * INFLOW, rel=1e-3)
    assert last["depthc"] > 0.0
    assert last["velc"] > 0.0
