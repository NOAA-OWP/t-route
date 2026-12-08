"""Compute nodes through main_v04 on the HFv4.0 subset, in flowpath and flowline mode.

Skipped unless TROUTE_HFV4_FIXTURE points at the subset gpkg; inputs are made as
in test_scaling_da_integration.
"""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

import test_scaling_da_integration as base
from test_scaling_da_integration import FACTOR, FIXTURE, T0, run_troute, write_forcing, write_timeslices

pytestmark = base.pytestmark  # skip unless TROUTE_HFV4_FIXTURE is set

NODES = {"compute_nodes": True}


@pytest.fixture(scope="module", params=["flowpath", "flowline"])
def case(request, tmp_path_factory):
    """Open-loop runs with nodes off and on, per mode."""
    pytest.importorskip("netCDF4")
    tmp = tmp_path_factory.mktemp(f"cn_{request.param}")
    write_forcing(FIXTURE, tmp / "runoff_forcing.nc")
    (tmp / "ts_empty").mkdir()
    off = run_troute(tmp, request.param, timeslices=tmp / "ts_empty")
    on = run_troute(tmp, request.param, timeslices=tmp / "ts_empty", compute=NODES)
    return SimpleNamespace(mode=request.param, tmp=tmp, off=off, on=on)


def node_ids(run):
    """Compute nodes of a run that are not hydrofabric segments."""
    crosswalk = run.network._compute_node_crosswalk_df
    return set(crosswalk.loc[crosswalk["key"] != crosswalk["original_key"], "key"].tolist())


def test_outputs_gages_and_lakes_use_segment_ids(case):
    """With nodes on, outputs, gages and lake outlets use hydrofabric ids only."""
    on = case.on
    nodes = node_ids(on)
    assert len(nodes) > 0, "no segment was split"
    output_ids = on.network.output_ids
    assert all(ids == output_ids for ids in on.included), "every loop reports the same ids"
    assert not nodes & output_ids, "outputs report no compute node"
    assert all(ids is None for ids in case.off.included), "nodes off reports every id"
    assert on.network.gages == case.off.network.gages
    assert not nodes & set(on.network.gages.get("gages", {})), "gages are on segment ids"
    assert not nodes & set((on.network.link_lake_crosswalk or {}).values()), "lake outlets are segment ids"
    flow = on.flow.to_numpy()
    assert np.isfinite(flow).all() and (flow >= 0).all()


def test_scaling_da_runs_on_nodes(case):
    """Scaling DA runs with nodes on, trees reach into nodes, and only non-gage tree members change."""
    site_seg = {str(s): int(g) for g, s in case.off.network.gages.get("gages", {}).items()
                if str(s).isdigit() and int(g) in case.off.flow.index}
    if not site_seg:
        pytest.skip("fixture has no USGS gage")
    write_timeslices(case.tmp / "ts_obs", {s: FACTOR * case.off.flow.loc[g].to_numpy(np.float64)
                                           for s, g in site_seg.items()})
    nd = run_troute(case.tmp, case.mode, timeslices=case.tmp / "ts_obs", compute=NODES)
    sc = run_troute(case.tmp, case.mode, timeslices=case.tmp / "ts_obs", compute=NODES, scaling={})
    t = sc.runtime.trees
    members, gages = set(t.seg.tolist()), set(t.seg[t.roots].tolist())
    assert len(members & node_ids(sc)) > 0, "trees reach into compute nodes"
    assert np.isfinite(t.area).all()
    changed = set(sc.flow.index[(sc.flow.to_numpy() != nd.flow.to_numpy()).any(axis=1)])
    assert changed and changed <= members - gages


def test_restart_without_nodes(case):
    """A run with nodes on starts from a restart written with nodes off."""
    q0 = case.off.q0[-1].assign(time=pd.Timestamp(T0))
    q0.to_pickle(case.tmp / "restart.pkl")
    warm = run_troute(case.tmp, case.mode, timeslices=case.tmp / "ts_empty",
                      compute={**NODES, "restart_parameters": {"lite_channel_restart_file": str(case.tmp / "restart.pkl")}})
    assert np.isfinite(warm.flow.to_numpy()).all()
    assert not np.array_equal(warm.flow[0].to_numpy(), case.on.flow[0].to_numpy())
