"""End-to-end main_v04 runs on the HFv4.0 LowerColorado test case with data assimilation.

The tests record each loop's routing results by wrapping nwm_route with pytest's
monkeypatch; the wrapper calls the real function and changes nothing.
"""
import shutil
from pathlib import Path

import pyogrio
import pytest
import yaml

import nwm_routing.__main__ as nwm_main

CASE = Path(__file__).parents[3].joinpath("test", "LowerColorado_TX_v4")
CONFIG = CASE.joinpath("test_AnA_V4_HYFeature.yaml")
GEOPACKAGE = CASE.joinpath("domain", "LowerColorado_HFv4.gpkg")

USGS_RESULT_INDEX = 4     # USGS persistence state in a compute_network_structured result
LAKE = 5654592            # lake with no gage in the test domain; outlet fp-599500
LAKE_OUTLET = "fp-599500"
MOVED_GAGE = "nwis-08151500"


def _geopackage_with_moved_gage(folder):
    """Copy the test geopackage with MOVED_GAGE placed on LAKE's outlet."""
    path = Path(folder, "LowerColorado_HFv4.gpkg")
    shutil.copy(GEOPACKAGE, path)
    hydrolocations = pyogrio.read_dataframe(path, layer="hydrolocations")
    on_gage = hydrolocations["hl_reference"].astype(str).str.contains(MOVED_GAGE)
    assert on_gage.sum() == 1, f"expected one {MOVED_GAGE} hydrolocation in the test domain"
    hydrolocations.loc[on_gage, "flowpath_id"] = LAKE_OUTLET
    pyogrio.write_dataframe(hydrolocations, path, layer="hydrolocations",
                            layer_options={"OVERWRITE": "YES"})
    return path


def _run(monkeypatch, tmp_path, edit):
    """Run main_v04 on an edited copy of the DA test config and return each loop's results."""
    config = yaml.safe_load(CONFIG.read_text())
    config["compute_parameters"]["cpu_pool"] = 1
    edit(config)
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(config))

    loops = []
    nwm_route = nwm_main.nwm_route

    def record_results(*args, **kwargs):
        output = nwm_route(*args, **kwargs)
        loops.append(output[0])
        return output

    monkeypatch.setattr(nwm_main, "nwm_route", record_results)
    monkeypatch.chdir(CASE)
    nwm_main.main_v04(["-f", str(path)])
    return loops


@pytest.mark.parametrize("section", ["streamflow_da", "reservoir_da",
                                     "reservoir_persistence_da", "reservoir_rfc_da"])
def test_missing_da_section(monkeypatch, tmp_path, section):
    """A config may leave out any DA section; the run completes as if it were empty."""
    def edit(config):
        compute = config["compute_parameters"]
        da = compute["data_assimilation_parameters"]
        if section in da:
            del da[section]
        else:
            del da["reservoir_da"][section]
        compute["forcing_parameters"]["nts"] = 12

    loops = _run(monkeypatch, tmp_path, edit)
    assert len(loops) == 1, f"the run without {section} should complete one loop"


def test_usgs_reservoir_persistence_several_loops(monkeypatch, tmp_path):
    """Nudging plus USGS persistence runs several loops on a domain with no USGS-gaged lake.

    The per-loop update used to fail in loop 2 on such domains.
    """
    def edit(config):
        config["compute_parameters"]["forcing_parameters"]["max_loop_size"] = 6

    loops = _run(monkeypatch, tmp_path, edit)
    assert len(loops) == 4, f"expected 4 loops of 6 hours, got {len(loops)}"


def test_usgs_reservoir_observations_refresh_without_nudging(monkeypatch, tmp_path):
    """Without nudging, USGS reservoir observations are re-read every loop.

    Before the fix, the first loop's observations were kept for the whole run, so the
    persisted release could not follow the observations.
    """
    geo_file = _geopackage_with_moved_gage(tmp_path)

    def edit(config):
        config["network_topology_parameters"]["supernetwork_parameters"]["geo_file_path"] = str(geo_file)
        compute = config["compute_parameters"]
        compute["forcing_parameters"]["max_loop_size"] = 6
        da = compute["data_assimilation_parameters"]
        da["streamflow_da"]["streamflow_nudging"] = False
        da["reservoir_da"]["reservoir_persistence_da"]["reservoir_persistence_usace"] = False
        da["reservoir_da"]["reservoir_rfc_da"] = {"reservoir_rfc_forecasts": False}

    persisted = []
    for results in _run(monkeypatch, tmp_path, edit):
        states = [r[USGS_RESULT_INDEX] for r in results if LAKE in r[USGS_RESULT_INDEX][0]]
        assert len(states) == 1, "the lake should run USGS persistence DA in every loop"
        persisted.append(float(states[0][2][0]))
    assert persisted[0] == pytest.approx(1.076046, rel=1e-6), \
        f"first loop should persist the observed release, got {persisted[0]}"
    assert len(set(persisted)) > 1, \
        f"the persisted release should follow new observations across loops: {persisted}"
