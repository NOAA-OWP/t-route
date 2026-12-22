import pytest

import yaml
from pathlib import Path
from typing import List

from troute.config import Config

TEST_DIR = Path(__file__).parent
ROOT_TEST_DIR = (TEST_DIR / "../../../test").resolve()

# Templates for operational runs. Their "#REQUIRED" fields (geo_file_path,
# restart_parameters.start_datetime, data paths, ...) are left empty on purpose
# for the user to fill in (see each file's header), so they cannot validate as
# shipped.
TEMPLATE_CONFIG_DIRS = {ROOT_TEST_DIR / "operational_configurations"}


def config_files() -> List[Path]:
    files = sorted(ROOT_TEST_DIR.glob("*/*.yaml"))
    return [f for f in files if f.parent not in TEMPLATE_CONFIG_DIRS]


@pytest.mark.parametrize(
    "file", config_files(), ids=lambda f: str(f.relative_to(ROOT_TEST_DIR))
)
def test_naive_deserialization(file: Path, monkeypatch: pytest.MonkeyPatch):
    # t-route resolves relative paths in a config against the working directory,
    # and is run from the config file's directory (see the CI workflow and
    # docker/troute.sh). Validate the same way, independent of pytest's cwd.
    monkeypatch.chdir(file.parent)
    data = yaml.load(file.read_text(), Loader=yaml.Loader)
    Config(**data)


def _lower_colorado_da_config(monkeypatch: pytest.MonkeyPatch) -> dict:
    """The LowerColorado HFv4 DA test config as a dict, with relative paths resolving."""
    file = ROOT_TEST_DIR / "LowerColorado_TX_v4" / "test_AnA_V4_HYFeature.yaml"
    monkeypatch.chdir(file.parent)
    return yaml.load(file.read_text(), Loader=yaml.Loader)


def test_diversion_da_config(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """
    diversion_da is off by default, accepts a file and a non-negative hold, and
    requires usgs_timeslices_folder when a diversion file is set.
    """
    data = _lower_colorado_da_config(monkeypatch)
    da = data["compute_parameters"]["data_assimilation_parameters"]
    assert Config(**data).compute_parameters.data_assimilation_parameters.diversion_da is None, \
        "diversion DA should be off unless configured"

    diversion_file = tmp_path / "diversions.csv"
    diversion_file.write_text("donor_id,receiver_id,gage_id\nfp-1,fp-2,01234567\n")
    da["diversion_da"] = {"diversion_file": str(diversion_file)}
    diversion_da = Config(**data).compute_parameters.data_assimilation_parameters.diversion_da
    assert diversion_da.diversion_file == diversion_file, "the diversion file should be kept"
    assert diversion_da.diversion_persist_days == 11, "the hold should default to 11 days"

    da["diversion_da"]["diversion_persist_days"] = -1
    with pytest.raises(ValueError, match="diversion_persist_days"):
        Config(**data)

    da["diversion_da"]["diversion_persist_days"] = 0
    del da["usgs_timeslices_folder"]
    da["reservoir_da"]["reservoir_persistence_da"]["reservoir_persistence_usgs"] = False
    da["streamflow_da"]["streamflow_nudging"] = False
    with pytest.raises(ValueError, match="usgs_timeslices_folder"):
        Config(**data)
