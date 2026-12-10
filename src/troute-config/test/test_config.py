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


def _hfv4_da_config(monkeypatch: pytest.MonkeyPatch) -> dict:
    """Load the HFv4.0 LowerColorado DA config, from its own folder so relative paths resolve."""
    case = ROOT_TEST_DIR / "LowerColorado_TX_v4"
    monkeypatch.chdir(case)
    return yaml.safe_load((case / "test_AnA_V4_HYFeature.yaml").read_text())


def test_usbr_reservoir_da_keys(monkeypatch: pytest.MonkeyPatch, tmp_path: Path):
    """The USBR flag and folder are kept by the config model (pydantic v1 drops unknown keys)."""
    data = _hfv4_da_config(monkeypatch)
    da = data["compute_parameters"]["data_assimilation_parameters"]
    da["reservoir_da"]["reservoir_persistence_da"]["reservoir_persistence_usbr"] = True
    da["usbr_timeslices_folder"] = str(tmp_path)
    da = Config(**data).dict()["compute_parameters"]["data_assimilation_parameters"]
    usbr_flag = da["reservoir_da"]["reservoir_persistence_da"]["reservoir_persistence_usbr"]
    assert usbr_flag is True, "reservoir_persistence_usbr should be kept"
    assert Path(da["usbr_timeslices_folder"]) == tmp_path, "usbr_timeslices_folder should be kept"


def test_usbr_reservoir_da_needs_folder(monkeypatch: pytest.MonkeyPatch):
    """Turning on USBR DA without a TimeSlice folder is a config error that names the key."""
    data = _hfv4_da_config(monkeypatch)
    da = data["compute_parameters"]["data_assimilation_parameters"]
    da["reservoir_da"]["reservoir_persistence_da"]["reservoir_persistence_usbr"] = True
    with pytest.raises(ValueError, match="usbr_timeslices_folder"):
        Config(**data)
