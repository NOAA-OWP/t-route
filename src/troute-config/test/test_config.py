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
