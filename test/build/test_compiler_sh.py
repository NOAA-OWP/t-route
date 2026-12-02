"""Regression tests for build failure propagation in compiler.sh.

Each test runs compiler.sh in a scratch copy of the repository's tracked
files, so the working tree is not modified. ``pip`` is replaced by a shim that
only records its arguments, so nothing is installed into the active
environment; the Fortran kernels are really compiled.

Run:  python -m pytest test/build -v

Requirements: bash, make, gfortran and NetCDF-Fortran (nf-config). Tests are
skipped when these are missing.
"""

import os
import shutil
import stat
import subprocess
import textwrap
from pathlib import Path

import pytest

REPO = Path(
    os.environ.get("TROUTE_BUILD_TEST_REPO", Path(__file__).resolve().parents[2])
)
GFORTRAN = shutil.which("gfortran")
NF_CONFIG = shutil.which("nf-config")

FAST_REACH = "src/troute-routing/troute/routing/fast_reach"
LIBS = "src/troute-network/libs"
KERNEL_OBJECTS = [
    f"{FAST_REACH}/{name}.o"
    for name in (
        "mc_single_seg",
        "pymc_single_seg",
        "diffusive",
        "pydiffusive",
        "chxsec_lookuptable",
        "pychxsec_lookuptable",
    )
]
RESERVOIR_LIBS = [f"{LIBS}/binding_lp.a", f"{LIBS}/bind_rfc.a"]


def _netcdf_includedir():
    if NF_CONFIG is None:
        return None
    out = subprocess.run(
        [NF_CONFIG, "--includedir"], capture_output=True, text=True
    ).stdout.strip()
    return out if out and Path(out, "netcdf.mod").is_file() else None


NETCDF_INCLUDEDIR = _netcdf_includedir()

pytestmark = pytest.mark.skipif(
    GFORTRAN is None or NETCDF_INCLUDEDIR is None,
    reason="gfortran and NetCDF-Fortran (nf-config) are required",
)


def write_script(path, body):
    path.write_text("#!/usr/bin/env bash\n" + textwrap.dedent(body))
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return path


@pytest.fixture
def tree(tmp_path):
    """Scratch copy of the tracked repository files (no build artifacts)."""
    dest = tmp_path / "t-route"
    files = subprocess.run(
        ["git", "-C", str(REPO), "ls-files", "compiler.sh", "src"],
        capture_output=True,
        text=True,
        check=True,
    ).stdout.split()
    for rel in files:
        target = dest / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(REPO / rel, target)
    (dest / LIBS).mkdir(parents=True, exist_ok=True)
    return dest


@pytest.fixture
def shims(tmp_path):
    """Directory placed first on PATH, and the log of `pip` calls."""
    bindir = tmp_path / "shims"
    bindir.mkdir()
    log = tmp_path / "pip.log"
    write_script(bindir / "pip", f'echo "pip $*" >> "{log}"\n')
    return bindir, log


def make_env(shims, **overrides):
    bindir, _ = shims
    env = {
        k: v
        for k, v in os.environ.items()
        if k not in ("F90", "FC", "NETCDF", "NETCDFALTERNATIVE", "MAKEFLAGS")
    }
    env["PATH"] = f"{bindir}{os.pathsep}{env['PATH']}"
    # Directory holding netcdf.mod (the reservoir kernel needs it).
    env["NETCDF"] = NETCDF_INCLUDEDIR
    env.update({k: str(v) for k, v in overrides.items()})
    return env


def run_compiler(tree, env, cwd=None):
    return subprocess.run(
        ["bash", str(tree / "compiler.sh"), "no-e"],
        cwd=cwd or tree,
        env=env,
        capture_output=True,
        text=True,
        timeout=900,
    )


def failing_compiler(tmp_path, source):
    """gfortran wrapper that fails when asked to compile `source`."""
    return write_script(
        tmp_path / "failing-fc",
        f"""\
        for a in "$@"; do
          if [ "${{a##*/}}" = "{source}" ]; then
            echo "fake compiler: forced failure on $a" >&2; exit 1
          fi
        done
        exec {GFORTRAN} "$@"
        """,
    )


def output(result):
    return result.stdout + result.stderr


def test_build_succeeds(tree, shims):
    result = run_compiler(tree, make_env(shims))
    assert result.returncode == 0, output(result)
    for rel in KERNEL_OBJECTS + RESERVOIR_LIBS:
        assert (tree / rel).is_file(), f"missing build artifact {rel}"
    assert len(shims[1].read_text().splitlines()) == 4


def test_muskingum_compile_failure_stops_build(tree, shims, tmp_path):
    fc = failing_compiler(tmp_path, "MCsingleSegStime_f2py_NOLOOP.f90")
    result = run_compiler(tree, make_env(shims, F90=fc))
    assert result.returncode != 0, output(result)
    assert not shims[1].exists(), "pip ran after a failed kernel build"


def test_reservoir_default_target_is_buildable(shims):
    result = subprocess.run(
        ["make", "-B", "-n", "-C", str(REPO / "src/kernel/reservoir"), "all"],
        env=make_env(shims, NETCDFINC=NETCDF_INCLUDEDIR, F90=GFORTRAN),
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, output(result)


def test_build_log_has_no_failed_make_target(tree, shims):
    result = run_compiler(tree, make_env(shims))
    assert result.returncode == 0, output(result)
    assert "No rule to make target" not in output(result)


@pytest.mark.parametrize("source", ["module_levelpool.F", "module_rfc_forecasts.F"])
def test_reservoir_compile_failure_stops_build(tree, shims, tmp_path, source):
    result = run_compiler(tree, make_env(shims, F90=failing_compiler(tmp_path, source)))
    assert result.returncode != 0, output(result)
    assert not shims[1].exists(), "pip ran after a failed kernel build"


@pytest.mark.parametrize(
    "source",
    [
        "diffusive.f90",
        "pydiffusive.f90",
        "chxsec_lookuptable.f90",
        "pychxsec_lookuptable.f90",
    ],
)
def test_diffusive_compile_failure_stops_build(tree, shims, tmp_path, source):
    result = run_compiler(tree, make_env(shims, F90=failing_compiler(tmp_path, source)))
    assert result.returncode != 0, output(result)
    assert not shims[1].exists(), "pip ran after a failed kernel build"
    assert not any((tree / rel).exists() for rel in RESERVOIR_LIBS)


@pytest.mark.parametrize("kernel", ["muskingum", "diffusive", "reservoir"])
def test_make_clean_failure_stops_build(tree, shims, kernel):
    real_make = shutil.which("make")
    write_script(
        shims[0] / "make",
        f"""\
        case "$PWD" in
          */src/kernel/{kernel})
            if [ "$1" = clean ]; then echo "fake make: clean failed" >&2; exit 4; fi ;;
        esac
        exec {real_make} "$@"
        """,
    )
    result = run_compiler(tree, make_env(shims))
    assert result.returncode == 4, output(result)
    assert "fake make: clean failed" in result.stderr
    assert not shims[1].exists(), "pip ran after a failed clean"


def test_missing_source_directory_stops_before_make(tree, shims, tmp_path):
    # REPOROOT is the current directory; from elsewhere every `cd` fails.
    # compiler.sh must stop instead of running make in the wrong directory.
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    marker = elsewhere / "make-ran-here"
    (elsewhere / "makefile").write_text(f"clean:\n\ttouch {marker}\n")
    result = run_compiler(tree, make_env(shims), cwd=elsewhere)
    assert result.returncode != 0, output(result)
    assert not marker.exists(), "compiler.sh ran make in the caller's directory"
    assert not shims[1].exists()


def test_stale_build_dir_removal_failure_stops_build(tree, shims):
    real_rm = shutil.which("rm")
    write_script(
        shims[0] / "rm",
        f"""\
        if [ "$*" = "-rf build" ]; then
          echo "fake rm: cannot remove build" >&2; exit 1
        fi
        exec {real_rm} "$@"
        """,
    )
    result = run_compiler(tree, make_env(shims))
    assert result.returncode != 0, output(result)
    assert "fake rm: cannot remove build" in result.stderr
    assert not shims[1].exists(), "pip ran with a stale build/ directory"
