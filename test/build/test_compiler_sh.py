"""Regression tests for the t-route native build (compiler.sh and kernel makefiles).

The tests run compiler.sh against a scratch copy of the repository's tracked
files, so the working tree is never modified. Python package stages are
disabled and ``PYTHON`` points at a recording shim (``-m pip`` calls are logged,
not run), so nothing is installed into the active environment, except in the
opt-in integration test at the end.

Run:  python -m pytest test/build -v
Opt-in full install (modifies the active environment):
      TROUTE_BUILD_INTEGRATION=1 python -m pytest test/build -v -k integration

Requirements: bash, make, gfortran; NetCDF-Fortran (nf-config) for the
reservoir tests. Tests whose toolchain is missing are skipped.
"""

import os
import shutil
import stat
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

REPO = Path(
    os.environ.get("TROUTE_BUILD_TEST_REPO", Path(__file__).resolve().parents[2])
)
GFORTRAN = shutil.which("gfortran")
NF_CONFIG = shutil.which("nf-config")
KERNEL_STAGES = (
    "build_mc_kernel",
    "build_diffusive_tulane_kernel",
    "build_reservoir_kernel",
)
PY_STAGES = (
    "build_framework",
    "build_routing",
    "build_config",
    "build_nwm",
    "build_verify",
)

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

needs_gfortran = pytest.mark.skipif(GFORTRAN is None, reason="gfortran not available")


def _netcdf_includedir():
    if NF_CONFIG is None:
        return None
    out = subprocess.run(
        [NF_CONFIG, "--includedir"], capture_output=True, text=True
    ).stdout.strip()
    return out if out and Path(out, "netcdf.mod").is_file() else None


NETCDF_INCLUDEDIR = _netcdf_includedir()
needs_netcdf = pytest.mark.skipif(
    NETCDF_INCLUDEDIR is None, reason="NetCDF-Fortran (nf-config) not available"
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
    """Shim directory (first on PATH) and pip-call log.

    ``python-shim`` (used as PYTHON) logs ``-m pip install`` calls with the
    linker environment instead of running them, answers ``-m pip --version``,
    and logs import-check (``-c``) calls. A bare ``pip`` on PATH records any
    call, which compiler.sh must never make.
    """
    bindir = tmp_path / "shims"
    bindir.mkdir()
    log = tmp_path / "pip.log"
    write_script(
        bindir / "python-shim",
        f"""\
        if [ "$1 $2 $3" = "-m pip --version" ]; then echo "pip 0.0 (shim)"; exit 0; fi
        if [ "$1 $2" = "-m pip" ]; then
          echo "pip $* | LIBRARY_PATH=$LIBRARY_PATH | LDFLAGS=$LDFLAGS" >> "{log}"; exit 0
        fi
        case "$1 $2" in
          "-c "*find_spec*) echo "$FAKE_RFC_SO"; exit 0 ;;
          "-c "*) echo "verify" >> "{tmp_path / 'verify.log'}"; exit 0 ;;
        esac
        exec {sys.executable} "$@"
        """,
    )
    write_script(
        bindir / "pip", f'echo "bare pip $*" >> "{tmp_path / "bare-pip.log"}"\n'
    )
    return bindir, log


def make_env(shims, **overrides):
    bindir, _ = shims
    env = {
        k: v
        for k, v in os.environ.items()
        if k
        not in (
            "F90",
            "FC",
            "NETCDF",
            "NETCDFINC",
            "NETCDFALTERNATIVE",
            "NETCDFLIBDIR",
            "NF_CONFIG",
            "NETCDF_FFLAGS",
            "PYTHON",
            "LDFLAGS",
            "LIBRARY_PATH",
            "MAKEFLAGS",
            "MFLAGS",
        )
    }
    env["PYTHON"] = str(bindir / "python-shim")
    env["PATH"] = f"{bindir}{os.pathsep}{env['PATH']}"
    for stage in KERNEL_STAGES:
        env[stage] = "true"
    for stage in PY_STAGES:
        env[stage] = "false"
    env.update({k: str(v) for k, v in overrides.items()})
    return env


def run_compiler(tree, env, *args, cwd=None):
    return subprocess.run(
        ["bash", str(tree / "compiler.sh"), *args],
        cwd=cwd or tree,
        env=env,
        capture_output=True,
        text=True,
        timeout=900,
    )


def failing_compiler(tmp_path, pattern):
    """gfortran wrapper that fails when compiling a source matching `pattern`."""
    return write_script(
        tmp_path / "fail-fc",
        f"""\
        for a in "$@"; do
          case "$a" in *{pattern}*) echo "fake compiler: forced failure on $a" >&2; exit 1;; esac
        done
        exec {GFORTRAN} "$@"
        """,
    )


def logging_compiler(tmp_path, log):
    return write_script(
        tmp_path / "log-fc",
        f"""\
        echo "$*" >> "{log}"
        exec {GFORTRAN} "$@"
        """,
    )


def fake_intel_compiler(tmp_path):
    return write_script(
        tmp_path / "ifort",
        """\
        if [ "$1" = --version ]; then
          echo "ifort (IFORT) 2021.10.0 20230609"; echo "Copyright (C) 1985-2023 Intel Corporation."; exit 0
        fi
        echo "fake ifort should not be used to compile" >&2; exit 1
        """,
    )


def output(result):
    return result.stdout + result.stderr


# --------------------------------------------------------------------------
# Successful builds
# --------------------------------------------------------------------------
@needs_gfortran
@needs_netcdf
def test_kernels_build_and_install(tree, shims):
    result = run_compiler(tree, make_env(shims))
    assert result.returncode == 0, output(result)
    for rel in KERNEL_OBJECTS + RESERVOIR_LIBS:
        assert (tree / rel).is_file(), f"missing build artifact {rel}"
    assert "No rule to make target" not in output(result)
    assert "build completed successfully" in result.stdout
    assert not shims[1].exists(), "pip must not run when Python stages are disabled"


@needs_gfortran
@needs_netcdf
def test_runs_from_another_directory(tree, shims, tmp_path):
    """REPOROOT must not depend on the caller's working directory."""
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    marker = elsewhere / "clean-ran-here"
    (elsewhere / "makefile").write_text(f"clean:\n\ttouch {marker}\nall:\n\t@false\n")
    result = run_compiler(tree, make_env(shims), cwd=elsewhere)
    assert not marker.exists(), "compiler.sh ran 'make clean' in the caller's directory"
    assert result.returncode == 0, output(result)
    assert (tree / KERNEL_OBJECTS[0]).is_file()


# --------------------------------------------------------------------------
# Failure propagation at each kernel build stage
# --------------------------------------------------------------------------
@needs_gfortran
@needs_netcdf
@pytest.mark.parametrize(
    "pattern, stage",
    [
        ("MCsingleSegStime_f2py_NOLOOP.f90", "muskingum kernel"),
        ("diffusive.f90", "diffusive kernel"),
        ("pydiffusive.f90", "diffusive kernel"),
        ("pychxsec_lookuptable.f90", "diffusive kernel"),
        ("module_levelpool.F", "reservoir kernel"),
        ("module_rfc_forecasts.F", "reservoir kernel"),
    ],
)
def test_compile_failure_stops_build(tree, shims, tmp_path, pattern, stage):
    env = make_env(
        shims, F90=failing_compiler(tmp_path, pattern), build_framework="true"
    )
    result = run_compiler(tree, env)
    assert result.returncode != 0, output(result)
    assert f"build stage '{stage}" in result.stderr, output(result)
    assert "build completed successfully" not in result.stdout
    assert not shims[1].exists(), "pip ran after a failed kernel build"


@needs_gfortran
def test_missing_compiler_fails_before_cleaning(tree, shims):
    sentinel = tree / FAST_REACH / "mc_single_seg.o"
    sentinel.write_text("previous build")
    result = run_compiler(tree, make_env(shims, F90="/nonexistent/gfortran"))
    assert result.returncode != 0
    assert "F90='/nonexistent/gfortran' was not found" in result.stderr, output(result)
    assert (
        sentinel.is_file()
    ), "existing build artifacts were deleted before the failure"


@needs_gfortran
def test_missing_netcdf_reports_reservoir_stage(tree, shims, tmp_path):
    empty = tmp_path / "no-netcdf"
    empty.mkdir()
    write_script(shims[0] / "nc-config", "exit 1\n")
    env = make_env(
        shims,
        NETCDFINC=empty,
        NF_CONFIG="/nonexistent/nf-config",
        build_mc_kernel="false",
        build_diffusive_tulane_kernel="false",
    )
    result = run_compiler(tree, env)
    assert result.returncode != 0
    assert "WARNING: netcdf.mod not found" in result.stderr, output(result)
    assert "build stage 'reservoir kernel" in result.stderr
    assert "NETCDFINC=" in result.stderr


# --------------------------------------------------------------------------
# NetCDF discovery and overrides
# --------------------------------------------------------------------------
@pytest.fixture
def custom_netcdf(tmp_path):
    if NETCDF_INCLUDEDIR is None:
        pytest.skip("NetCDF-Fortran (nf-config) not available")
    prefix = tmp_path / "custom-netcdf"
    (prefix / "include").mkdir(parents=True)
    (prefix / "lib").mkdir()
    for mod in Path(NETCDF_INCLUDEDIR).glob("*.mod"):
        shutil.copy2(mod, prefix / "include")
    return prefix


@needs_gfortran
@pytest.mark.parametrize(
    "layout", ["NETCDF=prefix", "NETCDF=moddir", "NETCDFALTERNATIVE", "NETCDFINC"]
)
def test_custom_netcdf_location(tree, shims, custom_netcdf, layout):
    write_script(shims[0] / "nc-config", "exit 1\n")
    inc = custom_netcdf / "include"
    var = {
        "NETCDF=prefix": ("NETCDF", custom_netcdf),
        "NETCDF=moddir": ("NETCDF", inc),
        "NETCDFALTERNATIVE": ("NETCDFALTERNATIVE", inc),
        "NETCDFINC": ("NETCDFINC", inc),
    }[layout]
    env = make_env(
        shims,
        NF_CONFIG="/nonexistent/nf-config",
        build_mc_kernel="false",
        build_diffusive_tulane_kernel="false",
        **{var[0]: var[1]},
    )
    result = run_compiler(tree, env)
    assert result.returncode == 0, output(result)
    assert f"using NETCDFINC={inc}" in result.stdout
    assert f"-I{inc}" in result.stdout
    for rel in RESERVOIR_LIBS:
        assert (tree / rel).is_file()
    if layout == "NETCDF=prefix":
        assert f"using NETCDFLIBDIR={custom_netcdf / 'lib'}" in result.stdout


# --------------------------------------------------------------------------
# Compiler selection
# --------------------------------------------------------------------------
@needs_gfortran
@needs_netcdf
@pytest.mark.parametrize("var", ["F90", "FC"])
def test_compiler_override_used_for_all_kernels(tree, shims, tmp_path, var):
    log = tmp_path / "fc.log"
    env = make_env(shims, **{var: logging_compiler(tmp_path, log)})
    result = run_compiler(tree, env)
    assert result.returncode == 0, output(result)
    compiled = log.read_text()
    for source in (
        "MCsingleSegStime_f2py_NOLOOP.f90",
        "pydiffusive.f90",
        "pychxsec_lookuptable.f90",
        "module_levelpool.F",
        "module_rfc_forecasts.F",
    ):
        assert source in compiled, f"{source} not compiled with {var} override"


@needs_gfortran
def test_mixed_compiler_families_rejected(tree, shims, tmp_path):
    env = make_env(
        shims, F90=GFORTRAN, FC=fake_intel_compiler(tmp_path), build_framework="true"
    )
    result = run_compiler(tree, env)
    assert result.returncode != 0
    assert "different compiler families" in result.stderr, output(result)
    assert not (tree / KERNEL_OBJECTS[0]).exists()
    assert not shims[1].exists()


# --------------------------------------------------------------------------
# Invalid configuration
# --------------------------------------------------------------------------
@pytest.mark.parametrize("args", [["--no-e"], ["noe"], ["no-e", "extra"]])
def test_invalid_arguments_rejected(tree, shims, args):
    result = run_compiler(
        tree, make_env(shims, **{s: "true" for s in PY_STAGES}), *args
    )
    assert result.returncode == 2, output(result)
    assert "unrecognized argument" in result.stderr
    assert not shims[1].exists()


def test_no_e_selects_non_editable_install(tree, shims):
    env = make_env(
        shims,
        **{s: "false" for s in KERNEL_STAGES},
        build_config="true",
        build_nwm="true",
    )
    for args, editable in (([], True), (["no-e"], False)):
        shims[1].unlink(missing_ok=True)
        result = run_compiler(tree, env, *args)
        assert result.returncode == 0, output(result)
        calls = shims[1].read_text().splitlines()
        assert len(calls) == 2
        assert all(("--editable" in c) == editable for c in calls), calls


# --------------------------------------------------------------------------
# Python interpreter consistency
# --------------------------------------------------------------------------
def test_install_and_import_check_use_same_python(tree, shims, tmp_path):
    env = make_env(
        shims,
        **{s: "false" for s in KERNEL_STAGES},
        build_config="true",
        build_nwm="true",
        build_verify="true",
    )
    result = run_compiler(tree, env, "no-e")
    assert result.returncode == 0, output(result)
    assert f"using PYTHON={shims[0] / 'python-shim'}" in result.stdout
    assert len(shims[1].read_text().splitlines()) == 2
    assert (tmp_path / "verify.log").read_text().strip() == "verify"
    assert not (tmp_path / "bare-pip.log").exists(), "bare `pip` from PATH was used"


@needs_gfortran
def test_python_without_pip_fails_before_building(tree, shims):
    sentinel = tree / FAST_REACH / "mc_single_seg.o"
    sentinel.write_text("previous build")
    env = make_env(shims, PYTHON="/nonexistent/python", build_framework="true")
    result = run_compiler(tree, env)
    assert result.returncode != 0
    assert "no usable Python with pip" in result.stderr, output(result)
    assert sentinel.read_text() == "previous build"


# --------------------------------------------------------------------------
# Failures in cleanup steps
# --------------------------------------------------------------------------
@needs_gfortran
@pytest.mark.parametrize("stage_var", KERNEL_STAGES)
def test_make_clean_failure_stops_build(tree, shims, stage_var):
    real_make = shutil.which("make")
    write_script(
        shims[0] / "make",
        f"""\
        if [ "$1" = clean ]; then echo "fake make: clean failed in $PWD" >&2; exit 4; fi
        exec {real_make} "$@"
        """,
    )
    stages = {s: str(s == stage_var).lower() for s in KERNEL_STAGES}
    result = run_compiler(tree, make_env(shims, **stages, build_framework="true"))
    name = {
        "build_mc_kernel": "muskingum",
        "build_diffusive_tulane_kernel": "diffusive",
        "build_reservoir_kernel": "reservoir",
    }[stage_var]
    assert result.returncode == 4, output(result)
    assert f"build stage '{name} kernel' failed" in result.stderr
    assert "fake make: clean failed" in result.stderr
    assert not any((tree / rel).exists() for rel in KERNEL_OBJECTS + RESERVOIR_LIBS)
    assert not shims[1].exists()


@needs_gfortran
def test_build_dir_removal_failure_stops_build(tree, shims):
    real_rm = shutil.which("rm")
    write_script(
        shims[0] / "rm",
        f"""\
        if [ "$*" = "-rf build" ]; then echo "fake rm: cannot remove build" >&2; exit 1; fi
        exec {real_rm} "$@"
        """,
    )
    env = make_env(shims, **{s: "false" for s in KERNEL_STAGES}, build_framework="true")
    result = run_compiler(tree, env)
    assert result.returncode != 0
    assert "build stage 'troute.network' failed" in result.stderr, output(result)
    assert not shims[1].exists(), "pip ran although stale build/ was not removed"


# --------------------------------------------------------------------------
# Compiler availability and --version
# --------------------------------------------------------------------------
@needs_gfortran
def test_missing_fc_fails(tree, shims):
    result = run_compiler(tree, make_env(shims, F90=GFORTRAN, FC="/nonexistent/ifort"))
    assert result.returncode != 0
    assert "FC='/nonexistent/ifort' was not found" in result.stderr, output(result)
    assert not (tree / KERNEL_OBJECTS[0]).exists()


@needs_gfortran
@pytest.mark.parametrize("var", ["F90", "FC"])
def test_compiler_version_failure_fails(tree, shims, tmp_path, var):
    broken = write_script(
        tmp_path / "broken-fc",
        'echo "license checkout failed" >&2; exit 3\n',
    )
    overrides = {"F90": GFORTRAN, var: broken}
    result = run_compiler(tree, make_env(shims, **overrides))
    assert result.returncode != 0
    assert "--version' failed" in result.stderr, output(result)
    assert "license checkout failed" in result.stderr
    assert not (tree / KERNEL_OBJECTS[0]).exists()


# --------------------------------------------------------------------------
# Custom NetCDF next to a conflicting system nf-config
# --------------------------------------------------------------------------
@pytest.fixture
def conflicting_nf_config(shims):
    write_script(
        shims[0] / "nf-config",
        """\
        case "$1" in
          --includedir) echo /conflict/include ;;
          --fflags) echo "-I/conflict/include" ;;
          --flibs) echo "-L/conflict/lib -lnetcdff" ;;
          *) echo "/conflict" ;;
        esac
        """,
    )
    write_script(shims[0] / "nc-config", 'echo "-I/conflict/nc"\n')


@needs_gfortran
@pytest.mark.parametrize("own_nf_config", [False, True])
def test_custom_netcdf_not_mixed_with_system_nf_config(
    tree, shims, custom_netcdf, conflicting_nf_config, own_nf_config
):
    if own_nf_config:
        (custom_netcdf / "bin").mkdir()
        write_script(
            custom_netcdf / "bin" / "nf-config",
            f'[ "$1" = --fflags ] && echo "-I{custom_netcdf}/include -DCUSTOM_NF"\n',
        )
    env = make_env(
        shims,
        NETCDF=custom_netcdf,
        build_mc_kernel="false",
        build_diffusive_tulane_kernel="false",
        build_framework="true",
    )
    result = run_compiler(tree, env)
    assert result.returncode == 0, output(result)
    assert "/conflict" not in output(result)
    assert f"-I{custom_netcdf / 'include'}" in result.stdout
    assert ("-DCUSTOM_NF" in result.stdout) == own_nf_config
    install = shims[1].read_text()
    assert "/conflict" not in install
    assert f"LIBRARY_PATH={custom_netcdf / 'lib'}" in install
    assert "-Wl,-rpath" not in install, "run-time path must stay under operator control"


@needs_gfortran
def test_explicit_nf_config_is_honoured(
    tree, shims, custom_netcdf, conflicting_nf_config
):
    own = write_script(
        custom_netcdf / "my-nf-config", f'echo "-I{custom_netcdf}/include -DMINE"\n'
    )
    env = make_env(
        shims,
        NETCDFINC=custom_netcdf / "include",
        NF_CONFIG=own,
        build_mc_kernel="false",
        build_diffusive_tulane_kernel="false",
    )
    result = run_compiler(tree, env)
    assert result.returncode == 0, output(result)
    assert "-DMINE" in result.stdout and "/conflict" not in output(result)


# --------------------------------------------------------------------------
# Run-time NetCDF library check (NETCDFLIBDIR)
# --------------------------------------------------------------------------
@pytest.fixture
def netcdf_copy(tmp_path):
    """A NetCDF "installation" made of copies of the system libraries, and a
    stand-in reservoir extension linked against its libnetcdff."""
    if NETCDF_INCLUDEDIR is None or not (shutil.which("ldd") and shutil.which("gcc")):
        pytest.skip("NetCDF-Fortran, ldd and gcc are required")
    libdir = subprocess.run(
        ["sh", "-c", "dirname $(gcc -print-file-name=libnetcdff.so)"],
        capture_output=True,
        text=True,
    ).stdout.strip()
    prefix = tmp_path / "nc-copy"
    (prefix / "lib").mkdir(parents=True)
    for lib in Path(libdir).glob("libnetcdf*.so*"):
        target = prefix / "lib" / lib.name
        if lib.is_symlink():
            target.symlink_to(os.readlink(lib))
        else:
            shutil.copy2(lib, target)
    fake = tmp_path / "rfc.cpython-fake.so"
    subprocess.run(
        [
            "gcc",
            "-shared",
            "-o",
            str(fake),
            "-Wl,--no-as-needed",
            f"-L{prefix / 'lib'}",
            "-lnetcdff",
        ],
        check=True,
    )
    return prefix / "lib", fake


@pytest.mark.parametrize(
    "ld_path, remove_libnetcdf, ok",
    [("copy", False, True), (None, False, False), ("copy", True, False)],
    ids=["env-points-at-NETCDFLIBDIR", "system-libs-loaded", "libnetcdf-mixed"],
)
def test_netcdf_runtime_library_check(
    tree, shims, netcdf_copy, ld_path, remove_libnetcdf, ok
):
    libdir, fake = netcdf_copy
    if remove_libnetcdf:  # libnetcdff from NETCDFLIBDIR, libnetcdf from the system
        for lib in libdir.glob("libnetcdf.so*"):
            lib.unlink()
    env = make_env(
        shims,
        **{s: "false" for s in KERNEL_STAGES},
        build_framework="true",
        build_verify="true",
        NETCDFLIBDIR=libdir,
        FAKE_RFC_SO=fake,
    )
    if ld_path:
        env["LD_LIBRARY_PATH"] = str(libdir)
    else:
        env.pop("LD_LIBRARY_PATH", None)
    result = run_compiler(tree, env, "no-e")
    assert (result.returncode == 0) == ok, output(result)
    assert "NetCDF run-time library check" in result.stdout
    if not ok:
        assert "does not load NetCDF from NETCDFLIBDIR" in result.stderr


@pytest.mark.parametrize(
    "ldd_body, message",
    [
        (
            'echo "ldd: cannot read header" >&2; exit 1\n',
            "failed: ldd: cannot read header",
        ),
        ("exit 0\n", "produced no output"),
        (
            'echo "\tlibnetcdff.so.7 => $NETCDFLIBDIR/libnetcdff.so.7 (0x0)"\n',
            "does not list both libnetcdff and libnetcdf",
        ),
        (
            'echo "\tlibnetcdf.so.19 => $NETCDFLIBDIR/libnetcdf.so.19 (0x0)"\n',
            "does not list both libnetcdff and libnetcdf",
        ),
    ],
    ids=["ldd-fails", "ldd-empty", "libnetcdf-missing", "libnetcdff-missing"],
)
def test_netcdf_runtime_library_check_rejects_bad_ldd(
    tree, shims, tmp_path, ldd_body, message
):
    libdir = tmp_path / "nc-lib"
    libdir.mkdir()
    write_script(shims[0] / "ldd", ldd_body)
    env = make_env(
        shims,
        **{s: "false" for s in KERNEL_STAGES},
        build_framework="true",
        build_verify="true",
        NETCDFLIBDIR=libdir,
        FAKE_RFC_SO=tmp_path / "rfc.so",
    )
    result = run_compiler(tree, env, "no-e")
    assert result.returncode != 0, output(result)
    assert message in result.stderr, output(result)
    assert "build stage 'NetCDF run-time library check' failed" in result.stderr


# --------------------------------------------------------------------------
# Parallel make (MAKEFLAGS=-j4)
# --------------------------------------------------------------------------
@needs_gfortran
@needs_netcdf
def test_parallel_make(tree, shims, tmp_path):
    # Slow down the sources that provide Fortran modules, so a missing
    # dependency or an install that does not wait for compilation shows up.
    slow = write_script(
        tmp_path / "slow-fc",
        f"""\
        for a in "$@"; do
          case "$a" in
            diffusive.f90|chxsec_lookuptable.f90|MCsingleSegStime_f2py_NOLOOP.f90|\
            module_reservoir.F|module_hydro_stop.F|module_reservoir_utilities.F) sleep 1 ;;
          esac
        done
        exec {GFORTRAN} "$@"
        """,
    )
    result = run_compiler(tree, make_env(shims, F90=slow, MAKEFLAGS="-j4"))
    assert result.returncode == 0, output(result)
    for rel in KERNEL_OBJECTS + RESERVOIR_LIBS:
        assert (tree / rel).is_file(), f"missing build artifact {rel}"


# --------------------------------------------------------------------------
# Reservoir makefile (dry runs, no compilation)
# --------------------------------------------------------------------------
RESERVOIR = REPO / "src/kernel/reservoir"


def make_dry_run(shims, *args, **env_overrides):
    env = make_env(shims, **env_overrides)
    env.pop("FC", None)
    return subprocess.run(
        ["make", "-B", "-n", "-C", str(RESERVOIR), *args],
        env=env,
        capture_output=True,
        text=True,
    )


def test_reservoir_default_target_is_buildable(shims):
    result = make_dry_run(shims, "all", NETCDF_FFLAGS="")
    assert result.returncode == 0, output(result)


@pytest.mark.parametrize(
    "f90, expected, unexpected",
    [
        ("ifort", "-free ", "-ffree-form"),
        ("/opt/intel/bin/mpiifort", "-free ", "-ffree-form"),
        ("gfortran", "-ffree-form", "-free "),
    ],
)
def test_reservoir_flags_follow_f90(shims, f90, expected, unexpected):
    # make's built-in FC is f77; flags must follow the compiler actually used.
    result = make_dry_run(shims, f"F90={f90}", "module_reservoir.o", NETCDF_FFLAGS="")
    assert result.returncode == 0, output(result)
    assert expected in result.stdout and unexpected not in result.stdout, result.stdout


def test_reservoir_netcdf_flags_from_nf_config(shims):
    # netcdf-c >= 4.9 nc-config has no --fflags; it must not be the flag source.
    write_script(shims[0] / "nc-config", 'echo "BOGUS-NC-CONFIG-OUTPUT $*"\n')
    write_script(shims[0] / "nf-config", 'echo "-I/nf/config/include"\n')
    result = make_dry_run(
        shims, "module_reservoir.o", F90="gfortran", NETCDFINC="/my/inc"
    )
    assert result.returncode == 0, output(result)
    assert "-I/my/inc" in result.stdout and "-I/nf/config/include" in result.stdout
    assert "BOGUS-NC-CONFIG-OUTPUT" not in result.stdout


def test_reservoir_netcdfinc_on_command_line(shims):
    result = make_dry_run(
        shims,
        "NETCDFINC=/cmdline/inc",
        "module_reservoir.o",
        F90="gfortran",
        NETCDF_FFLAGS="",
    )
    assert " -I/cmdline/inc " in result.stdout, result.stdout


# --------------------------------------------------------------------------
# setup.py Fortran compiler detection
# --------------------------------------------------------------------------
@needs_gfortran
@pytest.mark.parametrize(
    "env_fc, ok, message",
    [
        ({}, True, "Fortran compiler type is: gnu95"),
        ({"FC": "/nonexistent/gfortran"}, False, "Could not run Fortran compiler"),
    ],
)
def test_setup_py_fortran_detection(tree, shims, env_fc, ok, message):
    pytest.importorskip("numpy")
    env = make_env(shims, **env_fc)
    env["PATH"] = (
        f"{Path(GFORTRAN).parent}{os.pathsep}{Path(sys.executable).parent}{os.pathsep}/usr/bin:/bin"
    )
    result = subprocess.run(
        [sys.executable, "setup.py", "--name"],
        cwd=tree / "src/troute-network",
        env=env,
        capture_output=True,
        text=True,
    )
    assert (result.returncode == 0) == ok, output(result)
    assert message in output(result)


# --------------------------------------------------------------------------
# Opt-in: full non-editable build, install and import check in the active
# environment. (Editable mode is not tested here: it would leave the
# environment pointing at a temporary directory.)
# --------------------------------------------------------------------------
@pytest.mark.skipif(
    os.environ.get("TROUTE_BUILD_INTEGRATION") != "1",
    reason="set TROUTE_BUILD_INTEGRATION=1 (installs into the active environment)",
)
def test_integration_full_install_non_editable(tree):
    result = run_compiler(tree, dict(os.environ), "no-e")
    assert result.returncode == 0, output(result)
    assert "FAIL" not in result.stderr
    for module in (
        "troute.network.reservoirs.rfc.rfc",
        "troute.routing.fast_reach.diffusive",
        "nwm_routing",
    ):
        assert f"ok   {module}" in result.stdout
    assert (
        str(tree) not in result.stdout.split("import check")[-1]
    ), "imported from the source tree"
