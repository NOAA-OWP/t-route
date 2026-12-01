#!/usr/bin/env bash
# Build the t-route Fortran kernels and install the t-route Python packages.
#
# Usage: ./compiler.sh [no-e]     (no-e: non-editable install; default: pip -e)
#
# Stops at the first failing step and exits non-zero. Requirements, NetCDF
# discovery and environment-variable overrides are described in doc/build.md.
#
#TODO add options for clean/noclean, make/nomake, cython/nocython
#TODO include instuctions on blowing away entire package for fresh install e.g. rm -r ~/venvs/mesh/lib/python3.6/site-packages/troute/*

error() { echo "compiler.sh: ERROR: $*" >&2; }
usage() { echo "Usage: $0 [no-e]"; }

case "$#:${1:-}" in
    0:) WITH_EDITABLE=true ;;   # preserve old/default behavior of installing packages with -e
    1:no-e) WITH_EDITABLE=false ;;
    1:-h | 1:--help) usage; exit 0 ;;
    *) error "unrecognized argument(s): $*"; usage >&2; exit 2 ;;
esac

# Root of the checkout, independent of the caller's working directory.
REPOROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)" || exit 1

#For each build step, set to anything other than true (here or in the
#environment) to skip that step
: "${build_mc_kernel:=true}"
: "${build_diffusive_tulane_kernel:=true}"
: "${build_reservoir_kernel:=true}"
: "${build_framework:=true}"
: "${build_routing:=true}"
: "${build_config:=true}"
: "${build_nwm:=true}"
: "${build_verify:=true}"   # import the installed packages at the end

#------------------------------------------------------------------------------
# Compilers: kernels use F90; setup.py reads FC (falling back to F90).
#------------------------------------------------------------------------------
if [ -z "$F90" ]
then
    export F90="${FC:-gfortran}"
    echo "using F90=${F90}"
fi
if [ -z "$CC" ]
then
    export CC="gcc"
    echo "using CC=${CC}"
fi

# Run "<compiler> --version"; print its output, fail if it cannot be run.
compiler_version() {
    local var="$1" cmd="$2" out
    if ! command -v "${cmd%% *}" > /dev/null 2>&1; then
        error "${var}='${cmd}' was not found on PATH."
        return 1
    fi
    if ! out="$($cmd --version 2>&1)"; then
        error "'${cmd} --version' failed (${var}): ${out%%$'\n'*}"
        return 1
    fi
    echo "$out"
}

compiler_family() {
    case "$1" in
        *GNU*) echo gnu ;;
        *Intel*) echo intel ;;
        *) echo unknown ;;
    esac
}

if [[ "$build_mc_kernel$build_diffusive_tulane_kernel$build_reservoir_kernel$build_framework$build_routing" == *true* ]]; then
    f90_version="$(compiler_version F90 "$F90")" || exit 1
    compiler_version CC "$CC" > /dev/null || exit 1
    if [ -n "$FC" ] && [ "$FC" != "$F90" ]; then
        fc_version="$(compiler_version FC "$FC")" || exit 1
        if [ "$(compiler_family "$fc_version")" != "$(compiler_family "$f90_version")" ]; then
            error "FC='${FC}' and F90='${F90}' are different compiler families;" \
                  "kernels are built with F90 and setup.py links FC's runtime. Use the same compiler."
            exit 1
        fi
    fi
fi

#------------------------------------------------------------------------------
# Python: one interpreter for installing (python -m pip) and for the import
# check, so packages cannot land in a different environment than the one used.
#------------------------------------------------------------------------------
if [[ "$build_framework$build_routing$build_config$build_nwm$build_verify" == *true* ]]; then
    PYTHON="${PYTHON:-$(command -v python3 || command -v python)}"
    if [ -z "$PYTHON" ] || ! pip_version="$("$PYTHON" -m pip --version 2>&1)"; then
        error "no usable Python with pip (PYTHON='${PYTHON}'). Activate the target environment or set PYTHON."
        exit 1
    fi
    echo "using PYTHON=${PYTHON} (${pip_version})"
fi

#------------------------------------------------------------------------------
# NetCDF-Fortran (reservoir kernel). An explicitly chosen installation
# (NETCDFINC / NETCDF / NETCDFALTERNATIVE) is used on its own: a system
# nf-config on PATH is not consulted, so headers and libraries are not mixed.
#------------------------------------------------------------------------------
LEGACY_NETCDFINC=/usr/include/openmpi-x86_64/
netcdf_explicit=true
if [ -n "$NETCDFINC" ]
then
    : # used as given
elif [ -n "$NETCDF" ]
then
    # NETCDF names the netcdf.mod directory, or an install prefix (HPC modules).
    if [ ! -f "${NETCDF}/netcdf.mod" ] && [ -f "${NETCDF}/include/netcdf.mod" ]
    then
        NETCDFINC="${NETCDF}/include"
        if [ -z "$NETCDFLIBDIR" ]; then
            for d in "${NETCDF}/lib" "${NETCDF}/lib64"; do
                [ -d "$d" ] && NETCDFLIBDIR="${NETCDFLIBDIR:+${NETCDFLIBDIR}:}$d"
            done
        fi
        [ -z "$NF_CONFIG" ] && [ -x "${NETCDF}/bin/nf-config" ] && NF_CONFIG="${NETCDF}/bin/nf-config"
    else
        NETCDFINC="${NETCDF}"
    fi
elif [ -n "$NETCDFALTERNATIVE" ]
then
    # set alternative NETCDF variable include path, for example for WSL
    # (Windows Subsystems for Linux).
    # EXAMPLE USAGE: export NETCDFALTERNATIVE=$HOME/.conda/envs/py39/include/
    echo "using alternative NETCDF inc ${NETCDFALTERNATIVE}"
    NETCDFINC="$NETCDFALTERNATIVE"
else
    netcdf_explicit=false
    NF_CONFIG="${NF_CONFIG:-nf-config}"
    if [ -f "${LEGACY_NETCDFINC}/netcdf.mod" ]; then
        NETCDFINC="$LEGACY_NETCDFINC"   # historical default, used by the Dockerfile
    elif ! NETCDFINC="$("$NF_CONFIG" --includedir 2>/dev/null)" || [ -z "$NETCDFINC" ]; then
        NETCDFINC="$LEGACY_NETCDFINC"
    fi
fi

# Extra Fortran flags for the reservoir makefile. With an explicit
# installation, only its own nf-config (NF_CONFIG or $NETCDF/bin/nf-config).
if [ -z "${NETCDF_FFLAGS+set}" ]; then
    NETCDF_FFLAGS=""
    if [ -n "$NF_CONFIG" ]; then
        NETCDF_FFLAGS="$("$NF_CONFIG" --fflags 2>/dev/null)" || NETCDF_FFLAGS=""
    fi
fi
export NETCDFINC NETCDF_FFLAGS
echo "using NETCDFINC=${NETCDFINC}"
echo "using NETCDF_FFLAGS=${NETCDF_FFLAGS}"

if [ -n "$NETCDFLIBDIR" ]
then
    # Link against the chosen libraries. Nothing is embedded in the extensions:
    # the run-time library path stays under the control of the environment
    # (LD_LIBRARY_PATH / environment modules); see check_netcdf_libs below.
    echo "using NETCDFLIBDIR=${NETCDFLIBDIR}"
    export LIBRARY_PATH="${NETCDFLIBDIR}${LIBRARY_PATH:+:${LIBRARY_PATH}}"
elif [[ "$netcdf_explicit" == true && "$build_framework" == true ]]; then
    echo "compiler.sh: WARNING: NetCDF include directory was set but not its libraries;" \
         "set NETCDFLIBDIR so the matching libnetcdff/libnetcdf are linked." >&2
fi

if [[ "$build_reservoir_kernel" == true ]]; then
    mod_found=false
    for flag in "-I${NETCDFINC}" $NETCDF_FFLAGS; do
        case "$flag" in -I?*) [ -f "${flag#-I}/netcdf.mod" ] && mod_found=true ;; esac
    done
    # Warning only: compiler wrappers such as Cray ftn may add NetCDF flags themselves.
    [[ "$mod_found" == true ]] || echo "compiler.sh: WARNING: netcdf.mod not found in" \
        "NETCDFINC='${NETCDFINC}' or NETCDF_FFLAGS; set NETCDF or NETCDFINC (see doc/build.md)." >&2
fi

#------------------------------------------------------------------------------
# Build steps
#------------------------------------------------------------------------------
# Run a step in a subshell; on failure name it and exit with its status.
run_stage() {
    local name="$1" status
    shift
    echo "==> compiler.sh: ${name}"
    ( "$@" )
    status=$?
    if [ "$status" -ne 0 ]; then
        error "build stage '${name}' failed (exit status ${status}). See doc/build.md."
        exit "$status"
    fi
}

stage_kernel() {   # <dir> <make targets...>
    local dir="$1"
    shift
    cd "$REPOROOT/src/kernel/$dir" &&
    make clean &&
    make "$@"
}

pip_install() {    # <package dir> [cython]
    local args=()
    cd "$REPOROOT/src/$1" || return
    if [[ "$2" == cython ]]; then
        rm -rf build || return
        args=(--no-build-isolation --config-setting='--build-option=--use-cython')
        [[ ${WITH_EDITABLE} == true ]] && args+=(--config-setting='editable_mode=compat')
    fi
    [[ ${WITH_EDITABLE} == true ]] && args+=(--editable)
    "$PYTHON" -m pip install "${args[@]}" .
}

verify_imports() {
    # From outside the source tree, so the installed copy is imported.
    cd "${TMPDIR:-/tmp}" && "$PYTHON" -c '
import importlib, sys
failed = []
for name in sys.argv[1:]:
    try:
        print("  ok   %s (%s)" % (name, importlib.import_module(name).__file__))
    except Exception as exc:
        failed.append(name)
        print("  FAIL %s: %s: %s" % (name, type(exc).__name__, exc), file=sys.stderr)
sys.exit(1 if failed else 0)' "$@"
}

# With NETCDFLIBDIR set, require the run-time loader (in the current
# environment) to resolve libnetcdff and libnetcdf for the reservoir extension
# from NETCDFLIBDIR, so two NetCDF installations are not mixed.
check_netcdf_libs() {
    local so out lib path dir ok=true allowed=":" found_ff=false found_c=false
    if ! command -v ldd > /dev/null 2>&1; then
        echo "  ldd not found; NetCDF run-time library check skipped"
        return 0
    fi
    so="$(cd "${TMPDIR:-/tmp}" && "$PYTHON" -c 'import importlib.util as u
print(u.find_spec("troute.network.reservoirs.rfc.rfc").origin)')" || return
    IFS=: read -r -a netcdf_libdirs <<< "$NETCDFLIBDIR"
    for dir in "${netcdf_libdirs[@]}"; do
        allowed="${allowed}$(cd "$dir" 2> /dev/null && pwd -P):"
    done
    if ! out="$(ldd "$so" 2>&1)"; then
        error "'ldd ${so}' failed: ${out%%$'\n'*}"
        return 1
    fi
    if [ -z "$out" ]; then
        error "'ldd ${so}' produced no output."
        return 1
    fi
    while read -r lib _ path _; do
        case "$lib" in
            libnetcdff.so*) found_ff=true ;;
            libnetcdf.so*) found_c=true ;;
            *) continue ;;
        esac
        echo "  ${lib} => ${path}"
        [[ "$path" == /* ]] || { ok=false; continue; }   # "not found"
        dir="$(cd "$(dirname "$path")" 2> /dev/null && pwd -P)"
        [[ -n "$dir" && "$allowed" == *":${dir}:"* ]] || ok=false
    done <<< "$out"
    if [[ "$found_ff" != true || "$found_c" != true ]]; then
        error "'ldd ${so}' does not list both libnetcdff and libnetcdf."
        return 1
    fi
    if [[ "$ok" != true ]]; then
        error "the reservoir extension does not load NetCDF from NETCDFLIBDIR='${NETCDFLIBDIR}'" \
              "in this environment. Add it to LD_LIBRARY_PATH (e.g. load the matching NetCDF" \
              "module) so the libraries used at run time match the ones built against."
        return 1
    fi
}

[[ "$build_mc_kernel" == true ]] &&
    run_stage "muskingum kernel" stage_kernel muskingum all install
[[ "$build_diffusive_tulane_kernel" == true ]] &&
    run_stage "diffusive kernel" stage_kernel diffusive \
        diffusive.o pydiffusive.o chxsec_lookuptable.o pychxsec_lookuptable.o install
[[ "$build_reservoir_kernel" == true ]] &&
    run_stage "reservoir kernel" stage_kernel reservoir all install_lp install_rfc
[[ "$build_framework" == true ]] && run_stage "troute.network" pip_install troute-network cython
[[ "$build_routing" == true ]] && run_stage "troute.routing" pip_install troute-routing cython
[[ "$build_config" == true ]] && run_stage "troute.config" pip_install troute-config
[[ "$build_nwm" == true ]] && run_stage "nwm_routing" pip_install troute-nwm

if [[ "$build_verify" == true ]]; then
    modules=()
    [[ "$build_framework" == true ]] && modules+=(troute.network.reach troute.network.musking.mc_reach
        troute.network.reservoirs.levelpool.levelpool troute.network.reservoirs.rfc.rfc)
    [[ "$build_routing" == true ]] && modules+=(troute.routing.fast_reach.reach
        troute.routing.fast_reach.mc_reach troute.routing.fast_reach.simple_da
        troute.routing.fast_reach.diffusive troute.routing.fast_reach.chxsec_lookuptable)
    [[ "$build_config" == true ]] && modules+=(troute.config)
    [[ "$build_nwm" == true ]] && modules+=(nwm_routing)
    [ "${#modules[@]}" -gt 0 ] && run_stage "import check" verify_imports "${modules[@]}"
    [[ -n "$NETCDFLIBDIR" && "$build_framework" == true ]] &&
        run_stage "NetCDF run-time library check" check_netcdf_libs
fi

echo "compiler.sh: build completed successfully."
