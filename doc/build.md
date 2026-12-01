# Building and installing t-route

`compiler.sh` builds the Fortran kernels and installs the four t-route Python
packages. This page covers what it needs, how it finds NetCDF, the variables
that control it, and how it reports errors.

## Requirements

Build time:

| Component | Needed for | Notes |
|---|---|---|
| bash, GNU make | `compiler.sh`, kernel makefiles | |
| Fortran compiler | all kernels | gfortran (tested) or Intel `ifort`/`mpiifort` (flag sets present, not CI-tested) |
| C compiler | Cython extensions | gcc by default |
| NetCDF-Fortran with `netcdf.mod`, plus NetCDF-C | reservoir kernel and `troute.network` link step | `nf-config` is used for discovery when present |
| Python ≥ 3.9 with `pip`, `numpy`, `Cython>3,!=3.0.4`, `setuptools<69`, `wheel` | Python packages | packages with extensions are installed with `--no-build-isolation`, so these must already be installed (see `requirements.txt`) |

Run time: Python dependencies from `requirements.txt` and the package
`pyproject.toml` files, and the shared libraries `libnetcdff`, `libnetcdf` and
the Fortran runtime (`libgfortran`, or the Intel runtime) on the loader path.

On Ubuntu/Debian:

```shell
sudo apt-get install gfortran make libnetcdf-dev libnetcdff-dev netcdf-bin
python -m pip install -r requirements.txt
```

## Installing

```shell
./compiler.sh          # editable install (pip -e), the default
./compiler.sh no-e     # non-editable install, as used by CI and the Dockerfile
./compiler.sh --help
```

Any other argument is rejected with exit status 2. The script can be run from
any directory; it always builds the checkout it lives in.

## Python interpreter

All packages are installed with `"$PYTHON" -m pip`, and the final import check
runs with the same `$PYTHON`, so packages cannot be installed into one
environment and checked (or run) in another. `PYTHON` defaults to `python3`,
then `python`, on `PATH`; activate the target environment or set `PYTHON`
explicitly. A bare `pip` on `PATH` is not used. The script stops before
building anything if `$PYTHON -m pip --version` fails.

## Compiler selection

| Variable | Default | Used by |
|---|---|---|
| `F90` | `$FC`, else `gfortran` | kernel makefiles |
| `FC` | unset (setup.py then uses `F90`) | `setup.py` (chooses the Fortran runtime libraries to link) |
| `CC` | `gcc` | Cython extensions |

Setting either `FC` or `F90` is enough. Before any build step, `F90`, `CC`
and (if set) `FC` must be found on `PATH` and `<compiler> --version` must
succeed. If `FC` and `F90` are compilers of different families (for example
GNU and Intel), the build stops before compiling: objects from one family
cannot be linked against the other's runtime. Compiler-specific flags in every kernel makefile are chosen from the
compiler actually used (`F90`).

## NetCDF discovery

The reservoir kernel needs `netcdf.mod`. Its directory (`NETCDFINC`) is chosen
in this order (1–3 are an *explicit* installation, 4–5 are automatic):

1. `NETCDFINC`, if set.
2. `NETCDF`: used as-is if it contains `netcdf.mod`; otherwise, if
   `$NETCDF/include/netcdf.mod` exists, `NETCDF` is treated as an install
   prefix (HPC module convention) and `$NETCDF/include` is used, with
   `$NETCDF/lib` and `$NETCDF/lib64` added to `NETCDFLIBDIR` and
   `$NETCDF/bin/nf-config` used for flags if it exists.
3. `NETCDFALTERNATIVE` (for example a conda environment's `include/` on WSL).
4. `/usr/include/openmpi-x86_64/`, if it contains `netcdf.mod` (the historical
   default, used by `docker/Dockerfile.troute`).
5. `nf-config --includedir`.

Extra Fortran flags (`NETCDF_FFLAGS`) come from `nf-config --fflags`. With an
explicit installation, only that installation's `nf-config` is used (`NF_CONFIG`
if set, else `$NETCDF/bin/nf-config`); a system `nf-config` on `PATH` is
ignored, so headers from two NetCDF installations are never mixed. When the
reservoir makefile is run directly, it discovers flags itself with `nf-config`,
falling back to `nc-config` only if `nc-config --has-fortran` reports `yes`
(netcdf-c 4.9 removed `nc-config --fflags`).

Other overrides:

| Variable | Effect |
|---|---|
| `NF_CONFIG` | path to the `nf-config` to use |
| `NETCDF_FFLAGS` | replaces discovered Fortran flags (set it empty to add none) |
| `NETCDFLIBDIR` | directory or colon-separated list containing `libnetcdff`/`libnetcdf` |

`NETCDFLIBDIR` is prepended to `LIBRARY_PATH`, so the extensions link against
those libraries. No run-time path is embedded in the extensions: which
libraries are loaded at run time stays under the control of the environment
(`LD_LIBRARY_PATH`, typically set by `module load`). To prevent a mismatch,
the final build stage (`NetCDF run-time library check`) runs `ldd` on the
installed reservoir extension in the current environment and fails unless both
`libnetcdff` and `libnetcdf` resolve to a `NETCDFLIBDIR` directory; the error
message says to add that directory to `LD_LIBRARY_PATH` or load the matching
module. Operators who prefer an embedded path can pass their own linker flags,
for example `LDFLAGS="-Wl,-rpath,<dir>"`. When an explicit include directory is
given without libraries, a warning asks for `NETCDFLIBDIR`.

If `netcdf.mod` cannot be found, `compiler.sh` prints a warning but continues,
because compiler wrappers such as Cray `ftn` may supply NetCDF flags
themselves. The reservoir stage then fails with the error described below.

## Build stages and error handling

Stages run in this order; each can be skipped by setting its variable to
anything other than `true`:

| Variable | Stage |
|---|---|
| `build_mc_kernel` | `src/kernel/muskingum` |
| `build_diffusive_tulane_kernel` | `src/kernel/diffusive` |
| `build_reservoir_kernel` | `src/kernel/reservoir` |
| `build_framework` | `pip install src/troute-network` |
| `build_routing` | `pip install src/troute-routing` |
| `build_config` | `pip install src/troute-config` |
| `build_nwm` | `pip install src/troute-nwm` |
| `build_verify` | imports every installed native extension and package; with `NETCDFLIBDIR`, also checks which NetCDF libraries are loaded |

Parallel make (for example `MAKEFLAGS=-j4`) is supported: the kernel makefiles
declare their Fortran module dependencies, and each `install` target depends on
the objects it copies.

Every command in a stage is checked, including `make clean` and the removal of
old `build/` directories. On the first failure the script prints, after the
failing tool's own output,

```
compiler.sh: ERROR: build stage '<stage>' failed (exit status N). See doc/build.md.
```

to stderr and exits with the failing command's status. It never continues to
later stages after a failure, and it checks that the compilers exist before
cleaning any previous build output. `build completed successfully` is printed
only when every enabled stage succeeded.

The final import check runs from outside the source tree with `$PYTHON`. It
catches missing shared libraries and undefined symbols at build time instead
of at model run time.

## Examples

```shell
# Custom NetCDF install prefix (contains include/netcdf.mod and lib/)
export LD_LIBRARY_PATH=/opt/netcdf/lib:$LD_LIBRARY_PATH   # or: module load netcdf
NETCDF=/opt/netcdf ./compiler.sh no-e

# Specific gfortran version for kernels and extensions
FC=gfortran-12 ./compiler.sh no-e

# Rebuild only the Fortran kernels
build_framework=false build_routing=false build_config=false build_nwm=false \
    build_verify=false ./compiler.sh
```

## Tests

```shell
python -m pytest test/build -v
# Full non-editable install into the active environment (opt-in):
TROUTE_BUILD_INTEGRATION=1 python -m pytest test/build -v -k integration
```

The tests build in a scratch copy of the repository and replace `pip` with a
recording stub (via `PYTHON`), so they do not modify the checkout or the
active environment (except the opt-in integration test). Tests skip when gfortran or
NetCDF-Fortran is missing.

## Known limitations

- Intel flag sets are selected only for `ifort` and `mpiifort`. Other names
  (`ifx`, `ftn`, `mpif90` wrappers around Intel) get the gfortran flag set.
  The Intel sets in the muskingum and reservoir makefiles contain
  `-fconvert=big-endian`, which is a gfortran option. Intel support has not
  been tested and is tracked separately.
- `make` cannot handle spaces in `NETCDFINC`.
- `setup.py` links `netcdff` and `netcdf` by name; library locations come
  from `LIBRARY_PATH` (see `NETCDFLIBDIR`) and the system defaults.
- In automatic mode (no NetCDF variables set), linking and loading use the
  system default library paths, as before, and the run-time library check is
  not performed.
- The run-time library check needs `ldd` (glibc); it is skipped with a
  message where `ldd` is unavailable.
