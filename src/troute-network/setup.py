from setuptools import setup, find_namespace_packages
from distutils.extension import Extension
import sys
import numpy as np
from distutils.command.build_ext import build_ext
import os
import shutil
import subprocess

"""
If source ships with the cython generated .c code, then cython isn't a hard requirement
This setup can use if if passed the --use-cython flag, otherwise it looks for the c source
and builds using distutils.
"""

if "--use-cython" in sys.argv:
    USE_CYTHON = True
    sys.argv.remove("--use-cython")
else:
    USE_CYTHON = False

ext = "pyx" if USE_CYTHON else "c"

# adapted from https://stackoverflow.com/a/5192738/489116 and https://stackoverflow.com/a/32192172/489116
# also of interest: https://stackoverflow.com/a/60954137/489116
fcompopt = {
    'intel': [],
    'gnu95' : ['-g']
}
flinkopt = {
    'intel': [],
    'gnu95' : []
}
flibs = {
    'intel': ['mpifort','mpi','ifcoremt','ifport','imf','svml','intlc'],
    'gnu95' : ['gfortran']
}

#new_fcompiler = fcompiler.new_compiler()
#fcompiler_type = fcompiler.compiler_type
# Open to better suggestions...
#fc = numpy.distutils.fcompiler.FCompiler()
#fc.customize()
#fc = fc.executables["compiler_f90"][0]
# The Fortran compiler (FC, then F90, then fc/gfortran on PATH) must match the
# one used to build the Fortran kernels; see compiler.sh.
fc = os.environ.get('FC') or os.environ.get('F90') or shutil.which('fc') or shutil.which('gfortran')
if not fc:
    raise RuntimeError(
        "No Fortran compiler found: set FC (or F90) to the compiler used to build "
        "the t-route Fortran kernels, or install gfortran."
    )
try:
    result = subprocess.run(fc.split() + ['--version'], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
except OSError as exc:
    raise RuntimeError("Could not run Fortran compiler FC={!r}: {}".format(fc, exc)) from exc
result = result.stdout.decode('utf-8', errors='replace')
if "GNU" in result:
    fcompiler_type = 'gnu95'
elif "Intel" in result:
    fcompiler_type = 'intel'
else:
    raise Exception("Could not identify fortran compiler {!r}!".format(fc))
print("Fortran compiler type is: {0}".format(fcompiler_type))

class build_ext_subclass( build_ext ):
    def build_extensions(self):
        for e in self.extensions:
            if fcompiler_type in fcompopt:
                e.extra_compile_args.extend(fcompopt[fcompiler_type])
            if fcompiler_type in flinkopt:
                e.extra_link_args.extend(flinkopt[fcompiler_type])
            if fcompiler_type in flibs:
                e.libraries.extend(flibs[fcompiler_type])
        build_ext.build_extensions(self)

reach = Extension(
    "troute.network.reach",
    sources=[
            "troute/network/reach.{}".format(ext),
            ],
    include_dirs=[np.get_include()],
    extra_objects=[],
    libraries=[],
    extra_compile_args=["-g"],
)

musk = Extension(
    "troute.network.musking.mc_reach",
    sources=[
            "troute/network/musking/mc_reach.{}".format(ext),
            ],
    include_dirs=[np.get_include(), "troute/network/"],
    extra_objects=[],
    libraries=[],
    extra_compile_args=["-g"],
)

levelpool_reservoirs = Extension(
    "troute.network.reservoirs.levelpool.levelpool",
    sources=[
             "troute/network/reservoirs/levelpool/levelpool.{}".format(ext),
             ],
    include_dirs=[np.get_include(),  "troute/network/"],
    extra_objects=["./libs/binding_lp.a"],
    libraries=["netcdff", "netcdf"],
    extra_compile_args=["-g"],
)

#hybrid_reservoirs = Extension(
#    "troute.network.reservoirs.hybrid.hybrid",
#    sources=[
#             "troute/network/reservoirs/hybrid/hybrid.{}".format(ext),
#             ],
#    include_dirs=[np.get_include()],
#    extra_objects=["./libs/bind_hybrid.a"],
#    libraries=["netcdff", "netcdf"],
#    extra_compile_args=["-g"],
#)

rfc_reservoirs = Extension(
    "troute.network.reservoirs.rfc.rfc",
    sources=[
             "troute/network/reservoirs/rfc/rfc.{}".format(ext),
             ],
    include_dirs=[np.get_include(),  "troute/network/"],
    extra_objects=["./libs/bind_rfc.a"],
    libraries=["netcdff", "netcdf"],
    extra_compile_args=["-g"],
)

package_data = {"troute": ["__init__.pxd"],
                "troute.network": ["reach.pxd", "__init__.pxd", "reach_structs.h", "reach_structs.c"],
                "troute.network.musking": ["mc_reach.pxd", "__init__.pxd", "mc_reach_structs.h", "mc_reach_structs.c"],
                "troute.network.reservoirs":["__init__.pxd"],
                "troute.network.reservoirs.levelpool":["__init__.pxd", "levelpool.pxd", "levelpool_structs.h", "levelpool_structs.c"],
                "troute.network.reservoirs.hybrid":["__init__.pxd", "hybrid.pxd", "hybrid_structs.h", "hybrid_structs.c"],
                "troute.network.reservoirs.rfc":["__init__.pxd", "rfc.pxd", "rfc_structs.h", "rfc_structs.c"],
                 }
ext_modules = [reach, levelpool_reservoirs, rfc_reservoirs, musk]

if USE_CYTHON:
    from Cython.Build import cythonize

    ext_modules = cythonize(ext_modules, compiler_directives={"language_level": 3})

setup(
    name="troute.network",
    namespace_packages=["troute"],
    packages=['troute']+find_namespace_packages(include=["troute.*"]),#["troute.network", "troute.network.reservoirs", "troute.network.reservoirs.levelpool"],
    ext_modules=ext_modules,
    ext_package="",
    package_data=package_data,
    cmdclass = {'build_ext': build_ext_subclass }
)
