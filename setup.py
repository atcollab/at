import sys
import os
from pathlib import Path

# Numpy build dependency defined in pyproject.toml.
import numpy as np
from setuptools import setup, Extension


def select_omp():
    if os.uname().machine.startswith("arm"):
        homeb = Path("/opt/homebrew/opt/libomp")
    else:
        homeb = Path("/usr/local")

    if Path.exists(homeb / "include/omp.h"):  # Homebrew
        return f"-I{homeb}/include", f"{homeb}/lib"
    elif Path("/opt/local/include/libomp/omp.h").exists():  # MacPorts
        return "-I/opt/local/include/libomp", "/opt/local/lib/libomp"
    else:
        raise FileNotFoundError(
            "\n".join(  # noqa: FLY002
                (
                    "",
                    "libomp.dylib must be installed with your package manager:",
                    "",
                    'Use "$ brew install libomp"',
                    'Or  "$ sudo port install libomp"',
                    "",
                )
            )
        )


print("** Entering setup.py:", str(sys.argv))
print("** MPI:", os.environ.get("MPI", None))
print("** OPENMP:", os.environ.get("OPENMP", None))
print("** CUDA:", os.environ.get("CUDA", None))
print("** OPENCL:", os.environ.get("OPENCL", None))
print("** MARCH:", os.environ.get("MARCH", None))

platform = sys.platform
macros = [("PYAT", None)]

cflags = []
cppflags = []

if not platform.startswith("win32"):
    cflags += ["-std=c99", "-Wno-unused-function", "-Wno-unknown-pragmas"]
    cppflags += ["-Wno-unused-function", "-Wno-unknown-pragmas"]
    # -O3 enables the vectorisation of the integrator loops. -fno-math-errno
    # allows the vectorisation of sqrt and other math functions (errno is
    # never checked in AT).
    optflags = ["-O3", "-fno-math-errno"]
    cflags += optflags
    cppflags += optflags
    # Optional target architecture, for instance MARCH=native or
    # MARCH=x86-64-v3 (AVX2). The resulting binaries are not portable to
    # processors lacking these instructions: do not use it for distribution.
    march = os.environ.get("MARCH", None)
    if march:
        # Keep FMA contraction disabled for reproducibility (default for C++)
        cflags += [f"-march={march}", "-ffp-contract=off"]
        cppflags += [f"-march={march}", "-ffp-contract=off"]

if platform.startswith("darwin"):
    cflags += ["-ffp-contract=off"]
    cppflags += ["-ffp-contract=off"]

mpi = eval(os.environ.get("MPI", "None"))
if not mpi or (len(sys.argv) >= 2 and sys.argv[1] in {"egg_info", "sdist"}):
    mpi_macros = []
    mpi_includes = []
else:
    mpi_macros = [("MPI", None)]
    os.environ["CC"] = "mpicc"
    os.environ["CXX"] = "mpicxx"
    try:
        import mpi4py
    except ImportError:
        print(
            "\npyAT with MPI requires mpi4py. "
            'Please install mpi4py: "pip install mpi4py"\n'
        )
        sys.exit()
    mpi_includes = [mpi4py.get_include()]

gpu_src = Path("atgpu")

omp = eval(os.environ.get("OPENMP", "None"))
if not omp:
    omp_cflags = []
    omp_lflags = []
    omp_macros = []
else:
    # Get the location of an alternate OpenMP library
    # Example: OMP_MATLAB=$MATLABROOT/sys/os/glnx64
    omp_path = os.environ.get("OMP_MATLAB", None)
    # Get the threshold on the number of particles
    omp_threshold = int(os.environ.get("OMP_PARTICLE_THRESHOLD", "10"))
    omp_macros = [("OMP_PARTICLE_THRESHOLD", str(omp_threshold))]
    if platform.startswith("win"):
        omp_cflags = ["/openmp"]
        omp_lflags = []
    elif platform.startswith("darwin"):
        omp_inc, omp_lib = select_omp()
        omp_cflags = ["-Xpreprocessor", "-fopenmp", omp_inc]
        if omp_path is None:
            omp_lflags = [f"-L{omp_lib}", "-lomp"]
        else:
            omp_lflags = [f"-L{omp_path}", f"-Wl,-rpath,{omp_path}", "-liomp5"]
    else:
        omp_cflags = ["-fopenmp"]
        if omp_path is None:
            omp_lflags = ["-lgomp"]
        else:
            omp_lflags = [f"-L{omp_path}", f"-Wl,-rpath,{omp_path}", "-liomp5"]


cuda = eval(os.environ.get("CUDA", "None"))
if not cuda:
    cuda_cppflags = []
    cuda_lflags = []
    cuda_macros = []
else:
    # Generate the shared include file for the GPU kernel
    with (gpu_src / "genheader.py").open() as f:
        exec(f.read())  # noqa: S102
    cuda_path = os.environ.get("CUDA_PATH", None)
    cuda_macros = [("CUDA", None)]
    if cuda_path is None:
        msg = "CUDA_PATH environment variable not defined"
        raise RuntimeError(msg)
    if sys.platform.startswith("win"):
        cuda_cppflags = [f"-I{cuda_path}\\include"]
        cuda_lflags = [f"/LIBPATH:{cuda_path}\\lib\\x64", "cuda.lib", "nvrtc.lib"]
    else:
        cuda_cppflags = [f"-I{cuda_path}/include"]
        cuda_lflags = [
            f"-L{cuda_path}/lib64",
            f"-Wl,-rpath,{cuda_path}/lib64",
            "-lcuda",
            "-lnvrtc",
        ]

opencl = eval(os.environ.get("OPENCL", "None"))
if not opencl:
    opencl_cppflags = []
    opencl_lflags = []
    opencl_macros = []
else:
    # Generate the shared include file for the GPU kernel
    with (gpu_src / "genheader.py").open() as f:
        exec(f.read())  # noqa: S102
    opencl_ocl_path = os.environ.get("OCL_PATH", None)
    opencl_macros = [("OPENCL", None)]
    if sys.platform.startswith("win"):
        # Static link
        if opencl_ocl_path is None:
            msg = "OCL_PATH environment variable not defined"
            raise RuntimeError(msg)
        opencl_cppflags = [f"-I{opencl_ocl_path}\\include"]
        opencl_lflags = [
            f"/LIBPATH:{opencl_ocl_path}\\lib",
            "OpenCL.lib",
            "cfgmgr32.lib",
            "runtimeobject.lib",
            "Advapi32.lib",
            "ole32.lib",
        ]
    elif sys.platform.startswith("darwin"):
        opencl_cppflags = ["-std=c++11"]
        opencl_lflags = ["-Wl,-framework,OpenCL"]
    elif opencl_ocl_path is not None:
        # Private install
        opencl_cppflags = [f"-I{opencl_ocl_path}/include"]
        opencl_lflags = [
            f"-L{opencl_ocl_path}/lib",
            f"-Wl,-rpath,{opencl_ocl_path}/lib",
            "-lOpenCL",
        ]
    elif Path("/usr/include/CL/opencl.h").exists():
        # Standard install
        opencl_cppflags = []
        opencl_lflags = ["-lOpenCL"]
    else:
        msg = (
            "Install OpenCL include and driver (ICD) in standard path"
            " or set OCL_PATH environment variable"
        )
        raise RuntimeError(msg)

if not sys.platform.startswith("win32"):
    cflags += ["-Wno-unused-function"]

# It is easier to copy the integrator files into a directory inside pyat
# for packaging. However, we cannot always rely on this directory being
# inside a clone of at and having the integrator sources available, and
# this file is executed each time any setup.py command is run.
# It appears that only copying the files when they are available is
# sufficient.
integrator_src_orig = Path("atintegrators")
at_src = Path("pyat")

c_pass_methods = integrator_src_orig.glob("*Pass.c")
cpp_pass_methods = integrator_src_orig.glob("*Pass.cc")
gpu_pass_methods = gpu_src.glob("*Pass.cpp")
integrator_deps = sorted(
    str(p)
    for p in integrator_src_orig.glob("*.[ch]")
    if not p.name.endswith("Pass.c")
)


def integrator_ext(pass_method, flags):
    return Extension(
        name=f"at.integrators.{pass_method.stem}",
        sources=[pass_method],
        depends=integrator_deps,
        include_dirs=[np.get_include(), *mpi_includes, str(integrator_src_orig)],
        define_macros=macros + omp_macros + mpi_macros,
        extra_compile_args=flags + omp_cflags,
        extra_link_args=omp_lflags,
    )


at = Extension(
    "at.tracking.atpass",
    sources=[at_src / "at.c"],
    depends=integrator_deps,
    define_macros=macros + omp_macros + mpi_macros,
    include_dirs=[np.get_include(), str(integrator_src_orig)],
    extra_compile_args=cflags + omp_cflags,
    extra_link_args=omp_lflags,
)

cconfig = Extension(
    "at.cconfig",
    sources=[at_src / "at" / "cconfig.c"],
    define_macros=macros + omp_macros + mpi_macros + cuda_macros + opencl_macros,
    extra_compile_args=cflags + omp_cflags,
)

ibsrates = Extension(
    name="at.collective._ibs",
    sources=[at_src / "at" / "collective" / "_ibs.c"],
    depends=integrator_deps,
    include_dirs=[np.get_include(), str(integrator_src_orig)],
    define_macros=macros,
    extra_compile_args=cflags,
)

gpusource = [
    *gpu_pass_methods,
    gpu_src / "AbstractGPU.cpp",
    gpu_src / "AbstractInterface.cpp",
    gpu_src / "PyInterface.cpp",
    gpu_src / "Lattice.cpp",
    gpu_src / "PassMethodFactory.cpp",
    gpu_src / "SymplecticIntegrator.cpp",
]

cudaext = Extension(
    name="at.tracking.gpu",
    sources=[*gpusource, gpu_src / "CudaGPU.cpp"],
    define_macros=macros + cuda_macros,
    include_dirs=[np.get_include()],
    extra_compile_args=cppflags + cuda_cppflags,
    extra_link_args=cuda_lflags,
)

openclext = Extension(
    name="at.tracking.gpu",
    sources=[*gpusource, gpu_src / "OpenCLGPU.cpp"],
    define_macros=macros + opencl_macros,
    include_dirs=[np.get_include()],
    extra_compile_args=cppflags + opencl_cppflags,
    extra_link_args=opencl_lflags,
)

setup(
    ext_modules=[at, cconfig, ibsrates]
    + [integrator_ext(pm, cflags) for pm in c_pass_methods]
    + [integrator_ext(pm, cppflags) for pm in cpp_pass_methods]
    + ([cudaext] if cuda else [])
    + ([openclext] if opencl else []),
)

print("** Leaving setup.py")
