Installation
============

pyAT is a Python interface to Accelerator Toolbox. It uses the ‘pass
methods’ defined in Accelerator Toolbox, implemented by compiling the C
code used in the AT ‘integrators’ into a Python extension. These pass
methods are used by higher-level functions to provide physics results.

Requirements
------------

pyAT supports Python 3.10 to 3.14.

Installation
------------

From PyPI
~~~~~~~~~

PyPI maintains PyAT versions for Linux, MacOS and Windows, and python versions:

- CPython 3.10, 3.11, 3.12, 3.13, 3,14
- PyPI does not support PyPy, because of the missing numpy and scipy libraries

*Installation with minimal dependencies:*
.........................................

::

   $ pip install accelerator-toolbox

This minimal installation disables all plotting functions. Note that the plotting
functions can be enabled later by simply installing `matplotlib <https://matplotlib.org>`_.

*Standard installation:*
........................

::

   $ pip install "accelerator-toolbox[plot]"

This installs in addition the `matplotlib <https://matplotlib.org>`_ package and its
dependencies, which enables all plotting functions.

*Optional dependencies:*
........................

In addition to ``[plot]``, other modifiers are available for specific purposes:

``"accelerator-toolbox[dev]"``
    Installs the test framework: `pytest <https://docs.pytest.org/en/stable/>`_,
    `pytest-cov <https://pypi.org/project/pytest-cov/>`_ and
    `flake8 <https://flake8.pycqa.org/en/latest/>`_. This allows to run locally
    the test sequence executed on GitHub.

``"accelerator-toolbox[doc]"``
    Installs `Sphinx <https://www.sphinx-doc.org/en/master/index.html>`_ and its
    utilities, allowing the generate locally the HTML documentation.

These modifiers may be combined. Example: ``pip install "accelerator-toolbox[plot,dev]"``

From conda-forge
~~~~~~~~~~~~~~~~

conda-forge maintains PyAT versions for Linux, MacOS and Windows, and python versions:

- CPython 3.10, 3.11, 3.12, 3.13, 3.14

PyAT can be installed in a conda environment with::

   $ conda install -c conda-forge accelerator-toolbox

From source
~~~~~~~~~~~

1. Install git on your computer.

2. Download the latest version of AT::

    $ git clone https://github.com/atcollab/at.git

3. Go to the pyAT installation directory::

    $ cd at

4. Build and install::

    $ pip install .

Parallel computation
~~~~~~~~~~~~~~~~~~~~~
PyAT can be compiled for parallel processing. See :ref:`parallel`

Optimised build for the local processor
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
The magnet integrators process particles in blocks, using the vector (SIMD)
instructions of the processor. By default, the binary distribution and builds
from source only use the instructions available on all processors of their
architecture: SSE2 on x86-64 (2 double-precision numbers per instruction) and
NEON on arm64. Building for a more recent instruction set enables wider vector
instructions. Results are identical whatever the target: fused multiply-add
contraction is disabled.

The target architecture is given by the ``march`` option, passed to the
compiler as ``-march``. Useful values on x86-64:

==============  =======================  ===============================================
``march``       Vector instructions      Processors
==============  =======================  ===============================================
(not set)       SSE2, 2 doubles          all x86-64 processors
``x86-64-v3``   AVX2, 4 doubles          Intel since Haswell (2013), AMD since Zen (2017)
``x86-64-v4``   AVX-512, 8 doubles       Intel Xeon since Skylake-SP, AMD since Zen 4
``native``      all those of the         the processor of the build machine
                build machine
==============  =======================  ===============================================

``x86-64-v2`` brings no gain over the default: its vectors have the same width.
Most recent Intel desktop and laptop processors do not support AVX-512. On
Linux, the instruction sets of the processor are listed by ``lscpu`` (flags
``avx2`` and ``avx512f``).

When tracking many particles, AVX2 is typically 1.5 to 2 times faster than the
default build, and AVX-512 adds 10 to 15 %. Single-particle tracking is not
affected.

The option is given either by setting a ``MARCH`` environment variable or by
specifying the ``march`` configuration option. From the PyPI repository::

    pip install --no-binary accelerator-toolbox --config-settings march=native accelerator-toolbox

From a local clone::

    pip install --config-settings march=x86-64-v3 .   # AVX2, or
    MARCH=native pip install .

The resulting binaries do not run on processors lacking these instructions:
do not use this option for building distributions.

Usage
-----

Example::

    >>> import at
    >>> ring = at.Lattice.load('machine_data/hmba.mat')
    >>> print(at.radiation_parameters(ring))
              Frac. tunes: [0.2099983  0.34001317 0.00349013]
                    Tunes: [76.2099983  27.34001317]
           Chromaticities: [5.73409894 3.91761206]
    Momentum compact. factor: 8.506669e-05
              Slip factor: -8.505944e-05
                   Energy: 6.000000e+09 eV
       Energy loss / turn: 2.526189e+06 eV
    Radiation integrals - I1: 0.07179435013387388 m
                       I2: 0.13844595446798158 m^-1
                       I3: 0.003357584058614851 m^-2
                       I4: -0.07375725030666251 m^-1
                       I5: 5.281495714523264e-07 m^-1
          Mode emittances: [1.3148797e-10           nan           nan]
    Damping partition numbers: [1.53275121 1.         1.46724879]
            Damping times: [0.00872477 0.0133729  0.00911427] s
            Energy spread: 0.000934463
             Bunch length: 0.0030591 m
         Cavities voltage: 6000000.0 V
        Synchrotron phase: 2.70701 rd
    Synchrotron frequency: 1239.74 Hz

For more examples of how to use pyAT, see ``pyat_examples.rst``.
