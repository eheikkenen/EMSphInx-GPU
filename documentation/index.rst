
EMSphInx Documentation
==================================================

EMSphInx is a collection of modules and programs that can be used to index a variety of diffraction patterns, ranging from EBSD to TKD, ECP, and x-ray Laue patterns. EMSphInx is currently a public beta; please report bugs to the issue tracker. If you use these programs for research, consider citing the corresponding papers:

    * `EBSD Indexing <https://doi.org/10.1016/j.ultramic.2019.112841>`_
    * `Pseudo-symmetry Prediction <https://doi.org/10.1107/S1600576719011233>`_


Financial Support
------------------------------------
EMSphInx was developed with support from an ONR Vannevar Bush Faculty Fellowship grant, N00014-­16-­1-­2821. The central indexing algorithm is covered by a provisional patent application.

Installation
------------

Use a C++17 compiler and CMake 3.21 or newer for the build presets.
Run the following in the repository root to build the double-precision
CPU tools and run the tests, including a complete synthetic indexing scan.

.. code-block:: console

   $ cmake --preset cpu-release
   $ cmake --build --preset cpu-release --parallel
   $ ctest --preset cpu-release

Use ``gui-release`` for the wxWidgets desktop application. The optional
``cuda-release`` and ``cuda-gui-release`` presets require the NVIDIA CUDA
toolkit with cuFFT. Use the CPU presets on Apple Silicon. FFTW x86 SIMD
extensions are disabled by default.

The default build downloads SHTfile, FFTW and HDF5. The repository
README covers local dependencies and manual CPU builds with CMake 3.17
or newer. See ``documentation/platform-validation.md`` in the source
tree for native build commands and platform checks.

Contribute
----------

- Issue Tracker: https://github.com/EMsoft-org/EMSphInx/issues
- Source Code: https://github.com/EMsoft-org/EMSphInx


License
------------

EMSphInx is distributed under a GPL2 license with several external dependencies. Please refer to the license page for details.

Table of Contents
----------

.. toctree::
   :maxdepth: 2
   :caption: Contents:

   self
   emsphinxebsd
   license


Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`

