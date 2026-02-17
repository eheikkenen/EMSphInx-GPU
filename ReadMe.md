![EMSphInx Logo](icons/sphinx.png)

# EMSphInx
*EMSphInx* is a collection of modules and programs that can be used to index a variety of diffraction patterns, ranging from EBSD to TKD, ECP, and x-ray Laue patterns. EMSphInx is currently a public beta; please report bugs to the issue tracker. If you use these programs for research, consider citing the corresponding papers:

* [EBSD Indexing](https://doi.org/10.1016/j.ultramic.2019.112841)
* [Pseudo-symmetry Prediction](https://doi.org/10.1107/S1600576719011233)

## Financial Support 
The *EMSphInx* code was developed with support from an ONR Vannevar Bush Faculty Fellowship grant, N00014-­16-­1-­2821. The central indexing algorithm is covered by a provisional patent application.

## Master Pattern Database
A [database of master patterns](https://github.com/EMsoft-org/SHTdatabase) in the new SHT file format is now available. New EMSphInx releases (0.2+) use the same file version as the database (1.1) but EMSphInx 0.1 uses an older format and is incompatable.

## Build Instructions
Nightly builds will be available soon for a variety of operating systems. Binaries are also available as [assets for tagged releases](https://github.com/EMsoft-org/EMSphInx/releases).

*EMSphInx* requires [CMake 3.14 or higher](https://www.cmake.org/download) to build. All dependencies are downloaded and compiled as part of the build process by default. The easiest way to build a non-default version of *EMSphInx* is with the cmake gui or ccmake. If you are restricted to the command line and only need the default configuration you can build with the following sequence:

Download the source

> git clone https://github.com/EMsoft-org/EMSphInx

**[When building this on Mac OS X with an ARM processor (M1 or higher), please edit the top CMakeLists.txt file and turn the option EMSPHINX_FFTW_SIMD to OFF on line 50. MDG, 02/21/2023]**

Create a build directory and move into it

> mkdir EMSphInxBuild

> cd EMSphInxBuild

Run cmake and build, if you would like to build the GUIs you can optionally set the GUI CMake flag (e.g. -DEMSPHINX_BUILD_GUIS=ON)

> cmake ../EMSphInx

> make -j

For CUDA/Kokkos builds, you can explicitly select GPU architecture with `-DEMSPHINX_KOKKOS_CUDA_ARCH=<arch>` and optionally override the pinned Kokkos tag with `-DEMSPHINX_KOKKOS_GIT_TAG=<tag>`.
On RTX 4090 (compute capability 8.9), use `-DEMSPHINX_KOKKOS_CUDA_ARCH=ADA89` to avoid architecture mismatch warnings.

Clean CUDA/Kokkos build command (Linux/WSL):

```bash
CC=/usr/bin/gcc-12 CXX=/usr/bin/g++-12 cmake -S . -B build-cuda \
  -DCMAKE_BUILD_TYPE=Release \
  -DEMSPHINX_ENABLE_KOKKOS=ON \
  -DEMSPHINX_BUILD_TESTS=OFF

cmake --build build-cuda --target IndexEBSD -j "$(nproc)"
```

FFTW can compile SIMD instructions on some platforms even if they are not available on the current hardware. If you encounter illegal instructions at runtime try compiling with SIMD disabled (-DEMSPHINX_FFTW_SIMD=OFF). AVX2 instructions are disabled by default but can be enabled with EMSPHINX_FFTW_AVX2.

## Runtime Environment Variables
The command-line tools support optional runtime toggles through environment variables.

Recommended everyday GPU run:

`EMSPHINX_USE_CUFFT=1 EMSPHINX_GPU_COMPUTE=1 EMSPHINX_GPU_BACKPROJECT=0 /path/to/IndexEBSD your_input.nml`

To avoid long command lines, use:

`scripts/run_indexebsd_gpu.sh your_input.nml`

That launcher keeps stable GPU defaults and still lets you override/debug with options (`--profile`, `--debug`, `--fftw`, `--backproject`) or explicit environment variables.

Common run controls:

- `EMSPHINX_USE_CUFFT` (default: `1` when built with cuFFT support): set `0` to force FFTW fallback.
- `EMSPHINX_GPU_COMPUTE` (default: `0`): set `1` to enable GPU cross-correlation assembly.
- `EMSPHINX_GPU_BACKPROJECT` (default: `0`): set `1` to enable GPU backprojection (requires CUDA-enabled Kokkos build).
- `EMSPHINX_GPU_NORM_FAST` (default: `1`): set `0` to disable fast normalized-correlation GPU path.
- `EMSPHINX_PROFILE_STAGES` (default: `0`): set `1` to print stage timing summary.

Advanced/perf-debug controls:

- `EMSPHINX_GPU_GN_PRE` (default: `1`): set `0` to disable fused shared-memory `gn` spectrum path.
- `EMSPHINX_CUFFT_FULL3D` (default: `1`): set `0` to disable full 3D inverse and use separable inverse.
- `EMSPHINX_GPU_TPB` (default: `256`): CUDA thread-block size for spectrum kernels (`32` to `1024`, multiple of 32).
- `EMSPHINX_PRECOMP_FM` (default: `1`): set `0` to disable fm precompute cache.
- `EMSPHINX_BATCH_SCALE` (default: `1`): scales automatic `batchsize=0` estimate.
- `EMSPHINX_MIXED_SHT` (default: `0`): set `1` to enable mixed-precision SHT path.
- `EMSPHINX_GPU_DEBUG` (default: `0`): set `1` to print GPU path debug messages.

Runtime/environment controls:

- `EMSPHINX_OMP_AFFINITY_DEFAULTS` (default: `1`): set `0` to disable EMSphInx defaults for `OMP_PROC_BIND` and `OMP_PLACES`.
- `XDG_DATA_HOME` (optional): overrides FFTW wisdom location (helpful if `~/.local/share/fftw*.wisdom` is corrupted).
- `OMP_PROC_BIND` / `OMP_PLACES` (optional): OpenMP affinity controls. If unset, EMSphInx tools default to `OMP_PROC_BIND=spread` and `OMP_PLACES=threads` (unless `EMSPHINX_OMP_AFFINITY_DEFAULTS=0`).

## Documentation

Detailed documentation is available for the EMSphInxEBSD GUI program on [readthedocs](https://emsphinx.readthedocs.io/en/latest/). The functionality of the commandline programs is mostly equivlanet to the GUI and instruction are printed by running the program with no arguments.

## New features in 0.2
- Bug fixes
- GUI improvements

## What's coming in future versions
- Additional diffraction modalities
- Python bindings
- A GUI for pseudo-symmetry prediction (currently available through the command line program 'MasterXCorr')

Feel free to request additional features using the repo's [issue tracker](https://github.com/EMsoft-org/EMSphInx/issues) (please be sure to tag your issue with the 'enhancement flag')

## License ##

*EMSphInx* source files are distributed under GNU General Public License v2.0 (GPL2), see the license.txt file for details.

*EMSphInx* also includes several files from BSD licensed (3-clause) projects (please refer to the individual files for details):

- include/miniz/miniz.c
