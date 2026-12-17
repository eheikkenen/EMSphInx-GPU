![EMSphInx Logo](icons/sphinx.png)

# EMSphInx
*EMSphInx* is a collection of modules and programs that can be used to index a variety of diffraction patterns, ranging from EBSD to TKD, ECP, and x-ray Laue patterns. EMSphInx is currently a public beta; please report bugs to the issue tracker. If you use these programs for research, consider citing the corresponding papers:

* [EBSD Indexing](https://doi.org/10.1016/j.ultramic.2019.112841)
* [Pseudo-symmetry Prediction](https://doi.org/10.1107/S1600576719011233)

## Financial Support 
The *EMSphInx* code was developed with support from an ONR Vannevar Bush Faculty Fellowship grant, N00014-­16-­1-­2821. The central indexing algorithm is covered by a provisional patent application.

## Master Pattern Database
A [database of master patterns](https://github.com/EMsoft-org/SHTdatabase) in the new SHT file format is now available. New EMSphInx releases (0.2+) use the same file version as the database (1.1) but EMSphInx 0.1 uses an older format and is incompatable.

## Build and test

Start with the [platform validation guide](documentation/platform-validation.md)
for Windows, Apple Silicon macOS and Linux. It covers the CPU, desktop and
CUDA presets, the self-contained indexing test and native handoff checks.
All five presets passed on Windows x64. See the [Windows results](documentation/platform-validation.md#windows-x64-results)
for the tested toolchain, GPU and scan coverage. The [Apple Silicon results](test/benchmark/phase-9-macos.md)
cover native arm64 CPU indexing, both full titanium scans and the macOS application bundle.

With CMake 3.21 or newer, run these commands in the repository root.

```sh
cmake --preset cpu-release
cmake --build --preset cpu-release --parallel
ctest --preset cpu-release
```

### Manual Linux build

Use CMake 3.17 or newer and a C++17 compiler. Source archives without Git
metadata report the branch as `archive` and revision as `unknown`. By default
CMake downloads SHTfile and builds FFTW and HDF5. The CPU build needs no GPU
toolkit. Keep separate build directories for different compilers and backends.

```sh
cmake -S . -B build-validation/cpu -DCMAKE_BUILD_TYPE=Release
cmake --build build-validation/cpu --parallel
(cd build-validation/cpu && ctest --output-on-failure)
```

The tests include a comparison of synthetic EBSD scans. For experimental
data, see the [benchmark instructions](test/benchmark/README.md). Initial
runs can take longer while FFTW plans transforms.

- For an offline CPU build, supply local sources with
  `FETCHCONTENT_SOURCE_DIR_SHTFILE`, `EMSPHINX_FFTW_SOURCE_DIR` and
  `EMSPHINX_HDF5_SOURCE_DIR`. Use the pinned SHTfile revision `e49ad6b`
  so the version written into the generated header matches the source.
- To use installed libraries, set `-DEMSPHINX_BUILD_FFTW=OFF` and
  `-DEMSPHINX_BUILD_HDF5=OFF`. Supply `FFTW_ROOT` and `HDF5_ROOT` as CMake
  paths for installations outside the system search path.
- Bundled FFTW defaults to portable instructions. Enable
  `-DEMSPHINX_FFTW_SIMD=ON` for x86 SSE/SSE2 and optionally
  `-DEMSPHINX_FFTW_AVX2=ON` when every target CPU supports AVX2.
- EMSphInx code also defaults to portable instructions. Set
  `-DEMSPHINX_CPU_ARCH=AVX2` or `AVX512` when every target CPU supports
  them, or `native` with GCC and Clang. Newton refinement benefits most.
  Results match the default build because multiplies and adds stay separate.
- For the desktop application, add `-DEMSPHINX_BUILD_GUIS=ON` and build the
  `EMSphInxEBSD` target. Use `-DEMSPHINX_BUILD_wxWidgets=OFF` with installed
  wxWidgets development libraries including HTML and property grid support.
  Building wxWidgets from source requires GTK3 development files on Linux.
- `-DEMSPHINX_ENABLE_KOKKOS=ON` selects Kokkos Serial by default.
  `-DKokkos_ENABLE_OPENMP=ON` enables OpenMP independently of CUDA.

### CUDA indexing

The CUDA presets use the CMake CUDA language and a compatible host
compiler. Only the accelerator and the FFT implementation test compile
device code. The Linux example below selects the local GPU with CMake
3.24 or newer.

```sh
cmake --preset cuda-release -DCMAKE_CUDA_ARCHITECTURES=native
cmake --build --preset cuda-release --parallel
ctest --preset cuda-release
scripts/run_indexebsd_gpu.sh --bin build-validation/cuda-release/IndexEBSD --profile input.nml
```

The launcher enables GPU correlation and cuFFT and keeps backprojection on
the CPU. Use `--debug` to verify which kernels ran. A manual build can enable
the same backend with `-DEMSPHINX_USE_CUFFT=ON` and CMake 3.20 or newer.
Set `CMAKE_CUDA_HOST_COMPILER` at first configuration if needed.

The optional GPU backprojection experiment still uses Kokkos. To keep
the Kokkos CUDA compiler launcher, configure a separate build with
`-DEMSPHINX_ENABLE_KOKKOS=ON -DKokkos_ENABLE_CUDA=ON -DEMSPHINX_USE_CUFFT=ON`.
Set `CC`, `CXX` and `NVCC_WRAPPER_DEFAULT_COMPILER` consistently for this
build. Use `--backproject` only with this configuration.

With cuFFT enabled, CMake builds the [CUDA implementation](src/cuda)
as the static target `emsphinx_cuda`. Link programs in this build to
`EMSphInx::indexing` to inherit the selected backend, libraries and compile
definitions. The [C++ interface](include/portability/accelerator.hpp)
keeps CUDA types and kernel launches out of FFT and spherical correlation
code. Workers have separate cuFFT plans and scratch space. They share
read-only pattern transform plans, Legendre values and phase tables.
Both builds use the shared PNG encoder in `emsphinx_png` for scan
maps, diagrams and `sht2png`. The indexing target links it automatically.

### Running a scan from C++

The CLI and wxWidgets GUI use the same [EBSD indexing runner](include/modality/ebsd/idx.hpp).
Create a fresh `emsphinx::ebsd::IndexingData<double>` from a namelist for each
scan and call `run()` once. It schedules batches, waits for workers, saves a
complete scan and returns progress and cancellation status. This replaces
direct use of `workItem`, `idxCtr` and `save()`. The runner copies the settings.
Read the effective `threadCount` and `batchSize` from the runner and call
`stageStats()` after the run for profiling totals.

Pass [`RunOptions`](include/modality/ebsd/run.hpp) to receive periodic progress
on the calling thread. Progress counts selected patterns only. To cancel,
point `stop` at an atomic flag that stays alive throughout the call. Workers
finish their current batches before returning. A cancelled scan leaves existing
results intact.

### Reading patterns

Use `PatternFile::Read` to open a scan and `extract` to read the next
batch. The returned indices identify the corresponding scan pixels.
HDF5 inputs are read by batch, including chunked datasets. The reader
preserves the native unsigned 8-bit, unsigned 16-bit or float pixel type.
An incomplete read raises an error before the cursor advances.

For custom C++ readers, derive from `SequentialPatternFile` and implement
`readBatch` for ordered data, or implement `PatternFile::extract` for
reordered data. This replaces the old contiguous, streamed and chunked
helper classes. The unused `ThreadedIqCalc` helper has been removed.

### Saving results

Before reading the masters, both clients check the output paths and reserve
temporary files alongside the destinations. Use existing, writable folders
and distinct filenames for the HDF5, vendor and PNG outputs. An output
cannot be a symbolic link or overwrite a pattern file or master.

The runner finishes all writes before replacing any result. It publishes
the primary HDF5 file last and attempts to restore earlier files if a rename
fails. A power loss can still interrupt a multi-file update. Allow disk space
for the new results alongside the previous ones. HDF5 export uses memory
for the file image and a copy so disk errors can be reported after closing
the library. A successful path check cannot guarantee free space at save time.

## Runtime environment variables

Set these before launching the program. The CLI reads them once at startup.
Library users get the same immutable settings on first use of
`emsphinx::runtimeOptions()` from `portability/options.hpp`. Scientific inputs
and explicit batch sizes still come from the namelist.

- `EMSPHINX_USE_CUFFT` (default: `1` when built with cuFFT support): set `0` to force FFTW fallback.
- `EMSPHINX_GPU_COMPUTE` (default: `0`): set `1` to enable GPU cross-correlation assembly.
- `EMSPHINX_GPU_BATCHED_FFT` defaults to `1`. Set it to `0` to compare the original per-order inverse with the batched inverse on GPU-assembled spectra with rotational symmetry.
- `EMSPHINX_GPU_PATTERNS` selects how many patterns share a GPU launch. Eligible normalized scans use one or two by default while CPU refinement overlaps the next group. Multiphase scans use the smallest group size supported by all phases. Set `1`, `2` or `4` to request a group size, or `0` to disable the pipeline. Larger groups can require more GPU memory.
- `EMSPHINX_GPU_BACKPROJECT` (default: `0`): set `1` to enable GPU backprojection (requires CUDA-enabled Kokkos build).
- `EMSPHINX_GPU_NORM_FAST` (default: `1`): set `0` to disable fast normalized-correlation GPU path.
- `EMSPHINX_PROFILE_STAGES` (default: `0`): set `1` to print stage timing summary.

### Performance and debugging

With double-precision CUDA correlation and cuFFT, `nthread=0` estimates
a worker limit from CPU concurrency, scan size and available GPU memory.
The namelist's `batchsize` controls how many patterns a worker receives.
Each worker can issue multiple GPU launches per batch. Automatic batches
on normalized single-phase scans are rounded down to whole GPU groups
when at least one group fits. Explicit sizes are preserved. To measure both
settings on a representative region, see [tuning the worker count and
batch size](test/benchmark/README.md#tune-the-worker-count-and-batch-size).

- Leave `EMSPHINX_GRID_SIDE=0` (default) to keep the established rotation
  grid. An explicit side changes the orientations sampled at the same
  bandwidth. The [experimental grid tuner](test/benchmark/README.md#compare-rotation-grids)
  times candidate grids and checks their results against the default.
- `EMSPHINX_GPU_GN_PRE` (default: `1`): set `0` to disable fused shared-memory `gn` spectrum path.
- `EMSPHINX_CUFFT_FULL3D` (default: `1`): set `0` to disable full 3D inverse and use separable inverse.
- `EMSPHINX_GPU_TPB` (default: `256`): CUDA thread-block size for spectrum kernels (`32` to `1024`, multiple of 32).
- `EMSPHINX_PRECOMP_FM` (default: `1`): set `0` to disable fm precompute cache.
- `EMSPHINX_BATCH_SCALE` (default: `1`): scales the automatic `batchsize=0` estimate. With GPU computation enabled, the default or an explicit `1` selects a scale of 16.
- Keep `EMSPHINX_MIXED_SHT=0` (default) for double precision. Experimental
  mode `1` requires `-DEMSPHINX_FFTW_F=ON` alongside double FFTW and uses
  float for the pattern spherical harmonic transform. It changed some
  [titanium orientations](test/benchmark/phase-5.md#mixed-precision).
- `EMSPHINX_GPU_DEBUG` (default: `0`): set `1` to print GPU path debug messages.

### Runtime configuration

- `EMSPHINX_REFINE_TABLE` (default: `0`): set `1` to refine with the original
  kernel, which builds a full Wigner d table at each rotation. The default
  kernel runs the recursion alongside the sums and agrees to rounding.
- `EMSPHINX_OMP_AFFINITY_DEFAULTS` (default: `1`): set `0` to disable EMSphInx defaults for `OMP_PROC_BIND` and `OMP_PLACES`.
- `XDG_DATA_HOME` (optional): overrides FFTW wisdom location (helpful if `~/.local/share/fftw*.wisdom` is corrupted).
- `OMP_PROC_BIND` / `OMP_PLACES` (optional): OpenMP affinity controls. If unset, EMSphInx tools default to `OMP_PROC_BIND=spread` and `OMP_PLACES=threads` (unless `EMSPHINX_OMP_AFFINITY_DEFAULTS=0`).

## Documentation

Detailed documentation is available for the EMSphInxEBSD GUI program on [readthedocs](https://emsphinx.readthedocs.io/en/latest/). Run a command-line tool with no arguments to print its usage.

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
