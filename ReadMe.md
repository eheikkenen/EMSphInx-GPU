![EMSphInx Logo](icons/sphinx.png)

# EMSphInx
EMSphInx uses spherical harmonics to index diffraction patterns, including
EBSD, TKD, ECP and X-ray Laue patterns. If you use these programs for
research, please consider citing the corresponding papers.

* [EBSD Indexing](https://doi.org/10.1016/j.ultramic.2019.112841)
* [Pseudo-symmetry Prediction](https://doi.org/10.1107/S1600576719011233)

## Financial Support
The *EMSphInx* code was developed with support from an ONR Vannevar Bush Faculty Fellowship grant, N00014-­16-­1-­2821. The central indexing algorithm is covered by a provisional patent application.

## Master Pattern Database
The [master pattern database](https://github.com/EMsoft-org/SHTdatabase)
provides SHT files for indexing. File format 1.1 requires EMSphInx 0.2 or later.
For 20 kV titanium, use the corrected alpha and beta pair. The original
beta file lacks cubic symmetry. See the [packaging guide](documentation/packaging.md#master-pattern-database)
for the expected files.

## Build and test

The command-line tools and desktop application run on Linux, Windows x64
and Apple Silicon macOS. Optional GPU backends include Metal on macOS
and NVIDIA CUDA on Linux and Windows. See the [platform guide](documentation/platform-validation.md)
for native build commands, dependencies and validation results.

With CMake 3.21 or newer, run these commands in the repository root.

```sh
cmake --preset cpu-release
cmake --build --preset cpu-release --parallel
ctest --preset cpu-release
```

### Build options

The tools require double-precision FFTW. To experiment with mixed pattern
transforms, add `-DEMSPHINX_FFTW_F=ON` at configure time. Indexing remains
double precision until you explicitly enable `EMSPHINX_MIXED_SHT=1`.
If an old build directory has `EMSPHINX_FFTW_D=OFF`, pass
`-UEMSPHINX_FFTW_D` once when reconfiguring.

For a manual CPU build, use CMake 3.17 or newer and a C++17 compiler.
Source snapshots made with `git archive` retain the revision. Other copies
without Git metadata report `archive:unknown`. CMake downloads SHTfile and builds FFTW and HDF5
by default. The CPU build needs no GPU toolkit. Keep separate build
directories for different compilers and backends.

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
- Windows and Linux x64 builds include portable, AVX2 and AVX-512 CPU
  refinement when the compiler supports them. Only the separate refinement
  kernels use these flags. Keep the rest of the build, including FFTW,
  portable for distribution. Use `-DEMSPHINX_REFINE_SIMD=OFF` for a
  portable-only build. Apple Silicon uses the portable algorithm on ARM64.
- For the desktop application, add `-DEMSPHINX_BUILD_GUIS=ON` and build the
  `EMSphInxEBSD` target. Use `-DEMSPHINX_BUILD_wxWidgets=OFF` with installed
  wxWidgets development libraries including HTML and property grid support.
  Building wxWidgets from source requires GTK3 development files on Linux.
- `-DEMSPHINX_ENABLE_KOKKOS=ON` selects Kokkos Serial by default.
  `-DKokkos_ENABLE_OPENMP=ON` enables OpenMP independently of CUDA.

### Metal indexing on macOS

With the Apple command line tools and a Metal-capable Mac, build and test
the CLI as follows. To include the desktop app, replace `metal-release`
with `metal-gui-release` in the commands and executable path. Both programs
embed the shader source.

```sh
cmake --preset metal-release
cmake --build --preset metal-release --parallel
ctest --preset metal-release
EMSPHINX_GPU_DEBUG=1 EMSPHINX_PROFILE_STAGES=1 build-validation/metal-release/IndexEBSD input.nml
```

The Metal CLI and desktop app enable GPU search by default. Use a normalized
scan with refinement enabled (`normed = .TRUE.` and `refine = .TRUE.`).
Metal assembles the spectrum and runs inverse FFTs in single precision.
It combines the final FFT with peak selection, then recomputes the rows
needed for the winning peak's 27 samples. As on CUDA, points too close to
rank are listed and compared again in double precision. The CPU computes
pattern harmonics in double precision by default, settles these close calls
and refines the orientation and score in double precision. The rotation grid
stays unchanged.

Look for `GPU cross-correlation assembly path active (Metal)` after the first
successful search. The profile reports `GPU batch searches` across all phases
and how many close calls needed a complete search. Metal submits one pattern
per phase at a time, with multiple workers able to queue searches.

Set `EMSPHINX_GPU_COMPUTE=0` to force CPU processing. The programs use the
CPU if a device is unavailable or a grid is unsupported. They also use it
for double-precision, unrefined or unnormalized searches.
Library clients opt in with `EMSPHINX_GPU_COMPUTE=1` before runtime setup.
See [Metal validation](test/benchmark/metal-macos.md) for limits and results.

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
the CPU. Without `--bin`, it checks the `cuda-release` and `cuda-gui-release`
preset directories in order, then the older `build-cuda` directory. Use
`--debug` to verify which kernels ran. A manual build can enable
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

`PatternRepack scan.up2 patterns.h5` converts an EDAX UP1 or UP2 file
or an Oxford EBSP file to HDF5. Set `patfile = 'patterns.h5'` and
`patdset = 'patterns'` in the namelist. The converter preserves detector
row order and writes the manufacturer so indexing uses the same convention.

For custom C++ readers, derive from `SequentialPatternFile` and implement
`readBatch` for ordered data, or implement `PatternFile::extract` for
reordered data.

### Saving results

After validating the inputs and region, both clients check the output paths and reserve
temporary files alongside the destinations. Use existing, writable folders
and distinct filenames for the HDF5, vendor and PNG outputs. An output
cannot be a symbolic link or overwrite an input, including the open namelist.
`IndexEBSD -t` creates a new template only if `IndexEBSD.nml` does not exist.

An empty ROI means the full scan. A specified ROI must include at least one
pixel. HDF5 uses phase 255 for skipped pixels and for uniform patterns.
The saved settings reflect edits made before indexing. Before sharing
experimental results, check the embedded file paths, user and host metadata.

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
- Set `EMSPHINX_GPU_COMPUTE=1` to enable GPU correlation. The Metal programs and packaged CUDA programs enable it by default.
- `EMSPHINX_GPU_BATCHED_FFT` defaults to `1`. Set it to `0` to compare the original per-order inverse with the batched inverse on GPU-assembled spectra with rotational symmetry.
- `EMSPHINX_GPU_PATTERNS=0` disables the GPU pipeline. On CUDA, positive values select how many patterns share a launch. By default, eligible CUDA scans briefly time groups of one, two and four at startup and keep the fastest, because the best size depends on the GPU, the bandwidth and the crystal symmetry. Results do not depend on the group size. CPU refinement overlaps the next group. Multiphase scans use the smallest group size chosen for any phase. Set `1`, `2` or `4` to skip the timing and request a group size. `EMSPHINX_GPU_DEBUG=1` prints the timings. Larger groups can require more GPU memory.
- `EMSPHINX_GPU_BACKPROJECT` (default: `0`): set `1` to enable GPU backprojection (requires CUDA-enabled Kokkos build).
- `EMSPHINX_GPU_NORM_FAST` (default: `1`): set `0` to disable fast normalized-correlation GPU path.
- `EMSPHINX_GPU_SINGLE` (default: `1`): the grouped GPU search runs in single precision when refinement is on. It only picks where refinement starts, and points too close to rank are compared again in double precision. Refinement and scores always use double precision. Set `0` to search in double precision. Metal builds use FFTW for that search.
- `EMSPHINX_PROFILE_STAGES` (default: `0`): set `1` to print stage timing summary.
- `EMSPHINX_MEMORY_GB`: memory that full CPU searches may use, by default 80% of the installed memory. Each thread needs its own rotation grid, about 5.5 GB per phase at bandwidth 384. If they do not all fit, the indexer uses fewer threads and prints a warning. Set `0` to remove the limit. Scans that search on the GPU keep all their threads, but a Metal scan at bandwidth 384 still peaked at 14.5 GiB.

### Performance and debugging

Set `nthread=0` for automatic worker selection in IndexEBSD and the desktop
app. The scan size and available batches limit the worker count. CUDA
correlation with cuFFT also accounts for available GPU memory. A positive
`nthread` requests that exact number of workers.

On Windows, automatic selection starts with the physical cores available
to the process. When the workers fit on those cores, Windows can schedule
the indexing threads across one logical processor per core. Other threads
in the app retain their usual scheduling. A count above the physical core
count leaves all allowed processors available. If topology information is
unavailable, a process has a CPU Set policy, or the machine has multiple
processor groups, the existing concurrency estimate and system scheduling
apply. The CLI reports the worker count and any requested CPU mask. The
desktop app shows the count during indexing.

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
  The startup log shows how finely each phase is searched. Rotations of
  the master pattern give every grid orientation symmetric copies, and
  depending on the side these fall between grid points. `Search Sampling`
  is the spacing of a simple cubic grid with as many sample positions per
  cell (the grid step divided by the cube root of their number). Rotations
  that do not map the grid onto itself, such as the cubic 3-fold axes, add
  copies at orientation-dependent positions, listed separately. A warning
  means the master pattern lacks some rotations of its point group, so it
  may be faulty. Their copies are not counted.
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

- The indexer reports the selected CPU refinement implementation. Selection
  is automatic in both CPU and CUDA builds. Set `EMSPHINX_REFINE_CPU` to
  `portable`, `avx2` or `avx512` to cap the instruction set for testing.
  A cap can only lower the selection. Unsupported instructions are skipped.
- Use `EMSPHINX_REFINE_TABLE=1` to compare with the original Wigner table
  algorithm. The default computes the recurrence alongside the sums.
- Set `EMSPHINX_FFTW_CACHE_DIR` to isolate FFTW plans on any platform.
  Otherwise the tools use the user's local application data directory.
  On Linux and macOS, `XDG_DATA_HOME` overrides the default data directory.
- Kokkos builds set `OMP_PROC_BIND=spread` and `OMP_PLACES=threads` when
  those variables are unset. Set `EMSPHINX_OMP_AFFINITY_DEFAULTS=0` to
  disable these defaults.

## Documentation

See the [desktop guide](documentation/emsphinxebsd.rst) for the wizard,
namelist fields and indexing workflow. Run a command-line tool without
arguments to print its usage. `MasterXcorr` predicts pseudosymmetry, and
`IndexEBSD` warns about it and can [check for it](documentation/emsphinxebsd.rst#pseudosymmetry).
`IndexEBSD --fit input.nml` [fits the pattern center](documentation/emsphinxebsd.rst#camera-calibration).
The [packaging guide](documentation/packaging.md) covers versioned desktop
builds, the six-pattern example and the bundled [EBSD master patterns](https://github.com/EMsoft-org/SHTdatabase).
In the wizard, choose **Load bundled** on the Master Pattern Selection page
to search the database offline.

To build the local guide with Sphinx, run
`python -m sphinx -M html documentation documentation/_build -W` from
the repository root. Open `documentation/_build/html/index.html`.

## License

See the [GPL version 2 text](license.txt) and the license notice in each
source file. Many EMSphInx files permit version 2 or later. The bundled
[miniz code](include/miniz/LICENSE) uses the MIT license. See the
[redistribution notes](documentation/redistribution.md) for the linked
libraries and the outstanding CUDA licensing question.
