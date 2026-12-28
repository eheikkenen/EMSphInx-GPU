# Native platform validation

Start with a clean checkout of the development branch and a native C++17
toolchain. Run commands in the repository root. Use a separate build tree
on each machine. Keep scans, output files, FFTW plans and build directories
local. The small indexing test needs only the files already in Git.

The checks below have run on Windows x64, Linux x86-64 under WSL2 and
[Apple Silicon macOS](../test/benchmark/phase-9-macos.md). The macOS
build supports CPU and Metal indexing. Linux and Windows support CPU and NVIDIA CUDA.

## Build configurations

Use CMake 3.21 or newer for presets, Git for the fetched sources and
Python 3.8 or newer for the benchmark tests. CMake obtains SHTfile,
FFTW and HDF5 on the first build. The default CPU build uses double
precision and static libraries. The [build reference](reference.md) covers local
dependency sources and installed libraries.

| Preset | Executables | Configuration |
|---|---|---|
| `cpu-release` | CLI tools and tests | Release |
| `cpu-debug` | CLI tools and tests | Debug |
| `gui-release` | CPU tools, tests and wxWidgets application | Release |
| `metal-release` | Apple Silicon Metal tools and tests | Release |
| `metal-gui-release` | Metal tools, tests and wxWidgets application | Release |
| `cuda-release` | CUDA tools and tests | Release |
| `cuda-gui-release` | CUDA tools, tests and wxWidgets application | Release |

Each preset uses `build-validation/<preset>`. Pass the same name to
`cmake --preset`, `cmake --build --preset` and `ctest --preset`. Debug and
Release builds have separate trees even with Visual Studio. The first
test run can spend several minutes planning FFTs. Each test uses its own
`EMSPHINX_FFTW_CACHE_DIR`. Normal Windows runs use the user's local
application data folder. Leave FFTW SIMD off during initial validation.

## Windows x64

Use native PowerShell with Visual Studio C++ desktop tools and an x64
Windows SDK. This example uses the Visual Studio 2022 generator. Choose
the installed generator if different. A short checkout path helps with
nested dependency builds.

Choose a directory where MSBuild, CTest, Python and the new executables
can all write. Windows Controlled Folder Access may block writes in
Documents even if configuration succeeds. In that case, keep the checkout
in place and specify a writable build directory for each preset.

```powershell
$preset = "cpu-release"
$build = Join-Path $env:LOCALAPPDATA "EMSphInx-build/$preset"
cmake --preset $preset -B $build -G "Visual Studio 17 2022" -A x64
cmake --build $build --config Release --parallel 4
ctest --test-dir $build -C Release --output-on-failure --output-junit "$build/tests.xml"
```

Use `Debug` for both configuration arguments with `cpu-debug`. Choose a
writable location for benchmark outputs and GUI test files as well.
The following commands use the default preset directories.

```powershell
cmake --preset cpu-release -G "Visual Studio 17 2022" -A x64
cmake --build --preset cpu-release --parallel 4
ctest --preset cpu-release --output-junit "$PWD/build-validation/cpu-release/tests.xml"
python -B test/benchmark/test_profile.py
```

Repeat the configure, build and test commands with `cpu-debug` and
`gui-release`. Change the report path to match the preset. Launch the GUI
from PowerShell.

```powershell
& ".\build-validation\gui-release\Release\EMSphInxEBSD.exe"
```

On a machine with a compatible NVIDIA GPU, CUDA toolkit, cuFFT and
Visual Studio CUDA integration, also exercise both CUDA presets. With
CMake 3.24 or newer the local GPU can be selected at configure time.

```powershell
cmake --preset cuda-release -G "Visual Studio 17 2022" -A x64 -DCMAKE_CUDA_ARCHITECTURES=native
cmake --build --preset cuda-release --parallel 4
ctest --preset cuda-release --output-junit "$PWD/build-validation/cuda-release/tests.xml"
```

For a manual GPU run in this PowerShell session, set
`$env:EMSPHINX_GPU_COMPUTE = "1"`, `$env:EMSPHINX_USE_CUFFT = "1"` and
`$env:EMSPHINX_GPU_DEBUG = "1"` before launching the CUDA executable.
The benchmark runner and CTest set these values themselves. The
`cuda-gui-release` preset also uses the normal host compiler for wxWidgets.
Set these variables for the CUDA GUI as well. With CUDA 13.1, make sure
the toolkit's `bin/x64` directory is on `PATH` for `cufft64_12.dll`.

Bundled wxWidgets 3.1.2 defaults to precompiled headers off with CMake 4.
If upgrading a build tree that failed in `cotire.cmake`, rerun configuration
with `-UwxBUILD_PRECOMP` to clear the old cached value.

## Apple Silicon macOS

For release testing, run `bash scripts/validate_macos.sh 0.3.0-rc.1`.
See the [CPU and Metal disk image checks](packaging.md#apple-silicon-disk-images).
The commands below are for individual development builds.

Use a native terminal where `uname -m` prints `arm64`, Apple Clang and
the command line developer tools. Use arm64 dependencies throughout.
These examples use the default command line generator.

```sh
cmake --preset cpu-release -DCMAKE_OSX_ARCHITECTURES=arm64
cmake --build --preset cpu-release --parallel 4
ctest --preset cpu-release --output-junit "$PWD/build-validation/cpu-release/tests.xml"
python3 -B test/benchmark/test_profile.py
file build-validation/cpu-release/IndexEBSD
```

Repeat with `cpu-debug`. For the GUI, the default macOS build fetches
wxWidgets 3.2.12 and links it statically. To use installed native
core, base, HTML and property grid libraries, add
`-DEMSPHINX_BUILD_wxWidgets=OFF` to the configure command.

```sh
cmake --preset gui-release -DCMAKE_OSX_ARCHITECTURES=arm64
cmake --build --preset gui-release --parallel 4
ctest --preset gui-release --output-junit "$PWD/build-validation/gui-release/tests.xml"
app=build-validation/gui-release/EMSphInxEBSD.app
file "$app/Contents/MacOS/EMSphInxEBSD"
plutil -lint "$app/Contents/Info.plist"
test -f "$app/Contents/Resources/sphinx.icns"
open "$app"
```

Check that both executables report arm64. When supplying local sources,
use HDF5 1.8.23 on macOS. Use a fresh build tree when switching from the
older bundled dependencies. The application bundle is for local validation.
Signing, notarization and redistribution of third-party libraries are
separate release tasks.

The [Apple Silicon results](../test/benchmark/phase-9-macos.md) include
the build fixes, interactive checks and both full titanium comparisons.
The [desktop follow-up](../test/benchmark/phase-9-macos-desktop.md)
covers the revised refinement algorithm, wizard round trips and
[versioned disk image](packaging.md#apple-silicon-disk-images).
For a Finder-style launch, copy the synthetic test namelist and its
`input data` directory together into a fresh writable folder. Relative
paths in the macOS GUI use the namelist's directory. The CLI still uses
its working directory. Check the file paths after Save As.

For a wizard round trip, load a namelist with two compatible masters in
nonalphabetical order. Check both are selected in that order, including
after a restart with the same files in the library. Click through without
editing, finish and save a new namelist. Compare the vendor, numeric
pattern center, detector pitch, tilt and scan steps at double precision.
Run the same patterns through the CLI and GUI and compare all stored
fits. Repeat with an intentional change to one coordinate or scan step.

Run `ctest --preset gui-release -R 'TestMacFileAccess|TestIndexingRun'`
to test a stalled file check and cancellation without changing system
permissions. For an interactive check, use a copy in Documents. If the
status bar shows `Checking access`, try Stop, open a different scan, and
retry. A denied or timed-out request offers **Select Files**. Choose the
referenced files and retry the operation. Check Quit during a large batch
and verify that existing outputs remain intact with no new
`.emsphinx-*` directories.

## What to verify

1. Run the full CPU suite and Python tests. For a focused retry use
   `ctest --preset cpu-release -R 'TestIndexEBSD|TestCompareEBSD|TestNML'`.
   `TestIndexEBSD` creates a 3 × 2 scan with 64 × 64 synthetic UP2 patterns
   and uses the bundled nickel master at bandwidth 32. The input path
   includes spaces and a Greek letter. The comparison uses six fixed
   Linux double-precision fits in [fixtures.cpp](../test/benchmark/fixtures.cpp).
   These are regression values for the algorithm, without any claim of
   physical correctness.
2. Require identical phase IDs and missing-match status. Per pixel, allow
   up to 0.01° symmetry-aware disorientation and 0.00001 absolute difference
   in normalized score and image quality. Inspect `comparison.json` and
   `index.log` in `build-validation/<preset>/test/benchmark/work/TestIndexEBSD/`.
   The test also checks ANG output, both PNG maps and the isolated cache.
3. In CUDA builds, `TestIndexEBSDCUDA` requires the GPU correlation path.
   A fallback is a failed GPU check. CPU-only systems can run the CPU
   presets independently. The native CUDA build compiles only the
   accelerator and its FFT implementation test with the CUDA compiler.
   The optional Kokkos CUDA build also supports GPU backprojection.
4. In the GUI, verify the application name, icon, menus and file dialogs.
   Open the test namelist from its work directory with the working directory
   set there, or use the wizard to select its pattern file and master by
   absolute path. Save and reopen a namelist in a writable folder with
   spaces and non-ASCII characters. Index to new output files, inspect the
   maps, close and reopen the application, then check that the master
   library persists. Test cancellation on a larger scan.
5. For a local install, run
   `cmake --install build-validation/gui-release --config Release --prefix build-validation/staged`.
   Launch the installed application from outside the source tree. Check
   runtime library discovery, especially for system wxWidgets or shared
   dependencies. Report any additional runtime setup needed.

## Optional experimental scan

The private transfer folder contains two namelists, two master files,
a UP2 scan, a companion OSC file, a verifier and HDF5 references.
Copy the folder to writable local storage and run its `verify.py` with
Python. The folder's README includes the sample and full-scan commands.
The following examples check the first 12 patterns at bandwidth 113.
Replace the data path with the local copy. The output directory must be new.

```powershell
$data = "C:\Data\Titanium"
python scripts/benchmark.py "$data/alpha-113.nml" build-validation/sample-alpha --baseline "$data/reference/alpha-sample.h5" --roi 0 0 12 1 --cpu build-validation/cpu-release/Release/IndexEBSD.exe
```

```sh
data="$HOME/Data/Titanium"
python3 scripts/benchmark.py "$data/alpha-113.nml" build-validation/sample-alpha --baseline "$data/reference/alpha-sample.h5" --roi 0 0 12 1 --cpu build-validation/cpu-release/IndexEBSD
```

Repeat with `beta` in all three places. For CUDA use `--cuda` and the
corresponding CUDA executable. For full scans remove `--roi 0 0 12 1`
and select the matching `reference/alpha-113.h5` or `reference/beta-113.h5`.
Investigate failures individually before comparing speed. A build with
different floating-point behavior can select a different local peak.
Keep the same comparison limits and save diagnostics.

## Report back from each machine

Record the branch and commit, OS, CPU architecture, CMake generator,
compiler, dependency versions and any non-default flags. Include GPU,
driver and toolkit versions for CUDA. Record test counts, numerical
maxima, GUI checks and any skipped checks. For a failure, capture the
first failing command and diagnostic, make the smallest relevant fix
on the platform branch and rerun the original test and suite.
Keep raw scans, results, build logs and personal paths out of commits.

### Phase 10 integrated branch checks

These historical tables compare the revisions and inputs named below.
The Phase 7 titanium maps predate the [master corrections](../test/benchmark/README.md#historical-titanium-results).
Use fresh references for the current geometry and masters.

We tested the Windows and Apple Silicon changes together with the build
cleanup in `31a1727`. Linux ran under WSL2 with installed wxWidgets.
Native Windows x64 used Visual Studio 2022 and bundled static wxWidgets.
The Linux executables report the pre-commit revision `8847cfe` and the
Windows executables report `archive:unknown`. The C++ sources, tests and
CMake files in the Windows snapshot matched the tested Linux tree.

| Checks | Linux x86-64 | Windows x64 |
|---|---:|---:|
| CPU Release, CPU Debug, GUI Release | 22/22 each | 22/22 each |
| CUDA Release, CUDA GUI Release | 27/27 each | 27/27 each |
| Python benchmark suite | 11/11 | 11/11 |

Both platforms passed the calibration round-trip and offline pattern
tests. For each titanium master, the CPU and CUDA 12-pattern samples and
the entire 236,188-pattern CUDA scan matched the saved references at
bandwidth 113. Maximum differences in disorientation, score and image
quality were zero. The same one alpha pixel and two beta pixels remained
unindexed. The full PNG maps matched byte for byte and the ANG files
matched after normalizing line endings. Builds overlapped indexing, so
these checks establish accuracy only.

Both staged Linux GUIs and both unpacked Windows GUIs opened and closed
on their build hosts. Each Windows ZIP contained the desktop app and
seven CLI tools. The [packaging plan](packaging.md) covers runtime checks
on clean machines. This pass did not repeat the interactive wizard tests
or the [Apple Silicon validation](../test/benchmark/phase-9-macos.md).

### Linux preparation results

All five presets built on Linux under WSL2. GCC Release and Clang Debug
passed the CPU tests. Both desktop builds launched and closed on an
isolated X11 display with installed wxWidgets libraries. The native
CUDA presets and selected Kokkos CUDA checks ran on an NVIDIA device.
The multi-configuration Release build also passed focused tests in a
build path with spaces. The four 12-pattern titanium comparisons
(two masters, CPU and CUDA) had zero phase, angle, score or image
quality differences.

After integrating the Windows fixes at `e701454`, Linux passed all
22 tests in each CPU preset and 27 in each CUDA preset, plus the
11 Python tests. Both staged GUI applications opened and exited normally.
This run used the native CUDA build and installed wxWidgets. The Windows
run below covers the newer cuFFT headers and bundled wxWidgets on CMake 4.

### Windows x64 results

Phase 9 ran on `platform/windows` at `1f4f0fc`, based on
`refactor/indexebsd-core` at `a6f8b3a`. The host ran Windows 11 Pro 26H2
(build 26300) on an AMD Ryzen 9 9950X. CMake 4.3.1-msvc1 used the Visual
Studio 17 2022 x64 generator, MSVC 19.44.35219 and SDK 10.0.26100.0.
The CUDA builds used SM 8.9, driver 621.47, CUDA 13.1.115,
cuFFT 12.1.0 and `CMAKE_CUDA_ARCHITECTURES=native`.

Separate build trees reused pinned sources for SHTfile `e49ad6b`,
FFTW 3.3.7, HDF5 1.8.20 and wxWidgets 3.1.2. All used static project
dependencies, double precision only, FFTW SIMD off and no Kokkos.
The Python 3.15.2 benchmark suite passed all 11 tests.

| Preset | CTest passed |
|---|---:|
| `cpu-release` | 22/22 |
| `cpu-debug` | 22/22 |
| `gui-release` | 22/22 |
| `cuda-release` | 27/27 |
| `cuda-gui-release` | 27/27 |

Every six-pattern regression matched the Linux fits exactly. Both CUDA
suites confirmed GPU correlation without fallback in the indexing test.
Desktop checks covered the name, icon, menus, file dialogs, saving and
reopening a namelist in a Unicode path with spaces, and retaining the
nickel master after restart. Both GUIs produced the same ANG and PNG
files as the CPU CLI. Cancelling a large scan restored the Start button
and left no partial outputs. Both staged applications launched outside
the checkout with the installed MSVC and NVIDIA runtimes.

| Titanium at bandwidth 113 | Alpha pixels | Beta pixels | Linux reference |
|---|---:|---:|---|
| Windows CPU and CUDA, each | 12 | 12 | Handoff CPU samples |
| Windows CPU, larger regions | 4,384 | 548 | Saved CPU runs, first 8 and 1 rows respectively |
| Windows CUDA, full scan | 236,188 | 236,188 | Phase 7 CUDA full scans |

All comparisons had zero phase or missing-match changes. Maximum
symmetry-aware disorientation was 0 degrees. Maximum absolute score
and image quality differences were both 0. The full runs reproduced one
unindexed alpha pixel and two unindexed beta pixels. The regional CPU
checks include the first 12 patterns. Full Windows CPU scans were skipped.
The full CUDA scans and larger CPU regions ran with the fixes before
commit, so their logs show the base hash. The suites and 12-pattern
comparisons were repeated with the committed build.

Three failures required changes. `TestOutputFiles` reported an invalid
PNG signature because Windows text mode translated binary data.
The CUDA build referenced three [cuFFT status codes removed in CUDA 13](https://docs.nvidia.com/cuda/archive/13.0.0/cuda-toolkit-release-notes/index.html).
The status conversion now follows the cuFFT header version. Both GUI
builds failed because the separate cotire script requested compatibility
with CMake versions below 3.5. Disabling its precompiled headers on
CMake 4 resolved the build failure.
