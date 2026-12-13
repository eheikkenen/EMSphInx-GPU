# Native platform validation

Start with a clean checkout of the development branch and a native C++17
toolchain. Run commands in the repository root. Use a separate build tree
on each machine. Keep scans, output files, FFTW plans and build directories
local. The small indexing test needs only the files already in Git.

The Linux checks below have run on x86-64 under WSL2. Windows x64 and
Apple Silicon macOS are the next native validation targets. The macOS
build uses CPU indexing. GPU correlation currently uses NVIDIA CUDA.

## Build configurations

Use CMake 3.21 or newer for presets, Git for the fetched sources and
Python 3.8 or newer for the benchmark tests. CMake obtains SHTfile,
FFTW and HDF5 on the first build. The default CPU build uses double
precision and static libraries. The [README](../ReadMe.md) covers local
dependency sources and installed libraries.

| Preset | Executables | Configuration |
|---|---|---|
| `cpu-release` | CLI tools and tests | Release |
| `cpu-debug` | CLI tools and tests | Debug |
| `gui-release` | CPU tools, tests and wxWidgets application | Release |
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

```powershell
git switch -c platform/windows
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

## Apple Silicon macOS

Use a native terminal where `uname -m` prints `arm64`, Apple Clang and
the command line developer tools. Use arm64 dependencies throughout.
These examples use the default command line generator.

```sh
git switch -c platform/macos
cmake --preset cpu-release -DCMAKE_OSX_ARCHITECTURES=arm64
cmake --build --preset cpu-release --parallel 4
ctest --preset cpu-release --output-junit "$PWD/build-validation/cpu-release/tests.xml"
python3 -B test/benchmark/test_profile.py
file build-validation/cpu-release/IndexEBSD
```

Repeat with `cpu-debug`. For the GUI, prefer an installed native
wxWidgets development package with the core, base, HTML and property
grid libraries. Omit the wxWidgets option to test the bundled version.

```sh
cmake --preset gui-release -DCMAKE_OSX_ARCHITECTURES=arm64 -DEMSPHINX_BUILD_wxWidgets=OFF
cmake --build --preset gui-release --parallel 4
ctest --preset gui-release --output-junit "$PWD/build-validation/gui-release/tests.xml"
app=build-validation/gui-release/EMSphInxEBSD.app
file "$app/Contents/MacOS/EMSphInxEBSD"
plutil -lint "$app/Contents/Info.plist"
test -f "$app/Contents/Resources/sphinx.icns"
open "$app"
```

Check that both executables report arm64. The application bundle is for
local validation. Signing, notarization and redistribution of third-party
libraries are separate release tasks.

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
$data = "C:\Data\Titanium-852"
python scripts/benchmark.py "$data/alpha-113.nml" build-validation/sample-alpha --baseline "$data/reference/alpha-sample.h5" --roi 0 0 12 1 --cpu build-validation/cpu-release/Release/IndexEBSD.exe
```

```sh
data="$HOME/Data/Titanium-852"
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

### Linux preparation results

All five presets built on Linux under WSL2. GCC Release and Clang Debug
passed the CPU tests. Both desktop builds launched and closed on an
isolated X11 display with installed wxWidgets libraries. The native
CUDA presets and selected Kokkos CUDA checks ran on an NVIDIA device.
The multi-configuration Release build also passed focused tests in a
build path with spaces. The four 12-pattern titanium comparisons
(two masters, CPU and CUDA) had zero phase, angle, score or image
quality differences. Interactive indexing on native desktops remains
part of the platform handoff.
