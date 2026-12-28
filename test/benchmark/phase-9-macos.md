# Phase 9 on Apple Silicon

> **Historical benchmark.** These runs used [superseded titanium masters](README.md#historical-titanium-results). Use them only for comparisons within this report.

The native CPU and desktop builds ran on an Apple M4 with 10 CPU cores
and 24 GiB of memory, macOS 15.7.3 (24G419), Apple Clang 17.0.0
(1700.0.13.5), CMake 4.2.3, Unix Makefiles and Python 3.9.6.
Validation started from `refactor/indexebsd-core` at `a6f8b3a`. The
`platform/macos` branch includes the subsequent Windows and WSL2 changes
through `5100647`, the namelist precision fix in `e8965a2`, the macOS
build and menu fixes in `58119a4` and the file-access fix in `5826cb5`.
The two full scans used a CPU Release executable built with the precision
and dependency fixes before the later change to namelist loading.
It reports `platform/macos:a6f8b3a` and has SHA-256 prefix `b966b0256ff6`.
After rebuilding at `5826cb5`, all three CTest suites, the Python tests
and both 12-pattern comparisons in the CPU CLI and staged GUI passed
again. The full scans were compared again without reindexing.

## Build and tests

Use the [Apple Silicon commands](../../documentation/platform-validation.md#apple-silicon-macos)
with `CMAKE_OSX_ARCHITECTURES=arm64`. The builds used C++17, SHTfile
`e49ad6b`, static FFTW 3.3.7 and HDF5 1.8.23. Only double-precision
FFTW was enabled. SIMD options, mixed transforms, Kokkos and CUDA were
off. Debug and GUI builds reused local copies of the pinned sources.

| Preset | CTest | Synthetic pixels | Largest disorientation | Largest score and IQ differences |
|---|---:|---:|---:|---:|
| `cpu-release` | 22/22 | 6 | 3.32 × 10⁻¹⁵° | 0 |
| `cpu-debug` | 22/22 | 6 | 3.32 × 10⁻¹⁵° | 0 |
| `gui-release` | 22/22 | 6 | 3.32 × 10⁻¹⁵° | 0 |

All 11 Python profiling tests passed. Each synthetic run reported
double precision, matched the Linux phase IDs and missing-match status,
and produced HDF5, ANG, both PNGs and isolated FFTW wisdom. The input
folder contained spaces and the UP2 filename contained a Greek letter.
A clean source-archive build in a path with spaces also passed all 22
GUI Release tests and installed the bundle. A separate build using
`EMSPHINX_BUILD_wxWidgets=OFF` and locally installed static libraries
passed the pattern, namelist, comparison and indexing checks.

## Issues reproduced and fixed

* `cmake --build --preset cpu-release --parallel 4` failed in
  `H5Aint.c:2102`. Apple Clang rejected an integer assigned to an
  `H5A_t *`. The macOS dependency now uses HDF5 1.8.23, which returns a
  null pointer in that error path.
* `cmake --build --preset gui-release --parallel 4` failed in
  `pngpriv.h:524` because the libpng in wxWidgets 3.1.2 included the
  missing SDK header `fp.h`. The macOS build uses the SHA-256-verified
  wxWidgets 3.2.12 release with its Cocoa libraries. Static builds exclude
  the wxWidgets development files and utilities from the install.
* Saving an EBSD namelist rounded calibration values to six significant
  digits. `TestPattern` reproduced the loss and now checks exact
  round trips for a pattern-center coordinate and a scan step. Saved
  values use enough significant digits to recover the original doubles.
* The macOS application menu initially showed `Hide Emsphinxebsd` and
  `Quit Emsphinxebsd`. Setting the wxWidgets display name before creating
  the frame preserved `EMSphInxEBSD` in both commands.
* Opening a namelist in Documents stalled twice in the macOS `open`
  call. A process sample showed the GUI thread calling `H5Fis_hdf5` on
  the referenced UP2 file. The parser now uses the same filename rules
  as the pattern reader. It determines the scan metadata format from
  the scan filename separately. `TestPattern` also checks that opening
  a namelist retains its dataset path when an HDF5 input is offline.

## Desktop checks

The command-line tools and the executable inside `EMSphInxEBSD.app`
are arm64. The property list passed `plutil -lint` and the icon matched
`icons/sphinx.icns`. The staged installation contained the app and seven
CLI tools. The bundled build loaded only macOS system libraries and
frameworks at runtime. It launched from outside the checkout without
setting any library search paths.

The GUI loaded the synthetic nickel input and displayed its 3 × 2 map.
The File, Tools, Help and application menus worked, including About,
Open and Save As. Saving and reopening the titanium alpha sample in a
folder and filename containing spaces and Greek letters preserved the
original calibration. The wizard restored nickel and both titanium
masters after a restart and accepted a saved selection.

The nickel and both titanium sample GUI results passed the HDF5
comparisons. Each ANG file and both PNG maps matched the CLI byte for
byte. Stopping a larger beta run restored Start and the menus. Both
Stop and Quit during indexing preserved the existing HDF5 file and
left no staging directories.

At `5826cb5`, the app opened the namelist in Documents immediately.
On Start, the worker waited inside macOS `open` for the master file.
Stop did not interrupt that system call. The first successful GUI runs
used absolute paths in a private temporary directory. The follow-up
below covers the same Documents case. Signing for distribution and
notarization are outside these checks.

## File access and cancellation follow-up

Starting from `8847cfe`, the staged arm64 app ran with isolated settings.
A process sample showed a second wait in `getcwd` inside the native Open
panel when the bundle's parent was in Documents. The app now starts in
its user data directory and resolves relative paths from the namelist.
No system privacy settings were changed during testing.

* Stop returned control during the Documents master file check. Quit
  exited normally during another check. In the final bundle, the same
  session stopped the Documents check, indexed a different scan and then
  completed the original Documents scan. All three nickel cases passed
  the reference comparison, including relative paths and dimensions
  supplied by a separate ANG file.
* A missing pattern, missing scan metadata and missing output directory
  identified the failing path. A failed load preserved the previous
  settings. Denied inputs and a timed-out master check displayed the
  recovery dialog. Cancelling the file picker restored control.
* With one CPU worker and a 256-pattern beta batch, Stop restored Start
  in under a second. Stop and Quit preserved the checksum of a prior
  output and left no staging directories.
* All 23 CTest cases passed in each of CPU Release, CPU Debug and GUI
  Release, along with all 11 Python tests. The new macOS file-access
  test passed 15 consecutive runs per preset, including a late return
  after destruction of the caller. The scheduler test also stops during
  staged output.
* Both 12-pattern titanium comparisons passed again in the double CPU
  CLI and GUI. The GUI also saved, reopened and indexed the beta namelist.
  Stored phase, Euler angles, score and IQ matched the references exactly.
  ANG and both PNG files matched the previous CLI results byte for byte.
  Rechecking the previous full scans reproduced both comparison reports.
  The full scans were not reindexed for this follow-up.

The macOS file check stops waiting after 15 seconds per path or on
cancellation. An outstanding OS check may finish later. It owns no GUI
or indexing state and cannot create or truncate outputs. Once indexing
starts, cancellation is cooperative. An individual FFT plan, transform
or I/O call can delay it. The final output replacement runs to completion
once started.

## Titanium scan

All 12 transfer checksums passed. Each master used the same 548 × 431 scan
of 120 × 120 16-bit UP2 patterns, bandwidth 113, side 225, 12 workers,
automatic batching, normalized correlation and Newton refinement.
The first 12 patterns use the Linux Phase 7 CPU references. Full scans
use the corresponding Phase 7 CUDA references. All Mac runs used the CPU.
The limits are identical phase and missing-match status, at most 0.01°
symmetry-aware disorientation and at most 0.00001 absolute difference
in each of normalized score and image quality (IQ).

| Master | Pixels | Unindexed, reference / Mac | Phase changes | Maximum angle | Maximum score difference | Maximum IQ difference |
|---|---:|---:|---:|---:|---:|---:|
| Alpha sample | 12 | 0 / 0 | 0 | 3.19 × 10⁻¹⁵° | 0 | 0 |
| Beta sample | 12 | 0 / 0 | 0 | 3.00 × 10⁻¹⁵° | 0 | 0 |
| Alpha full | 236,188 | 1 / 1 | 0 | 6.88 × 10⁻¹⁵° | 0 | 0 |
| Beta full | 236,188 | 2 / 2 | 0 | 6.98 × 10⁻¹⁵° | 0 | 0 |

All four comparisons passed with identical missing-match locations.
Direct comparisons of the HDF5 `Phase`, `Phi1`, `Phi`, `Phi2`, `Metric`
and `IQ` datasets found zero differences in the stored values. The
near-zero angles come from the symmetry-aware quaternion calculation.
The comparator built from `5826cb5` reproduced both full-scan reports.

Both full scans used batches of three. Each read and processed 236,188
patterns, wrote 236,188 ANG records and produced 548 × 431 IPF and quality
maps. The benchmark runner reported no warnings.

| Full scan | Indexing seconds | Patterns/s | Wall seconds |
|---|---:|---:|---:|
| Alpha | 2,185.578 | 108.067 | 2,216.25 |
| Beta | 2,713.371 | 87.046 | 2,743.72 |

These are individual validation runs. Both scans overlapped other
builds and tests. Wall time includes FFT planning and output.
