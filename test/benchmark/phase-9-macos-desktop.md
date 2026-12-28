# Apple Silicon desktop and refinement follow-up

> **Earlier validation.** These results describe the revisions listed below. The detector geometry has since changed. See [baseline guidance](README.md#historical-titanium-results).

On December 24, 2026, `platform/macos` advanced from `7b135fb` to
`refactor/indexebsd-core` at `7f33aff`. The [earlier results](phase-9-macos.md)
cover the previous optimizer. The reference scans and comparison limits
are unchanged.

## Native tests

The machine was an Apple M4 running macOS 15.7.3, with 4 performance
cores, 6 efficiency cores and 24 GiB of memory. Apple Clang 17 and
CMake 4.2.3 built arm64 executables with static FFTW 3.3.7, HDF5 1.8.23
and wxWidgets 3.2.12. Indexing used
the portable CPU kernel, double-precision pattern transforms and FFTW.
The [platform commands](../../documentation/platform-validation.md#apple-silicon-macos)
and [DMG checks](../../documentation/packaging.md#apple-silicon-disk-images)
reproduce the build and install checks.

All three standard presets passed 22 of 23 tests at `7f33aff`.
`TestXCorr` failed at a start with β = π. Damping can make a step tiny
even at a saddle or minimum. The solver now distinguishes that case
from convergence near a maximum. Close to an Euler pole it also tilts
about a fixed axis so equivalent representations start in the same
direction. The existing 4,000-start test, equivalent-rotation checks
and a new small-gradient curvature test pass with `72951a3`.

After the fixes, CPU Release, CPU Debug, GUI Release and the versioned
desktop build each passed all 23 CTest cases. The six synthetic
patterns matched the Linux reference within 0.0000763° and 0.000000179
in score, with identical phase and image quality (IQ). All 11 Python profiling tests
passed. `TestMacFileAccess`, `TestIndexingRun` and `TestOutputFiles`
each passed 15 consecutive runs in GUI Release.

## Installer and GUI

The first disk image passed its SHA-256 and disk checks, but
`codesign --verify --strict` rejected the app. The linker signature
covered the executable alone. Starting at `ff7f199` the versioned
installer signs the complete local bundle after staging its resources
and the package checker verifies the signature. A deliberately altered
resource in a disposable copy failed verification.

The `0.3.0-preview.1` CPU DMG built at `d5d2e6e` passed `hdiutil verify`,
SHA-256 verification and the [desktop checker](../../scripts/check_desktop.py)
on a read-only mount. The app and seven CLI tools were arm64 with
system runtime dependencies. The bundle passed strict signature and
property-list checks. The icon matched the source. All 600 installed
masters matched the pinned database. The six-pattern example passed
through the CLI and through the copied app after ejecting the DMG.
This is an ad hoc local build. Developer ID distribution, notarization
and testing on a separate clean Mac remain outside these checks.

With isolated settings, the wizard loaded the bundled library and
filtered titanium phases. The external library persisted across
launches. The bundled paths stayed out of the saved library. Opening
a namelist in Documents exercised a pending file-access check. Stop
restored control and retry opened the wizard. Stop, restart and Quit
during a one-worker, 256-pattern beta batch preserved all four existing
output checksums and left no staging directories.

The wizard previously opened with an empty master selection. Finishing
it also converted the pattern center to rounded EMsoft coordinates and
rounded the scan steps. On 12 patterns with beta first, all scores
changed and one exceeded the score limit (maximum difference
0.0000100732). With `9c60c30` the wizard restored the namelist order
even when both phases were in the saved library. It identified a missing
file by path and retained the EDAX input values. The 12 fits after Finish
were identical to the CLI in all six stored fields. Editing one EDAX
coordinate and one scan step preserved both changes and the remaining
double-precision values. At `d5d2e6e` both coordinate displays populate
when reopening an EMsoft namelist. The EDAX and EMsoft coordinates
round-tripped exactly in their respective conventions.

## Titanium

All 12 transfer checksums passed. These tests use the supplied SHT files
as fixed inputs for software comparisons. A reported distortion in
EMsoft-generated masters is being investigated separately. These checks
do not establish physical accuracy or validate any regenerated masters.

The 12-pattern samples matched `7f33aff` exactly in phase, three Euler
angles, normalized score and IQ, using both the portable
and reference-table refinement kernels. The GUI produced the same fits
and byte-identical ANG and PNG files.

| Sample vs supplied CPU reference | Largest angle | Largest score difference | Largest IQ difference | Failures |
|---|---:|---:|---:|---|
| Alpha | 0.00000966° | 0.0000134110 | 0 | 1 score |
| Beta | 0.00003533° | 0.0000021458 | 0 | 0 |

Neither sample changed phase or missing-match status. Building the two
revisions around the upstream scoring change isolated the alpha
difference at (4, 0). The earlier `c9eaf0a` matched the transfer
reference. Starting at `6163cd2` the solver scores the rotation it
returns. The score changed from 0.8149021864 to 0.8149155974 and already
exceeded the 0.00001 limit before the macOS follow-up.

### Full scans

Both full CPU runs used `72951a3`, bandwidth 113, a grid side of 225,
12 workers and batches of three. Each read and processed 236,188 UP2
patterns and returned a fit for every one. Alpha ran alongside builds
and tests. The indexing rates exclude startup and output writing.

| Master | Indexing seconds | Patterns/s | Old missing fits recovered | Angle failures | Score failures | IQ failures |
|---|---:|---:|---:|---:|---:|---:|
| Alpha | 2,621.487 | 90.097 | 1 | 140 | 19,350 | 1 |
| Beta | 2,795.432 | 84.491 | 2 | 139 | 2,878 | 2 |

Both comparisons against the **Phase 7 CUDA references failed** at the
existing limits of 0.01° and 0.00001 in score and IQ. The maximum
symmetry-aware angles were 6.12469° for alpha and 21.59431° for beta.
The recovered fits account for all changes to phase, missing status and
IQ. Their zero-based coordinates were (426, 2) for alpha and (433, 93)
and (367, 306) for beta. The largest absolute score and IQ changes
also occurred on recovered fits, where the reference stored zeros.
Among patterns with a fit in both files, scores rose by more than
0.00001 at 19,349 alpha and 2,876 beta locations. No decrease exceeded
the limit. The largest angle changes occurred at (484, 397) for alpha
and (314, 215) for beta.

### Checking changes against the development branch

To isolate the effect of the macOS changes, the original `7f33aff`
executable reindexed a subset of the same 120 × 120 input records.
The subset included every location outside any transfer limit, plus
the first 12 records, every 509th record starting from zero and the
last record. After deduplication the selected records were copied
unchanged to a temporary UP2 file in scan order. The comparison used
the original indices to look up each corresponding full-scan fit.

| Master | Distinct transfer failures | Additional controls | Upstream fits checked | Different stored fits |
|---|---:|---:|---:|---:|
| Alpha | 19,350 | 441 | 19,791 | 0 |
| Beta | 2,881 | 472 | 3,353 | 0 |

All 23,144 replayed fits matched exactly in phase, Phi1, Phi, Phi2,
score and IQ. The development branch reproduced every difference
outside the transfer limits. The other in-tolerance locations were
not individually replayed.

### CPU throughput by worker count

The Release build at `d5d2e6e` indexed the first four rows of each scan
(548 × 4 = 2,192 patterns per trial). Each run used bandwidth 113, grid
side 225, batches of three, double precision, portable CPU refinement
and the saved FFTW wisdom from the corresponding full scan. The second
trial reversed the worker order for each master. None of 58 process
samples showed another IndexEBSD process running concurrently.

All rates are in patterns per second of indexing time.

| Master | Workers | Trial 1 | Trial 2 | Trial 3 | Median |
|---|---:|---:|---:|---:|---:|
| Alpha | 10 | 75.186 | 109.009 | 124.717 | 109.009 |
| Alpha | 12 | 102.082 | 109.595 | 124.418 | 109.595 |
| Beta | 10 | 94.936 | 96.514 | 105.169 | 96.514 |
| Beta | 12 | 91.421 | 97.333 | 110.125 | 97.333 |

The medians differed by less than 1% for each master. Variation across
trials was larger, so these measurements show no clear speed advantage
for 12 workers on the 10-core M4. All six stored fields matched exactly
across worker counts and trials for each master.
