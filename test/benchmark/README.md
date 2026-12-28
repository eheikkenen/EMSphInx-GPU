# Benchmarking IndexEBSD

The Python benchmark runner and comparator support single-configuration
and Visual Studio output layouts. See the [platform validation guide](../../documentation/platform-validation.md)
for a self-contained numerical test, native paths and Windows examples.
The original reference build helper and tracing examples below use Linux.
Build the CPU tools and tests as described in the [main README](../../ReadMe.md).
Use a fresh working directory for every benchmark. The scripts leave the
source scan, saved outputs and normal FFTW cache alone.

## Historical titanium results

The early Linux and cross-platform reports used titanium masters that
were replaced on 22 December 2026. The earlier beta master failed a cubic
symmetry check. Retain the timing and comparison results as records of
those runs. Do not infer phase fractions or use those maps as references
for the current detector geometry, scoring or masters.

For a new comparison, record the exact master checksums, pattern center,
mask, bandwidth and software revision. Establish a fresh baseline with
the same input files. The included nickel example is independent of the
private titanium scan.

## Check CPU refinement

Add `--refine-cpu portable`, `--refine-cpu avx2` or `--refine-cpu avx512`
to cap the candidate instruction set. The default is `auto`. The same
selection applies to CPU refinement during CUDA and Metal indexing. Check
`indexer["CPU refinement"]` in each `run.json` for the actual selection.
A machine without the required CPU features or OS register support
automatically uses a lower instruction set. Use `--refine-cpu table`
to measure the previous algorithm with the same executable.

For isolated kernel timings, build the `BenchRefine` target in Release mode.
The arguments are bandwidth, rotational fold, mirror flag and call count.
For example, with a single-configuration Linux build, run

```sh
EMSPHINX_REFINE_CPU=avx2 build-validation/cpu/test/benchmark/BenchRefine 113 6 1 400
```

This compares the new and table calculations on identical inputs. Use
the full indexer to measure patterns per second.

## Check a Metal build

On macOS, build the [Metal preset](../../documentation/reference.md#metal-indexing-on-macos)
and use a CPU result from the same solver revision, input and settings.
For example, to compare an entire refined, normalized scan, run

```sh
python3 -B scripts/benchmark.py /path/to/scan.nml build-validation/metal-check \
  --baseline /path/to/cpu/result.h5 --metal build-validation/metal-release/IndexEBSD
```

Use `--reference build-validation/cpu-release/IndexEBSD` in place of
`--baseline` to create a reference if needed. If the CPU run used the same
machine and FFTW build, add `--wisdom /path/to/cpu/fftw.wisdom` to start
each run from a private copy of its plans. The runner checks the Metal
completion message, precision and number of GPU searches. A CPU fallback or
missing search fails the benchmark. Double-precision retries after close
GPU results are allowed and counted. See the [full titanium comparisons](metal-macos.md).

## Check GPU search precision

The grouped CUDA search uses single precision by default. Add
`--gpu-search double` to run the candidate's search in double precision.
Check `gpu_search` in `run.json` for the precision that ran, and
`close_calls` for the number of searches that had to be settled in double
precision. Both should pass against the same baseline.

## Build a reference

From the repository root, use the original Git revision and a Release build
with bundled static FFTW and HDF5. The helper extracts source using Git and
compiles the original C++11 indexer with the same libraries and SHTfile header.
It includes `cstdint` for compatibility with current compilers. It does not
switch branches or modify the historical source.

```sh
scripts/build_reference.sh master build-validation/cpu build-validation/reference
```

Use a commit ID to pin the baseline across updates. For a custom dependency
layout, pass an existing reference executable to the runner instead.

## Run an experiment

Use Python 3.8 or later. Supply a normalized IndexEBSD namelist with one
assignment per line, a header or blank first line, and input filenames
relative to the namelist directory or its `ipath`. Start with a small
rectangle inside the scan. Omit `--roi` to use the original scan selection.

```sh
python3 scripts/benchmark.py /path/to/scan.nml build-validation/trial-1 \
  --reference build-validation/reference/IndexEBSD \
  --cpu build-validation/cpu/IndexEBSD \
  --cuda build-validation/cuda-release/IndexEBSD --roi 0 0 20 20
```

Omit `--cuda` for CPU-only validation. To use a previously saved reference
instead of rerunning the original executable, supply `--baseline` with an HDF5
file from the same scan and settings. For example, to repeat just the CUDA
run against a saved full scan, use the following command.

```sh
python3 scripts/benchmark.py /path/to/scan.nml build-validation/trial-2 \
  --baseline /path/to/reference.h5 --cuda build-validation/cuda-release/IndexEBSD \
  --compare build-validation/cpu/test/compare_ebsd
```

The runner starts each executable
sequentially in its own directory, sets explicit backend flags and enables
profiling. A CUDA run must log active GPU correlation and cannot fall back
to FFTW. The runner exits unsuccessfully on an indexing or comparison error.
A mismatch preserves the outputs for diagnosis.

To test mixed precision, add `-DEMSPHINX_FFTW_F=ON` to the double-precision
build. Save a double-precision baseline for the same input
and run the second command with `--mixed-sht`. This flag affects only
candidates. The runner verifies the CLI's reported pattern transform
precision and fails if float was unavailable. The same per-pixel limits
apply to both modes.

- `host.json` records the OS, CPU and available NVIDIA driver information.
- Each directory contains the effective `input.nml`, console log, HDF5 and ANG
  results, maps, and `run.json` with the executable hash, runtime settings,
  timings, and available CMake compiler and build metadata.
- `comparison.json` gives per-field error counts and maxima for each candidate.

Indexing throughput excludes initialization and output. Wall time includes
both, plus first-use FFT planning. Compare equal ROIs, bandwidth, thread
counts, normalization and refinement settings. For performance measurements,
run without other workloads, repeat in new directories and compare the median
throughput. Small ROIs are useful for correctness checks but can spend most
of their time reading the scan or setting up the GPU.

## Repeat GPU benchmarks

See the [phase 3.4 baseline](phase-3.4.md) and results for [3.5](phase-3.5.md),
[3.6](phase-3.6.md) and [3.7](phase-3.7.md) for throughput, GPU traces and
numerical comparisons. The [phase 4.1 and 4.2 checks](phase-4.2.md) cover
the compiled CUDA backend and the shared CLI and GUI runner. The
[phase 4.3–4.5 results](phase-4.5.md) cover experimental two-phase
titanium indexing, CPU and GPU agreement, and output failure tests.
The [phase 5 measurements](phase-5.md) cover independent alpha and beta
scans, CPU work per pattern, tuning and mixed precision.
The [phase 6 measurements](phase-6.md) cover symmetry, rotation grids,
CUDA memory use and an experimental single-precision GPU search.
The [phase 7 measurements](phase-7.md) compare 18 bandwidths, map changes
in orientation and test the updated double-precision GPU transforms.
The [phase 9 measurements](phase-9.md) compare native Windows and WSL2
on the same machine and investigate the effect of concurrent builds.
The [Apple Silicon results](phase-9-macos.md) cover both full titanium
scans on the arm64 CPU and the macOS application bundle.

Run from the repository root using Python 3.8 or newer. Each `--case`
sets bandwidth, worker count and batch size. A batch size of zero enables
automatic selection. Use a rectangle that fits your scan. Keep enough
patterns in each run to sample several seconds of indexing.

```sh
python3 -B scripts/profile_ebsd.py /path/to/scan.nml build-validation/profile \
  --cuda build-validation/gpu/IndexEBSD --reference build-validation/cpu/IndexEBSD \
  --compare build-validation/cpu/test/compare_ebsd --roi 0 0 548 8 \
  --case 113 12 48 --case 113 6 48 --case 113 12 12 --case 88 12 48 \
  --repeats 5 --seed 34
```

Add `--previous /path/to/older/IndexEBSD` to include a second CUDA build
at the first setting. The runner creates a CPU reference per bandwidth.
To reuse matching results from the same scan, mask and scientific settings,
replace `--reference` with `--references /path/to/references` containing
`bw113/result.h5`, `bw88/result.h5`, etc. A mismatch stops the run and
leaves the failed comparison on disk. Allow space for one set of maps and
output files per invocation.

Round 00 warms every case. The first warm-up for each bandwidth supplies
the same FFTW wisdom to every subsequent process at that bandwidth.
Each timed round runs every case once in a seeded random order. Each
invocation starts a fresh process and includes first-use costs inside the
indexing loop. Compare the same bandwidth across cases. Changing bandwidth
also changes the scientific calculation.

- `runs.csv` records the launch order, executable hashes, effective batch
  sizes, indexing and wall times, worker stage totals and GPU telemetry.
  `gpu_first_group` is the number of patterns in the first pipelined launch.
  It stays blank for older builds and individual indexing. Worker seconds
  overlap across threads. Pipelined runs count Newton refinement separately.
  Individual indexing counts it inside correlation.
- `summary.json` excludes warm-ups and gives the median, mean, sample standard
  deviation, minimum and maximum for each measure. `paired.json` reports the
  percentage change from the previous build in each timed round.
- If available, `nvidia-smi` samples every 250 ms. Raw CSV files cover the
  whole process. Only samples in the estimated indexing window contribute
  to the averages and peak memory. The window starts when the CLI flushes
  its batch size and lasts for the reported indexing duration. Samples
  include other activity on the device. Use `--device` to select the physical
  GPU index or UUID for monitoring. Set `CUDA_VISIBLE_DEVICES` separately
  to control the GPU used by the application. Missing counters are left blank.

## Tune the worker count and batch size

Replace `--case` with `--tune` to measure settings for the input bandwidth.
Choose a representative region that can keep all workers busy.

```sh
python3 -B scripts/profile_ebsd.py /path/to/scan.nml build-validation/tuning \
  --cuda build-validation/gpu/IndexEBSD --reference build-validation/cpu/IndexEBSD \
  --compare build-validation/cpu/test/compare_ebsd --roi 0 0 548 8 \
  --tune --repeats 3
```

The probe uses `nthread=0` and `batchsize=0`. On CUDA, automatic worker
selection uses up to half the logical CPUs (rounded up) and estimates
how many sets of work buffers fit in 75% of free device memory. Explicit
settings still take precedence in ordinary runs. The tuner tries a quarter,
half, three quarters and all of the probe's workers with both the estimated
batch size and twice that size. It checks every output against the same
reference, including the probe and warm-ups.

The tuner chooses the smallest worker count within 1% of the fastest
median rate, then the fastest batch at that worker count. This saves CPU
threads and GPU workspaces when performance levels off. Use
`--tune-slack 0` to select the highest median rate. `tuning.json` records
both the fastest case and the selected settings.
`tuned.nml` applies those settings to a copy of the original input. It
keeps the original scan selection and paths, including output filenames.
Check those destinations before running it and resolve relative paths from
the same working directory as the original. The best settings can change
with scan size, bandwidth, symmetry and other GPU workloads.

## Compare rotation grids

For a single master, use the CUDA tuner to test rotation grids at the
namelist bandwidth. The grid samples the orientation search. Changing
it can move the starting point of refinement to a different peak.
Keep the default grid for routine indexing.

```sh
python3 -B scripts/tune_grid.py /path/to/scan.nml build-validation/grids \
  --cuda build-validation/gpu/IndexEBSD \
  --compare build-validation/cpu/test/compare_ebsd \
  --roi 0 0 548 8 --repeats 3 --verify-full
```

Choose a fresh output directory. The script reads the master's Z rotation
order and the default side from a double-precision reference run. It
shortlists nearby FFT sizes using the number of active orders and the
period of the sampled rotation. Use repeated `--side N` arguments to
supply your own candidates. Each side must cover at least
`2 * bandwidth - 1` samples.

One warm-up per grid precedes timed rounds in randomized order. The
script rejects a grid as soon as an output fails comparison against the
default. It ranks survivors by median indexing rate. With `--verify-full`,
a faster alternative must also pass on the original scan selection.
This preserves any mask already in the input. Omitting `--roi` runs
every trial on that original selection.

`grid.json` records the recommendation, test region and failed runs.
Each candidate's `search_sampling` entry lists the equivalent spacing
reported for its master. This measures the density of regularly spaced
samples. It cannot predict the orientation error, so the tuner compares
the indexed results before recommending a grid.
The script leaves the namelist and runtime defaults unchanged. An ROI-only
result is provisional. Recheck after changing the master, bandwidth,
dataset or hardware. To reproduce a specific candidate, use
`--grid-side N` with `scripts/benchmark.py` or set `EMSPHINX_GRID_SIDE=N`
for a single IndexEBSD invocation. An unset value or zero restores the
default. All alternate sides tested on the [titanium scan](phase-6.md)
failed the numerical limits.

## Trace CUDA activity

Use a separate run for tracing. The profiler can substantially change
timings. Choose a validated run directory from the previous step and keep
its binary in place. Supply `--nsys /path/to/nsys` if needed.

```sh
python3 -B scripts/trace_ebsd.py build-validation/profile/01-bw113-t12-b48 \
  build-validation/trace --compare build-validation/cpu/test/compare_ebsd
```

The script verifies the executable hash and reuses the namelist and FFTW
wisdom. The example compares the traced output against the untraced one.
It requires Nsight Systems with CUDA tracing and SQLite export. To process
an existing export, use `python3 -B scripts/trace_ebsd.py --sqlite trace.sqlite
build-validation/trace-summary`. If a WSL trace contains only host APIs,
check for a newer Linux Nsight CLI with device tracing support.

`trace.json` summarizes worker threads that launched a spectrum kernel,
excluding the main thread's setup and denominator calculation. It groups
device kernels by short name, transfers by direction, and host calls by API,
including synchronization waits. The `transfer_details` table separates
host API duration from device copy duration by payload size. A host call can
wait for earlier work in its stream. Individual calls remain in the SQLite
file. Durations can overlap. The union of kernel, copy and memset intervals
gives device active time across streams. The worker API span runs from the
first to last CUDA call on those threads. Neither is an unprofiled throughput
measurement.

Test the analysis helpers without GPU hardware using
`python3 -B test/benchmark/test_profile.py`.

## Comparing existing results

Run `compare_ebsd reference.h5 candidate.h5` on two normalized IndexEBSD
outputs from the same input and settings. The tool compares the best match
(`Scan 1/EBSD`) by default. For multiphase runs, repeat with `--scan 2`
and each additional rank. Use the rank exactly as written in the HDF5
group name, including leading zeros. The tool checks scan dimensions,
material names, TSL symmetries and the region selected by the saved
`roimask`. An omitted or blank ROI means the whole scan. An explicit
ROI selecting no pixels is an error. Only selected pixels contribute to the differences.
Zero-valued measurements inside the selection still count.

| Measurement | Maximum allowed difference per selected pixel |
| --- | ---: |
| Zero-based phase index | Exact match |
| Disorientation | 0.01° |
| Normalized cross-correlation (`Metric`) | 0.00001 absolute |
| Image quality (`IQ`) | 0.00001 absolute |

Euler angles are stored as float radians. The comparator converts them to
double-precision quaternions and computes the smallest rotation under the
phase's rotational symmetry. This treats equivalent orientations and angle
wraparound correctly. Pixels assigned to different phases fail the phase
check and are omitted from the disorientation statistics. A phase of 255
represents an unindexed pattern. The report counts these separately in each
scan. A missing match in only one scan fails the phase check. If neither scan
indexed a pixel, the comparator skips its orientation and still compares
both scalar fields.

These are regression thresholds for the normalized benchmark. The angular
limit accommodates float rounding and small differences in peak refinement.
The two scalar limits allow small numerical changes on a unit scale, even
near zero. Check every pixel against the limits so a local error cannot
disappear in the mean. Other datasets or unnormalized metrics may
need separate validation of the limits.

By default the tool writes one JSON object to standard output. Exit status 0 means
all limits passed. Status 1 indicates at least one mismatch. The report
includes the number of compared pixels, phase mismatches, and each numeric
field's count, mean difference, maximum difference, tolerance and failure
count. Status 2 indicates incompatible or invalid input, including nonfinite
values, an out-of-range phase index, or missing required datasets. Diagnostics
go to standard error.

### Inspecting bandwidth changes

Use `--points` as the final argument to write CSV instead of the JSON summary.

```sh
build-validation/cpu/test/compare_ebsd bw113/result.h5 bw120/result.h5 --points > changes.csv
```

The CSV contains zero-based X and Y, both phase IDs, both normalized
scores and the symmetry-aware angle in degrees. Only selected pixels
are included. An empty angle indicates a missing match or a phase change.
Exit codes are the same as for the JSON summary. A different bandwidth
will usually return 1 because it changes the scientific inputs. Use
identical bandwidths for regression tests. For a region away from the
start of the scan, `Patterns Processed` counts selected points and
`Pattern Records Read` includes records traversed to reach those points.
