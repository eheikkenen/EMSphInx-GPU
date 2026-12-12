# Benchmarking IndexEBSD on Linux

Build the CPU tools and tests as described in the [main README](../../ReadMe.md).
Use a fresh working directory for every benchmark. The scripts leave the
source scan, saved outputs and normal FFTW cache alone.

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
  --cuda build-cuda/IndexEBSD --roi 0 0 20 20
```

Omit `--cuda` for CPU-only validation. To use a previously saved reference
instead of rerunning the original executable, supply `--baseline` with an HDF5
file from the same scan and settings. For example, to repeat just the CUDA
run against a saved full scan, use the following command.

```sh
python3 scripts/benchmark.py /path/to/scan.nml build-validation/trial-2 \
  --baseline /path/to/reference.h5 --cuda build-cuda/IndexEBSD \
  --compare build-validation/cpu/test/compare_ebsd
```

The runner starts each executable
sequentially in its own directory, sets explicit backend flags and enables
profiling. A CUDA run must log active GPU correlation and cannot fall back
to FFTW. The runner exits unsuccessfully on an indexing or comparison error.
A mismatch preserves the outputs for diagnosis.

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

## Comparing existing results

Run `compare_ebsd reference.h5 candidate.h5` on two normalized IndexEBSD
outputs from the same input and settings. The tool compares the best match
(`Scan 1/EBSD`). It checks scan dimensions, material names, TSL symmetries,
and the region selected by the saved `roimask`. As in IndexEBSD, an omitted
or empty selection means the whole scan. Only selected pixels contribute to
the differences. Zero-valued measurements inside the selection still count.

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

The tool writes one JSON object to standard output. Exit status 0 means
all limits passed. Status 1 indicates at least one mismatch. The report
includes the number of compared pixels, phase mismatches, and each numeric
field's count, mean difference, maximum difference, tolerance and failure
count. Status 2 indicates incompatible or invalid input, including nonfinite
values, an out-of-range phase index, or missing required datasets. Diagnostics
go to standard error.
