# Metal indexing on Apple Silicon

Both full titanium 852 scans passed the existing CPU comparison limits.
Each search covered all 236,188 patterns with its own master. Every point
had the same phase and indexed status as the CPU result. The ANG file,
inverse pole figure PNG and quality PNG matched byte for byte for both
masters.

## Full-scan results

The fused search in `e7e24e4` combines the last inverse FFT with peak
selection. It uses the same mixed-radix transforms as `platform/macos`
at `bebb960`. With the correlation grid removed and the partial results
buffer resized, Metal uses 7.5 MB less buffer space for alpha and 22.6 MB
less for beta.

| Master | Before pat/s | Fused pat/s | Rate change | Before seconds | Fused seconds | FFTW rechecks |
|---|---:|---:|---:|---:|---:|---:|
| Alpha | 1,240.179 | 1,218.450 | −1.8% | 190.447 | 193.843 | 132 |
| Beta | 546.637 | 628.138 | +14.9% | 432.075 | 376.013 | 212 |

These are indexing times from one run per master and build on the M4
described below. Both series ran alpha then beta on AC power with the
same inputs, 12 workers, batch size 48 and copies of the same FFTW plans.
The baseline came from an earlier profiling session. The two scans took
52.7 seconds less in total with fusion. Alpha slowed from about 1,490
pat/s in the first minute to 1,165 pat/s in the second. Its full-scan
rate change is small compared with that variation.

After the full runs, two trials per build on the first 4,384 beta
patterns averaged 538 pat/s before fusion and 728 pat/s with fusion
(+35.5%). The trials used the same worker and batch counts and reversed
the build order on the second pass. The fused rates ranged from 673 to
784 pat/s. Use the full-scan timings above to estimate sustained performance.

Every pattern completed a Metal search. Both builds produced identical
stored phase, Euler angle, score and image quality values at every pixel.
They also made the same number of double-precision rechecks. The CPU
comparison errors were unchanged. The fused CLI had SHA-256 prefix
`825c0b2df90d` in both Release presets.

### Original Metal validation under shared load

| Master | CPU seconds | Metal seconds | CPU pat/s | Metal pat/s | Speedup | GPU searches | FFTW rechecks |
|---|---:|---:|---:|---:|---:|---:|---:|
| Alpha | 2,621.487 | 419.243 | 90.097 | 563.368 | 6.25× | 236,188 | 132 |
| Beta | 2,795.432 | 672.002 | 84.491 | 351.469 | 4.16× | 236,188 | 212 |

Times use the indexer's timer, excluding startup and output. Each rate
comes from one full run. Both CPU runs finished before full Metal indexing
started. The Mac also handled builds, tests and other indexing work during
parts of the measurements. Treat these speedups as observations under
shared load. Each FFTW recheck followed a completed GPU search. Neither
Metal run reported a fallback or skipped a pattern.

| Master | Phase or status changes | Maximum disorientation | Maximum absolute score change | Maximum absolute IQ change | Failed pixels |
|---|---:|---:|---:|---:|---:|
| Alpha | 0 | 2.6680 × 10⁻⁸° | 0 | 0 | 0 |
| Beta | 0 | 2.7321 × 10⁻⁵° | 1.4901 × 10⁻⁸ | 0 | 0 |

The comparator built with the CPU preset independently reproduced both
reports. Six alpha pixels and five beta pixels had differences in the
stored Euler angles. The largest beta disorientation was at zero-based
(x, y) = (350, 174). The only differing score was at (355, 124) in beta.
The HDF5 files therefore differ despite the matching text and map exports.

## Configuration and baseline

The test machine was an Apple M4 MacBook Air with 10 CPU cores, a 10-core
GPU and 24 GiB of unified memory, running macOS 15.7.3. The arm64 Release
build used Apple Clang 17, static double-precision FFTW 3.3.7, HDF5 1.8.23
and the pinned SHTfile sources. The desktop build used wxWidgets 3.2.12.
The original Metal executable reported `platform/macos-metal:0b78ba8`
with SHA-256 prefix `311a72f506e5`.

Both CPU results came from an existing `platform/macos:72951a3` CPU-only
build with SHA-256 prefix `22aec10aaa8c`. The changes between that revision
and the branch point `d5d2e6e` affected the desktop interface and packaging.
The CLI, solver and numerical comparison code were unchanged. Each pair
had identical input namelists. Metal used a copy of the corresponding CPU
plans. The input files passed the scan's SHA-256 manifest.

The two masters were indexed separately against every pattern in titanium
scan 852. Each run read 548 × 431 patterns, 120 × 120 pixels, 16 bits per
pixel, with the corresponding 20 kV master. All runs used bandwidth 113,
grid side 225, normalized correlation, double-precision pattern transforms,
portable double-precision refinement and 12 workers. Automatic batch size
selected 3 on CPU and 48 on Metal. The Metal search used 19 orders and a
75-column period for sixfold alpha, and 29 orders and all 225 columns for
fourfold beta.

The supplied Phase 7 CUDA files predate changes to scoring and convergence.
The current CPU results themselves exceed the comparison thresholds against
those files, including one additional indexed point in alpha and two in beta.
These comparisons measure agreement with the current CPU solver.

## Build checks

| Release configuration | CTest |
|---|---:|
| CPU | 23/23 |
| Metal CLI | 26/26 |
| Metal with desktop app | 26/26 |

Both Metal presets passed all 26 tests again with the fused search.
`TestMetal` also passed with Metal API and GPU validation enabled.

In the original validation, all 13 Python benchmark tests passed. The
locally staged application passed strict code-signature verification.
Its packaged CLI indexed the six-pattern example on Metal with default
settings. The local staging test omitted the optional master database.

The 12-pattern two-phase test completed 24 Metal searches and matched the
CPU for every saved rank. Separate unrefined and unnormalized runs completed
zero GPU searches and matched their CPU results. With GPU access blocked,
the CLI warned that no device was available and used FFTW successfully.

## How to reproduce the comparison

Build the [Metal preset](../../ReadMe.md#metal-indexing-on-macos). Set
`SCAN_ROOT` to the private scan directory and `CPU_ROOT` to the directory
containing the saved `full-alpha` and `full-beta` runs. Each CPU folder
in this example contains `result.h5`, `fftw.wisdom` and `input.nml`.
Run from the repository root with new output directories.

```sh
for phase in alpha beta; do
    cpu="$CPU_ROOT/full-$phase/cpu"
    out="build-validation/metal-validation/full-$phase"
    python3 -B scripts/benchmark.py "$SCAN_ROOT/$phase-113.nml" "$out" \
        --baseline "$cpu/result.h5" --wisdom "$cpu/fftw.wisdom" \
        --metal build-validation/metal-release/IndexEBSD || exit 1
    cmp "$cpu/input.nml" "$out/metal/input.nml" || exit 1
done
```

The runner copies the plans into each isolated FFTW cache. `host.json`
records hashes of the reference and input plans. In the `metal` directory,
`run.json` records the executable hash, stage timings and number of GPU
searches. `comparison.json` summarizes the errors across pixels. The runner requires
a completed Metal search for every pattern and phase. The comparator
checks phase and match status and uses limits of 0.01° for symmetry-aware
disorientation and 10⁻⁵ for absolute score and image quality differences.

## Scope

- The CLI and desktop app use the same indexing code. Normalized indexing
  with refinement and without pseudo-symmetry search is eligible. All
  phases must qualify. Each phase shares its tables and scratch space on
  an ordered Metal command queue. Each worker owns its inputs and results.
- Metal assembles the active Fourier orders and runs mixed-radix inverse
  transforms. It shortens the final X transform only if the normalization
  repeats over the same period. Each SIMD group keeps the two largest
  normalized samples from its part of a row pair. After reducing these
  candidates, Metal repeats nine paired X transforms to gather the 27
  samples around the winner. The CPU fits the peak and runs the existing
  double-precision Newton refinement. A relative gap of 10⁻⁵ or less
  between the best two samples triggers a complete double-precision FFTW
  search on nonblank input.
- Supported rotation grids have side lengths from 2 through 512 with
  prime factors drawn from 2, 3, 5, 7, 11 and 13. The kernels require
  32-lane SIMD groups. Unsupported inputs or devices, insufficient buffer
  space and failed GPU work use CPU indexing. `EMSPHINX_GPU_COMPUTE=0`
  forces the CPU. `EMSPHINX_GPU_SINGLE=0`, `EMSPHINX_GPU_PATTERNS=0`,
  `EMSPHINX_GPU_NORM_FAST=0` or `EMSPHINX_PRECOMP_FM=0` also bypass Metal.
- `TestMetal` compares the raw peak and its neighborhood with the CPU
  grid before refinement on eight configurations. These include padded
  transforms, both titanium grid shapes, and cases with and without a
  mirror plane. It also checks concurrent submissions, blanks and ties.
  Two additional cases use a constant correlation and known normalization
  factors to force peaks at the Euler poles. They check wrapping, the
  unpaired last row, a close call within a row pair and negative maxima.
  The CLI tests check GPU use, explicit CPU selection and a request for
  double-precision search.
