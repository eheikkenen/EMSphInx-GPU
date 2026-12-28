# Metal indexing on Apple Silicon

> **Earlier validation.** These results describe the revisions listed below. The detector geometry has since changed. See [baseline guidance](README.md#historical-titanium-results).

Both full titanium scans passed the existing CPU comparison limits.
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
784 pat/s. Builds and tests also ran during part of both fused full scans.
Repeat them on an otherwise idle machine before relying on the rates.

Every pattern completed a Metal search. Both builds produced identical
stored phase, Euler angle, score and image quality values at every pixel.
They also made the same number of double-precision rechecks. The CPU
comparison errors were unchanged. The fused CLI had SHA-256 prefix
`825c0b2df90d` in both Release presets.

### Even rotation grids

Two-fold axes normal to z put an exact copy of every rotation on grids
with an even number of points per side. Both titanium phases have these
axes. Up to `1001969`, Metal answered each of these ties with a complete
FFTW search. It now compares the two points directly. These trials indexed
the same 1,096 patterns at bandwidth 128, which uses a side of 256, with
12 workers on battery power.

| Master | CPU pat/s | Metal before | Metal after | Complete searches before | After |
|---|---:|---:|---:|---:|---:|
| Alpha | 80 | 77 | 669 | 1,096 | 0 |
| Beta | 70 | 64 | 554 | 1,096 | 0 |

The new results passed the CPU comparison limits. The largest
disorientation was 3.5 × 10⁻⁵° and no score changed. A copy can have
different Euler angles from the CPU result but describes the same
orientation. Bandwidths with odd grids rarely have ties. Three trials per
build on 2,192 patterns, in alternating order, averaged these rates:

| Bandwidth | Alpha before | Alpha after | Beta before | Beta after |
|---:|---:|---:|---:|---:|
| 113 | 1,225 | 1,268 | 825 | 832 |
| 123 | 808 | 809 | 676 | 680 |

These short trials show that the close-call handling adds no measurable
cost. They do not predict sustained rates on a hot machine.

Both full scans at bandwidth 113 were repeated with this version to check
the results, not the speed. Their errors matched the tables on this page
and their ANG and PNG files still matched the CPU files byte for byte. The
132 alpha and 212 beta close calls no longer needed a complete search.

At bandwidth 384, which uses a side of 770, 24 patterns per master passed
the same comparison. The largest disorientation was 1.9 × 10⁻⁵° and no
score changed. Metal used 12 workers and peaked at 14.5 GiB. The CPU runs
had a 15 GB limit, used two workers and peaked at 14.1 GiB. Planning the
FFTs took most of the first run. Later runs reuse the saved plans.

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

The two masters were indexed separately against every pattern in the titanium
scan. Each run read 548 × 431 patterns, 120 × 120 pixels, 16 bits per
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

Build the [Metal preset](../../documentation/reference.md#metal-indexing-on-macos). Set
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
  with refinement is eligible. Pseudosymmetry checks (`psymfile`) can use the
  same path but haven't been tested on Metal. All
  phases must qualify. Each phase shares its tables and scratch space on
  an ordered Metal command queue. Each worker owns its inputs and results.
- Metal assembles the active Fourier orders and runs mixed-radix inverse
  transforms. It shortens the final X transform only if the normalization
  repeats over the same period. Each SIMD group keeps the two largest
  normalized samples from its part of a row pair. After reducing these
  candidates, Metal repeats nine paired X transforms to gather the 27
  samples around the winner. The CPU fits the peak and runs the existing
  double-precision Newton refinement.
- If the best two samples are within a relative gap of 10⁻⁵, Metal also
  lists every grid point that close to the maximum. It uses the margin,
  the limit of 16 points and the treatment of the Euler poles from the
  CUDA search. Both backends then share the code that compares the points
  in double precision. Exact ties go to the first grid point. Longer lists
  need a complete FFTW search. The workers take turns to run these and
  release the grids afterwards.
- Supported rotation grids have side lengths from 2 through 770 with
  prime factors drawn from 2, 3, 5, 7, 11 and 13. This covers the default
  grids for bandwidths up to 384. The kernels require 32-lane SIMD groups.
  Unsupported inputs or devices, insufficient buffer space and failed GPU
  work use CPU indexing. `EMSPHINX_GPU_COMPUTE=0` forces the CPU.
  `EMSPHINX_GPU_SINGLE=0`, `EMSPHINX_GPU_PATTERNS=0`,
  `EMSPHINX_GPU_NORM_FAST=0` or `EMSPHINX_PRECOMP_FM=0` also bypass Metal.
- `TestMetal` compares the raw peak and its neighborhood with the CPU
  grid before refinement on eight configurations. These include padded
  transforms, both titanium grid shapes, and cases with and without a
  mirror plane. It also checks concurrent submissions, blanks and ties.
  Four additional cases use a constant correlation and known normalization
  factors to force peaks at the Euler poles on grids with 105 and 525
  points per side. They check wrapping, the unpaired last row and negative
  maxima. Further cases place known close calls on even and odd grids, and
  check masters with two-fold axes normal to z.
  The CLI tests check GPU use, explicit CPU selection and a request for
  double-precision search.
