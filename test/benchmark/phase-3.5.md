# Phase 3.5 indexing results

> **Historical benchmark.** These runs used [superseded titanium masters](README.md#historical-titanium-results). Use them only for comparisons within this report.

**The full scan indexed 2.45 times as many patterns per second** on
Linux under WSL2 with CUDA and Kokkos. Both runs used the same namelist
for a 548 × 431 titanium scan at bandwidth 113, with 120 × 120 patterns,
12 workers, automatic batch size 48, CPU backprojection, normalized
correlation and refinement.

| Full scan | Before | After |
|---|---:|---:|
| Indexing time | 417.844 s | 170.822 s |
| Patterns/s | 565.254 | 1,382.653 |
| Process time including setup and output | 435.3 s | 187.2 s |

The baseline is the saved CUDA executable and full result from
`216cc69` used for [phase 3.4](phase-3.4.md). The executable's embedded
revision predates that build. The baseline and optimized executable
SHA-256 prefixes are `d36b8c611e70` and `0939e7efb302` respectively.
The measurements describe one sixfold phase on one machine. Performance
depends on symmetry, grid size and the balance of CPU and GPU work.

## Paired benchmarks

The [profiling workflow](README.md#repeat-gpu-benchmarks) ran separately
for each bandwidth with `--previous`, `--roi 0 0 548 8`, 12 workers, batch
size 48 and seed 34. Both executables used the same CMake settings and
one FFTW wisdom file per bandwidth. After one warm-up per executable,
each of five rounds ran both builds in randomized order. The table gives
median patterns/s and the median of the sampled device memory peaks.
Memory includes other activity on the GPU.

| Bandwidth | Before | After | Before peak | After peak |
|---|---:|---:|---:|---:|
| 113 | 584.2 | 1,348.1 | 8,748 MiB | 8,714 MiB |
| 88 | 1,438.2 | 2,476.3 | 7,428 MiB | 7,232 MiB |

At bandwidth 113 the gain averaged 130.5% across pairs, ranging from
127.4% to 135.5%. At bandwidth 88 it averaged 74.4%, ranging from 71.9%
to 78.5%. All 24 outputs, including warm-ups, passed the comparisons
against the saved CPU regions. The figures exclude setup, output and
tracing.

## Numerical checks

The [comparison tool](README.md) checked all 236,188 pixels. Both full
outputs left the same one pixel unindexed. Phase, correlation metric
and IQ agreed exactly. The maximum symmetry-aware disorientation across
236,187 indexed points was 0.000024° against a 0.01° limit. Neither
the thresholds nor the scan mask changed. The [original upstream IQ
difference](phase-3.4.md#numerical-checks) remains a separate issue.

The optimized CPU results matched the saved CPU results at both
bandwidths on the first eight rows. The CUDA checks at bandwidth 113
also passed with batching disabled, host normalization, GPU
backprojection, uncached master products and the alternate cached
assembly kernel, each tested separately.

All 18 CPU tests, 21 CUDA tests and six profiling tests passed. The FFT
test checks every sample against the per-order inverse on odd and even
grids, changing the fold and reusing the plans. The Wigner test checks
the rows needed for values and derivatives against the dense table.
The Linux GUI built successfully. Interactive GUI behavior, Windows and
macOS were outside this validation run.

## What changed

The GPU spectrum kernels now put the active Fourier orders next to each
other. Two batched complex inverses transform the entire set. The final
real inverse needs only one period when the rotational fold and grid
length share a divisor. At bandwidth 113 the grid has 225 columns and
sixfold symmetry, so the inverse computes 75 columns and repeats them
three times. At bandwidth 88 the grid has 175 columns and uses the full
length. Both paths return the original grid dimensions.

The phase shares its Wigner table and normalized master coefficients
across workers. Each worker keeps its own stream, FFT plans and scratch
space. The peak index, peak value and 27 interpolation samples return
together in one transfer. CPU refinement builds only the Wigner rows
used by the phase and its derivatives. The normalization terms reuse
those rows when the angle and required orders match.

Set `EMSPHINX_GPU_BATCHED_FFT=0` to use the per-order inverse for a
comparison. This switch leaves the refinement and table sharing changes
in place. GPU assembly still requires `EMSPHINX_GPU_COMPUTE=1`. If the
batched plans cannot be created, the correlator can use the original
layout. The CPU path still uses FFTW in a CPU-only build.

## GPU trace

Separate Nsight Systems traces cover 4,384 patterns at bandwidth 113
with 12 workers. The [baseline trace](phase-3.4.md#worker-trace) and
the new trace exclude main-thread setup. Durations sum across streams
and can overlap.

| Worker activity | Before | After |
|---|---:|---:|
| Complex FFT kernel launches | 166,592 | 8,768 |
| Complex FFT kernel time | 4,014.6 ms | 655.6 ms |
| All kernel time | 7,649.6 ms | 3,245.6 ms |
| Spectrum clearing | 401.3 GB | 0 GB |
| Host to device | 1,311.5 MB | 895.9 MB |
| Device to host | 8,768 copies | 4,384 copies |
| Device to host payload | 1,017,088 bytes | 1,017,088 bytes |

The compact layout needs no clearing on this grid. Padded grids still
clear their compact buffer before assembly. The extra kernels to insert
missing orders and repeat the output rows took 109.3 and 253.0 ms.

The pinned readback moved much of the host wait from the copy call to
the stream synchronization. The workers still wait once per pattern.
The device transfers themselves took 22.4 ms in total, up from 17.3 ms.
These measurements do not establish a separate speed gain from pinning.

## Precision

A development build stored the precomputed master products as pairs of
32-bit floats on the GPU and promoted them to double for arithmetic.
It passed the two region comparisons. Its bandwidth 113 runs reached
1,291 and 1,280 patterns/s, versus 1,334 and 1,336 for double precision.
This small experiment gave no reason to keep a lower-precision path.
The implementation retains double precision throughout this calculation.
