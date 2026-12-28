# Phase 3.4 GPU indexing baseline

> **Historical benchmark.** These runs used [superseded titanium masters](README.md#historical-titanium-results). Use them only for comparisons within this report.

**Start phase 3.5 with the separable inverse FFT.** At bandwidth 113, cuFFT
accounted for 82.3% of summed worker kernel duration. Spectrum assembly
accounted for 9.7%. Keep 12 workers and batch size 48 as the comparison
case for this workload.

## Method

The [profiling workflow](README.md#repeat-gpu-benchmarks) ran on Linux under
WSL2 with CUDA and Kokkos. The input was the first eight complete rows of a
548-column titanium scan, 4,384 patterns of 120 × 120 pixels each. All runs
used normalized correlation, refinement and CPU backprojection. Each case
had one excluded warm-up and five timed runs in randomized blocks with seed
34. The two CUDA builds used the same compiler, libraries and FFTW wisdom
per bandwidth. Timing excludes setup, output and Nsight tracing.

The current executable matches the SHA-256 of the final phase 3.3 benchmark
for `216cc69`. Its embedded version reflects the earlier CMake configuration.
The comparison executable was rebuilt from `9dc7f4b`. Keep hashes and the
local hardware metadata with the raw results when repeating the experiment.

## Throughput and device use

Rates are patterns per second. SD is the sample standard deviation. GPU use
is the median of the five run averages. Memory is the median sampled peak
across runs, including other activity on the device.

| Build | Bandwidth | Workers | Batch | Median | Mean | SD | GPU use | Peak MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Previous | 113 | 12 | 48 | 566.1 | 569.1 | 8.8 | 78.4% | 9,560 |
| Current | 113 | 12 | 48 | 558.6 | 560.0 | 13.3 | 77.0% | 8,508 |
| Current | 113 | 12 | 12 | 558.6 | 561.7 | 26.8 | 75.9% | 8,502 |
| Current | 113 | 6 | 48 | 440.9 | 439.9 | 9.6 | 64.2% | 7,228 |
| Current | 88 | 12 | 48 | 1,379.7 | 1,385.3 | 27.2 | 89.8% | 7,182 |

At matching settings the current build averaged **1.6% slower** by paired
round, ranging from 3.4% slower to 0.4% faster. Its median device peak was
1,052 MiB lower. Reducing the batch size doubled the throughput SD with
almost no change in median. Six workers reduced both utilization and
throughput. Changing bandwidth changes the scientific calculation.

The earlier full scans measured 538.5 and 565.3 patterns/s respectively,
while short paired runs put the newer build 4.7% behind. The new comparison
shows why a single run is a weak baseline. Even with fixed inputs, the
current primary case ranged from 546.9 to 576.5 patterns/s. These results
do not establish a repeatable speed gain or isolate the cause of the
earlier variation. Repeat the full scan for a release decision.

## Worker trace

A separate Nsight Systems run replayed the current 113/12/48 case and
matched the untraced output exactly. Worker stage counters attributed
95.0% of measured worker time to correlation, including refinement inside
that call. The trace isolated the 12 spectrum-producing workers and
excluded main-thread setup.

| Kernel group | Calls | Summed ms | Share of kernel time |
|---|---:|---:|---:|
| Complex FFT | 166,592 | 4,014.6 | 52.5% |
| Complex-to-real FFT | 4,384 | 2,279.5 | 29.8% |
| Spectrum assembly | 4,384 | 742.5 | 9.7% |
| Peak reductions | 8,768 | 596.8 | 7.8% |
| Neighborhood gather and map updates | 4,476 | 16.1 | 0.2% |

The worker API span was 7.954 s. GPU kernels, copies and memory fills
occupied 6.087 s after merging overlapping intervals. The workers issued
4,962 uploads totaling 1.31 GB and 116.7 ms, and 8,768 downloads totaling
1.02 MB and 17.3 ms. Clearing the spectrum wrote 401 GB across the run
and took 448.3 ms summed across streams. These durations can overlap.

The 4,384 stream synchronizations took 29.4 ms of host time and 1,196
device synchronizations took 190.1 ms. The 16-byte peak readbacks alone
accounted for 13.16 seconds summed across host threads and just 11.0 ms
of device transfer. The destination was pageable host memory. Earlier work
in each stream can delay the call. This distinction matters when estimating
the potential benefit of changing the readback.

## Numerical checks

All 30 GPU invocations matched the development CPU reference at their
respective bandwidths. Phase, correlation metric and IQ matched exactly.
The largest symmetry-aware orientation difference was 0.000024°.

A separate original-master comparison at bandwidth 113 failed the IQ limit
at zero-based pixel (426, 2). Both builds left that pixel unindexed. Master
`5383edd` stored 0.243190, equal to the preceding pixel's IQ, while both
development builds stored zero. The original batch loop reuses a result
whose IQ is only set on a successful match. The bandwidth 88 original
comparison passed. No pixels were excluded or tolerances relaxed.

## Experiments for phase 3.5

1. Batch the 38 complex FFT launches per pattern in the sixfold-symmetry
   path. Compare against the same settings and track temporary memory.
2. Test a single pinned result buffer for the peak and its neighborhood.
   Measure whether it overlaps useful work before claiming time saved.
3. Measure strategies for clearing only required padding and symmetry
   gaps. Check the uncached path, odd and even grids, and repeated plan use.
