# Phase 3.6 indexing results

> **Historical benchmark.** These runs used [superseded titanium masters](README.md#historical-titanium-results). Use them only for comparisons within this report.

**Indexing took 65.1 seconds less on the 236,188-pattern scan.** Throughput
increased by 61.6% over [phase 3.5](phase-3.5.md). The comparison reported
zero differences in phase, symmetry-aware orientation, correlation metric
and image quality. Both runs left the same one pixel unindexed.

| Full scan | Phase 3.5 | Phase 3.6 |
|---|---:|---:|
| Indexing time | 170.822 s | 105.694 s |
| Patterns/s | 1,382.653 | 2,234.637 |
| Wall time including setup and output | 187.2 s | 122.0 s |

Both runs used the same 548 × 431 titanium scan on Linux under WSL2 with
CUDA and Kokkos. The namelist specified 120 × 120 patterns, bandwidth 113,
12 workers, automatic batch size (48), normalized correlation and
refinement. Backprojection ran on the CPU. These are single full runs on
one machine and one sixfold phase. The saved executables have SHA-256
prefixes `0939e7efb302` and `94b3f8576094`. Their embedded Git revisions
predate the builds.

## Paired benchmarks

The [profiling workflow](README.md#repeat-gpu-benchmarks) compared the
same two executables on the first eight rows (4,384 patterns). Each
bandwidth used 12 workers, batch size 48 and one FFTW wisdom file. After
a warm-up per build, each of five rounds ran both builds in randomized
order with seed 34. Rates are medians. The gain is the average percentage
change within each pair.

| Bandwidth | 3.5 patterns/s | 3.6 patterns/s | Mean gain | Range of gains |
|---|---:|---:|---:|---:|
| 113 | 1,327.3 | 2,161.9 | 62.7% | 60.5–65.1% |
| 88 | 2,513.6 | 2,619.1 | 4.6% | 3.7–5.8% |

At bandwidth 113 the median sampled memory peak rose from 8,458 to
8,654 MiB. At bandwidth 88 it stayed at 6,977 MiB. The samples include
other activity on the device. All 24 outputs including warm-ups matched
the saved CPU regions exactly in the comparison tool. Both new CPU runs
matched those regions too. The limits remain 0.01° disorientation and
10⁻⁵ absolute error for metric and IQ. The [upstream IQ
difference](phase-3.4.md#numerical-checks) remains a separate issue.

## Additional checks

All 18 CPU tests, 21 CUDA tests and seven profiling tests passed. The
new tests check derivatives against finite differences, compare batched
and individual refinement across symmetries, and verify tied maxima and
all 27 samples around the peak on odd and even grids. The Linux GUI
built successfully. Interactive GUI use, Windows and macOS remain untested.

Region comparisons passed with automatic settings, one and four patterns
per launch, an uneven final group, GPU backprojection, host normalization,
alternate spectrum kernels and the pipeline disabled. Forcing two patterns
per launch at bandwidth 88 also passed. The original per-order inverse
differed by at most 0.000024° at bandwidth 113. A separate run with
refinement disabled matched the corresponding unrefined 3.5 result.

## What changed

Each worker keeps two groups of spherical harmonic coefficients. Once it
submits one group to its CUDA stream, it refines the previous group on
the CPU and prepares the next inputs. Each group shares one spectrum
assembly launch, a set of cuFFT transforms and a single peak readback.
Only the valid patterns of a partial final group contribute results.

The peak search uses a block reduction followed by a second reduction
that also gathers the 27 interpolation samples. It retains full-grid
indices so equal values select the first maximum. The search uses a
shorter period only when the normalization repeats exactly. For bandwidth
113 with sixfold symmetry, it reads 75 of 225 columns. At bandwidth 88
it reads all 175 columns. The default uses two patterns per launch when
both sets of transforms fit the original buffers and one otherwise.

This path applies to double-precision, normalized, single-phase indexing
with rotational symmetry, cached master terms and the shared-memory
assembly kernel. Multiphase, pseudosymmetry and refinement-only work
continue through the individual path. Set `EMSPHINX_GPU_PATTERNS=0` to
disable pipelining or request `1`, `2` or `4` patterns per launch.

CPU refinement now computes the first derivative from successive degrees
in the same Wigner row and the second derivative from the Wigner
differential equation. This avoids generating neighboring rows for
derivatives. Both CPU and GPU indexing use the revised solver. Profiling
reports refinement separately on the pipelined path. The correlation
counter covers submission, exposed wait time and interpolation, so it
excludes device work that overlaps host calculations.

## GPU trace

Separate Nsight Systems runs replayed the same region at bandwidth 113
with 12 workers and batch size 48. Both matched the untraced results.
The measurements cover indexing workers and exclude main-thread setup.

| Worker activity | Phase 3.5 | Phase 3.6 |
|---|---:|---:|
| Spectrum assembly launches | 4,384 | 2,192 |
| Complex FFT launches | 8,768 | 4,384 |
| Repeating output columns | 267.3 ms | 0 ms |
| Peak reduction and neighborhood gather | 676.2 ms | 206.7 ms |
| Total kernel time | 3,333.9 ms | 2,356.9 ms |
| Device-to-host copies | 4,384 | 2,192 |
| Device-to-host bytes | 1,017,088 | 1,017,088 |
| Stream synchronization calls | 4,384 | 2,192 |
| Time in stream synchronization | 11,495 ms | 3,255 ms |
| Time in device-wide synchronization | 258 ms | 1,693 ms |
| GPU active time, overlapping intervals merged | 2,464 ms | 1,937 ms |

Kernel times sum over streams. Synchronization times sum over workers
and include waits for prior work. The increase in device-wide wait
time warrants investigation before adding more streams. The untraced
paired runs above measure the actual throughput change.

## Worker and batch tuning

The [tuner](README.md#tune-the-worker-count-and-batch-size) probed 16
workers and a batch size of 18 on the eight-row region at bandwidth 113.
It tried 8, 12 and 16 workers at batch sizes 18 and 36, with three timed
rounds. All 25 comparisons passed, including the probe and warm-ups.
The highest median was 2,140.4 patterns/s with 12 workers and a batch
size of 36. All three worker counts at size 36 were within 1% of that
rate. The full scan kept the original settings. Tuning used a development
build before the even-grid boundary correction, on an odd grid.

## GPU refinement experiment

A standalone CUDA experiment replayed 1,024 sets of pattern coefficients
and interpolated angles from the bandwidth 113 scan. One block of 256
threads per orientation computed derivatives, Newton updates and the
normalization in double precision. The largest sum of absolute Euler
angle differences from the CPU was 5.5 × 10⁻¹³ degrees. The maximum
absolute score difference was 6.7 × 10⁻¹⁴. All sampled solves converged.

| Orientations per launch | GPU microseconds per orientation |
|---:|---:|
| 2 | 2,325 |
| 4 | 1,236 |
| 16 | 356 |
| 64 | 92 |
| 1,024 | 39 |

These timings cover sequential launches on one stream with resident
inputs. They exclude transfers, gathering patterns across workers and
competition with the FFTs. Small launches cost more per pattern than
the entire indexing pipeline. The production path keeps refinement on
the CPU. A future experiment could queue orientations across workers
and measure the effect on end-to-end throughput and memory use.
