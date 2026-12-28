# Phase 3.7 indexing results

> **Historical benchmark.** These runs used [superseded titanium masters](README.md#historical-titanium-results). Use them only for comparisons within this report.

**The full scan reached 3,253 patterns/s, a 45.6% throughput gain over
[Phase 3.6](phase-3.6.md).** The [comparison tool](README.md#comparing-existing-results)
reported zero differences in phase, symmetry-aware orientation, correlation
score and IQ. The two builds left the same one pixel unindexed. The ANG
file and both standalone PNG maps were byte-for-byte identical.

| 236,188 patterns at bandwidth 113 | Phase 3.6 | Phase 3.7 |
|---|---:|---:|
| Indexing time | 105.694 s | 72.608 s |
| Patterns/s | 2,234.637 | 3,252.924 |
| Process time including setup and output | 122.0 s | 88.3 s |

The full results are one run per build on the same Linux machine under
WSL2 with CUDA and Kokkos. The 548 × 431 titanium scan used 120 × 120
patterns, sixfold symmetry, normalized correlation, CPU backprojection and
Newton refinement, 12 workers and automatic batch size 48. The saved
executable SHA-256 prefixes are `94b3f8576094` and `354baf25d893`. Both
builds have older embedded revision strings.

## Paired benchmarks

The [profiling workflow](README.md#repeat-gpu-benchmarks) ran both builds
on the first eight rows (4,384 patterns) with 12 workers and batch size
48. Each bandwidth used one shared FFTW wisdom file, a warm-up per build
and five rounds in randomized order with seed 34. Rates are medians.
Gains are the percentage change within each pair of runs.

| Bandwidth | 3.6 patterns/s | 3.7 patterns/s | Median gain | Range of gains |
|---|---:|---:|---:|---:|
| 113 | 2,075.5 | 2,988.0 | 47.6% | 41.3–52.9% |
| 88 | 2,411.5 | 3,634.1 | 52.1% | 49.4–59.8% |

The median sampled peak GPU memory fell from 8,775 to 7,228 MiB at
bandwidth 113 and from 7,387 to 6,898 MiB at bandwidth 88. These samples
include other GPU activity. All 24 outputs, including warm-ups, matched
the saved CPU regions exactly in the comparison tool.

## GPU work and memory

Each worker writes its own pixels directly to the host orientation maps.
This removes the duplicate device maps, staging arrays, launch lock and
per-batch device fences. The GUI still receives live IPF updates. Saved
HDF5 images now use the data from their own match rank. An empty rank
gets a black quality image.

Each worker allocates the spectrum for its active Fourier orders and FFT
dimensions. The three packed transforms run in order on one stream, so
they can share a workspace sized for the largest transform. The general
inverse allocates its larger buffers and plans on demand.

For odd transform lengths, two real rows within one pattern share one
complex inverse. The input combines their Hermitian spectra as A + iB.
The peak reduction reads the real and imaginary components as separate
rows, skips padding and retains the full-grid index for breaking ties.
Even lengths continue to use the real inverse.

For a master with equatorial mirror symmetry, four real dot products
supply both complex sums. When the active orders fit a warp, the spectrum
kernel lets different warps process neighboring rows at the same time.

### GPU trace

Separate Nsight Systems replays covered the same eight rows at bandwidth
113. Both matched their untraced outputs. The measurements exclude
main-thread setup. Kernel times sum over streams, while active time
counts overlapping GPU intervals once.

| Indexing worker activity | Phase 3.6 | Phase 3.7 |
|---|---:|---:|
| Device-wide synchronization calls | 1,196 | 0 |
| Stream synchronization calls | 2,192 | 2,192 |
| Host-to-device copies | 2,818 | 2,240 |
| Device-to-host copies | 2,192 | 2,192 |
| Kernel launches | 22,012 | 17,536 |
| Spectrum assembly | 685.8 ms | 377.6 ms |
| Total kernel time | 2,356.9 ms | 1,843.9 ms |
| GPU active time | 1,936.9 ms | 1,356.9 ms |

An intermediate build with only the map changes eliminated all 1,196
device-wide waits, 552 host-to-device copies and 92 map kernels. Workers
spent more time waiting on their own streams. The paired timings measure
the combined effect of all changes.

## Multiphase indexing

The worker computes each pattern's spherical harmonics once. Eligible
normalized phases use the smallest supported group size and submit work
on separate streams. The CPU refines the previous group and ranks each
pattern's matches in descending score order. Equal scores retain master
file order. If any phase cannot use this path, the worker indexes the
group individually. A failed submission or readback drains pending
streams before retrying. Use `EMSPHINX_GPU_PATTERNS=0` for the individual
path.

The namelist reader now preserves spaces inside every quoted master
filename. The comparison tool accepts `--scan 2` and additional ranks
to verify secondary matches independently.

For a two-phase benchmark, the original titanium master and a synthetic
sixfold master competed on the first 1,644 patterns at bandwidth 88.
With eight workers and batch size 31, median throughput rose from
1,190.2 to 1,893.7 patterns/s. The median gain across three randomized
pairs was 55.7% (47.4–59.9%). All three saved ranks matched the CPU
reference exactly in all eight runs, including warm-ups.

Thirteen cases covered one-, two-, three-, four- and sixfold symmetry,
odd and padded grids, two and three phases, equal scores, masks and
refinement on and off. All 28 rank comparisons passed. The maximum
disorientation was 0.0000351° against a 0.01° limit. Phase,
score and IQ matched the CPU references. In three multiphase cases,
the saved XC and IQ images matched the values rescaled from each rank's
data byte for byte. Secondary IPF images differed from the first rank.

These tests use one real scan with additional synthetic masters. Early
lower-symmetry fixtures retained extra symmetry from the source spectrum,
so equivalent peaks could appear 180° apart even with the 3.6 builds.
The final cases break that extra symmetry. Validation on an experimental
multiphase scan remains open.

## Interpolation and compatibility

An interpolation-only comparison exposed three mixed terms that lacked
a squared factor in the reported peak score. The solver already used the
correct powers in its derivatives. Both backends now evaluate the score
with the same powers, and a regression test checks the value against a
known polynomial and its reflection. **With refinement disabled, scores
can change relative to 3.6**, which can also affect close phase rankings.
The refined full scan above uses the Newton score.

## Linux validation

All 18 CPU tests, 21 CUDA tests and seven profiling tests passed. Both
fresh CPU runs matched the saved bandwidth 88 and 113 regions exactly.
The Linux GUI built successfully. Interactive GUI use, Windows and
macOS remain untested.

The bandwidth 113 region also passed with automatic worker and batch
settings, one pattern per launch, four patterns with an uneven final
group, GPU backprojection, host normalization, the individual path,
the original inverse, uncached master terms and the alternate spectrum
kernel.

## GPU refinement experiment

A local development build ran the sixfold double-precision Newton solver
on the GPU after collecting each worker's interpolated angles and spectra.
It used pinned staging and a separate stream per worker. The comparison
build used the same paired FFT implementation and overlapped CPU refinement.
This experiment preceded the final mirror and spectrum kernel changes.

| Worker batch size | GPU refinement, patterns/s | CPU refinement, patterns/s |
|---|---:|---:|
| 48 | 2,196.6 | 2,499.5 |
| 96 | 2,182.6 | 2,531.6 |
| 192 | 2,017.9 | 2,471.9 |

These are single exploratory runs on the first 4,384 patterns at bandwidth
113 with 12 workers. They include copies, scheduling and competition with
correlation for GPU time. One pattern per run used the CPU fallback. All
six outputs passed the CPU comparison. The production path keeps CPU
refinement.
