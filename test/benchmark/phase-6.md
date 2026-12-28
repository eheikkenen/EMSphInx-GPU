# Phase 6 GPU search and rotation grids on Linux

> **Historical benchmark.** These runs used [superseded titanium masters](README.md#historical-titanium-results). Use them only for comparisons within this report.

**Keep double precision and the default rotation grid.** The main
improvement was a reduction of about 1.57 GiB in peak host memory for
12 workers. Full-scan indexing time was similar to [phase 5](phase-5.md).
Faster grids and a single-precision GPU search both changed results.

## 6.1 Where GPU time goes

The first eight rows contain 4,384 patterns. Each Nsight Systems trace
used 12 workers and a batch of 48. Times below sum the durations of
individual CUDA operations in milliseconds. Concurrent streams overlap,
so the columns cannot be added to get elapsed time.

| Operation | Alpha before | Alpha after | Beta before | Beta after |
|---|---:|---:|---:|---:|
| Spectrum assembly | 378 | 373 | 485 | 457 |
| Inverse FFTs | 1,056 | 1,041 | 2,262 | 2,199 |
| Pairing rows | 145 | 143 | 403 | 395 |
| Peak search and neighborhood | 264 | 261 | 876 | 881 |
| Host to device | 73 | 73 | 79 | 78 |
| Device to host | 12 | 12 | 27 | 26 |
| Device active time, counting overlaps once | 1,350 | 1,345 | 2,886 | 2,818 |

On the previous build, device work covered 97% of the alpha worker
interval and 99% of beta. Workers spent a combined 6.48 s and 20.12 s
waiting in stream synchronization. Much of this wait coincided with FFT
work. Each trace reproduced its untraced result. Single short traces
identify where time is spent, with limited precision for small changes.

## 6.2 Rotation grid selection

For bandwidth `B`, the minimum side is `2B - 1`. The default chooses an
FFT-friendly size at least that large. For side `N` and rotational order
`f` about the master's Z axis, only `ceil(B / f)` orders are active. The
sampled function repeats after `N / gcd(N, f)` columns. The compact GPU
search checks that the normalization also repeats exactly.

At bandwidth 113 the default side is 225. Alpha has 19 active orders
and a 75-column period. Beta has 29 active orders and a 225-column
period. This accounts for much of the extra FFT and peak search work
for beta. The total number of crystal symmetry operators alone does
not predict the cost.

The [grid tuner](README.md#compare-rotation-grids) considers nearby
sizes with factors 2, 3, 5 and 7, up to 15% above the default. It
estimates transform work, tries the two cheapest alternatives and
includes the next power of two when in range. It ranks measured
throughput only for grids that pass the numerical checks.

| Side | Alpha period | Beta period | Alpha angles outside tolerance | Beta angles outside tolerance |
|---:|---:|---:|---:|---:|
| 225 | 75 | 225 | 0 | 0 |
| 240 | 40 | 60 | 36 | 1,838 |
| 252 | 42 | 63 | 40 | 1,626 |
| 256 | 128 | 64 | 31 | 1,670 |

Each count covers the same eight rows, comparing orientations where
both runs found a match. At sides 240, 252 and 256 the alpha match
status also changed at one, two and one pixels respectively. The tuner
kept 225 for both masters. All three alternatives failed during warm-up,
so none advanced to full-scan verification. In a separate single trial
at fixed batch size 48, beta reached 2,616 patterns/s at 256 and 1,516
at 225. The speed difference came with a large change in orientations.
Even with the same harmonic content, changing grid spacing can change
which peak seeds the Newton refinement.

### Coverage across crystal systems

We used the first 548 patterns at bandwidth 60, six workers, batch
size 18 and sides 120 and 125. Each row describes one setting tested.
Other point groups and axis settings can change the rotation order.

| Crystal system | Space group number | Z order | Period at side 120 | Master |
|---|---:|---:|---:|---|
| Triclinic | 1 | 1 | 120 | Synthetic |
| Monoclinic | 10 | 1 | 120 | Synthetic |
| Orthorhombic | 47 | 2 | 60 | Synthetic |
| Tetragonal | 75 | 4 | 30 | Synthetic |
| Trigonal | 143 | 3 | 40 | Synthetic |
| Hexagonal | 194 | 6 | 20 | Alpha titanium |
| Cubic | 229 | 4 | 30 | Beta titanium |

All seven default CPU runs matched the previous CPU results. All 14
CUDA runs agreed with the CPU at the same side within 0.000036° with
identical scores, phase IDs and image quality. Each crystal system
exceeded the comparison limits when changing from 120 to 125. The
synthetic masters exercise the symmetry code with modified harmonics.
Only the titanium cases used physical masters for the scan.

At bandwidth 113 we also compared CPU and GPU on the first 548 patterns
for both titanium masters at all four sides. The CPU path had left
padded columns untouched after a destructive FFTW inverse. It now
restores the zeros on every call. All eight same-grid comparisons
passed after this fix, with maximum angle difference below 0.000032°.

## 6.3 Spectrum assembly and peak search

The shared-memory CUDA path packs precomputed master coefficients once
per master. Adjacent threads now read adjacent active orders. At bandwidth
113 this cuts the double-complex device table from 22.0 MiB to 3.7 MiB
for alpha and 5.7 MiB for beta. The peak search assigns whole row pairs
to a block and preserves the original linear index for tie breaking.

Three randomized rounds per variant used the same eight rows, 12
workers, batch 48, side 225 and seed 61. All 24 outputs matched the
previous GPU build exactly.

| Cumulative variant | Alpha median patterns/s | Beta median patterns/s |
|---|---:|---:|
| Configurable side at its default | 3,123 | 1,541 |
| Packed master table | 3,172 | 1,551 |
| Revised peak search | 3,184 | 1,551 |
| Extra pinned input buffer, experiment only | 3,174 | 1,546 |

## 6.4 Batching and memory

Single trials with groups of one, two and four patterns respectively
gave 3,153, 3,166 and 3,151 patterns/s for alpha and 1,544, 1,526
and 1,525 for beta. We kept the existing automatic choices of two for
alpha and one for beta. Additional pinned staging did not help.

Grouped searches return just the peak and its neighborhood. Workers
now allocate full host correlation grids and spectra on demand for
scalar processing, explicit grid reads or CPU fallback. Peak process
resident memory from GNU time on 4,384 patterns fell from 2,309 to
700 MiB for alpha and from 2,298 to 689 MiB for beta. The CUDA build
with GPU correlation and cuFFT disabled matched both previous CPU
results on the first 548 patterns.

## 6.5 Single-precision GPU search

An isolated prototype converted the spectrum products and sums and
the three inverse FFT axes to FP32 for grouped searches. It retained
double precision for master preparation, pattern transforms, peak
normalization and Newton refinement. This experiment used the pinned
staging variant. It is separate from the [float pattern transform](phase-5.md#mixed-precision)
selected by `EMSPHINX_MIXED_SHT`. The prototype is excluded from the
distributed code.

| Full scan | Prototype time | Patterns/s | Largest angular change | Largest score change |
|---|---:|---:|---:|---:|
| Alpha | 41.655 s | 5,670.2 | 0.00003055° | 0.00003248 |
| Beta | 66.519 s | 3,550.7 | 0.92453° | 0.00046629 |

Both eight-row comparisons passed. Both full scans failed. Alpha
exceeded the score limit at (433, 258). Beta exceeded both score and
angle limits at (508, 339). Coordinates are zero-based. All phase IDs,
missing matches and image quality values agreed with double precision.
These are differences relative to the saved double result. Determining
which orientation is physically correct needs an independent reference.

## 6.6 Full scans and regression checks

The tests used Linux under WSL2, Release builds, the same 548 × 431
scan of 120 × 120 16-bit patterns and separate 20 kV titanium masters
as [phase 5](phase-5.md#reproduction). Both scans used bandwidth 113,
side 225, normalized correlation, Newton refinement, CPU backprojection,
12 workers and automatic batch size 48. The GPU handled spectrum
assembly and the inverse FFTs. Times exclude startup and output.

| Master | Phase 5 | Phase 6 before CPU padding fix | Final Phase 6 | Final patterns/s |
|---|---:|---:|---:|---:|
| Alpha | 72.086 s | 73.246 s | 73.222 s | 3,225.6 |
| Beta | 151.958 s | 152.017 s | 157.990 s | 1,495.0 |

Both Phase 6 builds matched the previous saved phase IDs, orientations,
scores and image quality values at all 236,188 pixels for each master.
The same one alpha pixel and two beta pixels remained unindexed.
The ANG files and both PNG maps matched byte for byte. Each full-scan
cell is one run. The final times were 1.6% and 4.0% longer than Phase 5.
The short-run throughput improvements did not carry over to the full
scans. The FP32 prototype was 1.76× and 2.38× as fast as the final
double build in these trials, with the accuracy failures above.

To repeat the double-precision checks, save a reference per master
with the [benchmark runner](README.md#run-an-experiment) and compare
the same scan selection on the new executable. Use the existing
0.01° symmetry-aware angle limit and 0.00001 absolute limits on
score and image quality. Phase and unindexed status must match.
The SHA-256 prefixes for the previous build, final build and isolated
prototype were `21d905a3cd97`, `d9c6b37642ac` and `6bec7e04fc2d`.

Both Linux builds included the CLI and wxWidgets GUI. All 21 CPU
tests, 25 CUDA-build tests and 10 Python tests passed on the final
runs. One CUDA FFT test failed intermittently during the earlier
checks. One failure reported a device-to-host copy error. The test
then passed 30 consecutive times. Repeating the suites concurrently
and alternating the previous and diagnostic FFT executables also
passed. The cause remains unresolved. Compute Sanitizer could not
instrument the executable in this environment. None of the full-scan
logs reported a CUDA fallback.
