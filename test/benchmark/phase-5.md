# Phase 5 single-phase indexing on Linux

> **Historical benchmark.** These runs used [superseded titanium masters](README.md#historical-titanium-results). Use them only for comparisons within this report.

**Keep double precision for indexing.** Faster CPU transforms and refinement
reduced the work per pattern. With 12 workers the GPU already stayed busy,
so indexing time changed by less than 0.3% in either direction.

## Full scans

Each run indexed all 236,188 patterns against **one** 20 kV titanium master
from the [previous experiment](phase-4.5.md). Alpha and beta are separate
searches of the same scan. A beta-only result is the best fit to the beta
master even where alpha would fit better. These comparisons measure changes
in the software. They cannot establish the true phase or orientation.

| Master | Previous time | Updated time | Previous patterns/s | Updated patterns/s |
|---|---:|---:|---:|---:|
| Alpha, A3 | 72.260 s | 72.086 s | 3,268.6 | 3,276.5 |
| Beta, A2 | 151.722 s | 151.958 s | 1,556.7 | 1,554.3 |

Both updated double-precision runs matched every saved phase ID,
symmetry-aware orientation, normalized score and image quality value.
Alpha left the same one pixel unindexed and beta left the same two.
Each ANG file and both PNG maps matched their respective baseline byte
for byte. The intermediate build with only the refinement changes also
matched the HDF5 measurements for both full scans.

## CPU work

The Newton calculation reuses the angle factors for each order and
combines the contributions of symmetric orders. The two normalization
integrals now share one traversal of the Wigner coefficients. Pattern
processing finds the intensity limits in a single pass and handles
constant input before computing the scale.

The forward spherical harmonic transform (SHT) caches the associated
Legendre values for repeated use. Workers share this table and the
read-only ring FFT plans. Each worker has its own input and output arrays.
The table takes about 2.85 MiB at bandwidth 113 in double precision.
Above 16 MiB the transform computes the values on demand.

| Summed worker seconds | Alpha before | Alpha after | Beta before | Beta after |
|---|---:|---:|---:|---:|
| Pattern processing | 19.63 | 14.44 | 20.23 | 15.22 |
| Backprojection | 36.57 | 36.38 | 38.51 | 38.70 |
| SHT | 110.05 | 62.11 | 121.71 | 80.81 |
| Refinement | 437.02 | 361.96 | 670.71 | 563.83 |
| Correlation including waits | 260.59 | 386.66 | 966.21 | 1,121.92 |

These counters sum elapsed time across 12 workers running concurrently.
They include scheduling and GPU waits. The increase in correlation time
is consistent with workers reaching the synchronization point earlier.
The table cannot measure GPU kernel duration independently.

For a CPU-only check, the first 548 patterns with 12 workers and batch
size 3 matched the previous CPU outputs exactly for each master. Alpha
took 5.484 s before and 5.516 s after. Beta took 6.182 s before and
6.157 s after. The SHT counter increased on these short CPU-only runs
even though it decreased on the full CUDA runs. There is no measured
overall CPU-only speedup here.

## Workload tuning

The automatic batch size for normalized single-phase indexing now respects
the active GPU group size. For example, a 35-pattern batch at two patterns
per launch previously used 18 groups with one unused slot. A batch of 34
fills 17 groups. Explicit batch sizes still take precedence. Automatic
worker counts also stay within the number of available batches.

The [tuner](README.md#tune-the-worker-count-and-batch-size) searches a
wider range of worker counts. Its default allows a 1% margin below peak
median throughput to save threads and device memory. Tune each master
separately since their symmetry changes the cost of the search.

On the first eight alpha rows (4,384 patterns), one warm-up per case
preceded three rounds in randomized order with seed 34. The probe,
warm-ups and measured runs all matched the saved branch CPU results
exactly across 37 comparisons.

| CPU workers feeding CUDA | Batch 18, median patterns/s | Batch 36, median patterns/s |
|---:|---:|---:|
| 4 | 2,279.6 | 2,340.0 |
| 8 | 3,144.3 | 3,188.4 |
| 12 | 3,190.7 | 3,094.1 |
| 16 | 3,146.3 | 3,135.4 |

At four workers and batch 18, the previous build reached a median
1,822.7 patterns/s. Throughput rose by 9.5%, 26.9% and 25.1% in the
three paired runs. This gain applies to the worker-limited alpha case.
It did not carry over to the full scans with 12 workers. Short runs
were variable, including a 2,188.7 patterns/s sample at 16 workers and
batch 36. All timed runs are included.

The tuner selected eight workers and batch 36, within 0.1% of the fastest
median on that region. **The full alpha scan took 72.509 s with eight
workers** (3,257.3 patterns/s), just 0.423 s longer than with 12. The
HDF5 measurements matched exactly and the ANG and PNG files were
byte-identical. The tuned namelist is a separate output. The input
namelist and the program's default worker budget are unchanged.

On a separate 16-row region, automatic selection
chose batch 34 and an explicit batch of 35 was preserved. Both outputs
matched the previous build. Automatic selection used just one worker
when the batch covered all the input records needed for a small mask.

## Mixed precision

The experimental path converts the backprojected pattern to float, runs
the forward SHT in float and widens the coefficients back to double.
Master preparation, CUDA correlation, cuFFT and Newton refinement remain
in double precision. Both tests used the same executable, with the
reported pattern SHT precision verified in each log.

| Master | Double | Mixed | Mixed patterns/s | Angles over 0.01° | Largest angle | Scores over 0.00001 |
|---|---:|---:|---:|---:|---:|---:|
| Alpha | 72.086 s | 71.439 s | 3,306.1 | 1 | 0.499° | 2 |
| Beta | 151.958 s | 150.143 s | 1,573.1 | 7 | 59.843° | 16 |

Float reduced the summed SHT time by 30% for alpha and 42% for beta.
Elapsed indexing time fell by only 0.9% and 1.2%, respectively. **Both
mixed runs failed the existing regression limits.** The comparison uses
the smallest rotation allowed by the crystal symmetry and excludes
missing matches from the angle calculation.

- Two distinct alpha pixels failed. The largest angular difference was
  at zero-based (140, 12). Both runs left the same pixel unindexed and
  all image quality values matched.
- Sixteen distinct beta pixels failed. Four angular differences exceeded
  10°, with the largest at (315, 384). At (140, 384) the mixed run lost a
  match, increasing the unindexed count from two to three. Its score and
  image quality changed from 0.210585 and 0.206138 to zero. That pixel
  accounts for the single phase-ID and image-quality failures.

Small average differences conceal these individual changes. The results
apply to the float pattern SHT on this dataset. They leave the effect of
changing precision in the GPU correlation itself open.

## Regression tests

The Linux CPU and CUDA builds included the CLI and wxWidgets GUI.
All 21 CPU tests, 25 CUDA-build tests and eight Python benchmark tests
passed. The cases cover the three refinement angles and Hessian, paired
normalization, cached and uncached transforms, flat patterns, batch
alignment and CPU fallback. A double-only CPU build also correctly
reported its precision and the runner rejected a mixed benchmark on it.

An extra check against upstream `5383edd` on the first eight alpha rows
reproduced the [known upstream IQ discrepancy](phase-3.4.md#numerical-checks)
at the unindexed pixel (426, 2). The phase, score and indexed angles
matched. The tuning comparison uses the saved development CPU output
for that region, with all pixels and tolerances unchanged.

## Reproduction

Use the [benchmark runner](README.md#run-an-experiment) with one master
per namelist, first saving a reference from the previous build. Repeat
with the updated build in double precision and then add `--mixed-sht`
to compare the experimental path to the updated double output. Keep
the comparison limits at 0.01° and 0.00001 for score and image quality.
The phase ID and missing-match status must agree exactly.

The main full-scan comparisons used Linux under WSL2, Release builds,
EDAX geometry, a 548 × 431
scan of 120 × 120 16-bit UP2 patterns, ten histogram tiles per axis,
bandwidth 113, normalized correlation and Newton refinement. CUDA
correlation and cuFFT were active with CPU backprojection, 12 workers
and automatic batch size 48. The first GPU group held two patterns for
alpha and one for beta. Each mode used the same saved double FFTW plans.
The executable SHA-256 prefixes were `0c8c157cf250` for the previous
build and `21d905a3cd97` for the updated build. The embedded Git strings
predate the respective source commits.

Times exclude startup and output. Each full-scan cell is a single run.
Some CPU builds and tests overlapped the timing runs. Small differences
can reflect background load and are insufficient evidence of a speedup.
