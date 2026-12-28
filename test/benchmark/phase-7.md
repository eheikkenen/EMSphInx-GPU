# Phase 7 bandwidth and double-precision GPU indexing

> **Historical benchmark.** These runs used [superseded titanium masters](README.md#historical-titanium-results). Use them only for comparisons within this report.

**Bandwidth 120 was faster than 113 on both titanium searches.** The
largest relative gain was for beta. The bandwidth change also moved
some orientations and changed which patterns produced matches. Keep
the original settings for a reproducible scan. Include 120 when testing
whether a higher bandwidth helps a new scan.

## 7.1 Bandwidth sweep

Small prime factors help FFT performance. The default side is the first
FFT-friendly size found at or above `2 * bw - 1`. For a full cubic grid
of side N, FFT work grows roughly as N³ log N. The CUDA search can skip
inactive Fourier orders and repeated samples. For rotational order f
about Z the discrete period is `N / gcd(N, f)`, provided that the
normalization repeats too. The cost of the rest of the indexing
pipeline also changes with bandwidth.

At 113 the minimum side 225 already factors into small primes. Beta
still needs all 225 columns. At 120 the minimum is 239, which pads to
240. Fourfold beta needs 60 columns and sixfold alpha needs 40. At
112, beta benefits from side 224 while alpha needs more columns than
at 113. The [grid-only experiment](phase-6.md#62-rotation-grid-selection)
kept bandwidth fixed. Here the harmonic content changes as well.

The table uses the previous double-precision CUDA build to isolate
bandwidth from code changes. Rates are median patterns per second.
Angles are median symmetry-aware differences from the corresponding
bandwidth 160 output on the same pixels. They measure agreement with
a higher-bandwidth fit. Establishing absolute accuracy would require
an independent orientation reference.

| BW | Side | Period α / β | α pat/s | β pat/s | α angle | β angle |
|---:|---:|---:|---:|---:|---:|---:|
| 53 | 105 | 35 / 105 | 16,973 | 11,481 | 0.949° | 36.583° |
| 60 | 120 | 20 / 30 | 14,398 | 13,406 | 0.685° | 36.862° |
| 63 | 125 | 125 / 125 | 10,290 | 9,813 | 0.577° | 32.118° |
| 68 | 135 | 45 / 135 | 12,586 | 7,916 | 0.546° | 34.790° |
| 74 | 147 | 49 / 147 | 9,368 | 4,402 | 0.449° | 30.620° |
| 88 | 175 | 175 / 175 | 3,646 | 3,283 | 0.309° | 0.860° |
| 95 | 189 | 63 / 189 | 5,220 | 2,630 | 0.265° | 0.747° |
| 100 | 200 | 100 / 50 | 3,588 | 3,432 | 0.241° | 0.883° |
| 112 | 224 | 112 / 56 | 2,038 | 2,773 | 0.182° | 0.788° |
| 113 | 225 | 75 / 225 | 2,855 | 1,415 | 0.176° | 0.479° |
| 114 | 231 | 77 / 231 | 2,467 | 1,020 | 0.176° | 0.484° |
| 120 | 240 | 40 / 60 | 2,989 | 1,966 | 0.150° | 0.541° |
| 123 | 245 | 245 / 245 | 1,103 | 991 | 0.140° | 0.371° |
| 128 | 256 | 128 / 64 | 1,715 | 1,689 | 0.115° | 0.437° |
| 144 | 288 | 48 / 72 | 1,740 | 1,030 | 0.059° | 0.357° |
| 150 | 300 | 50 / 75 | 1,300 | 849 | 0.042° | 0.327° |
| 158 | 315 | 105 / 315 | 996 | 472 | 0.033° | 0.230° |
| 160 | 320 | 160 / 80 | 752 | 635 | reference | reference |

The first four rows contain 2,192 patterns. Each master and bandwidth
had its own warm-up and three measured runs in randomized order
(seed 71), with 12 workers and batch 48. Every timed result matched
its warm-up exactly. The fastest cases took under 0.2 s, so small
differences there are sensitive to timing noise.

## 7.2 Changes in orientation and score

On the four-row sample, the alpha median score rose from 0.627 at 53
to 0.747 at 95 and then fell to 0.670 at 160. Median alpha orientation
differences from 160 generally declined with increasing bandwidth.
Comparing scores across bandwidths alone can therefore be misleading.

For the full scan we indexed all 236,188 patterns independently with
each master at both 113 and 120. The following comparisons use only
pixels indexed at both bandwidths for angles. Scores are medians of
normalized correlation among indexed points. They do not estimate
the probability of a correct match.

| Full scan, 113 to 120 | Alpha | Beta |
|---|---:|---:|
| Median score at 113 / 120 | 0.713 / 0.708 | 0.286 / 0.279 |
| Missing at 113 / 120 | 1 / 6 | 2 / 17 |
| Changed match status | 7 | 19 |
| Comparable orientations | 236,181 | 236,169 |
| Median angular change | 0.052° | 0.331° |
| 95th percentile change | 0.127° | 59.905° |
| Changes above 1° | 2,235 (0.95%) | 66,218 (28.04%) |
| Changes above 10° | 1,864 | 57,580 |

Of the 2,235 alpha changes above 1°, 2,089 fell in the lowest quarter
of 113 scores. Large changes occurred across the scan. From top to
bottom, the four horizontal bands contained 480, 676, 563 and 516
alpha changes above 1°. The beta counts were 16,810, 16,603, 15,416
and 17,389. The bands covered 108, 108, 108 and 107 rows respectively.

A single-master search fits that master at every pixel, including
where another phase would fit much better. At 113, beta outscored
alpha at 559 pixels with comparable beta orientations. Only one
changed by more than 1° at 120. Of those 559 pixels, 523 also favored
beta at 120. This comparison of two independent runs is a diagnostic.
It cannot establish the true beta fraction.

## 7.3 Double-precision FFTs

For odd periods the CUDA backend already combines two real rows into
one complex inverse. The updated Y transform stores adjacent active
orders together, so neighboring threads can read them when pairing
rows. The final inverse runs in place in the output buffer. In the
beta case at 113 this reduces the requested spectrum buffer by about
21 MiB per grouped worker. The grid, order selection, normalization,
peak tie breaking and refinement remain unchanged.

Two alternatives were slower on the same 2,192-pattern sample. One
combined the first two axes into a full 2D transform. The other used a
real inverse for odd periods. At bandwidth 113 their beta trial rates
were 1,265 and 1,052 patterns/s, respectively, alongside 1,397 before
and 1,452 with the revised Y layout. Only the revised layout was
retained. The trials screened candidates before the paired runs.

## 7.4 GPU memory traffic

The shared CUDA kernel now writes padding while constructing the
packed spectrum. This avoids clearing the entire array and then
overwriting its interior. Grouped transforms assign a warp to each
row and iterate over active orders when necessary. Other layouts
retain their explicit initialization.

Three paired rounds on the same four rows compared Phase 6 with the
combined changes at each bandwidth. The two builds ran in randomized
order (seed 73). All 36 results matched their same-bandwidth reference
exactly. The following figures are median patterns per second.

| BW | Alpha before | Alpha after | Beta before | Beta after |
|---:|---:|---:|---:|---:|
| 113 | 2,816 | 2,886 | 1,406 | 1,436 |
| 120 | 2,977 | 3,123 | 1,946 | 2,057 |
| 144 | 1,715 | 1,744 | 1,046 | 1,049 |

The most consistent gain was at 120. For beta at 144 the three
paired throughput changes ranged from −4.5% to +1.2%.

## 7.5 CUDA reliability

The [intermittent device-to-host copy failure](phase-6.md#66-full-scans-and-regression-checks)
has no confirmed cause. GPU readbacks now report the CUDA error name,
description, operation, grid side and byte count. A failed transfer
or completion wait drains and disables the affected plan. A new test
rejects a null read destination after launching a transform, checks
resource cleanup, then verifies that a different input on the same
object returns the correct FFTW result.

The CLI now distinguishes selected patterns from records traversed.
In an offset region at row 202, 12 selected patterns required reading
110,708 records. Throughput already used the selected count.

## 7.6 Full scans and validation

Each row uses one full scan per build. Times cover indexing only.
The last column is peak host resident memory for the Phase 7 process.

| Master | BW | Phase 6 | Phase 7 | Phase 7 pat/s | Host MiB |
|---|---:|---:|---:|---:|---:|
| Alpha | 113 | 73.222 s | 76.474 s | 3,088 | 700 |
| Alpha | 120 | 70.999 s | 68.557 s | 3,445 | 796 |
| Beta | 113 | 157.990 s | 160.534 s | 1,471 | 689 |
| Beta | 120 | 115.744 s | 105.222 s | 2,245 | 797 |

At 113 the new build took 4.4% longer for alpha and 1.6% longer for
beta than the saved [Phase 6 runs](phase-6.md#66-full-scans-and-regression-checks).
At 120 it took 3.4% less time for alpha and 9.1% less for beta.
Some measurements overlapped CPU build work. The short paired runs
and these single full runs give limited evidence for small gains.

**Changing bandwidth on the Phase 7 build** from 113 to 120 cut
indexing time by 10.4% for alpha and 34.5% for beta. Those savings
include the effect of automatic batching. They come with the
orientation and match changes in section 7.2.

**Keeping bandwidth fixed** gave identical phase IDs, missing matches,
orientations, scores and image quality for both masters on both grids
across builds. ANG output and both PNG maps were byte-identical. All
36 sample comparisons across the 18 bandwidths matched too. The same
held for all seven [crystal system checks](phase-6.md#coverage-across-crystal-systems)
on sides 120 and 125. Five of those systems use synthetic coefficients.

To reproduce, use the [benchmark runner](README.md#run-an-experiment)
with the [Phase 5 scan settings](phase-5.md#reproduction). Index the
548 × 431 scan of 120 × 120 16-bit patterns separately with each
20 kV titanium master. Set `bw` to 113 or 120, `nthread` to 12 and
`batchsize` to 0. Keep the default grid, normalized correlation,
Newton refinement, double precision, CPU pattern transforms and GPU
correlation with cuFFT. At 113, batches of 48 used GPU groups of two
for alpha and one for beta. At 120, batches of 38 used groups of two
for both. Save a reference per master and bandwidth. Use the existing
0.01° angle and 0.00001 absolute score and image quality limits.
The 1° threshold above only describes differences across bandwidths.

The full runs used Linux under WSL2 and Release builds with executable
SHA-256 prefixes `d9c6b37642ac` and `4888259697f6`. The CLI count
and template edits followed the timed build. Both CPU and CUDA builds
included the CLI and wxWidgets GUI. All 21 CPU, 25 CUDA-build and
10 Python tests passed. The CUDA FFT test passed 50 consecutive runs.
The earlier intermittent readback failure did not recur. No full
scan reported a fallback.
