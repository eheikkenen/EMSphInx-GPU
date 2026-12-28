# Phases 4.3–4.5 · Titanium indexing on Linux

> **Historical benchmark.** These runs used [superseded titanium masters](README.md#historical-titanium-results). Use them only for comparisons within this report.

Two-phase indexing assigned **235,628 pixels to alpha Ti and 560 to beta Ti**
across a 548 × 431 experimental scan. Every pixel had a top match. The
[comparison tool](README.md#comparing-existing-results) found zero differences
in the saved phase IDs, symmetry-aware orientations, correlation scores or
image quality between the original and updated CUDA runs. The ANG file and
both PNG maps were byte-identical.

## What the phase assignments mean

The 560 beta matches are 0.237% of sampled pixels. This scan has no
independent reference phase map. The assignments establish reproducibility
under the selected geometry and masters. They cannot establish the physical
beta volume fraction or the accuracy of an individual identification.

| HDF5 phase ID | Master | Space group | Top matches | Runner-up matches |
|---|---|---:|---:|---:|
| 0 | Alpha Ti, A3 | 194 | 235,628 | 559 |
| 1 | [Beta Ti, A2](https://github.com/EMsoft-org/SHTdatabase/blob/master/EBSD/Cubic/Ti%20%28beta-Titanium%29%20%5BA2%5D/Ti%20%28beta-Titanium%29%20%5BA2%5D%20%7B20kV%7D.sht) | 229 | 560 | 235,626 |
| 255 | Unindexed | | 0 | 3 |

Phase IDs follow the order of the masters in this scan. The existing SHT
reader leaves the material name blank in the exported headers. Use the
master list and symmetry to identify each phase. The extra third result
slot is empty throughout.

* Counting only edge-sharing neighbors gives 131 beta groups. The two
  largest contain 73 and 66 pixels. There are 63 isolated beta pixels.
* Of the 559 beta assignments with an alpha runner-up, the median
  beta-minus-alpha correlation score was 0.07739. For 52 pixels the
  difference was below 0.01. These gaps describe the separation of the
  two scores. They have no calibrated probability interpretation.
* The alpha-only run left one pixel unindexed. At that location beta was
  the only available match. In the two-phase run, selecting the alpha
  result at either rank reproduced the entire alpha-only map, including
  the missing match.

## Validation method

Both masters have a beam energy of 20 kV, a 70° sample tilt and harmonic
bandwidth 384. The beta SHT file matched the EMsoft database Git blob
`371d697bdd5ba8b3f630760c437449b7c750b16a`. The scan used 120 × 120
UP2 patterns at 0.2 µm spacing, the existing EDAX geometry, bandwidth 113,
normalized correlation and Newton refinement. The Linux runs used WSL2,
12 workers and the same saved FFTW plans. CUDA correlation and cuFFT
were active. Backprojection ran on the CPU.

For the CPU check, pack every beta match and 3,536 randomly sampled alpha
matches from the original GPU result in scan order into a 64 × 64 UP2 file.
Selection used Python `random.Random(45).sample` on the sorted alpha indices.
Map each packed result back to its original scan index before comparing.
The CPU check covers 4,096 patterns and deliberately overrepresents beta.

The first comparison found 19 top-ranked orientation and score differences
and one second-ranked difference. Phase assignments agreed. The CPU peak
interpolator shifted a row and column across all slices when a neighborhood
crossed a pole of the Euler grid. Correcting the reflected slice fixed all
20 differences. The regression test covers both poles on odd and even grids.
No comparison thresholds changed.

After the fix the CPU and GPU results agreed at all ranks on the sample.
Reversing the two CUDA masters and remapping the IDs to their original
order also produced zero differences.

## Timings

| Full scan | Indexing time | Patterns/s | Process time |
|---|---:|---:|---:|
| Two phases, [4.2](phase-4.2.md) | 236.676 s | 997.939 | 240.5 s |
| Two phases, 4.5 first run | 415.730 s | 568.128 | 418.6 s |
| Two phases, 4.5 final build | 243.613 s | 969.522 | 246.1 s |
| Alpha only, 4.5 final build | 74.992 s | 3,149.494 | 76.3 s |

The first 4.5 run overlapped some build and test work. The final build also
includes the legacy UP header and namelist path checks. Its full scan ran
after the suites finished. The compiled CUDA kernels were byte-identical
across builds. The executable hashes in the local run records identify the
binaries, since the configured revision strings predate the commits.

Three additional pairs used the same 4,096-pattern file, batch size 48
and identical FFTW plans. Each run started a new process. All six matched
the CPU reference at every rank.

| Run order | 4.2 patterns/s | 4.5 patterns/s |
|---|---:|---:|
| 4.2 then 4.5 | 549.300 | 543.437 |
| 4.5 then 4.2 | 950.921 | 977.086 |
| 4.2 then 4.5 | 970.561 | 963.960 |
| Median | 950.921 | 963.960 |

Both executables showed substantial variation between runs. The small
difference in paired medians provides no evidence of a consistent speedup
or regression. The cause of the variation remains open.

## Deferred work on multiphase performance

Prioritize single-phase indexing because the usual workflow runs each
master separately. On this scan, joint alpha and beta indexing took
3.25 times as long as alpha alone (243.613 s versus 74.992 s). Beta
alone was not timed, so the cost of two separate runs is still unknown.

If joint indexing becomes a priority, profile GPU batch sizes and time
spent refining each phase. The first GPU launch processed two patterns
with alpha alone and one with both masters. That observation alone cannot
explain the timing gap. Any experiment that skips refinement for some
candidates should check both ranks against the fully refined reference,
especially where the phase scores are close.

## Other checks

* **Saving results.** Missing folders, duplicate outputs, directories used
  as files, read-only destinations and unsupported vendor formats failed
  before indexing. Forced write limits during ANG, CTF and HDF5 export
  preserved previous outputs and left no staging folders. The
  [save guarantees and memory costs](../../documentation/reference.md#saving-results) apply.
* **Builds.** The Linux Release builds passed all 21 CPU and 25 CUDA tests
  plus seven Python profiling tests. A source archive with Git disabled
  built against local SHTfile, FFTW and HDF5 sources and passed six selected
  tests. Windows and macOS still need verification.
* **Readers.** Synthetic contiguous and chunked HDF5 inputs preserved
  unsigned 8-bit, unsigned 16-bit and float pixels. UP tests cover the
  legacy header, invalid offsets and incomplete batches.
* **Desktop.** In isolated GTK sessions the CPU and CUDA applications
  loaded a namelist, stopped without replacing the previous result,
  restarted and saved. The 2,192-pattern CPU and 4,384-pattern CUDA runs
  matched their references. The CUDA GUI also matched the 4,096-pattern
  two-phase CPU sample. No GTK sizing warnings appeared.

Raw patterns, master files, full maps and machine-specific logs stay in
local storage outside version control.
