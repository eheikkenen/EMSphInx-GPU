# Phases 4.1 and 4.2 indexing results

> **Historical benchmark.** These runs used [superseded titanium masters](README.md#historical-titanium-results). Use them only for comparisons within this report.

The [compiled CUDA backend](../../src/cuda) and [shared indexing runner](../../include/modality/ebsd/run.hpp)
preserved the full [Phase 3.7](phase-3.7.md) scan. The
[comparison tool](README.md#comparing-existing-results) reported zero phase,
symmetry-aware orientation, correlation score or image quality differences.
Both builds left one pixel unindexed at the same location. The ANG file and both PNG
maps were byte-for-byte identical.

| 236,188 patterns at bandwidth 113 | Phase 3.7 | Phase 4.2 |
|---|---:|---:|
| Indexing time | 72.608 s | 73.194 s |
| Patterns/s | 3,252.924 | 3,226.873 |
| Process time including setup and output | 88.3 s | 89.4 s |

This was one full scan per build. Throughput changed by −0.8%. The 548 × 431
titanium scan used 120 × 120 patterns, normalized correlation, CPU
backprojection, Newton refinement, 12 workers and automatic batch size 48.
The saved CUDA executable SHA-256 prefixes are `354baf25d893` and
`5042b473caf5`. Use the hashes to identify the builds because the embedded
revision strings predate the respective commits.

## Paired runs

The [profiling script](README.md#repeat-gpu-benchmarks) ran the first eight
rows (4,384 patterns) with 12 workers and batch size 48. Each bandwidth
used one shared FFTW wisdom file, a warm-up per build and five randomized
pairs with seed 34. Rates are medians. Percentage changes compare the two
runs within each pair.

| Bandwidth | 3.7 patterns/s | 4.2 patterns/s | Median change | Range |
|---|---:|---:|---:|---:|
| 113 | 3,043.1 | 3,081.5 | +0.67% | −1.20% to +1.94% |
| 88 | 3,959.6 | 3,974.6 | −0.01% | −1.97% to +0.80% |

All 24 runs, including warm-ups, matched their saved CPU references
exactly. Changes in throughput were small and varied in direction across
pairs. These measurements show no consistent speedup or slowdown.

## Regression checks

* All 19 CPU tests and 23 tests in the CUDA build passed, including forced
  FFTW fallback. A standalone C++17 translation unit instantiated the
  indexing interface with cuFFT support enabled without including CUDA headers.
* The [3.7 cases](phase-3.7.md#multiphase-indexing) covered masks, odd and
  padded grids, different symmetries, ties and multiple phases. All 28 rank
  comparisons against the saved 3.7 outputs matched exactly. Two CPU
  regions and eight runtime configurations also matched, including GPU
  backprojection, uneven batches and the FFTW fallback.
* On a virtual Linux display, both wxWidgets builds opened an EDAX
  namelist, started indexing, stopped without replacing an existing HDF5
  file, then restarted and completed. The CPU GUI matched the CPU CLI on
  2,192 selected pixels at bandwidth 60. The CUDA GUI logged active GPU
  correlation and matched the CPU reference on 4,384 selected pixels at
  bandwidth 113. Closing the CPU GUI mid-scan also preserved the file.
* The CPU GUI retained the EDAX pattern center, eight workers and a batch
  size of 48. The earlier GUI reset these settings on load. To check this
  with another scan, open the same namelist in both clients, give them
  separate output folders, and compare the HDF5 maps and stored settings.
* The scheduler tests cover partial batches, progress, cancellation, worker
  exceptions, callback exceptions, incomplete work and save failures.
  The Oxford reader test uses out-of-order records to check masked selection.

These checks used Linux under WSL2, one physical scan and additional
synthetic masters. GTK logged button sizing warnings at startup.
Experimental multiphase data, Windows and macOS remain untested here.
