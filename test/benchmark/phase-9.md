# Phase 9.3 Windows and WSL2 indexing performance

> **Historical benchmark.** These runs used [superseded titanium masters](README.md#historical-titanium-results). Use them only for comparisons within this report.

**Native Windows processed 10.4% more alpha patterns per second than
WSL2** in a full scan on this workstation. Beta throughput was within
0.05%. The earlier 27% Windows slowdown for alpha disappeared after the
builds finished. The measurements give no reason to change platform
defaults or reduce precision.

## Full CUDA scans

Each entry covers one run of all 236,188 patterns with one master.
Throughput uses the indexer's timer, which excludes startup, FFT planning
and output. Percentages use WSL2 throughput as the denominator.

| Titanium, bandwidth 113 | WSL2 pat/s | Windows pat/s | Windows change | WSL2 index s | Windows index s |
|---|---:|---:|---:|---:|---:|
| Alpha | 3,365.9 | 3,717.1 | +10.4% | 70.171 | 63.541 |
| Beta | 1,586.7 | 1,587.5 | +0.05% | 148.851 | 148.781 |

All four results matched the saved Phase 7 HDF5 references. There
were zero phase or match-status changes, zero maximum symmetry-aware
disorientation and zero maximum absolute differences in score and
image quality. Both systems left the same one alpha pixel and two beta
pixels unindexed. The IPF and quality PNGs matched byte for byte.
The ANG exports matched after normalizing Windows line endings.

Median GPU utilization was 100% in all four runs. Median GPU clocks
were 2,790 MHz except for WSL2 beta at 2,775 MHz. These are device-wide
`nvidia-smi` samples every 0.5 seconds, excluding the first three and
last two seconds of each run. They cannot isolate kernel timings.

## Repeated regions

The values are medians of three runs after one warm-up per platform,
backend and master. Windows and WSL2 took turns going first. Each
region starts at the top left and spans the full width of 548 patterns.
The CPU figures describe one row and are unsuitable for estimating
a full-scan CPU to GPU speedup.

| Backend and master | Patterns | WSL2 pat/s | Windows pat/s | Windows change |
|---|---:|---:|---:|---:|
| CUDA alpha | 8,768 | 3,306.5 | 3,640.0 | +10.1% |
| CUDA beta | 8,768 | 1,583.4 | 1,578.7 | −0.3% |
| CPU alpha | 548 | 94.9 | 97.0 | +2.2% |
| CPU beta | 548 | 84.4 | 86.2 | +2.1% |

## Why the earlier result was misleading

The [Phase 7](phase-7.md) WSL2 runs reached 3,088.5 pat/s for alpha and
1,471.3 for beta. The first Windows validation reached 2,260.8 and
1,383.7 pat/s respectively. That comparison mixed different builds and
different system loads.

Two Windows builds of wxWidgets overlapped the original alpha run.
The estimated indexing interval ends at the write time of `run.json`
and spans the logged indexing duration. Within it the two build trees
recorded 1,443 object files. Even dropping five seconds at either end
leaves 1,360 files. Neither build wrote any of those objects during
the estimated beta interval.

CPU work continues during CUDA indexing. On Windows the time spent in
refinement fell from 3.02 to 1.36 ms per alpha pattern on the repeat.
Preprocessing, backprojection and the spherical harmonic transform
together fell from 1.11 to 0.48 ms per pattern. These are elapsed times
summed across workers and divided by pattern count. Workers overlap,
so the figures cannot be added to predict wall time. Competition for
CPU resources likely contributed to the original slowdown. The old
and new runs also differed in executable and FFTW plan history, so the
observations cannot isolate the exact cost of the concurrent builds.

## Checking the Linux builds

The WSL2 CUDA build linked an existing FFTW 3.3.7 library with AVX2.
The CMake option `EMSPHINX_FFTW_SIMD` only controls bundled FFTW
builds. To match Windows we relinked the same WSL2 objects with the
CPU preset's FFTW 3.3.7 library built without SIMD. We also verified
the saved Phase 7 executable's SHA-256 against its original run and
retested it with the same inputs. Both checks used the 16-row CUDA
region, one warm-up and three measured runs per master.

| WSL2 build | Median alpha pat/s | Median beta pat/s |
|---|---:|---:|
| Current CUDA with AVX2 FFTW | 3,306.5 | 1,583.4 |
| Current CUDA with SIMD disabled in FFTW | 3,300.0 | 1,571.2 |
| Phase 7 with Kokkos CUDA enabled (`9502eb6`) | 3,301.4 | 1,575.7 |

Both checks stayed within 0.8% of the current medians. All regional
comparisons reported zero differences in the measured fields. These
small samples cannot distinguish the performance of the two CUDA
toolchains from the effect of the operating system.

## Reproducing the comparison

1. Use the [platform validation guide](../../documentation/platform-validation.md)
   and verify the local Titanium files on each system. The UP2 scan,
   two 20 kV masters and both namelists matched by SHA-256 here.
2. Build Release on both systems. Windows used `1f4f0fc` and WSL2 used
   `e701454`, which adds documentation only. Both used double precision,
   native CUDA without Kokkos, and CPU backprojection. The Windows build
   used MSVC 19.44 and CUDA 13.1. WSL2 used GCC 12.4 and CUDA 12.0 for
   CUDA, and GCC 13.3 for the CPU executable. The machine and driver
   were shared. Compiler, cuFFT and runtime differences remain.
3. Run the two masters separately. Keep normalized correlation, Newton
   refinement, bandwidth 113, default side 225 and 12 workers. Set
   `batchsize` to 48 for CUDA or 3 for CPU in a working copy of each
   namelist beside the originals. Confirm active GPU correlation and
   two patterns per launch for alpha or one for beta in CUDA runs.
4. Use the [benchmark runner](README.md) in a fresh directory for each
   run. For the regional tests use `--roi 0 0 548 16` for CUDA or
   `--roi 0 0 548 1` for CPU. Each system used its own fixed FFTW
   plans per backend, seeded from its 12-pattern alpha check via the
   `wisdom` argument to `benchmark.benchmark`. Finish builds first,
   run one job at a time and keep data and output on native storage.
5. For the full CUDA scans omit `--roi` and compare against the matching
   `reference/alpha-113.h5` or `reference/beta-113.h5`. The regional
   tests used saved CPU results for the first row and the WSL2 CUDA
   warm-up for each 16-row region. Only compare runs with matching
   inputs, region and scientific settings.
