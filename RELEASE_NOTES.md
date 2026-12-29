# EMSphInx 0.3.0-rc.1

This preview is an independent fork of [EMSphInx 0.2](https://github.com/EMsoft-org/EMSphInx).
It includes the EBSD desktop app and command-line tools.

## First scan

Copy the entire `example` folder somewhere writable. In EMSphInxEBSD,
choose **File > Open**, select the copy of `index.nml` and click **Start**.
Expect six matches on a 3 × 2 nickel map. For the command line, run
`IndexEBSD index.nml` from the copied folder. The first scan may take
longer while FFTW plans the transforms.

## What's changed

- The CPU selects portable, AVX2 or AVX-512 refinement according to the
  processor, operating system and build. Apple Silicon uses portable CPU
  refinement.
- NVIDIA CUDA accelerates indexing on Windows and Linux. Metal accelerates
  normalized searches with refinement on Apple Silicon. Both GPU backends
  check close search results in double precision. Refinement and final
  scoring use double precision.
- The wizard and `IndexEBSD --fit` fit a pattern center from a selection
  of patterns. Check the fit and its uncertainty before accepting it.
- The app and CLI report rotational sampling and warn about master
  symmetry and ambiguous orientations. Use `psymfile` to test additional
  rotations. The app allows copying the suggested rotations.
- Scan reporting separates unmatched patterns from errors that stop a run.
  Filename handling, cancellation and checks for conflicting input and
  output paths have been improved.

## Comparing results with earlier versions

Detector coordinates now account for pixel centers. Masking, peak refinement
near the poles and scoring at the reported orientation have changed. Recheck
the pattern center and keep old results separate when generating new
references. Small score changes can affect a close phase decision.

The beta titanium master used in early experiments did not reproduce the
expected cubic symmetry. The source archive identifies affected historical
benchmarks in `test/benchmark/README.md`.
The full database is temporarily excluded. Supply a validated master for
each phase, beam energy and sample geometry.

## Compatibility and limits

- Windows x64 builds are unsigned and require the Microsoft Visual C++ x64
  runtime. Windows may warn about or block a new executable. The CPU ZIP
  is portable. Extract the entire folder before opening `bin/EMSphInxEBSD.exe`.
- The CUDA editions require a supported NVIDIA GPU and compatible driver.
  Windows setup downloads and verifies the NVIDIA libraries on first
  installation. Ubuntu 24.04 obtains the runtime libraries through APT
  from multiverse. The CPU editions run without CUDA.
- Apple Silicon builds support CPU and Metal. Local builds use ad hoc
  signing and have not been notarized.
- The source archive includes installation details in `documentation/packaging.md`
  and C++ interface changes in `documentation/reference.md`.
- Benchmark timings depend on the scan, bandwidth, phase and hardware.
  Numerical agreement with a reference measures reproducibility. It does
  not establish the physical accuracy of a phase assignment.
