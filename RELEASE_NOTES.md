# EMSphInx 0.3.0-rc.1

This preview is an independent development of [EMSphInx 0.2](https://github.com/EMsoft-org/EMSphInx).
It includes the EBSD desktop app and command-line tools. Start with the
[six-pattern nickel example](ReadMe.md#try-the-example) before indexing
experimental data.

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
expected cubic symmetry. See the [historical benchmark notes](test/benchmark/README.md#historical-titanium-results).
The full database is temporarily excluded. Supply a validated master for
each phase, beam energy and sample geometry.

## Compatibility and limits

- The [package guide](documentation/packaging.md) lists desktop prerequisites,
  separate GPU packages and how to verify the example. These are test builds.
  Windows packages are unsigned. macOS test images use local ad hoc signing.
- The CUDA installer downloads NVIDIA libraries separately. Public distribution
  of prelinked CUDA binaries remains [under review](documentation/redistribution.md).
  The source supports local CUDA builds.
- See the [C++ interface changes](documentation/reference.md#running-a-scan-from-c)
  before updating applications that schedule their own indexing work.
- Benchmark timings depend on the scan, bandwidth, phase and hardware.
  Numerical agreement with a reference measures reproducibility. It does
  not establish the physical accuracy of a phase assignment.
