![EMSphInx logo](icons/sphinx.png)

# EMSphInx

EMSphInx uses spherical harmonics to index diffraction patterns, including
EBSD, TKD, ECP and X-ray Laue patterns. This independent development fork
of [EMsoft-org/EMSphInx](https://github.com/EMsoft-org/EMSphInx) focuses
on EBSD indexing, desktop usability and CPU and GPU performance.

The [0.3.0 release candidate](RELEASE_NOTES.md) includes a desktop app,
command-line tools and a six-pattern nickel example. Choose the CPU build
for general use or the CUDA build for a supported NVIDIA GPU. Apple
Silicon builds also support Metal. See the [package guide](documentation/packaging.md)
for installation and the [desktop guide](documentation/emsphinxebsd.rst)
for scan setup.

## Try the example

1. Copy the entire `example` folder from a desktop package to a writable location.
2. Open `index.nml` in **EMSphInxEBSD** using **File > Open**, then click
   **Start**. For the command line, run `IndexEBSD index.nml` from the copy.
3. Check the 3 × 2 map and the HDF5, ANG and PNG files beside the namelist.
   The first run may take longer while FFTW plans the transforms.

For your own patterns, choose **File > Wizard** and add validated `.sht`
files for each expected phase and beam energy. The [full master database](documentation/packaging.md#master-pattern-database)
is temporarily omitted pending corrected masters. SHT format 1.1 needs
EMSphInx 0.2 or later.

## Build from source

Use CMake 3.21 or newer and a C++17 compiler. From the repository root,
build and test the CPU tools with

```sh
cmake --preset cpu-release
cmake --build --preset cpu-release --parallel
ctest --preset cpu-release
```

Choose one preset throughout. CMake fetches the default dependencies on
first configuration. The desktop presets also build wxWidgets by default.

| Platform | Command line | Desktop and command line |
|---|---|---|
| Linux, Windows x64, Apple Silicon | `cpu-release` | `gui-release` |
| Linux and Windows with the NVIDIA CUDA toolkit | `cuda-release` | `cuda-gui-release` |
| Apple Silicon with Metal | `metal-release` | `metal-gui-release` |

- [Native dependencies and platform checks](documentation/platform-validation.md)
- [Build options, C++ migration and runtime settings](documentation/reference.md)
- [Benchmarks and numerical comparisons](test/benchmark/README.md)

## Indexing tools

Run a tool without arguments for usage. `IndexEBSD --fit input.nml` fits
the [pattern center](documentation/emsphinxebsd.rst#camera-calibration).
`MasterXcorr` predicts pseudosymmetry. The desktop app and `IndexEBSD`
warn about [pseudosymmetry](documentation/emsphinxebsd.rst#pseudosymmetry)
and can test additional rotations supplied in a file.

Build the local manual with
`python -m sphinx -M html documentation documentation/_build -W`.
Open `documentation/_build/html/index.html`.

## Credit and support

If you use EMSphInx in research, please cite the corresponding papers.

* [EBSD Indexing](https://doi.org/10.1016/j.ultramic.2019.112841)
* [Pseudo-symmetry Prediction](https://doi.org/10.1107/S1600576719011233)

The *EMSphInx* code was developed with support from an ONR Vannevar Bush Faculty Fellowship grant, N00014-­16-­1-­2821. The central indexing algorithm is covered by a provisional patent application.

## License

See the [GPL version 2 text](license.txt) and the license notice in each
source file. Many EMSphInx files permit version 2 or later. The bundled
[miniz code](include/miniz/LICENSE) uses the MIT license. See the
[redistribution notes](documentation/redistribution.md) for the licenses
and sources of the libraries used by each build.
