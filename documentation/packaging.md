# Desktop packaging plan

The goal for phase 10.4 is to run a scan on a machine without a compiler,
CMake or a source checkout. Start with a CPU package for each platform.
Offer a separate CUDA package on Linux and Windows so a missing NVIDIA
library cannot prevent the CPU application from starting.
See the [redistribution review](redistribution.md) before sharing binaries.

## Proposed first packages

| Target | Format | What to check on a clean machine |
|---|---|---|
| Windows x64 | ZIP | Extract to a user folder, verify the Microsoft C++ runtime and launch from Explorer. Check cuFFT and CUDA runtime discovery for the GPU edition. |
| Linux x86-64 | Ubuntu 24.04 DEB | Install one variant through APT. Check desktop launch and indexing with the system libraries. |
| Apple Silicon | DMG with the arm64 app | Drag the app to Applications and launch it from Finder. Check the icon, menus, file access and cancellation. Keep the CLI tools accessible separately. |

The desktop build installs `EMSphInxEBSD` and seven command-line tools.
The CPU-only CLI build omits the desktop application. Static wxWidgets
builds should leave headers and development libraries out of the package.
Include the applicable license files, third-party notices, basic usage
instructions and a small reproducible example. Keep private scans, local
settings, build logs and machine-specific FFTW plans out of the package.

## What CPack does today

After a [native build and test](platform-validation.md), stage the files
in a fresh directory. For example, use the following for the CPU desktop
build from the repository root.

```sh
cmake --install build-validation/gui-release --config Release --prefix build-validation/stage/cpu
cpack --config build-validation/gui-release/CPackConfig.cmake -C Release -B build-validation/packages/cpu
```

Use `cuda-gui-release` with separate staging and package directories for
CUDA. CPack currently selects ZIP on Windows, DragNDrop on macOS and
RPM, DEB or TGZ on Linux according to the available tools. Use `-G DEB`
on the packaging host to explicitly choose DEB. The current filename
can be identical for different backends.

## Ubuntu 24.04 desktop packages

Build with the distribution's wxWidgets and a clean library search path.
This lets CPack's `dpkg-shlibdeps` identify package owners. A private
wxWidgets directory on `LD_LIBRARY_PATH` previously allowed a local launch
while leaving wxWidgets out of the DEB dependencies.

The following commands use the normal build prerequisites and the
Ubuntu wxWidgets development package. Run them in the repository root.

```sh
sudo apt install libwxgtk3.2-dev dpkg-dev
unset LD_LIBRARY_PATH
preset=gui-release
out="$PWD/build-validation/packages/$preset"
cmake --preset "$preset" -DEMSPHINX_BUILD_wxWidgets=OFF -DwxWidgets_CONFIG_EXECUTABLE=/usr/bin/wx-config
cmake --build --preset "$preset" --parallel
ctest --preset "$preset"
cpack --config "build-validation/$preset/CPackConfig.cmake" -G DEB -C Release -B "$out"
python3 scripts/check_ubuntu_deb.py "$out"/*.deb
```

For the GPU build use `preset=cuda-gui-release` and repeat from the
`out` assignment with a compatible CUDA toolchain. The validation build
used Ubuntu's CUDA 12.0 packages, GCC 12 and
`'-DCMAKE_CUDA_ARCHITECTURES=75;80-real;86-real;89-real;90-real'`.
Review the targets when changing toolchains.

The [checker](../scripts/check_ubuntu_deb.py) runs `ldd` on trusted local
builds, looks up the library owners and checks that an APT simulation
with an empty installed-package list would select them. Run it on the
build distribution. It needs no root access and installs nothing.
It cannot verify the GPU driver, runtime-loaded plugins or GUI behavior.

| Build | Runtime packages selected on Ubuntu 24.04 x86-64 |
|---|---|
| Both desktop variants | `libwxbase3.2-1t64` and `libwxgtk3.2-1t64` pull in GTK, `libnotify4` and `libpcre2-32-0`. |
| CUDA only | `libcudart12` and `libcufft11` from Ubuntu's multiverse repository. A supported NVIDIA GPU and driver are needed for acceleration. |

Install one local file with `sudo apt install ./filename.deb` to resolve
the dependencies. Both variants use the package name `emsphinx` and
install to the same paths. Start the CPU GUI with `EMSphInxEBSD`.
For GPU correlation run
`EMSPHINX_GPU_COMPUTE=1 EMSPHINX_USE_CUFFT=1 EMSphInxEBSD`.

The builds at `d108f77` passed 22 CPU and 27 CUDA tests. In an isolated
library directory for each variant, all eight executables resolved their
dependencies. Both GUIs opened and closed on a virtual X11 display.
Both packaged CLIs matched the 12-pattern alpha and beta titanium
references exactly at bandwidth 113. The CUDA runs used the WSL2 host
driver and reported GPU correlation. An installation on a fresh physical
machine remains a separate release check.

## Release checks to add

1. Set a release version, maintainer and build revision. Include the
   platform, architecture and CPU or CUDA variant in each filename.
   Retain revision information when building from a source archive.
2. Check the file list and runtime libraries. Document which dependencies
   ship in the package and which the user installs. Provide a way to
   select GPU correlation from the desktop without setting environment
   variables. Verify that a CUDA scan actually used the GPU.
3. Install or unpack on a clean system with ordinary user permissions.
   Run the same six-pattern example through the CLI and GUI, compare
   results to the fixed reference, and test cancellation and relaunch.
   Exercise paths with spaces and non-ASCII characters.
4. Before public distribution, plan Windows code signing and macOS
   signing and notarization, verify the final downloads and publish
   checksums. Test upgrades and removal without losing user settings.
