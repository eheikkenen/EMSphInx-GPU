# Desktop packaging plan

The goal for phase 10.4 is to run a scan on a machine without a compiler,
CMake or a source checkout. Start with a CPU package for each platform.
Offer a separate CUDA package on Linux and Windows so a missing NVIDIA
library cannot prevent the CPU application from starting.

## Proposed first packages

| Target | Format | What to check on a clean machine |
|---|---|---|
| Windows x64 | ZIP | Extract to a user folder, verify the Microsoft C++ runtime and launch from Explorer. Check cuFFT and CUDA runtime discovery for the GPU edition. |
| Linux x86-64 | DEB for a specified Ubuntu release | Install through the package manager. Check wxWidgets and GTK dependencies and the minimum system library versions. Test CUDA separately. |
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

Successful archive creation alone does not verify runtime dependencies.
For example, a Linux build using a private wxWidgets installation ran
with a custom library path. Exposing that path to CPack produced a DEB
whose dependency list omitted wxWidgets. Build the DEB with distribution
packages and compare `dpkg-deb -f <package.deb> Depends` with the shared
libraries used by the installed programs.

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
