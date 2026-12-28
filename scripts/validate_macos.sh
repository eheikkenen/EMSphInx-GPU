#!/bin/bash
# Build and check the two Apple Silicon desktop packages from a checkout or source kit.
# Compatible with the system Bash on macOS.
set -euo pipefail

if [[ $(uname -s) != Darwin || $(uname -m) != arm64 ]]; then
    echo "Run this check from a native arm64 terminal on an Apple Silicon Mac." >&2
    exit 1
fi
version=${1:?Supply the release version, e.g. 0.3.0-rc.1}
root=$(cd "$(dirname "$0")/.." && pwd)
cd "$root"
for command in cmake ctest cpack python3 xcrun hdiutil ditto codesign shasum; do
    command -v "$command" >/dev/null
done
xcrun --find clang++
mkdir -p build-validation
work=$(mktemp -d "$root/build-validation/mac-release-XXXXXX")
echo "Builds, tests and disk images will be in $work"
exec > >(tee "$work/validation.log") 2>&1
mkdir "$work/mounted" "$work/cache"
export EMSPHINX_FFTW_CACHE_DIR="$work/cache"
unset EMSPHINX_GPU_COMPUTE EMSPHINX_GPU_PATTERNS EMSPHINX_GPU_SINGLE EMSPHINX_GPU_NORM_FAST
unset EMSPHINX_PRECOMP_FM EMSPHINX_MEMORY_GB EMSPHINX_GRID_SIDE EMSPHINX_REFINE_CPU
options=(-DCMAKE_OSX_ARCHITECTURES=arm64 "-DEMSPHINX_RELEASE_VERSION=$version" -DEMSPHINX_BUNDLE_MASTERS=OFF)
if [[ -d offline-sources ]]; then
    (cd offline-sources && shasum -a 256 -c ../packaging/dependency-sources.sha256)
    src="$work/deps"
    mkdir "$src"
    for archive in SHTfile-e49ad6b.tar.gz fftw-3.3.7.tar.gz hdf5-1.8.23.tar.gz wxWidgets-3.2.12.tar.bz2; do
        tar -xf "offline-sources/$archive" -C "$src"
    done
    options+=("-DEMSPHINX_FFTW_SOURCE_DIR=$src/fftw-3.3.7"
             "-DEMSPHINX_HDF5_SOURCE_DIR=$src/hdf5-hdf5-1_8_23"
             "-DFETCHCONTENT_SOURCE_DIR_WXWIDGETS=$src/wxWidgets-3.2.12"
             "-DFETCHCONTENT_SOURCE_DIR_SHTFILE=$src/SHTfile-e49ad6b"
             -DFETCHCONTENT_FULLY_DISCONNECTED=ON)
else
    echo "CMake will fetch the default dependencies, including wxWidgets."
fi

attached=no
detach() {
    if [[ "$attached" = yes ]]; then
        hdiutil detach "$work/mounted"
        attached=no
    fi
}
trap detach EXIT
python3 -B test/benchmark/test_profile.py
for backend in CPU Metal; do
    preset=gui-release
    if [[ "$backend" = Metal ]]; then preset=metal-gui-release; fi
    out="$work/$backend"
    build="$out/build"
    cmake --preset "$preset" -B "$build" -G "Unix Makefiles" "${options[@]}"
    cmake --build "$build" --config Release --parallel 4
    ctest --test-dir "$build" -C Release --no-tests=error --output-on-failure --output-junit "$out/tests.xml"
    cpack --config "$build/CPackConfig.cmake" -G DragNDrop -C Release -B "$out"
    (cd "$out" && shasum -a 256 -c ./*.dmg.sha256)
    hdiutil verify "$out"/*.dmg
    hdiutil attach -readonly -nobrowse -noautoopen -mountpoint "$work/mounted" "$out"/*.dmg
    attached=yes
    python3 -B scripts/check_desktop.py "$work/mounted" --backend "$backend" --compare "$build/test/compare_ebsd"
    app="$out/EMSphInxEBSD.app"
    ditto "$work/mounted/EMSphInxEBSD.app" "$app"
    ditto "$work/mounted/example" "$out/example"
    xcrun lipo "$work/mounted/bin/IndexEBSD" -verify_arch arm64
    detach
    xcrun lipo "$app/Contents/MacOS/EMSphInxEBSD" -verify_arch arm64
    plutil -lint "$app/Contents/Info.plist"
    codesign --verify --strict "$app"
done
echo "Automated checks passed. In each folder, open the app and run example/index.nml."
echo "Return both DMGs, their checksums, tests.xml files and validation.log from $work."
