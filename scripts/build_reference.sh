#!/usr/bin/env bash
# Build a historical IndexEBSD from Git with the Linux CPU build's dependencies.
set -euo pipefail
if [[ $# != 3 ]]; then
    echo "Usage: $0 <git-ref> <cpu-build-with-bundled-dependencies> <new-directory>" >&2
    exit 2
fi

commit=$(git rev-parse --verify --end-of-options "$1^{commit}")
build=$(realpath "$2")
out=$3
fftw="$build/fftwd/install"
hdf="$build/hdf5/install"
# The bundled HDF5 version uses a suffix for builds without a build type.
suffix=""
if [[ -f "$hdf/lib/libhdf5_cpp-static.a" ]]; then suffix="-static"; fi
mkdir "$out"
mkdir "$out/source"
git archive "$commit" include programs | tar -x -C "$out/source"
printf '%s\n' "$commit" > "$out/revision.txt"
"${CXX:-c++}" --version > "$out/compiler.txt"
# Some older revisions rely on another header to include cstdint.
"${CXX:-c++}" -std=c++11 -O3 -DNDEBUG -pthread -include cstdint -DEM_USE_D \
    "-DEMSPHINX_GIT_HASH=${commit:0:7}" -DEMSPHINX_GIT_BRANCH=reference \
    -I"$out/source/include" -I"$build/_deps/shtfile-build" \
    -I"$fftw/include" -I"$hdf/include" "$out/source/programs/index_ebsd.cpp" \
    "$fftw/lib/libfftw3.a" "$hdf/lib/libhdf5_cpp$suffix.a" "$hdf/lib/libhdf5$suffix.a" \
    -ldl -o "$out/IndexEBSD"
