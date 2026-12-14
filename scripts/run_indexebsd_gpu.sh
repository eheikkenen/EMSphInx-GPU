#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  scripts/run_indexebsd_gpu.sh [options] <input.nml> [indexebsd args...]

Options:
  -b, --bin <path>   Path to IndexEBSD executable.
  -p, --profile      Enable stage profiling (EMSPHINX_PROFILE_STAGES=1).
  -d, --debug        Enable GPU debug logs (also enables profiling).
  --fftw             Force FFTW backend (EMSPHINX_USE_CUFFT=0).
  --backproject      Enable GPU backprojection in Kokkos CUDA builds.
  -h, --help         Show this help.

Notes:
  - Existing EMSPHINX_* environment values are respected unless overridden by options.
  - If --bin is omitted, this script checks these paths in order:
      ./build-validation/cuda-release/IndexEBSD
      ./build-validation/cuda-gui-release/IndexEBSD
      ./build-cuda/IndexEBSD
EOF
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "${script_dir}/.." && pwd)"

bin_path=""
args=()
while (( $# )); do
  case "$1" in
    -b|--bin)
      [[ $# -ge 2 ]] || { echo "error: missing value for $1" >&2; exit 2; }
      bin_path="$2"
      shift
      ;;
    -p|--profile) export EMSPHINX_PROFILE_STAGES=1 ;;
    -d|--debug) export EMSPHINX_GPU_DEBUG=1 EMSPHINX_PROFILE_STAGES=1 ;;
    --fftw) export EMSPHINX_USE_CUFFT=0 ;;
    --backproject) export EMSPHINX_GPU_BACKPROJECT=1 ;;
    -h|--help) usage; exit 0 ;;
    --) shift; args+=("$@"); break ;;
    -*) echo "error: unknown option '$1'" >&2; usage; exit 2 ;;
    *) args+=("$1") ;;
  esac
  shift
done

if (( ${#args[@]} == 0 )); then
  usage
  exit 2
fi

if [[ -z "$bin_path" ]]; then
  for dir in build-validation/cuda-release build-validation/cuda-gui-release build-cuda; do
    if [[ -x "$repo_root/$dir/IndexEBSD" ]]; then
      bin_path="$repo_root/$dir/IndexEBSD"
      break
    fi
  done
fi
if [[ ! -x "$bin_path" ]]; then
  echo "error: cannot run IndexEBSD at '$bin_path'. Use --bin <path>." >&2
  exit 2
fi

# RuntimeOptions owns the tuning defaults. Only request the GPU backend here.
export EMSPHINX_USE_CUFFT="${EMSPHINX_USE_CUFFT:-1}"
export EMSPHINX_GPU_COMPUTE="${EMSPHINX_GPU_COMPUTE:-1}"

echo "IndexEBSD binary : $bin_path"
echo "Runtime flags    : EMSPHINX_USE_CUFFT=$EMSPHINX_USE_CUFFT EMSPHINX_GPU_COMPUTE=$EMSPHINX_GPU_COMPUTE"
exec "$bin_path" "${args[@]}"
