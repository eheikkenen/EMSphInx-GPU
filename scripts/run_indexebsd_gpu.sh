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
      ./build-cuda/IndexEBSD
      ./build-validation/cuda-release/IndexEBSD
      ./build-validation/cuda-gui-release/IndexEBSD
EOF
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "${script_dir}/.." && pwd)"

bin_path=""
enable_profile=0
enable_debug=0
force_fftw=0
enable_backproject=0
nml_path=""
extra_args=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    -b|--bin)
      [[ $# -ge 2 ]] || { echo "error: missing value for $1" >&2; exit 2; }
      bin_path="$2"
      shift 2
      ;;
    -p|--profile)
      enable_profile=1
      shift
      ;;
    -d|--debug)
      enable_debug=1
      shift
      ;;
    --fftw)
      force_fftw=1
      shift
      ;;
    --backproject)
      enable_backproject=1
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    --)
      shift
      if [[ -z "${nml_path}" && $# -gt 0 ]]; then
        nml_path="$1"
        shift
      fi
      extra_args+=("$@")
      break
      ;;
    -*)
      echo "error: unknown option '$1'" >&2
      usage
      exit 2
      ;;
    *)
      if [[ -z "${nml_path}" ]]; then
        nml_path="$1"
      else
        extra_args+=("$1")
      fi
      shift
      ;;
  esac
done

if [[ -z "${nml_path}" ]]; then
  usage
  exit 2
fi

if [[ -z "${bin_path}" ]]; then
  for dir in build-cuda build-validation/cuda-release build-validation/cuda-gui-release; do
    if [[ -x "${repo_root}/${dir}/IndexEBSD" ]]; then
      bin_path="${repo_root}/${dir}/IndexEBSD"
      break
    fi
  done
fi

if [[ ! -x "${bin_path}" ]]; then
  echo "error: cannot run IndexEBSD at '${bin_path}'. Use --bin <path>." >&2
  exit 2
fi

# Stable defaults for production GPU runs (override externally if needed).
: "${EMSPHINX_USE_CUFFT:=1}"
: "${EMSPHINX_GPU_COMPUTE:=1}"
: "${EMSPHINX_GPU_BATCHED_FFT:=1}"
: "${EMSPHINX_GPU_BACKPROJECT:=0}"
: "${EMSPHINX_GPU_NORM_FAST:=1}"
: "${EMSPHINX_GPU_GN_PRE:=1}"
: "${EMSPHINX_CUFFT_FULL3D:=1}"
: "${EMSPHINX_PROFILE_STAGES:=0}"
: "${EMSPHINX_GPU_DEBUG:=0}"

if (( force_fftw )); then EMSPHINX_USE_CUFFT=0; fi
if (( enable_backproject )); then EMSPHINX_GPU_BACKPROJECT=1; fi
if (( enable_profile )); then EMSPHINX_PROFILE_STAGES=1; fi
if (( enable_debug )); then
  EMSPHINX_GPU_DEBUG=1
  EMSPHINX_PROFILE_STAGES=1
fi

export EMSPHINX_USE_CUFFT
export EMSPHINX_GPU_COMPUTE
export EMSPHINX_GPU_BATCHED_FFT
export EMSPHINX_GPU_BACKPROJECT
export EMSPHINX_GPU_NORM_FAST
export EMSPHINX_GPU_GN_PRE
export EMSPHINX_CUFFT_FULL3D
export EMSPHINX_PROFILE_STAGES
export EMSPHINX_GPU_DEBUG

echo "IndexEBSD binary : ${bin_path}"
echo "NML input        : ${nml_path}"
echo "Runtime flags    : EMSPHINX_USE_CUFFT=${EMSPHINX_USE_CUFFT} EMSPHINX_GPU_COMPUTE=${EMSPHINX_GPU_COMPUTE} EMSPHINX_GPU_BATCHED_FFT=${EMSPHINX_GPU_BATCHED_FFT} EMSPHINX_GPU_PATTERNS=${EMSPHINX_GPU_PATTERNS:-auto} EMSPHINX_GPU_BACKPROJECT=${EMSPHINX_GPU_BACKPROJECT} EMSPHINX_GPU_NORM_FAST=${EMSPHINX_GPU_NORM_FAST} EMSPHINX_GPU_GN_PRE=${EMSPHINX_GPU_GN_PRE} EMSPHINX_CUFFT_FULL3D=${EMSPHINX_CUFFT_FULL3D} EMSPHINX_PROFILE_STAGES=${EMSPHINX_PROFILE_STAGES} EMSPHINX_GPU_DEBUG=${EMSPHINX_GPU_DEBUG}"

exec "${bin_path}" "${nml_path}" "${extra_args[@]}"
