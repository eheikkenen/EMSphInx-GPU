#!/usr/bin/env python3
"""Run IndexEBSD builds sequentially on one scan and compare their HDF5 outputs."""
import argparse
import hashlib
import json
import os
from pathlib import Path, PureWindowsPath
import platform
import re
import shutil
import subprocess
import time


def file_hash(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def build_dir(binary):
    # Multi-configuration generators put programs under e.g. Release/.
    folder = binary.parent
    if not (folder / "CMakeCache.txt").exists() and (folder.parent / "CMakeCache.txt").is_file():
        return folder.parent
    return folder


def comparator(binary, override=None):
    if override:
        return override.resolve(strict=True)
    folder = binary.parent
    name = "compare_ebsd.exe" if binary.suffix.lower() == ".exe" else "compare_ebsd"
    for path in (folder / "test" / name, folder.parent / "test" / folder.name / name):
        if path.is_file():
            return path.resolve()
    raise FileNotFoundError(f"Cannot locate {name} for {binary}. Build the tests or pass --compare.")


def prepare(source, roi):
    # IndexEBSD skips the first line. Keep all scientific inputs unchanged.
    text = source.read_text(encoding="utf-8-sig")
    lines = text.splitlines()
    if not lines or "=" in lines[0]:
        raise ValueError("Expected a namelist with a blank or header first line")
    outputs = dict(opath="", datafile="result.h5", vendorfile="result.ang",
                   ipfmap="ipf.png", qualmap="quality.png")
    # The namelist parser prepends ipath to all input files. Resolve a
    # relative prefix beside the original namelist before changing directory.
    def field(key):
        return next((line.partition("=")[2].strip().rstrip(",").strip().strip("'")
                     for line in lines if line.partition("=")[0].strip().lower() == key), "")

    path, pattern = field("ipath"), field("patfile")
    if path or not (Path(pattern).is_absolute() or PureWindowsPath(pattern).is_absolute()):
        outputs["ipath"] = (source.parent / path).resolve().as_posix().rstrip("/") + "/"
    if roi:
        dims = re.search(r"(?im)^\s*scandims\s*=\s*(\d+)\s*,\s*(\d+)", text)
        x, y, w, h = roi
        if dims and (x + w > int(dims[1]) or y + h > int(dims[2])):
            raise ValueError("ROI exceeds scan dimensions")
        outputs["roimask"] = ", ".join(map(str, roi))
    settings = [f" {key} = '{value}'," for key, value in outputs.items()]
    for line in lines[1:]:
        key = line.partition("=")[0].strip().lower()
        if key not in outputs:
            settings.append(line)
    return "\n".join([lines[0], *settings, ""])


def hardware():
    info = dict(platform=platform.platform(), logical_cpus=os.cpu_count())
    if Path("/proc/cpuinfo").exists():
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                info["cpu"] = line.split(":", 1)[1].strip()
                break
    if shutil.which("nvidia-smi"):
        gpu = subprocess.run(["nvidia-smi", "--query-gpu=name,driver_version",
                              "--format=csv,noheader"], capture_output=True, text=True)
        if not gpu.returncode:
            info["gpu_and_driver"] = gpu.stdout.splitlines()
    return info


def benchmark(binary, folder, nml, gpu, *, wisdom=None, prefix=(), monitor=None, mixed_sht=False,
              grid_side=0, refine_cpu="auto", gpu_search="single", metal=False):
    binary = binary.resolve(strict=True)
    folder.mkdir()
    if wisdom:
        shutil.copyfile(wisdom, folder / "fftw.wisdom")
        float_wisdom = wisdom.with_name("fftwf.wisdom")
        if mixed_sht and float_wisdom.is_file():
            shutil.copyfile(float_wisdom, folder / float_wisdom.name)
    (folder / "input.nml").write_text(nml, encoding="utf-8")
    env = {k: v for k, v in os.environ.items() if not k.startswith("EMSPHINX_")}
    env.update(XDG_DATA_HOME=str(folder.resolve()), EMSPHINX_FFTW_CACHE_DIR=str(folder.resolve()),
               EMSPHINX_PROFILE_STAGES="1",
               EMSPHINX_USE_CUFFT=str(int(gpu and not metal)), EMSPHINX_GPU_COMPUTE=str(int(gpu)),
               EMSPHINX_GPU_DEBUG=str(int(gpu)), EMSPHINX_GPU_BACKPROJECT="0")
    if mixed_sht:
        env["EMSPHINX_MIXED_SHT"] = "1"
    if grid_side:
        env["EMSPHINX_GRID_SIDE"] = str(grid_side)
    if refine_cpu == "table":
        env["EMSPHINX_REFINE_TABLE"] = "1"
    elif refine_cpu != "auto":
        env["EMSPHINX_REFINE_CPU"] = refine_cpu
    if gpu_search == "double":
        env["EMSPHINX_GPU_SINGLE"] = "0"
    report = dict(binary=str(binary), sha256=file_hash(binary),
                  environment={k: v for k, v in env.items() if k.startswith(
                      ("EMSPHINX_", "OMP_", "CUDA_VISIBLE_DEVICES", "KOKKOS_"))})
    build = build_dir(binary)
    cache = build / "CMakeCache.txt"
    compiler = binary.parent / "compiler.txt"
    if compiler.is_file():
        report["compiler"] = compiler.read_text().splitlines()[0]
    if cache.exists():
        keys = ("CMAKE_BUILD_TYPE:", "CMAKE_CXX_COMPILER:", "EMSPHINX_",
                "Kokkos_ARCH_", "Kokkos_ENABLE_")
        report["build"] = [line for line in cache.read_text(encoding="utf-8").splitlines()
                           if ":INTERNAL=" not in line and line.startswith(keys)]
        for config in build.glob("CMakeFiles/*/CMakeCXXCompiler.cmake"):
            report["compiler"] = dict(re.findall(
                r'set\(CMAKE_CXX_COMPILER_(ID|VERSION) "([^"]+)"', config.read_text()))
    log = folder / "index.log"
    print(f"Running {binary} in {folder}", flush=True)
    start = time.monotonic()
    with log.open("w") as stream:
        command = [*prefix, binary, "input.nml"]
        if monitor is None:
            run = subprocess.run(command, cwd=folder, env=env, stdout=stream, stderr=subprocess.STDOUT)
        else:
            # The CLI flushes its configuration immediately before starting the indexing timer.
            with subprocess.Popen(command, cwd=folder, env=env, text=True,
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT) as run:
                for line in run.stdout:
                    stream.write(line)
                    if line.strip().startswith("Batch Size"):
                        monitor.index_start = time.time()
    report["wall_seconds"] = time.monotonic() - start
    report["exit_code"] = run.returncode
    text = log.read_text(errors="replace")
    report["indexer"] = dict(re.findall(
        r"^\s*(Version String|Thread Count|Batch Size|Bandwidth|Side Length|Patterns Processed|"
        r"Pattern Records Read|Kokkos Exec Space|Pattern SHT precision|CPU refinement|Grid Step) *: (.+)$",
        text, re.MULTILINE))
    report["search_sampling"] = re.findall(r"^\s*Search Sampling *: (.+)$", text, re.MULTILINE)
    report["z_folds"] = [int(v) for v in re.findall(r"^\s*Z Rotational Symmetry *: (\d+)$", text, re.MULTILINE)]
    rate = re.search(r"([\d.]+)s to index \(([\d.]+) pat/s\)", text)
    if rate:
        report["index_seconds"], report["patterns_per_second"] = map(float, rate.groups())
    report["worker_seconds"] = {key: float(value) for key, value in re.findall(
        r"^\s*(process|unproject|SHT|correlate|refine) sec +: ([\d.]+)", text, re.MULTILINE)}
    if monitor is not None and rate:
        report["gpu_samples"] = monitor.summary(report["index_seconds"])
    marker = "GPU cross-correlation assembly path active"
    report["gpu_active"] = marker in text
    if metal:
        report["gpu_active"] = marker + " (Metal)" in text
        batches = re.search(r"^\s*GPU batch searches +: (\d+)", text, re.MULTILINE)
        report["gpu_searches"] = int(batches[1]) if batches else None
    pipeline = re.search(r"GPU pattern pipeline active, patterns per launch = (\d+)", text)
    report["gpu_first_group"] = int(pipeline[1]) if pipeline else None
    search = re.search(r"GPU pattern pipeline active.*, (\w+)-precision search", text)
    report["gpu_search"] = search[1] if search else None
    close = re.search(r"^\s*close calls +: (\d+)", text, re.MULTILINE)
    report["close_calls"] = int(close[1]) if close else None
    report["warnings"] = [s for s in text.splitlines() if "warning" in s.lower()]
    (folder / "run.json").write_text(json.dumps(report, indent=2) + "\n")
    if run.returncode or not rate or not (folder / "result.h5").is_file():
        raise SystemExit(f"Indexing failed, see {log}")
    if mixed_sht and report["indexer"].get("Pattern SHT precision") != "float":
        raise SystemExit(f"Mixed SHT execution could not be confirmed, see {log}")
    if grid_side and report["indexer"].get("Side Length") != str(grid_side):
        raise SystemExit(f"Requested correlation grid could not be confirmed, see {log}")
    if gpu and (not report["gpu_active"] or "falling back to FFTW" in text
                or "assembly disabled" in text or "GPU pattern pipeline unavailable" in text):
        backend = "Metal" if metal else "CUDA"
        raise SystemExit(f"{backend} execution could not be confirmed, see {log}")
    if metal:
        expected = int(report["indexer"]["Patterns Processed"]) * len(report["z_folds"])
        if not expected or report["gpu_searches"] != expected or report["gpu_search"] != "single":
            raise SystemExit(f"Incomplete Metal search coverage, see {log}")
    print(rate.group(), flush=True)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path, help="new directory for this run")
    baseline = parser.add_mutually_exclusive_group(required=True)
    baseline.add_argument("--reference", type=Path, help="original IndexEBSD")
    baseline.add_argument("--baseline", type=Path, help="existing HDF5 result for the same scan and ROI")
    parser.add_argument("--wisdom", type=Path, help="seed each isolated FFTW cache from this fftw.wisdom file")
    parser.add_argument("--cpu", type=Path, help="CPU IndexEBSD")
    parser.add_argument("--cuda", type=Path, help="CUDA IndexEBSD")
    parser.add_argument("--metal", type=Path, help="Metal IndexEBSD with refined normalized search")
    parser.add_argument("--mixed-sht", action="store_true", help="use float pattern transforms in candidates only")
    parser.add_argument("--grid-side", type=int, default=0, help="experimental candidate rotation grid side")
    parser.add_argument("--refine-cpu", choices=["auto", "portable", "avx2", "avx512", "table"],
                        default="auto", help="cap the candidate CPU kernels or use the original table algorithm")
    parser.add_argument("--gpu-search", choices=["single", "double"], default="single",
                        help="precision of the candidate GPU search; refinement always uses double")
    parser.add_argument("--compare", type=Path, help="defaults to test/compare_ebsd beside the first candidate")
    parser.add_argument("--roi", type=int, nargs=4, metavar=("X", "Y", "WIDTH", "HEIGHT"))
    args = parser.parse_args()
    if args.grid_side < 0:
        parser.error("Grid side must be nonnegative")
    if args.roi and (min(args.roi[:2]) < 0 or min(args.roi[2:]) < 1):
        parser.error("ROI requires nonnegative coordinates and positive dimensions")
    if args.wisdom and not args.wisdom.is_file():
        parser.error(f"Missing FFTW wisdom file: {args.wisdom}")
    if args.metal and args.gpu_search != "single":
        parser.error("Metal requires a single-precision GPU search")
    if not (args.cpu or args.cuda or args.metal):
        parser.error("Select at least one of --cpu, --cuda or --metal")
    compare = comparator(args.cpu or args.cuda or args.metal, args.compare)
    source = args.input.resolve(strict=True)
    root = args.output.resolve()
    try:
        nml = prepare(source, args.roi)
    except ValueError as error:
        parser.error(str(error))
    if root.exists():
        parser.error(f"Output directory already exists: {root}")
    root.mkdir(parents=True, exist_ok=False)
    host = hardware()
    if args.wisdom:
        host["wisdom"] = str(args.wisdom.resolve())
        host["wisdom_sha256"] = file_hash(args.wisdom)
    if args.baseline:
        reference = args.baseline.resolve(strict=True)
    else:
        benchmark(args.reference, root / "reference", nml, False, wisdom=args.wisdom)
        reference = root / "reference/result.h5"
    host["reference"] = str(reference)
    host["reference_sha256"] = file_hash(reference)
    (root / "host.json").write_text(json.dumps(host, indent=2) + "\n")
    failed = False
    for name, binary in [("cpu", args.cpu), ("cuda", args.cuda), ("metal", args.metal)]:
        if not binary:
            continue
        folder = root / name
        benchmark(binary, folder, nml, name != "cpu", metal=name == "metal",
                  wisdom=args.wisdom, mixed_sht=args.mixed_sht,
                  grid_side=args.grid_side, refine_cpu=args.refine_cpu, gpu_search=args.gpu_search)
        result = subprocess.run([compare, reference, folder / "result.h5"],
                                stdout=subprocess.PIPE, text=True)
        (folder / "comparison.json").write_text(result.stdout)
        print(result.stdout, end="", flush=True)
        failed |= result.returncode != 0
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
