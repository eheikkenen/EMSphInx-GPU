#!/usr/bin/env python3
"""Compare CUDA IndexEBSD configurations in randomized blocks against CPU results."""
import argparse
import csv
from datetime import datetime
import json
from pathlib import Path
import random
import re
import shutil
import statistics
import subprocess

import benchmark


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def configure(nml, bw, threads, batch):
    for key, value in (("bw", bw), ("nthread", threads), ("batchsize", batch)):
        nml, count = re.subn(rf"(?im)^[ \t]*{key}[ \t]*=.*$", f" {key} = {value},", nml)
        if count != 1:
            raise ValueError(f"Expected exactly one {key} assignment")
    return nml


def stats(values):
    return dict(n=len(values), median=statistics.median(values), mean=statistics.mean(values),
                stdev=statistics.stdev(values) if len(values) > 1 else None,
                minimum=min(values), maximum=max(values))


class Monitor:
    """Record whole-device samples. Keep the raw CSV including startup and output."""
    fields = ("gpu_percent", "memory_mib", "sm_mhz", "power_w", "temperature_c")

    def __init__(self, path, device):
        self.path = path
        self.device = device
        self.index_start = None
        self.process = None

    def __enter__(self):
        if shutil.which("nvidia-smi"):
            with self.path.open("w") as stream:
                self.process = subprocess.Popen([
                    "nvidia-smi", "-i", self.device, "-lms", "250",
                    "--query-gpu=timestamp,index,utilization.gpu,memory.used,clocks.sm,power.draw,temperature.gpu",
                    "--format=csv,noheader,nounits"], stdout=stream, stderr=subprocess.STDOUT)
        return self

    def stop(self):
        if self.process is not None:
            self.process.terminate()
            self.process.wait()
            self.process = None

    def __exit__(self, *args):
        self.stop()

    def summary(self, seconds):
        self.stop()
        samples = {field: [] for field in self.fields}
        if self.path.exists() and self.index_start is not None:
            for row in csv.reader(self.path.read_text().splitlines(), skipinitialspace=True):
                if len(row) != 7:
                    continue
                try:
                    stamp = datetime.strptime(row[0], "%Y/%m/%d %H:%M:%S.%f").timestamp()
                except ValueError:
                    continue
                if self.index_start <= stamp <= self.index_start + seconds:
                    for field, value in zip(self.fields, row[2:]):
                        try:
                            samples[field].append(float(value))
                        except ValueError:
                            pass  # Some drivers omit clocks or power.
        if not samples["gpu_percent"] or not samples["memory_mib"]:
            print(f"WARNING: GPU samples incomplete for {self.path}")
        return {key: stats(values) for key, values in samples.items() if values}


def summarize(rows):
    summary = {}
    for row in rows:
        if row["round"] > 0:
            case = summary.setdefault(row["case"], {})
            for key, value in row.items():
                if key not in ("round", "case", "build") and value is not None:
                    case.setdefault(key, []).append(value)
    return {name: {key: stats(values) for key, values in case.items()}
            for name, case in summary.items()}


def paired_changes(rows, baseline):
    """Percent change in each block relative to the previous CUDA build."""
    rates = {(r["round"], r["case"]): float(r["pat_s"]) for r in rows if int(r["round"]) > 0}
    changes = [100 * (rate / rates[block, "previous-" + baseline] - 1)
               for (block, case), rate in rates.items() if case == baseline]
    return dict(case=baseline, percent_by_round=changes, percent=stats(changes))


def tuning_cases(bw, workers, batch):
    """Search below the worker budget reported by the automatic run."""
    counts = sorted({max(1, fraction * workers // 4) for fraction in range(1, 5)})
    sizes = [batch, 2 * batch] if batch <= (2**31 - 1) // 2 else [batch]
    return [(bw, n, size) for n in counts for size in sizes]


def select_tuning(cases, summary, slack):
    """Save CPU threads and device workspaces on a throughput plateau."""
    rates = {name: summary[name]["pat_s"]["median"]
             for name in cases if not name.startswith("previous-")}
    fastest = max(rates, key=rates.get)
    threshold = rates[fastest] * (1 - slack / 100)
    eligible = (name for name, rate in rates.items() if rate >= threshold)
    # Prioritize the fastest batch at the lowest eligible worker count.
    selected = min(eligible, key=lambda name: (cases[name][2], -rates[name], cases[name][3]))
    return selected, fastest


def validate(compare, reference, folder):
    result = subprocess.run([compare, reference, folder / "result.h5"],
                            stdout=subprocess.PIPE, text=True)
    (folder / "comparison.json").write_text(result.stdout)
    if result.returncode or not json.loads(result.stdout)["pass"]:
        raise SystemExit(f"Numerical regression in {folder}")


def run(args):
    root = args.output.resolve()
    source = args.input.resolve(strict=True)
    nml = benchmark.prepare(source, args.roi)
    compare = benchmark.comparator(args.cuda, args.compare)
    probe = None
    requested = args.case
    if args.tune:
        bandwidth = re.findall(r"(?im)^[ \t]*bw[ \t]*=[ \t]*(\d+)", nml)
        if len(bandwidth) != 1 or int(bandwidth[0]) < 2:
            raise ValueError("Expected one valid bandwidth for tuning")
        bw = int(bandwidth[0])
        settings = configure(nml, bw, 0, 0)
        root.mkdir(parents=True)
        probe = root / "probe"
        automatic = benchmark.benchmark(args.cuda, probe, settings, True)["indexer"]
        requested = tuning_cases(bw, int(automatic["Thread Count"]), int(automatic["Batch Size"]))
    cases = {}
    for bw, threads, batch in requested:
        if bw < 2 or threads < 1 or batch < 0:
            raise ValueError("Each case requires bandwidth >= 2, threads >= 1 and batch size >= 0")
        settings = configure(nml, bw, threads, batch)
        key = f"bw{bw}-t{threads}-b{batch}"
        if key in cases:
            raise ValueError(f"Duplicate case {key}")
        cases[key] = (args.cuda, bw, threads, batch, settings)
        if args.previous and len(cases) == 1:
            cases["previous-" + key] = (args.previous, bw, threads, batch, settings)
    if not probe:
        root.mkdir(parents=True)
    host = benchmark.hardware()
    host.update(input=str(source), input_sha256=benchmark.file_hash(source), device=args.device,
                seed=args.seed, repeats=args.repeats, roi=args.roi, cases=list(cases))
    refs = {}
    for _, bw, _, _, settings in cases.values():
        if bw in refs:
            continue
        if args.references:
            ref = (args.references / f"bw{bw}" / "result.h5").resolve(strict=True)
        else:
            directory = root / f"reference-bw{bw}"
            benchmark.benchmark(args.reference, directory, settings, False)
            ref = directory / "result.h5"
        refs[bw] = ref
    host["references"] = {bw: dict(file=str(ref), sha256=benchmark.file_hash(ref))
                          for bw, ref in refs.items()}
    save(root / "host.json", host)
    rng = random.Random(args.seed)
    rows = []
    wisdom = {}
    if probe:
        bw = requested[0][0]
        validate(compare, refs[bw], probe)
        wisdom[bw] = probe / "fftw.wisdom"
    for block in range(args.repeats + 1):
        order = list(cases)
        rng.shuffle(order)
        for name in order:
            binary, bw, threads, batch, settings = cases[name]
            folder = root / f"{block:02d}-{name}"
            # Freeze a single wisdom file per bandwidth, including the previous build.
            seed = wisdom.get(bw)
            with Monitor(folder.with_suffix(".csv"), args.device) as monitor:
                report = benchmark.benchmark(binary, folder, settings, True, wisdom=seed, monitor=monitor)
            effective = report["indexer"]
            if (int(effective["Bandwidth"]) != bw or int(effective["Thread Count"]) != threads
                    or (batch and int(effective["Batch Size"]) != batch)):
                raise SystemExit(f"Unexpected effective settings in {folder}")
            wisdom.setdefault(bw, folder / "fftw.wisdom")
            validate(compare, refs[bw], folder)
            samples = report["gpu_samples"]
            row = dict(round=block, case=name, build=report["sha256"],
                       gpu_first_group=report["gpu_first_group"],
                       pat_s=report["patterns_per_second"], index_s=report["index_seconds"],
                       wall_s=report["wall_seconds"], batch=int(report["indexer"]["Batch Size"]),
                       **{k+"_worker_s": v for k, v in report["worker_seconds"].items()},
                       **{k: samples.get(k, {}).get("mean") for k in Monitor.fields},
                       peak_mib=samples.get("memory_mib", {}).get("maximum"))
            rows.append(row)
            with (root / "runs.csv").open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(row))
                writer.writeheader()
                writer.writerows(rows)
            save(root / "summary.json", summarize(rows))
    if args.previous:
        save(root / "paired.json", paired_changes(rows, next(iter(cases))))
    summary = summarize(rows)
    for name, case in summary.items():
        rate = case["pat_s"]
        print(f"{name}: median {rate['median']:.2f} pat/s, mean {rate['mean']:.2f}, SD {rate['stdev']:.2f}")
    if args.tune:
        best, fastest = select_tuning(cases, summary, args.tune_slack)
        _, bw, threads, batch, _ = cases[best]
        # Keep the user's full input, including the original ROI and output paths.
        (root / "tuned.nml").write_text(configure(source.read_text(encoding="utf-8-sig"), bw, threads, batch), encoding="utf-8")
        save(root / "tuning.json", dict(case=best, nthread=threads, batchsize=batch,
                                        median_pat_s=summary[best]["pat_s"]["median"],
                                        fastest_case=fastest, fastest_pat_s=summary[fastest]["pat_s"]["median"],
                                        slack_percent=args.tune_slack))
        print(f"Selected {threads} workers and batch size {batch} for {root / 'tuned.nml'}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cuda", type=Path, required=True)
    parser.add_argument("--previous", type=Path, help="also run this CUDA build on the first case")
    parser.add_argument("--compare", type=Path)
    refs = parser.add_mutually_exclusive_group(required=True)
    refs.add_argument("--reference", type=Path, help="CPU executable to generate reference outputs")
    refs.add_argument("--references", type=Path, help="existing bwN/result.h5 directories for this ROI")
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--case", nargs=3, type=int, action="append", metavar=("BW", "THREADS", "BATCH"))
    selection.add_argument("--tune", action="store_true",
                           help="measure worker and batch settings and write a tuned namelist")
    parser.add_argument("--tune-slack", type=float, default=1.0, metavar="PERCENT",
                        help="prefer fewer workers within this percent of peak median throughput (default 1)")
    parser.add_argument("--roi", type=int, nargs=4)
    parser.add_argument("--device", default="0", help="physical GPU index or UUID to monitor")
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--seed", type=int, default=34)
    args = parser.parse_args()
    if args.repeats < 2:
        parser.error("Use at least two timed rounds")
    if not 0 <= args.tune_slack < 100:
        parser.error("Tuning slack must be in [0, 100)")
    if args.roi and (min(args.roi[:2]) < 0 or min(args.roi[2:]) < 1):
        parser.error("Invalid ROI")
    try:
        run(args)
    except (ValueError, FileExistsError, FileNotFoundError) as error:
        parser.error(str(error))
