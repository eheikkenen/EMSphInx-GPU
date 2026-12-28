#!/usr/bin/env python3
"""Measure double-precision CUDA rotation grids against the current single-phase result."""
import argparse
import json
import math
from pathlib import Path
import random
import statistics
import subprocess

import benchmark


def candidates(side, bandwidth, fold):
    """Shortlist nearby smooth sizes. Actual timings and comparisons decide."""
    def smooth(n):
        for prime in (2, 3, 5, 7):
            while n % prime == 0:
                n //= prime
        return n == 1

    def work(n):
        # The first two transforms operate on active orders only. The
        # final transform and peak search cover one discrete period.
        orders = (bandwidth + fold - 1) // fold
        half = n // 2 + 1
        period = n // math.gcd(n, fold)
        return orders * n * (n + half) + period * n * half

    limit = side * 115 // 100
    sizes = [n for n in range(2 * bandwidth - 1, limit + 1) if n != side and smooth(n)]
    choices = sorted(sizes, key=work)[:2]
    power = 1 << (side - 1).bit_length()
    if power in sizes and power not in choices:
        choices.append(power)
    return choices


def compare(executable, reference, folder):
    result = subprocess.run([executable, reference / "result.h5", folder / "result.h5"],
                            capture_output=True, text=True)
    (folder / "comparison.json").write_text(result.stdout)
    if result.returncode not in (0, 1):
        raise ValueError(f"Cannot compare {folder}. {result.stderr.strip()}")
    return json.loads(result.stdout)["pass"] and result.returncode == 0


def run(args):
    root = args.output.resolve()
    source = args.input.resolve(strict=True)
    compare_exe = benchmark.comparator(args.cuda, args.compare)
    settings = benchmark.prepare(source, args.roi)
    root.mkdir(parents=True)
    reference = root / "reference"
    probe = benchmark.benchmark(args.cuda, reference, settings, True)
    indexer = probe["indexer"]
    if len(probe["z_folds"]) != 1 or indexer.get("Pattern SHT precision") != "double":
        raise ValueError("Expected one master and double-precision pattern transforms")
    fold = probe["z_folds"][0]
    bw = int(indexer["Bandwidth"])
    default = int(indexer["Side Length"])
    others = args.side or candidates(default, bw, fold)
    if any(n < 2 * bw - 1 for n in others):
        raise ValueError("Grid side must be at least 2 * bandwidth - 1")
    sides = list(dict.fromkeys([default, *others]))
    results = {n: dict(period=n // math.gcd(n, fold), rates=[], passed=True) for n in sides}
    seeds = {default: reference / "fftw.wisdom"}
    rng = random.Random(args.seed)
    # The probe is the default grid's warm-up. Reject failures immediately,
    # but keep testing other grids and retain the failed outputs.
    for block in range(args.repeats + 1):
        order = sides.copy() if block else sides[1:]
        rng.shuffle(order)
        for side in order:
            entry = results[side]
            if not entry["passed"]:
                continue
            folder = root / f"{block:02d}-side{side}"
            report = benchmark.benchmark(args.cuda, folder, settings, True,
                                         wisdom=seeds.get(side, seeds[default]), grid_side=side)
            seeds.setdefault(side, folder / "fftw.wisdom")
            entry.setdefault("search_sampling", report["search_sampling"])
            if not compare(compare_exe, reference, folder):
                entry.update(passed=False, failed_run=folder.name)
                if side == default:
                    raise ValueError("Default grid did not reproduce the reference")
                print(f"Rejected side {side} on numerical comparison")
            elif block:
                entry["rates"].append(report["patterns_per_second"])

    for entry in results.values():
        if entry["passed"]:
            entry["median_pat_s"] = statistics.median(entry["rates"])
    eligible = [n for n in sides if results[n]["passed"]]
    eligible.sort(key=lambda n: results[n]["median_pat_s"], reverse=True)
    selected = eligible[0]
    full_recheck = bool(selected != default and args.verify_full and args.roi)
    if full_recheck:
        full = benchmark.prepare(source, None)
        baseline = root / "full-reference"
        benchmark.benchmark(args.cuda, baseline, full, True, wisdom=seeds[default])
        for side in eligible:
            selected = side
            if side == default:
                break
            folder = root / f"full-side{side}"
            benchmark.benchmark(args.cuda, folder, full, True, wisdom=seeds[side], grid_side=side)
            if compare(compare_exe, baseline, folder):
                break
            results[side].update(passed=False, failed_run=folder.name)

    roi_only = bool(args.roi and not args.verify_full and selected != default)
    summary = dict(input_sha256=benchmark.file_hash(source), binary_sha256=probe["sha256"],
                   hardware=benchmark.hardware(), repeats=args.repeats,
                   bandwidth=bw, z_fold=fold, default=default, selected=selected,
                   roi=args.roi, roi_only=roi_only, seed=args.seed, results=results,
                   full_recheck=full_recheck)
    (root / "grid.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    if selected == default:
        print(f"Keep the default grid ({default})")
    else:
        scope = "test region only" if roi_only else "original scan selection"
        print(f"Selected EMSPHINX_GRID_SIDE={selected} for the {scope}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cuda", required=True, type=Path)
    parser.add_argument("--compare", type=Path)
    parser.add_argument("--roi", type=int, nargs=4, metavar=("X", "Y", "W", "H"))
    parser.add_argument("--side", type=int, action="append", help="override the shortlist, repeat per side")
    parser.add_argument("--verify-full", action="store_true", help="recheck ROI winners on the original scan selection")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--seed", type=int, default=61)
    args = parser.parse_args()
    if args.repeats < 2 or (args.roi and (min(args.roi[:2]) < 0 or min(args.roi[2:]) < 1)):
        parser.error("Use at least two timed rounds and a valid region")
    try:
        run(args)
    except (ValueError, FileExistsError, FileNotFoundError) as error:
        parser.error(str(error))
