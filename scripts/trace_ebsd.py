#!/usr/bin/env python3
"""Capture a separate Nsight Systems trace of an already validated GPU run."""
import argparse
from contextlib import closing
import json
from pathlib import Path
import shutil
import sqlite3
import subprocess

import benchmark


def occupied(intervals):
    """Union length of start-sorted activity intervals across all streams."""
    total = last = 0
    for start, end in intervals:
        total += max(0, end - max(start, last))
        last = max(last, end)
    return total


def analyze(db):
    # Nsight encodes the OS thread ID in the low bits of globalTid. Restrict
    # activity to workers that launched a spectrum, excluding initialization
    # on the main thread (including normalization reference transforms).
    db.executescript("""
        CREATE TEMP TABLE workers AS
        SELECT DISTINCT r.globalTid, k.globalPid
        FROM CUPTI_ACTIVITY_KIND_KERNEL k
        JOIN CUPTI_ACTIVITY_KIND_RUNTIME r USING(correlationId)
        JOIN PROCESSES p ON p.globalPid=k.globalPid
        JOIN StringIds s ON s.id=k.shortName
        WHERE s.value LIKE '%buildSpectrum%' AND r.globalTid != p.globalPid+p.pid;
        CREATE TEMP TABLE api AS
        SELECT r.start, r.end, r.correlationId, w.globalPid, s.value AS name
        FROM CUPTI_ACTIVITY_KIND_RUNTIME r JOIN workers w USING(globalTid)
        JOIN StringIds s ON s.id=r.nameId;
        CREATE INDEX temp.by_call ON api(globalPid, correlationId);
    """)
    workers, processes = db.execute("SELECT count(*), count(DISTINCT globalPid) FROM workers").fetchone()
    if processes != 1:
        raise ValueError("Expected a single IndexEBSD process with GPU spectrum launches on workers")
    tables = {r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    groups = {
        "kernels": ("KERNEL", "StringIds", "shortName", "value"),
        "copies": ("MEMCPY", "ENUM_CUDA_MEMCPY_OPER", "copyKind", "label"),
        "memsets": ("MEMSET", None, None, None),
    }
    report = {"workers": workers}
    intervals = []
    for key, (suffix, names, column, label) in groups.items():
        table = "CUPTI_ACTIVITY_KIND_" + suffix
        if key == "memsets" and table not in tables:
            continue
        join = f"JOIN {names} s ON s.id=a.{column}" if names else ""
        group = f"s.{label}" if names else "'memset'"
        size = "sum(a.bytes)" if key != "kernels" else "NULL"
        source = f"FROM {table} a JOIN api USING(globalPid, correlationId)"
        rows = db.execute(f"""
            SELECT {group}, count(*), sum(a.end-a.start)/1e6, {size}
            {source} {join} GROUP BY 1 ORDER BY 3 DESC
        """)
        report[key] = [dict(name=name, calls=count, total_ms=ms, mean_us=ms*1000/count,
                            **({"bytes": n} if n is not None else {}))
                       for name, count, ms, n in rows]
        intervals.append(f"SELECT a.start, a.end {source}")
    # Pageable copies can wait for earlier GPU work in the calling thread.
    # Compare API time with actual transfer time for each payload size.
    report["transfer_details"] = [
        dict(direction=direction, api=api, bytes_per_call=size, calls=count,
             host_ms=host_ms, device_ms=device_ms)
        for direction, api, size, count, host_ms, device_ms in db.execute("""
            SELECT s.label, api.name, a.bytes, count(*),
                   sum(api.end-api.start)/1e6, sum(a.end-a.start)/1e6
            FROM CUPTI_ACTIVITY_KIND_MEMCPY a JOIN api USING(globalPid, correlationId)
            JOIN ENUM_CUDA_MEMCPY_OPER s ON s.id=a.copyKind
            GROUP BY 1,2,3 ORDER BY 5 DESC
        """)]
    report["host_api"] = [
        dict(name=name, calls=n, total_ms=ms, mean_us=1000*ms/n)
        for name, n, ms in db.execute(
            "SELECT name,count(*),sum(end-start)/1e6 FROM api GROUP BY name ORDER BY 3 DESC")]
    start, end = db.execute("SELECT min(start), max(end) FROM api").fetchone()
    report["worker_api_span_ms"] = (end-start)/1e6
    events = db.execute(" UNION ALL ".join(intervals) + " ORDER BY 1")
    report["device_active_ms"] = occupied(events)/1e6
    return report


def capture(source, folder, nsys):
    run = json.loads((source / "run.json").read_text())
    binary = Path(run["binary"])
    if not run["gpu_active"] or benchmark.file_hash(binary) != run["sha256"]:
        raise ValueError("Source run must use the same CUDA binary")
    nsys = shutil.which(nsys)
    if nsys is None:
        raise ValueError("Nsight Systems CLI was not found")
    prefix = [str(Path(nsys).resolve()), "profile", "--trace=cuda", "--sample=none",
              "--cpuctxsw=none", "--export=sqlite", "-o", "trace"]
    env = run.get("environment", {})
    benchmark.benchmark(binary, folder, (source / "input.nml").read_text(), True,
                        wisdom=source / "fftw.wisdom", prefix=prefix,
                        grid_side=int(env.get("EMSPHINX_GRID_SIDE", 0)),
                        mixed_sht=env.get("EMSPHINX_MIXED_SHT") == "1")
    return folder / "trace.sqlite"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="GPU run directory, or exported SQLite with --sqlite")
    parser.add_argument("output", type=Path, help="new trace directory")
    parser.add_argument("--nsys", default="nsys")
    parser.add_argument("--sqlite", action="store_true", help="summarize an existing Nsight SQLite export")
    parser.add_argument("--compare", type=Path, help="compare_ebsd for checking the traced output")
    args = parser.parse_args()
    src, out = args.source.resolve(), args.output.resolve()
    try:
        if args.sqlite:
            out.mkdir(parents=True)
            trace = src
        else:
            trace = capture(src, out, args.nsys)
            if args.compare:
                with (out / "comparison.json").open("w") as stream:
                    subprocess.run([args.compare, src / "result.h5", out / "result.h5"],
                                   stdout=stream, check=True)
        if not trace.is_file():
            parser.error(f"Missing SQLite export at {trace}. Check the Nsight importer and index.log.")
        with closing(sqlite3.connect(trace.as_uri() + "?mode=ro", uri=True)) as db:
            report = analyze(db)
        (out / "trace.json").write_text(json.dumps(report, indent=2) + "\n")
        for kernel in report["kernels"]:
            print(f"{kernel['name']}: {kernel['calls']} calls, {kernel['total_ms']:.2f} ms")
    except sqlite3.Error as error:
        parser.error(f"Incomplete CUDA trace or incompatible Nsight schema ({error})")
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
