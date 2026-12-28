"""Run with python3 -B test/benchmark/test_profile.py. No GPU required."""
import json
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from datetime import datetime
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import profile_ebsd as profile
import trace_ebsd as trace
import tune_grid as grid


class ProfileTests(unittest.TestCase):
    def test_grid_candidates(self):
        for fold in (1, 2, 3, 4, 6):
            sizes = grid.candidates(225, 113, fold)
            self.assertIn(240, sizes)
            self.assertIn(256, sizes)
            self.assertEqual(len(sizes), len(set(sizes)))
            self.assertTrue(all(225 < n <= 258 for n in sizes))
        self.assertNotEqual(grid.candidates(225, 113, 1), grid.candidates(225, 113, 6))

    @patch("builtins.print")
    def test_grid_rejects_mismatches(self, _print):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "case.nml"
            source.write_text("\n bw=113,\n")
            args = SimpleNamespace(input=source, output=root / "out", cuda=source, compare=source,
                                   roi=[0, 0, 10, 10], repeats=2, seed=61, side=[240, 256], verify_full=True)

            def run(binary, folder, settings, gpu, *, grid_side=0, wisdom=None):
                folder.mkdir()
                side = grid_side or 225
                return dict(sha256="test", z_folds=[4], patterns_per_second=side,
                            search_sampling=[f"sampling for side {side}"],
                            indexer={"Pattern SHT precision": "double", "Side Length": str(side), "Bandwidth": "113"})

            def compare(exe, ref, folder):
                return folder.name not in ("00-side256", "full-side240")

            with patch.object(grid.benchmark, "benchmark", run), patch.object(grid, "compare", compare), \
                    patch.object(grid.benchmark, "hardware", return_value={}):
                grid.run(args)
                result = json.loads((args.output / "grid.json").read_text())
                self.assertEqual(result["selected"], 225)
                self.assertTrue(result["full_recheck"])
                for side in (225, 240, 256):
                    self.assertEqual(result["results"][str(side)]["search_sampling"], [f"sampling for side {side}"])
                self.assertFalse(result["results"]["256"]["passed"])
                self.assertFalse(result["results"]["240"]["passed"])
                self.assertFalse((args.output / "01-side256").exists())
                args.verify_full = False
                args.output = root / "roi"
                grid.run(args)
                result = json.loads((args.output / "grid.json").read_text())
                self.assertTrue(result["roi_only"])
                self.assertFalse(result["full_recheck"])
                self.assertEqual(result["selected"], 240)
                args.verify_full = True
                args.output = root / "verified"
                with patch.object(grid, "compare", return_value=True):
                    grid.run(args)
                result = json.loads((args.output / "grid.json").read_text())
                self.assertEqual(result["selected"], 256)
                self.assertTrue(result["full_recheck"])
                self.assertFalse(result["roi_only"])
                self.assertTrue((args.output / "full-side256").is_dir())
                self.assertEqual(source.read_text(), "\n bw=113,\n")

    def test_overrides(self):
        original = "\n BW=113,\n nthread = 12,\n batchsize=0,\n normed=.TRUE.,\n"
        changed = profile.configure(original, 88, 6, 24)
        self.assertEqual(changed, "\n bw = 88,\n nthread = 6,\n batchsize = 24,\n normed=.TRUE.,\n")
        for invalid in (original + " bw=5,\n", " nthread=1,\n"):
            with self.assertRaises(ValueError):
                profile.configure(invalid, 88, 6, 24)

    def test_rounds(self):
        rows = [dict(round=i, case="test", pat_s=v, gpu_percent=None)
                for i, v in enumerate([1, 8, 10, 12])]
        summary = profile.summarize(rows)["test"]
        self.assertEqual(summary["pat_s"], dict(n=3, mean=10, median=10, minimum=8, maximum=12, stdev=2))
        self.assertNotIn("gpu_percent", summary)

    def test_tuning_limits_workers(self):
        cases = profile.tuning_cases(113, 16, 18)
        self.assertEqual({n for _, n, _ in cases}, {4, 8, 12, 16})
        self.assertEqual({size for _, _, size in cases}, {18, 36})
        self.assertEqual(profile.tuning_cases(88, 1, 1), [(88, 1, 1), (88, 1, 2)])
        self.assertEqual(profile.tuning_cases(88, 1, 2**30), [(88, 1, 2**30)])

    def test_tuning_throughput_plateau(self):
        settings = [("previous-full", 1, 16, 200), ("quarter", 4, 16, 98),
                    ("half", 8, 16, 99), ("half-large", 8, 32, 99.5), ("full", 16, 32, 100)]
        cases = {k: (None, 113, n, size, "") for k, n, size, _ in settings}
        summary = {k: {"pat_s": {"median": rate}} for k, _, _, rate in settings}
        self.assertEqual(profile.select_tuning(cases, summary, 1), ("half-large", "full"))
        self.assertEqual(profile.select_tuning(cases, summary, 0), ("full", "full"))

    def test_pairing_uses_round_numbers(self):
        rows = [dict(round=i, case=c, pat_s=v) for i, c, v in (
            (0, "x", 5), (1, "previous-x", 8), (1, "x", 12),
            (2, "x", 4), (2, "previous-x", 8))]
        paired = profile.paired_changes(rows, "x")
        self.assertEqual(paired["percent_by_round"], [50, -50])
        self.assertEqual(paired["percent"]["mean"], 0)

    def test_samples(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "telemetry.csv"
            path.write_text("".join(f"2026/01/02 03:04:0{i}.000, 0, {i}, {10*i}, 200, N/A, 43\n"
                                    for i in range(5)))
            monitor = profile.Monitor(path, "0")
            monitor.index_start = datetime(2026, 1, 2, 3, 4, 1).timestamp()
            summary = monitor.summary(2)
            self.assertEqual(summary["gpu_percent"]["mean"], 2)
            self.assertEqual(summary["memory_mib"]["maximum"], 30)
            self.assertNotIn("power_w", summary)

    def test_multi_config_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "build with spaces"
            exe = root / "Release/IndexEBSD.exe"
            exe.parent.mkdir(parents=True)
            (root / "CMakeCache.txt").touch()
            compare = root / "test/Release/compare_ebsd.exe"
            compare.parent.mkdir(parents=True)
            compare.touch()
            self.assertEqual(profile.benchmark.comparator(exe), compare.resolve())
            self.assertEqual(profile.benchmark.build_dir(exe), root)
            source = root / "input.nml"
            for name in ["C:/scan data/file.up2", r"\\server\scan data\file.up2"]:
                source.write_text(f"\n patfile = '{name}',\n")
                self.assertNotIn("ipath", profile.benchmark.prepare(source, None))
            source.write_text("\n patfile = 'file.up2',\n")
            self.assertIn(root.resolve().as_posix() + "/", profile.benchmark.prepare(source, None))

    @patch("shutil.which", return_value=None)
    def test_run_with_fake_binaries(self, _which):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "test.nml"
            source.write_text("\n bw=88,\n batchsize=0,\n nthread=1,\n")
            exe = root / "index.py"
            exe.write_text("""import os, sys
from pathlib import Path

assert Path(os.environ["EMSPHINX_FFTW_CACHE_DIR"]).resolve() == Path.cwd().resolve()
if os.environ["EMSPHINX_GPU_COMPUTE"] == "1":
    print("GPU cross-correlation assembly path active")
    print("GPU pattern pipeline active, patterns per launch = 2")
print("Bandwidth : 88")
print("Grid Step            : 2.000 degrees")
print("Search Sampling      : 2.000 degrees equivalent (6/mmm)")
print("Search Sampling      : 2.000 degrees equivalent (m3m)")
print("Patterns Processed : 20")
print("Pattern Records Read : 80")
size = 4 if "batchsize = 4," in Path(sys.argv[1]).read_text() else 2
print(f"Batch Size : {size}")
print("Thread Count : 1")
print(f"2.0s to index ({size * 5}.0 pat/s)")
print("correlate sec : 1.0")
Path("result.h5").touch()
Path("fftw.wisdom").touch()
""")
            compare = root / "compare.py"
            compare.write_text("""print('{"pass":true}')\n""")
            # Use this interpreter for the test doubles on every platform.
            popen = subprocess.Popen

            def launch(command, **kwargs):
                if Path(command[0]) in (exe.resolve(), compare.resolve()):
                    command = [sys.executable, *command]
                return popen(command, **kwargs)

            launcher = patch("subprocess.Popen", launch)
            launcher.start()
            self.addCleanup(launcher.stop)
            args = SimpleNamespace(input=source, output=root / "results", cuda=exe, previous=exe,
                                   reference=exe, references=None, compare=compare, device="0",
                                   roi=None, case=[(88, 1, 2)], seed=34, repeats=2, tune=False, tune_slack=1)
            with patch("builtins.print"):
                profile.run(args)
            summary = json.loads((args.output / "summary.json").read_text())
            self.assertEqual(summary["bw88-t1-b2"]["correlate_worker_s"]["n"], 2)
            self.assertEqual(summary["bw88-t1-b2"]["gpu_first_group"]["median"], 2)
            paired = json.loads((args.output / "paired.json").read_text())
            self.assertEqual(paired["percent_by_round"], [0, 0])
            self.assertEqual(len(list(args.output.glob("*/comparison.json"))), 6)

            original = source.read_text()
            args.case, args.previous, args.tune = None, None, True
            args.output = root / "tuning"
            args.roi = (0, 0, 20, 2)
            with patch("builtins.print"):
                profile.run(args)
            self.assertEqual(source.read_text(), original)
            self.assertEqual((args.output / "tuned.nml").read_text(), profile.configure(original, 88, 1, 4))
            self.assertEqual(json.loads((args.output / "tuning.json").read_text())["median_pat_s"], 20)
            self.assertEqual(len(list(args.output.glob("*/comparison.json"))), 7)

            with patch("builtins.print"), self.assertRaisesRegex(SystemExit, "Mixed SHT"):
                profile.benchmark.benchmark(exe, root / "unsupported", original, True, mixed_sht=True)
            with patch("builtins.print"), self.assertRaisesRegex(SystemExit, "Requested correlation grid"):
                profile.benchmark.benchmark(exe, root / "ignored-side", original, True, grid_side=240)
            with exe.open("a") as stream:
                stream.write('if os.environ.get("EMSPHINX_MIXED_SHT") == "1": print("Pattern SHT precision: float")\n')
            (root / "fftwf.wisdom").write_text("float seed")
            (root / "fftw.wisdom").touch()
            with patch("builtins.print"):
                report = profile.benchmark.benchmark(exe, root / "float", original, True,
                                                     wisdom=root / "fftw.wisdom", mixed_sht=True)
            self.assertEqual(report["indexer"]["Pattern SHT precision"], "float")
            self.assertEqual(report["indexer"]["Grid Step"], "2.000 degrees")
            self.assertEqual(report["search_sampling"], ["2.000 degrees equivalent (6/mmm)",
                                                         "2.000 degrees equivalent (m3m)"])
            self.assertEqual(report["indexer"]["Patterns Processed"], "20")
            self.assertEqual(report["indexer"]["Pattern Records Read"], "80")
            self.assertEqual((root / "float/fftwf.wisdom").read_text(), "float seed")

            # A successful individual retry would distort the measured launch size.
            with exe.open("a") as stream:
                stream.write("print('GPU pattern pipeline unavailable, retrying individually')\n")
            with patch("builtins.print"), self.assertRaisesRegex(SystemExit, "CUDA execution"):
                profile.benchmark.benchmark(exe, root / "retry", original, True)

    def test_benchmark_shared_plans(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "input.nml"
            source.write_text("! scan\n patfile = 'scan.up2',\n")
            seed = root / "fftw.wisdom"
            seed.write_text("CPU plans")
            exe = root / "IndexEBSD"
            exe.touch()
            output = root / "results"
            argv = ["benchmark.py", source, output, "--reference", exe, "--metal", exe,
                    "--compare", exe, "--wisdom", seed]

            def run(binary, folder, nml, gpu, *, wisdom, **kwargs):
                self.assertEqual(wisdom, seed)
                folder.mkdir()
                (folder / "result.h5").touch()

            with patch.object(sys, "argv", list(map(str, argv))), \
                    patch.object(profile.benchmark, "benchmark", run), \
                    patch("subprocess.run", return_value=SimpleNamespace(returncode=0, stdout="")):
                self.assertEqual(profile.benchmark.main(), 0)
            info = json.loads((output / "host.json").read_text())
            self.assertEqual(info["wisdom_sha256"], profile.benchmark.file_hash(seed))
            self.assertEqual(seed.read_text(), "CPU plans")

    @patch("builtins.print")
    def test_metal_requires_all_searches(self, _print):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            exe = root / "IndexEBSD"
            exe.touch()
            log = """GPU cross-correlation assembly path active (Metal)
GPU pattern pipeline active, patterns per launch = 1, single-precision search
Patterns Processed : 20
Z Rotational Symmetry: 6
Z Rotational Symmetry: 4
GPU batch searches : {count}
2.0s to index (10.0 pat/s)
"""

            def run(command, *, cwd, env, stdout, stderr):
                self.assertEqual(env["EMSPHINX_USE_CUFFT"], "0")
                self.assertEqual(env["EMSPHINX_GPU_COMPUTE"], "1")
                (cwd / "result.h5").touch()
                stdout.write(log.format(count=40 if cwd.name == "complete" else 39))
                return SimpleNamespace(returncode=0)

            with patch("subprocess.run", run):
                report = profile.benchmark.benchmark(exe, root / "complete", "", True, metal=True)
                self.assertEqual(report["gpu_searches"], 40)
                with self.assertRaisesRegex(SystemExit, "Incomplete Metal"):
                    profile.benchmark.benchmark(exe, root / "partial", "", True, metal=True)
                log = log.replace(" (Metal)", "")
                with self.assertRaisesRegex(SystemExit, "Metal execution"):
                    profile.benchmark.benchmark(exe, root / "unconfirmed", "", True, metal=True)

    def test_worker_trace(self):
        db = sqlite3.connect(":memory:")
        self.addCleanup(db.close)
        db.executescript("""
            CREATE TABLE PROCESSES(globalPid,pid);
            INSERT INTO PROCESSES VALUES(100,1);
            CREATE TABLE StringIds(id,value);
            INSERT INTO StringIds VALUES(1,'buildSpectrum'),(2,'cudaLaunchKernel'),
                (3,'cudaStreamSynchronize'),(4,'cudaMemcpyAsync');
            CREATE TABLE CUPTI_ACTIVITY_KIND_RUNTIME(start,end,globalTid,correlationId,nameId);
            INSERT INTO CUPTI_ACTIVITY_KIND_RUNTIME VALUES
                (1,2,101,1,2),(10,12,102,2,2),(11,13,102,3,4),(14,30,102,4,3);
            CREATE TABLE CUPTI_ACTIVITY_KIND_KERNEL(start,end,globalPid,correlationId,shortName);
            INSERT INTO CUPTI_ACTIVITY_KIND_KERNEL VALUES (3,7,100,1,1),(12,20,100,2,1);
            CREATE TABLE ENUM_CUDA_MEMCPY_OPER(id,label);
            INSERT INTO ENUM_CUDA_MEMCPY_OPER VALUES(1,'Host-to-Device');
            CREATE TABLE CUPTI_ACTIVITY_KIND_MEMCPY(start,end,globalPid,correlationId,copyKind,bytes);
            INSERT INTO CUPTI_ACTIVITY_KIND_MEMCPY VALUES(15,24,100,3,1,500);
        """)
        report = trace.analyze(db)
        self.assertEqual(report["workers"], 1)
        self.assertEqual(report["kernels"][0]["calls"], 1)
        self.assertEqual(report["copies"][0]["bytes"], 500)
        self.assertEqual(report["transfer_details"][0]["host_ms"], 2e-6)
        self.assertEqual(report["transfer_details"][0]["device_ms"], 9e-6)
        self.assertEqual(report["device_active_ms"], 12e-6)
        self.assertEqual(report["host_api"][0]["name"], "cudaStreamSynchronize")


if __name__ == "__main__":
    unittest.main()
