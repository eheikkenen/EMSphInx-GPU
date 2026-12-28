"""Test an unpacked, trusted EMSphInx desktop package on its target platform."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_masters(database, corrected_titanium=False):
    for name in ("LICENSE", "README.md", "DatabaseConventions.md"):
        require((database / name).stat().st_size, f"Empty database notice {name}")
    # Hash paths and contents, sorted identically on Windows, Linux and macOS.
    # Pin each complete set separately so a missing replacement fails validation.
    root = database / "EBSD"
    names = sorted(p.relative_to(root).as_posix() for p in root.rglob("*.sht"))
    count = 600 if corrected_titanium else 598
    require(len(names) == count, f"Expected {count} masters, found {len(names)}")
    digest = hashlib.sha256()
    for name in names:
        digest.update(name.encode() + b"\0" + hashlib.sha256((root / name).read_bytes()).digest())
    expected = ("f4cbfb86c4d98ced1b48b91dc3d5d2fa60a3fe8b680514405cee13ba99dafd00" if corrected_titanium else
                "d990940714f404bf9f68ab5aad8aaf834b584bd0b58c89aaefbfcec50994a2a2")
    require(digest.hexdigest() == expected, "Bundled master files differ from the selected database")
    print(f"Verified all {count} EBSD masters")


def check(args, work):
    root = args.prefix.resolve()
    binaries = root / "bin"
    resources = root / "share/emsphinx" if sys.platform.startswith("linux") else root
    database = resources / "SHTdatabase"
    ext = ".exe" if os.name == "nt" else ""
    gui = binaries / ("EMSphInxEBSD" + ext)
    if sys.platform == "darwin":
        app = root / "EMSphInxEBSD.app/Contents"
        gui = app / "MacOS/EMSphInxEBSD"
        database = app / "Resources/SHTdatabase"
        subprocess.run(["/usr/bin/codesign", "--verify", "--strict", app.parent], check=True)
    require(gui.is_file(), f"Missing {gui}")
    for name in ("IndexEBSD", "MasterXcorr", "PatternRepack", "EBSPDims", "ShtWisdom", "mp2sht", "sht2png"):
        require((binaries / (name + ext)).is_file(), f"Missing {name}")
    for name in ("README.txt", "licenses/EMSphInx.txt", "licenses/miniz.txt", "licenses/SHTfile.txt"):
        require((resources / name).stat().st_size, f"Empty file {name}")
    if args.without_masters:
        require(not database.exists(), "Unexpected bundled database")
    else:
        check_masters(database, args.corrected_titanium)

    # Run as an ordinary user with a fresh cache and no backend overrides.
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("EMSPHINX_", "CUDA_", "LD_", "DYLD_"))}
    if os.name == "nt":
        system = Path(os.environ["SystemRoot"])
        env["PATH"] = os.pathsep.join(map(str, (system / "System32", system)))
        for lib in ("cufft", "cudart"):
            expected = 1 if args.backend == "CUDA" else 0
            require(len(list(binaries.glob(lib + "64_*.dll"))) == expected, f"Unexpected {lib} DLL count")
    cache = work / "cache"
    cache.mkdir()
    env.update(EMSPHINX_FFTW_CACHE_DIR=str(cache), EMSPHINX_GPU_DEBUG="1")
    example = shutil.copytree(resources / "example", work / "Test scan")
    outputs = ("indexed scan.h5", "indexed scan.ang", "ipf.png", "quality.png")
    require(not any((example / name).exists() for name in outputs), "Example includes stale results")
    index = binaries / ("IndexEBSD" + ext)

    def run(*cmd, environment=env):
        return subprocess.check_output(cmd, env=environment, cwd=example, stderr=subprocess.STDOUT,
                                       encoding="utf-8", errors="replace", timeout=180)

    version = run(index, "--version").strip()
    print(version)
    require(version.endswith(" " + args.backend) and ":unknown" not in version, "Unexpected build")
    log = run(index, "index.nml")
    if args.backend in ("CUDA", "Metal"):
        require("GPU cross-correlation assembly path active" in log and
                not any(s in log for s in ("falling back to FFTW", "assembly disabled",
                                            "GPU pattern pipeline unavailable")), log)
        print("Confirmed GPU correlation with default settings")
    for name in outputs:
        require((example / name).stat().st_size, f"Empty output {name}")
    report = json.loads(run(args.compare.resolve(), "reference.h5", outputs[0], environment=None))
    require(report["pass"] and report["pixels"] == 6, report)
    print(json.dumps(report))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", type=Path, help="directory containing bin, e.g. extracted/usr")
    parser.add_argument("--compare", type=Path, required=True, help="compare_ebsd test executable")
    parser.add_argument("--backend", choices=("CPU", "CUDA", "Metal"), required=True)
    masters = parser.add_mutually_exclusive_group()
    masters.add_argument("--without-masters", action="store_true", help="expect a build without SHTdatabase")
    masters.add_argument("--corrected-titanium", action="store_true", help="expect both corrected 20 kV Ti masters")
    options = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        try:
            check(options, Path(temp))
        except (OSError, ValueError, subprocess.SubprocessError) as error:
            parser.exit(1, f"{error}\n{getattr(error, 'output', '')}\n")
