"""Test an unpacked, trusted EMSphInx desktop package on its target platform."""

import argparse
import hashlib
import json
import os
import re
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_macos_paths(binary):
    # Removing NULs also catches ASCII path prefixes in UTF-16 and UTF-32.
    data = binary.read_bytes().replace(b"\0", b"")
    for prefix in (b"/Users/", b"/var/folders/", b"/tmp/"):
        require(prefix not in data, f"Local build path embedded in {binary.name}")


def check_masters(database):
    require(database.is_dir(), "Missing SHTdatabase in a build expected to include masters")
    for name in ("LICENSE", "README.md", "DatabaseConventions.md"):
        require((database / name).stat().st_size, f"Empty database notice {name}")
    # Hash paths and contents, sorted identically on Windows, Linux and macOS.
    # This fingerprint corresponds to EMsoft-org/SHTdatabase at 7d41f76.
    root = database / "EBSD"
    names = sorted(p.relative_to(root).as_posix() for p in root.rglob("*.sht"))
    require(len(names) == 600, f"Expected 600 masters, found {len(names)}")
    digest = hashlib.sha256()
    for name in names:
        digest.update(name.encode() + b"\0" + hashlib.sha256((root / name).read_bytes()).digest())
    require(digest.hexdigest() == "cf4f74cb484a5d01a99051cd87be2b2a97e300d6f91b7b3bca51b67b2ccecfbf",
            "Bundled master files differ from the pinned database")
    print("Verified all 600 EBSD masters")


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
    if sys.platform == "darwin":
        check_macos_paths(gui)
    for name in ("IndexEBSD", "MasterXcorr", "PatternRepack", "EBSPDims", "ShtWisdom", "mp2sht", "sht2png"):
        binary = binaries / (name + ext)
        require(binary.is_file(), f"Missing {name}")
        if sys.platform == "darwin":
            check_macos_paths(binary)
    notices = ["NOTICE", "EMSphInx", "miniz", "SHTfile", "FFTW", "FFTW-COPYRIGHT", "HDF5"]
    if os.name == "nt" or sys.platform == "darwin":
        notices += ["wxWidgets", "wxWidgets-LGPL", "wxWidgets-GPL"]
    if os.name == "nt":
        notices += ["libpng", "jpeg", "libtiff", "zlib", "regex"]
        if args.backend == "CUDA":
            notices.append("NVIDIA-CUDA")
        for pattern in ("vcruntime*.dll", "msvcp*.dll"):
            require(not list(binaries.glob(pattern)), "Unexpected bundled Microsoft runtime")
    for name in notices:
        require((resources / "licenses" / (name + ".txt")).stat().st_size, f"Empty notice for {name}")
    readme = (resources / "README.txt").read_text(encoding="utf-8")
    metadata = re.match(r"EMSphInx (\S+) +(\S+) +[^\n]+\nBuild ([a-f0-9]+)\n", readme)
    require(metadata is not None and metadata[2] == args.backend, "Unexpected release metadata")
    source = f"EMSphInx-{metadata[1]}-g{metadata[3]}-source.zip"
    require(source in readme, f"Missing matching source archive name {source}")
    if args.with_masters:
        check_masters(database)
    else:
        require(not database.exists(), "Unexpected bundled database. Reconfigure with -DEMSPHINX_BUNDLE_MASTERS=OFF")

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
    nickel = example / "input data" / "Ni {20kV 75.7deg}.sht"
    require(hashlib.sha256(nickel.read_bytes()).hexdigest() ==
            "56ee6a55f15149ca37d546656f5389b2f569d8d2ac3dab54cada9969c376efa4",
            "Unexpected nickel master in the example")
    outputs = ("indexed scan.h5", "indexed scan.ang", "ipf.png", "quality.png")
    require(not any((example / name).exists() for name in outputs), "Example includes stale results")
    index = binaries / ("IndexEBSD" + ext)

    def run(*cmd, environment=env):
        return subprocess.check_output(cmd, env=environment, cwd=example, stderr=subprocess.STDOUT,
                                       encoding="utf-8", errors="replace", timeout=180)

    version = run(index, "--version").strip()
    print(version)
    require(version == f"IndexEBSD {metadata[1]}:{metadata[3]} {args.backend}",
            "Executable and package metadata disagree")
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
    masters.add_argument("--with-masters", action="store_true", help="verify the optional legacy SHTdatabase")
    masters.add_argument("--without-masters", dest="with_masters", action="store_false",
                         help="require the default package without SHTdatabase")
    options = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        try:
            check(options, Path(temp))
        except (OSError, ValueError, subprocess.SubprocessError) as error:
            parser.exit(1, f"{error}\n{getattr(error, 'output', '')}\n")
