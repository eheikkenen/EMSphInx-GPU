"""Build a user-local CUDA installer from a trusted Windows x64 Release build."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
WINDOWS = ROOT / "packaging/windows"


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def package(stage, payload, components):
    """Require the exact tested runtime pair but never embed vendor DLLs."""
    readme = (stage / "README.txt").read_text(encoding="utf-8")
    match = re.match(r"EMSphInx (\d+\.\d+\.\d+(?:-[a-z0-9.]+)?) +CUDA +Windows x64\nBuild ([a-f0-9]+)\n", readme)
    if not match:
        raise ValueError("Expected a versioned Windows x64 CUDA installation")
    for item in ("bin/IndexEBSD.exe", "bin/EMSphInxEBSD.exe", "licenses/NVIDIA-CUDA.txt",
                 "licenses/EMSphInx.txt", "licenses/FFTW.txt", "example/index.nml"):
        if not (stage / item).is_file():
            raise ValueError(f"Missing {item}")
    files = [p for p in sorted(stage.rglob("*")) if p.is_file()]
    required = {stage / "bin" / part["dll"]: part["dll_sha256"] for part in components}
    if {p for p in files if p.suffix.lower() == ".dll"} != set(required):
        raise ValueError("Unexpected DLLs in the install tree. Check the toolkit and use static dependencies.")
    for dll, expected in required.items():
        if sha256(dll) != expected:
            raise ValueError(f"{dll.name} differs from the pinned NVIDIA download. Check packaging/windows/cuda.json.")
    with zipfile.ZipFile(payload, "w", zipfile.ZIP_DEFLATED) as archive:
        for path in files:
            if path not in required:
                archive.write(path, path.relative_to(stage).as_posix())
    return match.groups()


def build(build_dir, output, cmake):
    manifest = json.loads((WINDOWS / "cuda.json").read_text(encoding="utf-8"))
    compiler = Path(os.environ["SystemRoot"]) / "Microsoft.NET/Framework64/v4.0.30319/csc.exe"
    if not compiler.is_file():
        raise ValueError("Install the .NET Framework 4.x C# compiler on the Windows build machine")
    with tempfile.TemporaryDirectory(prefix="emsph-") as tmp:
        work = Path(tmp)
        stage = work / "install"
        subprocess.run([cmake, "--install", build_dir, "--config", "Release", "--prefix", stage], check=True)
        version, revision = package(stage, work / "app.zip", manifest["components"])
        values = {"@ASSEMBLY_VERSION@": version.split("-")[0] + ".0",
                  "@BUILD@": f"{version}-g{revision}", "@TOOLKIT@": manifest["toolkit"],
                  "@SIZE@": str(round(sum(p["size"] for p in manifest["components"]) / 2**20))}
        for name in ("Setup.cs", "setup.manifest"):
            text = (WINDOWS / (name + ".in")).read_text(encoding="utf-8")
            for key, value in values.items():
                text = text.replace(key, value)
            (work / name).write_text(text, encoding="utf-8-sig")
        setup = work / f"EMSphInx-{version}-g{revision}-Windows-x64-CUDA-Setup.exe"
        libraries = ["System.IO.Compression", "System.IO.Compression.FileSystem", "System.Net.Http",
                     "System.Windows.Forms", "System.Drawing", "Microsoft.CSharp", "System.Web.Extensions"]
        subprocess.run([compiler, "/nologo", "/optimize+", "/platform:x64", "/target:winexe",
                        "/win32icon:" + str(ROOT / "icons/sphinx.ico"), "/win32manifest:setup.manifest",
                        "/out:" + setup.name, "/resource:app.zip,app.zip",
                        "/resource:" + str(WINDOWS / "cuda.json") + ",cuda.json",
                        *("/r:" + lib + ".dll" for lib in libraries), "Setup.cs"], cwd=work, check=True)
        output.mkdir(parents=True, exist_ok=True)
        target = output / setup.name
        target.write_bytes(setup.read_bytes())
        with target.with_suffix(".exe.sha256").open("w", encoding="ascii", newline="\n") as sums:
            sums.write(f"{sha256(target)}  {target.name}\n")
        print("Created", target)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path, help="completed cuda-gui-release build directory")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cmake", default="cmake")
    args = parser.parse_args()
    if os.name != "nt":
        parser.error("Run this builder on Windows x64")
    try:
        build(args.build.resolve(), args.output.resolve(), args.cmake)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"{error}\n")
