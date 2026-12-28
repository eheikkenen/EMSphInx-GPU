"""Exercise a trusted CUDA setup in disposable Windows folders, without creating shortcuts."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from build_windows_setup import WINDOWS, sha256
from check_desktop import require


def check(args, work):
    expected = args.setup.with_suffix(".exe.sha256").read_text().split()[0]
    require(sha256(args.setup) == expected, "Setup checksum mismatch")
    parts = json.loads((WINDOWS / "cuda.json").read_text())["components"]
    exe = Path(shutil.copyfile(args.setup, work / "Setup.exe"))
    root = work / "Installed CUDA"
    system = Path(os.environ["SystemRoot"])
    env = {k: v for k, v in os.environ.items() if not k.startswith(("EMSPHINX_", "CUDA"))}
    env["PATH"] = os.pathsep.join(map(str, (system / "System32", system)))
    for key in ("APPDATA", "LOCALAPPDATA", "TEMP", "TMP"):
        (work / key).mkdir()
        env[key] = str(work / key)

    def install(folder, error=None):
        result = subprocess.run([exe, "--install-only", folder, "--accept-nvidia-license"],
                                cwd=work, env=env, capture_output=True, timeout=1200)
        log = (result.stdout + result.stderr).decode(errors="replace")
        if error is None:
            require(result.returncode == 0, "Install failed\n" + log)
        else:
            require(result.returncode != 0 and error in log, "Unexpected setup result\n" + log)
        require(not list(work.glob(".emsphinx-*")), "Setup left temporary files")

    def archive(part):
        return work / Path(part["path"]).name

    def supply(part):
        source = args.offline / archive(part).name
        require(sha256(source) == part["sha256"], f"Invalid offline archive {source.name}")
        shutil.copyfile(source, archive(part))

    if args.offline:
        for part in parts:
            supply(part)
    install(root)
    for part in parts:
        require(sha256(root / "bin" / part["dll"]) == part["dll_sha256"], "Unexpected installed DLL")
        # Never change the supplied archives. Corrupt only the test copies.
        archive(part).write_bytes(b"invalid test archive")

    marker = root / "example" / "user file.txt"
    marker.write_text("keep me")
    install(root)  # No archive should be opened when both installed DLLs are valid.
    install(work / "APPDATA", "already exists")
    bad = work / "Corrupt"
    install(bad, "failed verification")
    require(not bad.exists(), "Failed setup published a partial installation")
    if args.offline:
        (root / "bin" / parts[0]["dll"]).write_bytes(b"invalid test DLL")
        supply(parts[0])
        install(root)
        require(sha256(root / "bin" / parts[0]["dll"]) == parts[0]["dll_sha256"], "Repair failed")
    require(marker.read_text() == "keep me", "Reinstallation changed the user's file")
    print("Setup checks passed. Comparing the installed GPU example.", flush=True)
    subprocess.run([sys.executable, "-B", Path(__file__).resolve().with_name("check_desktop.py"), root,
                    "--backend", "CUDA", "--compare", args.compare.resolve()],
                   check=True, env=env, cwd=work, timeout=240)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("setup", type=Path, help="locally built EXE with matching .exe.sha256")
    parser.add_argument("--compare", type=Path, required=True)
    parser.add_argument("--offline", type=Path, help="folder holding both unmodified NVIDIA ZIP files")
    parser.add_argument("--accept-nvidia-license", action="store_true", required=True,
                        help="run only if you accept the applicable NVIDIA CUDA terms")
    options = parser.parse_args()
    if os.name != "nt":
        parser.error("Run this test on Windows")
    try:
        with tempfile.TemporaryDirectory(prefix="EMSphInx test ") as temp:
            check(options, Path(temp))
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        parser.exit(1, f"{error}\n")
