"""Check locally built EMSphInx DEBs against the build host's Ubuntu repositories."""

import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile


def output(*args):
    return subprocess.check_output(args, text=True, stderr=subprocess.STDOUT)


def check(archive, work):
    # Ignore packages installed on the build host, including the development kits.
    status = work / "status"
    status.touch()
    plan = output("apt-get", "--simulate", "--no-install-recommends", "install",
                  "-o", f"Dir::State::status={status}", archive.resolve())
    selected = set(re.findall(r"^Inst ([^ :]+)", plan, re.MULTILINE))

    root = work / "root"
    output("dpkg-deb", "--extract", archive, root)
    programs = sorted((root / "usr/bin").glob("*"))
    if not (root / "usr/bin/IndexEBSD").is_file():
        raise ValueError("missing usr/bin/IndexEBSD")

    # ldd includes indirect dependencies such as the GTK libraries used by wx.
    libraries = set()
    for program in programs:
        listing = output("ldd", program)
        if "not found" in listing:
            raise ValueError(f"{program.name} has unresolved dependencies\n{listing}")
        for path in re.findall(r"=> (/.+?) \(0x", listing):
            libraries.add(Path(path).resolve())
    if not libraries:
        raise ValueError("no shared libraries found")

    owners = output("dpkg-query", "--search", *sorted(libraries))
    missing = sorted({row.split(":", 1)[0] for row in owners.splitlines()} - selected)
    if missing:
        raise ValueError("APT would omit " + ", ".join(missing))
    print(f"{archive.name} passed for {len(programs)} programs and {len(libraries)} libraries")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packages", nargs="+", type=Path, help="trusted local .deb files")
    args = parser.parse_args()
    os.environ["LC_ALL"] = "C"
    os.environ.pop("LD_LIBRARY_PATH", None)
    os.environ.pop("LD_PRELOAD", None)
    for archive in args.packages:
        with tempfile.TemporaryDirectory() as tmp:
            try:
                check(archive, Path(tmp))
            except (OSError, ValueError, subprocess.CalledProcessError) as error:
                parser.exit(1, f"{archive.name} failed\n{getattr(error, 'output', None) or error}\n")
