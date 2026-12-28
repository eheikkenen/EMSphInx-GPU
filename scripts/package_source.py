"""Export the committed source plus the six pinned dependency archives used by desktop builds."""
import argparse
import hashlib
from pathlib import Path
import re
import subprocess
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT, text=True).strip()


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def package(version, dependencies, output):
    if not re.fullmatch(r"[0-9]+\.[0-9]+\.[0-9]+(?:-[a-z0-9.]+)?", version):
        raise ValueError("Invalid release version")
    revision = git("rev-parse", "HEAD")
    short = git("rev-parse", "--short", revision)
    prefix = f"EMSphInx-{version}/"
    filename = f"EMSphInx-{version}-g{short}-source.zip"
    manifest = git("show", f"{revision}:packaging/dependency-sources.sha256")
    output.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=output) as tmp:
        archive = Path(tmp) / filename
        git("archive", "--format=zip", f"--prefix={prefix}", f"--output={archive}", revision)
        with zipfile.ZipFile(archive, "a") as bundle:
            for entry in manifest.splitlines():
                expected, name = entry.split()
                path = dependencies / name
                if path.name != name or sha256(path) != expected:
                    raise ValueError(f"Wrong dependency source archive for {name}")
                bundle.write(path, prefix + "offline-sources/" + name, compress_type=zipfile.ZIP_STORED)
        with zipfile.ZipFile(archive) as bundle:
            metadata = bundle.read(prefix + "packaging/revision.txt").decode().split()
            if metadata != [short, git("show", "-s", "--format=%ct", revision)] or bundle.testzip():
                raise ValueError("Source ZIP verification failed")
        checksum = sha256(archive)
        archive.replace(output / filename)
    with (output / (filename + ".sha256")).open("w", encoding="ascii", newline="\n") as sums:
        sums.write(f"{checksum}  {filename}\n")
    print(f"Created {output / filename} from {revision}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("version", help="desktop release version, e.g. 0.3.0-rc.1")
    parser.add_argument("--dependencies", required=True, type=Path, help="directory of original source archives")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    try:
        package(args.version, args.dependencies.resolve(), args.output.resolve())
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"{error}\n")
