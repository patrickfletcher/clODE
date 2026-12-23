"""Check a built clODE wheel and sdist against their checkout and installed wheel."""

import argparse
from email.parser import BytesParser
from importlib.metadata import version
from pathlib import Path
import subprocess
import tarfile
import tomllib
from zipfile import ZipFile

import clode


ROOT = Path(__file__).resolve().parents[1]


def check_distribution(dist: Path, expected: str | None = None) -> None:
    installed = version("clode")
    if Path(clode.__file__).resolve().is_relative_to(ROOT / "clode"):
        raise ValueError("Run with python -I after installing the wheel")
    if clode.__version__ != installed or (expected is not None and installed != expected):
        raise ValueError(
            f"Version mismatch: expected {expected}, metadata {installed}, "
            f"clode.__version__ {clode.__version__}"
        )

    stem = f"clode-{installed}"
    wheel = dist / f"{stem}-py3-none-any.whl"
    sdist = dist / f"{stem}.tar.gz"
    if {p for p in dist.iterdir() if p.name != ".gitignore"} != {wheel, sdist}:
        raise ValueError(f"Expected only {wheel.name} and {sdist.name} in dist/")

    with ZipFile(wheel) as archive:
        wheel_files = {name: archive.read(name) for name in archive.namelist()}
    with tarfile.open(sdist) as archive:
        source_files = {}
        for member in archive.getmembers():
            if member.isdir():
                continue
            if not member.isfile() or not member.name.startswith(f"{stem}/"):
                raise ValueError(f"Unexpected sdist member {member.name}")
            source_files[member.name.split("/", 1)[1]] = archive.extractfile(member).read()

    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    tracked = subprocess.check_output(
        ["git", "ls-files", "--", "clode"], cwd=ROOT, text=True
    ).splitlines()
    sources = {path: (ROOT / path).read_bytes() for path in tracked}
    license_text = (ROOT / "docs/LICENSE.md").read_bytes()
    for files, metadata, license_path in (
        (wheel_files, f"{stem}.dist-info/METADATA", f"{stem}.dist-info/licenses/docs/LICENSE.md"),
        (source_files, "PKG-INFO", "docs/LICENSE.md"),
    ):
        headers = BytesParser().parsebytes(files[metadata], headersonly=True)
        for name, value in (
            ("Name", project["name"]),
            ("Version", installed),
            ("Requires-Python", project["requires-python"]),
            ("License-Expression", project["license"]),
        ):
            if headers[name] != value:
                raise ValueError(f"{metadata}: expected {name} {value}, got {headers[name]}")
        if files.get(license_path) != license_text:
            raise ValueError(f"Missing or changed {license_path}")
        for path, data in sources.items():
            if files.get(path) != data:
                raise ValueError(f"{metadata}: missing or changed {path}")
        for path in files:
            if path.startswith((".", "AGENTS.md")) or (
                path.startswith("clode/") and path not in sources
            ):
                raise ValueError(f"{metadata}: unexpected {path}")
    print(f"Verified {wheel.name} and {sdist.name} against {len(sources)} package files")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dist-dir", type=Path, default=ROOT / "dist")
    parser.add_argument("--expected-version")
    args = parser.parse_args()
    check_distribution(args.dist_dir, args.expected_version)
