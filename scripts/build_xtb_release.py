# This file is part of chemsuite.
# Copyright (C) 2026 Hunter Picard
#
# chemsuite is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# chemsuite is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with chemsuite.  If not, see <https://www.gnu.org/licenses/>.

"""The archives of the ``qm-xtb-1`` release, built from conda-forge's packages.

    python scripts/build_xtb_release.py OUT [--platform osx-arm64 ...]

**A developer's tool, not the app's**: it needs ``zstd`` and LLVM's ``objdump`` on ``PATH`` (macOS
has the second). It publishes nothing. What it writes to *OUT* is one ``.tar.gz`` a platform and
the lines ``chemsuite/chem/qm/install.py`` pins them with.

conda-forge and not upstream's own binaries: upstream has none for macOS, its Windows one is a
pre-release, and the build ``docs/qm/x0-review.md`` measured is conda-forge's. The packages are
listed in ``scripts/xtb_release``, each with its digest, so the same bytes come out again.

An archive holds ``bin/xtb``, the parameters, **the libraries xtb loads and no others** (found by
asking each file what it needs), every included package's license, and a NOTICE that says what each
one is and where its source is. The files are the packages' own, unmodified.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import re
import shutil
import subprocess
import sys
import tarfile
import zipfile
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from chemsuite.chem.qm.install import ARCHIVES, VERSION  # noqa: E402
from chemsuite.core.download import download_file  # noqa: E402

LISTS = ROOT / "scripts" / "xtb_release"
PLATFORMS = {
    "osx-arm64": ("darwin", "arm64"),
    "osx-64": ("darwin", "amd64"),
    "linux-64": ("linux", "amd64"),
    "linux-aarch64": ("linux", "arm64"),
    "win-64": ("win32", "amd64"),
}
#: what the operating system itself provides, so an archive does not carry it
SYSTEM = {
    "osx": re.compile(r"^(/usr/lib/|/System/)"),
    "linux": re.compile(r"^(lib(c|m|dl|rt|pthread)\.so\.\d+|ld-linux[\w-]*\.so\.\d+)$"),
    "win": re.compile(r"^(kernel32|user32|advapi32|msvcrt|ucrtbase|shell32|dbghelp|"
                      r"psapi|ntdll|api-ms-win-[\w-]+)\.dll$", re.IGNORECASE),
}  # fmt: skip
#: a recipe's first source address, on the key's own line or the first of a list under it
SOURCE = re.compile(r"^\s*-?\s*(?:url|git):[ \t]*(?:\n\s*-\s*)?(\S+)", re.MULTILINE)
#: GCC's runtime libraries: GPL-3.0 with the runtime exception, and libquadmath the LGPL-2.1
GCC = {"libgcc", "libgfortran", "libgfortran5", "libgomp"}
NEEDS = {
    "osx": re.compile(r"^\s+(\S+) \(compatibility version", re.MULTILINE),
    "linux": re.compile(r"^\s*NEEDED\s+(\S+)", re.MULTILINE),
    # what it imports, and what it hands calls on to: conda-forge's libblas.dll is nothing but
    # forwards to openblas.dll, which its imports do not mention
    "win": re.compile(r"(?:^\s*DLL Name:\s*|forwarded to )(\S+?\.dll)\b", re.MULTILINE | re.I),
}


@dataclass(frozen=True)
class Package:
    url: str
    sha256: str
    license: str

    @property
    def file(self) -> str:
        return self.url.rsplit("/", 1)[1]

    @property
    def name(self) -> str:
        return self.file.rsplit("-", 2)[0]

    @property
    def version(self) -> str:
        return self.file.rsplit("-", 2)[1]


def packages(platform: str) -> list[Package]:
    lines = (LISTS / f"{platform}.txt").read_text(encoding="utf-8").splitlines()
    split = [line.split() for line in lines if line and not line.startswith("#")]
    return [Package(url, digest, license.replace("_", " ")) for url, digest, license in split]


def fetched(package: Package, cache: Path) -> Path:
    """The package's file, checked against its digest whether or not it was here already."""
    held = cache / f"{package.sha256[:12]}-{package.file}"
    if not held.is_file():
        download_file(package.url, held, purpose="a package of the xtb release")
    if hashlib.sha256(held.read_bytes()).hexdigest() != package.sha256:
        held.unlink()
        raise SystemExit(f"{package.file} is not the file it should be")
    return held


def unpacked(held: Path, into: Path) -> Path:
    """A ``.conda`` package: a zip of two zstd tarballs, its files and what is said about them."""
    shutil.rmtree(into, ignore_errors=True)
    into.mkdir(parents=True)
    with zipfile.ZipFile(held) as package:
        for member in package.namelist():
            if member.endswith(".tar.zst"):
                done = subprocess.run(["zstd", "-dc"], input=package.read(member),
                                      capture_output=True, check=True)  # fmt: skip
                with tarfile.open(fileobj=io.BytesIO(done.stdout)) as files:
                    files.extractall(into, filter="data")
    return into


def needs(binary: Path, system: str) -> list[str]:
    """The libraries *binary* asks for by name, the operating system's own left out."""
    flags = ["--macho", "--dylibs-used"] if system == "osx" else ["-p"]
    done = subprocess.run(["objdump", *flags, str(binary)], capture_output=True, text=True,
                          check=True)  # fmt: skip
    found = [name for name in NEEDS[system].findall(done.stdout) if not SYSTEM[system].match(name)]
    return sorted({name.rsplit("/", 1)[-1] for name in found} - {binary.name})


def source_of(tree: Path) -> str:
    """Where the package's own recipe took its source from."""
    for name in ("meta.yaml", "rendered_recipe.yaml", "recipe.yaml"):
        recipe = tree / "info" / "recipe" / name
        if recipe.is_file():
            urls = SOURCE.findall(recipe.read_text(encoding="utf-8"))
            if urls:
                return urls[0].strip("'\"")
    return ""


NOTICE = """xtb {version}, as chemsuite downloads it

xtb is the semi-empirical extended tight-binding program of the Grimme group,
LGPL-3.0-or-later: https://github.com/grimme-lab/xtb (tag v{version}).

chemsuite runs it as a separate program. The files here are conda-forge's own
builds, unmodified, taken from the packages below. Each package's license is in
the folder named after it. The source of each is at the address given, and
conda-forge's recipe and patches for it are at
https://github.com/conda-forge/<package>-feedstock. If any of these addresses
stops working, ask for the source at https://github.com/hunterp5/chemsuite/issues.

Any of the libraries may be replaced by a build of your own with the same name.
"""


def build(platform: str, out: Path, cache: Path) -> Path:
    system = platform.split("-")[0]
    listed = packages(platform)
    with ThreadPoolExecutor(6) as pool:
        held = list(pool.map(lambda package: fetched(package, cache), listed))
    trees = {
        package.name: unpacked(file, cache / platform / package.name)
        for package, file in zip(listed, held, strict=True)
    }
    prefix = "Library/" if system == "win" else ""
    libraries = "Library/bin" if system == "win" else "lib"
    binary = trees["xtb"] / f"{prefix}bin" / ("xtb.exe" if system == "win" else "xtb")
    taken: dict[str, Path] = {f"bin/{binary.name}": binary}
    used, waiting, seen = {"xtb"}, [binary], set()
    while waiting:
        for name in needs(waiting.pop(), system):
            if name.lower() in seen:
                continue
            seen.add(name.lower())
            # A name can be a link into another package's file (libblas is OpenBLAS), so both are
            # looked for by name, and the file and its license come from where it really is.
            owner, real = _library(name, trees, libraries)
            used |= owner
            taken[f"{'bin' if system == 'win' else 'lib'}/{name}"] = real
            waiting.append(real)
    for held_file in sorted((trees["xtb"] / f"{prefix}share" / "xtb").glob("param_*")):
        taken[f"share/xtb/{held_file.name}"] = held_file
    said = [NOTICE.format(version=VERSION)]
    for package in listed:
        if package.name not in used:
            continue
        source = source_of(trees[package.name])
        texts = [f for f in (trees[package.name] / "info" / "licenses").rglob("*") if f.is_file()]
        if not texts and package.name in GCC:  # conda-forge's hold none, so they come from GCC's
            texts = sorted((LISTS / "gcc").iterdir())
        if not texts or not source:
            raise SystemExit(f"{platform}: {package.name} says no license or no source")
        for text in texts:
            taken[f"share/licenses/{package.name}/{text.name}"] = text
        said.append(f"{package.name} {package.version}  ({package.license})\n"
                    f"  package  {package.url}\n  source   {source}\n")  # fmt: skip
    archive = out / ARCHIVES[PLATFORMS[platform]].name
    _write(archive, taken, "\n".join(said))
    return archive


def _library(name: str, trees: dict[str, Path], folder: str) -> tuple[set[str], Path]:
    owners, wanted = set(), name
    for _step in range(8):
        for package, tree in trees.items():
            for held in (tree / folder).glob("*"):
                if held.name.lower() != wanted.lower():
                    continue
                owners.add(package)
                if not held.is_symlink():
                    return owners, held
                wanted = Path(held.readlink()).name
                break
            else:
                continue
            break
        else:
            break
    raise SystemExit(f"nothing listed provides {name}")


def _write(archive: Path, taken: dict[str, Path], notice: str) -> None:
    """The same bytes every time: sorted, and no times or owners."""
    top = f"xtb-{VERSION}"
    files = {name: path.read_bytes() for name, path in taken.items()}
    files["share/licenses/NOTICE.txt"] = notice.encode()
    with (
        open(archive, "wb") as raw,
        gzip.GzipFile("", "wb", 9, raw, mtime=0) as packed,
        tarfile.open(fileobj=packed, mode="w", format=tarfile.PAX_FORMAT) as out,
    ):
        for name in sorted(files):
            info = tarfile.TarInfo(f"{top}/{name}")
            info.size = len(files[name])
            info.mode = 0o755 if name.startswith(("bin/", "lib/")) else 0o644
            out.addfile(info, io.BytesIO(files[name]))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out", type=Path)
    parser.add_argument("--platform", choices=PLATFORMS, action="append")
    args = parser.parse_args()
    cache = args.out / "packages"
    cache.mkdir(parents=True, exist_ok=True)
    for platform in args.platform or PLATFORMS:
        made = build(platform, args.out, cache)
        digest = hashlib.sha256(made.read_bytes()).hexdigest()
        print(PLATFORMS[platform], made.name, made.stat().st_size, digest, flush=True)


if __name__ == "__main__":
    main()
