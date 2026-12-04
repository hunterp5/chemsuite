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

"""Download the hERG and microsomal-clearance training data at pinned digests.

    .venv/Scripts/python.exe scripts/admet/fetch.py

The files land in ``samples/admet/snapshot``, which is local test data and is not committed —
the same arrangement as ``samples/permeability/``. Nothing downloaded here ever ships; what
ships is the ``.csqm`` archive fitted from it. docs/ADMET_PLAN.md holds the design.

Two sources, both attribution-only, so a model fitted from them can ship under
GPL-3.0-or-later with credit in a NOTICE:

* **hERG** — Zenodo record 8359714 v5 (Arab, Egghe, Laukens, Chen, Barakat & Bittremieux,
  *J. Chem. Inf. Model.* 2023, doi:10.1021/acs.jcim.3c01301), **CC BY 4.0**. One ``.rar``
  holding three cardiac channels; only the hERG folder is read. Its development set is 22,246
  compounds with pIC50, and it carries two external test sets capped at Tanimoto 0.6 and 0.7
  against the training chemistry — a real out-of-domain check, which is why this record is
  preferred over the same authors' earlier CSV (Zenodo 5807719, also CC BY 4.0, 8,879 rows).
* **Human liver microsomal intrinsic clearance** — Fang et al. 2023 (doi:10.1021/acs.jcim.3c00160),
  Biogen's public ADME set, **MIT**. The same file ``scripts/permeability/fetch.py`` pins, fetched
  again here so this script stands alone.

**The hERG archive is a RAR**, which Python cannot read and GNU tar will not open. Windows ships
libarchive as ``C:/Windows/System32/tar.exe`` and macOS's own ``tar`` is libarchive too; both
read it. :func:`extract_herg` tries those and reports what to install if neither works.
"""

from __future__ import annotations

import argparse
import hashlib
import platform
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

from chemsuite.core.download import fetch_bytes

REPO = Path(__file__).resolve().parents[2]
DESTINATION = REPO / "samples" / "admet" / "snapshot"

#: The Zenodo record every digest below was taken at, and its only data file.
ZENODO_RECORD = "8359714"
_ZENODO = f"https://zenodo.org/records/{ZENODO_RECORD}/files"

#: Biogen's public ADME set, at the commit ``scripts/permeability/fetch.py`` also pins.
BIOGEN_COMMIT = "b00df003de117ce9e5b381afd886095c5f2af2d5"
_BIOGEN = (
    f"https://raw.githubusercontent.com/molecularinformatics/Computational-ADME/{BIOGEN_COMMIT}"
)

#: The three files inside the archive that this work reads. The other six are Nav1.5 and
#: Cav1.2, which the same curation would cover and which are a follow-up, not scope today.
HERG_MEMBERS = (
    "dataset/hERG/data_herg_dev.csv",
    "dataset/hERG/eval_set_herg_60.csv",
    "dataset/hERG/eval_set_herg_70.csv",
)


@dataclass(frozen=True)
class Source:
    """One file to fetch: where it comes from, and what it must hash to."""

    name: str
    url: str
    sha256: str
    #: bytes the file has, as a second opinion on the digest
    size: int
    #: lines including the header, for a text file; None for an archive
    rows: int | None
    note: str


FILES = (
    Source(
        "herg_cardiac_dataset.rar",
        f"{_ZENODO}/dataset.rar?download=1",
        "bb2270e55c7989b29b3de1a77c34dd8aac4fcc6e766b5d27c3be06663148fbab",
        739019,
        None,
        "hERG pIC50, continuous (Zenodo 8359714, CC BY 4.0)",
    ),
    Source(
        "biogen_adme_public_3521.csv",
        f"{_BIOGEN}/ADME_public_set_3521.csv",
        "2cfabc2667740c224487876c33b23124159ef43294e0f9e4d926cb6276c95a3b",
        0,  # filled by --update-digests; the row count is the check that matters here
        3522,
        "HLM CLint, continuous but censored at the LOQ (MIT)",
    ),
    Source(
        "biogen_LICENSE.txt",
        f"{_BIOGEN}/LICENSE",
        "06557ca6eeee99c162df4e5e819167c6103f35faffb51f7b0a4833905280a740",
        0,
        21,
        "the MIT license for the file above; ships beside the model",
    ),
)

#: What the hERG CSVs must be once unpacked. Pinned separately from the archive because the
#: extraction tool is the machine's, not ours: a tool that silently mangled line endings or
#: dropped a row would otherwise go unnoticed.
MEMBER_ROWS = {
    "data_herg_dev.csv": 22247,
    "eval_set_herg_60.csv": 251,
    "eval_set_herg_70.csv": 474,
}


def count_rows(data: bytes) -> int:
    """Lines in *data*, header included. Not a CSV parse: a cheap second opinion on the digest."""
    return data.count(b"\n") + (1 if data and not data.endswith(b"\n") else 0)


def download(source: Source, into: Path) -> bytes:
    """Fetch *source* and write it under *into*, returning what was fetched."""
    data = fetch_bytes(source.url, purpose="ADMET training data")
    into.mkdir(parents=True, exist_ok=True)
    (into / source.name).write_bytes(data)
    return data


def libarchive_tar() -> str | None:
    """A ``tar`` that reads RAR: Windows' own, or the system one on macOS."""
    if platform.system() == "Windows":
        windows = Path("C:/Windows/System32/tar.exe")
        return str(windows) if windows.is_file() else None
    return shutil.which("tar")


def extract_herg(archive: Path, into: Path) -> list[Path]:
    """Unpack the three hERG CSVs from *archive* into ``into/herg``.

    Returns the files written, newest extraction each time: the archive is small and a stale
    half-extraction is worse than redoing it.
    """
    tool = libarchive_tar()
    if tool is None:
        raise SystemExit(
            "No tar that reads RAR was found. The hERG data is a .rar, which Python cannot\n"
            "read. On Windows use C:/Windows/System32/tar.exe (part of Windows 10 and later);\n"
            "on macOS the system tar is libarchive and reads it. Otherwise unpack\n"
            f"  {archive}\n"
            "by hand so that the three files below sit in\n"
            f"  {into / 'herg'}\n"
            "  " + "\n  ".join(Path(member).name for member in HERG_MEMBERS)
        )
    folder = into / "herg"
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)
    try:
        # a fixed tool and our own paths, never a shell
        subprocess.run(
            [tool, "-xf", str(archive), "-C", str(folder), *HERG_MEMBERS],
            check=True,
            capture_output=True,
        )
    except subprocess.CalledProcessError as err:
        raise SystemExit(
            f"{tool} could not unpack {archive.name}:\n"
            f"{err.stderr.decode('utf-8', 'replace').strip()}\n"
            "If this tar is GNU tar it cannot read RAR; see the note above."
        ) from err
    except OSError as err:
        raise SystemExit(f"Could not run {tool}: {err}") from err

    written = []
    for member in HERG_MEMBERS:
        found = folder / member
        if not found.is_file():
            raise SystemExit(f"{tool} ran but did not write {member}.")
        moved = folder / found.name
        if found != moved:
            found.replace(moved)
        written.append(moved)
    shutil.rmtree(folder / "dataset", ignore_errors=True)
    return written


def check_members(files: list[Path]) -> list[str]:
    """Row counts of the unpacked CSVs against :data:`MEMBER_ROWS`."""
    wrong = []
    for path in files:
        rows = count_rows(path.read_bytes())
        want = MEMBER_ROWS[path.name]
        mark = "ok" if rows == want else "MISMATCH"
        print(f"  {path.name:28s} {rows:6d} lines  {mark}")
        if rows != want:
            wrong.append(f"  {path.name}: expected {want} lines, found {rows}")
    return wrong


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--into", type=Path, default=DESTINATION, help="where to put the files")
    parser.add_argument(
        "--update-digests",
        action="store_true",
        help="print the digests of what was downloaded instead of checking them, to pin them",
    )
    arguments = parser.parse_args(argv[1:])

    print(f"two ADMET sources -> {arguments.into}")
    wrong = []
    for source in FILES:
        data = download(source, arguments.into)
        found, rows = hashlib.sha256(data).hexdigest(), count_rows(data)
        if arguments.update_digests:
            print(f'        "{found}",\n        {len(data)},\n        {rows},  # {source.name}')
            continue
        bad = found != source.sha256
        if source.rows is not None and rows != source.rows:
            bad = True
        if source.size and len(data) != source.size:
            bad = True
        if bad:
            wrong.append(
                f"  {source.name}\n    expected {source.sha256}"
                f"\n    found    {found} ({len(data)} bytes, {rows} lines)"
            )
        size = len(data) / 1e6
        print(f"  {source.name:30s} {size:5.1f} MB  {'MISMATCH' if bad else 'ok':8s} {source.note}")

    if wrong:
        print(
            "\nWhat is served now is not what these digests were taken from. That is the pin\n"
            "doing its job: find out what changed upstream before measuring anything against\n"
            "it, then rerun with --update-digests to pin the new files deliberately.\n"
            + "\n".join(wrong),
            file=sys.stderr,
        )
        return 1

    if not arguments.update_digests:
        print("\nunpacking the hERG archive")
        bad_members = check_members(
            extract_herg(arguments.into / "herg_cardiac_dataset.rar", arguments.into)
        )
        if bad_members:
            print(
                "\nThe archive unpacked to something other than it did when these counts were\n"
                "pinned. Check the extraction tool before measuring anything against it.\n"
                + "\n".join(bad_members),
                file=sys.stderr,
            )
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
