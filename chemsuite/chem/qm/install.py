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

"""Fetching xtb: one archive for this machine, checked before it is kept.

**Nothing of xtb ships.** It is too large to put in the installer against the size check in
``docs/ROADMAP.md`` §1, and the upstream project publishes no macOS binary at all, so a bundle
would mean building one ourselves for the machine this is most often developed on. Instead it is
downloaded once, on request, from a release of chemsuite's own — the pattern
:mod:`chemsuite.apps.extractor.recognize.models` already uses for the recognition weights and the
pKa model uses for its own.

A release of ours rather than conda-forge directly, for three reasons: it pins exactly the build
that ``docs/qm/x0-review.md`` measured, it is a plain ``.tar.gz`` rather than a ``.conda`` package
(a zip of zstd-compressed tarballs, and ``compression.zstd`` only arrives in Python 3.14, past
this project's 3.11–3.13), and it is one place to put the LGPL text and the written offer of
source beside the binary.

**xtb is LGPL-3.0-or-later.** It is redistributed unmodified and run as a separate program over
files; it is never imported into the app's interpreter and is not a pip dependency. The license
and a NOTICE naming the version, the upstream tag and where its corresponding source is go into
the same folder as the binary, as ``apps/viewer/dock/bin`` does for AutoDock Vina.

This module is Qt-free and takes the folder to work in, as ``models.download`` does; the
application passes its own cache folder.
"""

from __future__ import annotations

import hashlib
import os
import platform
import shutil
import stat
import sys
import tarfile
from dataclasses import dataclass
from pathlib import Path

from chemsuite.core.download import DownloadError, Opener, download_file
from chemsuite.core.jobs import CancelToken, Progress, check

from .errors import NotInstalled, QmError
from .program import BINARY, Program, beside

#: the release of chemsuite's own that carries the binaries
RELEASE = "qm-xtb-1"
URL = f"https://github.com/hunterp5/chemsuite/releases/download/{RELEASE}/"
#: the upstream version in that release, for the NOTICE and for what the review measured.
#: **Not to be raised without measuring the new build**: xtb 6.8.0's macOS build fails every
#: drug-sized geometry optimization inside a second, where 6.7.1 does all of them, and single
#: points succeed on both — so nothing short of ``scripts/review/qm_bench.py`` catches it
#: (``docs/qm/x0-review.md``).
VERSION = "6.7.1"
PURPOSE = "the xtb semi-empirical engine"
CHUNK = 1 << 20


@dataclass(frozen=True)
class Archive:
    """One machine's xtb: the file in the release, its size and its digest.

    *sha256* empty means **this platform is not pinned yet**: the release has no build for it, or
    the build was never measured. Nothing is downloaded in that state — an unpinned download is
    the one thing this module exists to prevent.
    """

    name: str
    size: int
    sha256: str

    @property
    def pinned(self) -> bool:
        return bool(self.sha256)


#: ``(sys.platform, machine)`` → the archive to fetch. ``scripts/build_xtb_release.py`` builds
#: the archives and prints their sizes and digests. It builds Windows' and Linux's too, but nobody
#: has run those, so they are not in the release and stay unpinned: the download is refused there
#: with a message saying so.
ARCHIVES: dict[tuple[str, str], Archive] = {
    ("darwin", "arm64"): Archive(
        f"xtb-{VERSION}-macos-arm64.tar.gz",
        21_044_371,
        "4cde0f14a5fae8aae42149213ec420b08b3e02bf44c68c118bcca27e41ee7811",
    ),
    ("darwin", "amd64"): Archive(
        f"xtb-{VERSION}-macos-x86_64.tar.gz",
        45_643_858,
        "1c8978a6ce13de784fbe833d2ab118ded1192cce95f57843241d3038c47e44d0",
    ),
    ("linux", "amd64"): Archive(f"xtb-{VERSION}-linux-x86_64.tar.gz", 0, ""),
    ("linux", "arm64"): Archive(f"xtb-{VERSION}-linux-aarch64.tar.gz", 0, ""),
    ("win32", "amd64"): Archive(f"xtb-{VERSION}-windows-x86_64.tar.gz", 0, ""),
}


def machine() -> str:
    """This machine's architecture, spelled as :data:`ARCHIVES` spells it."""
    found = platform.machine().lower()
    if found in ("amd64", "x86_64", "x64"):
        return "amd64"
    if found in ("arm64", "aarch64"):
        return "arm64"
    return found


def archive(key: tuple[str, str] | None = None) -> Archive:
    """The archive for this machine, or raise :class:`~.errors.NotInstalled` naming the machine."""
    where = key or (sys.platform, machine())
    found = ARCHIVES.get(where)
    if found is None:
        raise NotInstalled(f"chemsuite has no xtb build for {where[0]} {where[1]}.")
    if not found.pinned:
        raise NotInstalled(
            f"chemsuite's xtb build for {where[0]} {where[1]} is not published yet. "
            "Install xtb yourself and set its path in Settings \u25b8 External."
        )
    return found


def megabytes(where: Archive | None = None) -> int:
    """How large the download is, for the question that asks whether to start it."""
    return round((where or archive()).size / 1e6)


def installed(folder: Path) -> Path | None:
    """The xtb inside *folder* if it is there, else None."""
    found = folder / "bin" / BINARY
    return found if found.is_file() else None


def program(folder: Path, *, threads: int = 1) -> Program:
    """The downloaded xtb in *folder*, ready to run.

    Raises :class:`~.errors.NotInstalled` when it is not there, so the caller can offer to fetch
    it. A chemist who has their own xtb does not come through here at all: their path comes from
    ``chemsuite.core.external_tools.resolve`` and goes to
    :func:`chemsuite.chem.qm.program.configured`.
    """
    binary = installed(folder)
    if binary is None:
        raise NotInstalled("xtb has not been downloaded yet.")
    return Program(str(binary), beside(binary), threads)


def download(
    folder: Path,
    *,
    cancel: CancelToken | None = None,
    progress: Progress | None = None,
    opener: Opener | None = None,
) -> Path:
    """Fetch xtb into *folder* and unpack it: the binary's path.

    A canceled or broken download goes on where it stopped, as the recognition models' does. The
    archive is checked against its digest before anything is unpacked, and is deleted if it is not
    the file it should be.
    """
    already = installed(folder)
    if already is not None:
        return already
    wanted = archive()
    folder.mkdir(parents=True, exist_ok=True)
    held = folder / f"{wanted.name}.new"  # no finished name until it has been checked
    try:
        download_file(
            URL + wanted.name, held, purpose=PURPOSE, opener=opener, cancel=cancel,
            report=lambda got: _tell(progress, got, wanted.size),
        )  # fmt: skip
    except DownloadError as error:
        raise QmError(str(error)) from error
    _verify(held, wanted, cancel)
    return _unpack(held, folder)


def install(source: Path, folder: Path, *, cancel: CancelToken | None = None) -> Path:
    """Unpack an archive already on this machine into *folder*: the binary's path.

    For a machine with no network, and for the PC, which takes the same file the Mac measured.
    """
    wanted = archive()
    if not source.is_file():
        raise QmError(f"There is no file at {source}.")
    folder.mkdir(parents=True, exist_ok=True)
    held = folder / f"{wanted.name}.new"
    try:
        shutil.copyfile(source, held)
    except OSError as error:
        held.unlink(missing_ok=True)
        raise QmError(f"{source.name} cannot be copied: {error}") from error
    _verify(held, wanted, cancel)
    return _unpack(held, folder)


def _tell(progress: Progress | None, done: int, total: int) -> None:
    if progress is not None:
        progress(done, total)


def _verify(path: Path, wanted: Archive, cancel: CancelToken | None) -> None:
    """Check the archive's digest, and delete it when it is not the file it should be."""
    digest = hashlib.sha256()
    with open(path, "rb") as held:
        while block := held.read(CHUNK):
            check(cancel)
            digest.update(block)
    if digest.hexdigest() != wanted.sha256:
        path.unlink(missing_ok=True)
        raise QmError(f"{wanted.name} is not the file it should be, and was not kept.")


def _unpack(held: Path, folder: Path) -> Path:
    """Unpack the checked archive into *folder*, flattening its one top-level directory.

    The archive holds ``xtb-<version>/bin/xtb``, its libraries in ``lib`` (on Windows they are in
    ``bin``) and ``share/xtb/…``; what is wanted is those three directly inside *folder*, so that
    xtb finds its libraries and :func:`.program.beside` the parameters from the binary.
    ``filter="data"`` refuses a member that would write outside the folder it is unpacked into —
    the digest has already been checked, so this is only the second lock on the same door.
    """
    into = folder / "unpacking"
    if into.exists():
        shutil.rmtree(into, ignore_errors=True)
    try:
        with tarfile.open(held, "r:gz") as archived:
            archived.extractall(into, filter="data")
    except (OSError, tarfile.TarError) as error:
        shutil.rmtree(into, ignore_errors=True)
        raise QmError(f"xtb's archive could not be unpacked: {error}") from error
    finally:
        held.unlink(missing_ok=True)
    _move(into, folder)
    shutil.rmtree(into, ignore_errors=True)
    binary = installed(folder)
    if binary is None:
        raise QmError("xtb's archive has no bin/xtb in it.")
    _make_runnable(binary)
    return binary


def _move(into: Path, folder: Path) -> None:
    """Move the archive's folders out of its top-level directory into *folder*.

    ``bin`` goes last: :func:`installed` looks for the binary, so a move broken off halfway is not
    taken for an xtb that is ready.
    """
    roots = [child for child in into.iterdir() if child.is_dir()]
    top = roots[0] if len(roots) == 1 and not (into / "bin").is_dir() else into
    for name in ("lib", "share", "bin"):
        source = top / name
        if not source.is_dir():
            continue
        target = folder / name
        if target.exists():
            shutil.rmtree(target, ignore_errors=True)
        shutil.move(str(source), str(target))


def _make_runnable(binary: Path) -> None:
    """Give the binary its executable bit, which a tarball can lose on the way through.

    :func:`chemsuite.apps.viewer.dock.vina.executable` fixes the same thing for the bundled Vina
    when an install drops the permission.
    """
    if os.name == "nt":
        return
    mode = binary.stat().st_mode
    binary.chmod(mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
