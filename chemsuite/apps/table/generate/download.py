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
"""Fetching REINVENT's prior models, and checking they are what they claim to be.

The four priors phase 1 needs come to about 294 MB, so:

- each file is written to ``<name>.part`` and renamed only when complete, so a finished file is
  never a truncated one, and a file already in the folder is not fetched again;
- an interrupted ``.part`` resumes with an HTTP range request where the server allows it;
- a cancel stops within one chunk and keeps the ``.part`` for next time.

**Every file is verified before it is kept.** Zenodo publishes an md5 per file and chemsuite
pins a SHA-256 of its own (``docs/generate/phase0.md`` §2a); a file that matches neither its size
nor both digests is deleted rather than left to be loaded. These are model weights that another
interpreter will unpickle, so a silently corrupted or substituted file is not something to carry
on with. Retrosynthesis' data is only checked for length, which is the weaker guarantee; this is
deliberately stricter.

Downloads go through :mod:`chemsuite.core.download` (HTTPS only, the audit log, the IT policy's
``network_allowed``). The *opener* is injectable so tests run without a network.
"""

from __future__ import annotations

import hashlib
import logging
from pathlib import Path

from chemsuite.core.download import DownloadError, Opener, download_file
from chemsuite.core.jobs import CancelToken, Progress, check

from .priors import NEEDED, PURPOSE, PriorFile, missing

log = logging.getLogger(__name__)

CHUNK = 1 << 20  # 1 MiB, for hashing


def download_priors(
    folder: Path | str,
    *,
    opener: Opener | None = None,
    cancel: CancelToken | None = None,
    progress: Progress | None = None,
) -> list[PriorFile]:
    """Fetch into *folder* the priors that are not there yet, and return the ones fetched."""
    folder = Path(folder).expanduser()
    folder.mkdir(parents=True, exist_ok=True)
    todo = missing(folder)
    done_bytes = 0
    total_bytes = sum(item.size for item in todo)

    def report(extra: int) -> None:
        if progress is not None:
            progress((done_bytes + extra) >> 20, max(total_bytes, done_bytes + extra) >> 20)

    fetched: list[PriorFile] = []
    for item in todo:
        check(cancel)
        written = download_file(
            item.url,
            folder / item.name,
            purpose=PURPOSE,
            opener=opener,
            cancel=cancel,
            report=report,
        )
        _verify(folder / item.name, item)
        done_bytes += written
        report(0)
        fetched.append(item)
    return fetched


def _verify(path: Path, item: PriorFile) -> None:
    """Check *path* against its pinned size and digests, deleting it if it does not match."""
    size = path.stat().st_size
    if size != item.size:
        _discard(path)
        raise DownloadError(
            f"{item.name} is {size:,} bytes, not the {item.size:,} it should be. It was not kept."
        )
    md5, sha256 = _digests(path)
    if md5 != item.md5 or sha256 != item.sha256:
        _discard(path)
        raise DownloadError(
            f"{item.name} does not match its published checksum, so it was not kept. "
            "Download it again; if it fails twice, the copy being served has changed."
        )


def _digests(path: Path) -> tuple[str, str]:
    """The file's md5 (Zenodo's own) and SHA-256 (ours), in one pass over it."""
    md5 = hashlib.md5()
    sha256 = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(CHUNK), b""):
            md5.update(block)
            sha256.update(block)
    return md5.hexdigest(), sha256.hexdigest()


def _discard(path: Path) -> None:
    log.warning("deleting %s: it is not the file it should be", path.name)
    path.unlink(missing_ok=True)


def approx_megabytes() -> int:
    """How much a full download is, for the button that offers it."""
    return sum(item.size for item in NEEDED) >> 20
