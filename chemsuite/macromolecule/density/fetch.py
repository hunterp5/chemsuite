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
"""Downloading a deposited map: an X-ray entry's from PDBe, a cryo-EM entry's from EMDB.

Both archives' data are CC0 (wwPDB usage policy). Every file comes through
:mod:`chemsuite.core.download` (HTTPS only, audited, refused when IT policy turns the network
off), into a cache folder the caller names; only the entry's ID is sent, and a file already in
the folder is used again rather than fetched twice. Maps are never shipped.

- **PDBe** (``www.ebi.ac.uk/pdbe/entry-files``) computes each X-ray entry's 2Fo-Fc map
  (``{id}.ccp4``) and its Fo-Fc difference map (``{id}_diff.ccp4``) from the deposited data. An
  entry with no map answers 404 (V0 checked ``4hhb`` and ``1hvr``), which reads "no map".
- **EMDB** (``files.wwpdb.org/pub/emdb``) keeps each cryo-EM map as deposited, gzipped.
"""

from __future__ import annotations

import re
import urllib.error
from pathlib import Path

from chemsuite.core.download import DownloadError, Opener, download_file
from chemsuite.core.jobs import CancelToken

PDBE, EMDB = "pdbe", "emdb"
SOURCES = {PDBE: "PDBe (X-ray)", EMDB: "EMDB (cryo-EM)"}
MAP, DIFFERENCE = "map", "difference"
PDBE_URLS = {
    MAP: "https://www.ebi.ac.uk/pdbe/entry-files/{id}.ccp4",
    DIFFERENCE: "https://www.ebi.ac.uk/pdbe/entry-files/{id}_diff.ccp4",
}
EMDB_URL = "https://files.wwpdb.org/pub/emdb/structures/EMD-{n}/map/emd_{n}.map.gz"
CREDITS = {
    PDBE: "Map computed by PDBe (EMBL-EBI) from the deposited data, CC0",
    EMDB: "Map deposited in EMDB, CC0",
}
_PDB_ID = re.compile(r"^[0-9][A-Za-z0-9]{3}$")
_EMDB_ID = re.compile(r"^(?:EMD-?)?([0-9]{4,6})$", re.IGNORECASE)


class NoMap(DownloadError):
    """The archive has no map for this entry."""


def pdb_id(text: str) -> str | None:
    """*text* as a four-character PDB ID in lower case (PDBe's file names), or None."""
    text = text.strip()
    return text.lower() if _PDB_ID.match(text) else None


def emdb_number(text: str) -> str | None:
    """The number of an EMDB entry written ``EMD-3488``, ``emd3488`` or ``3488``, or None."""
    found = _EMDB_ID.match(text.strip())
    return found.group(1) if found else None


def url(source: str, code: str, kind: str = MAP) -> str:
    """Where *source* keeps entry *code*'s map of *kind* (EMDB keeps no difference map)."""
    if source == PDBE:
        return PDBE_URLS[kind].format(id=code)
    return EMDB_URL.format(n=code)


def file_name(source: str, code: str, kind: str = MAP) -> str:
    return url(source, code, kind).rsplit("/", 1)[1]


def fetch(
    source: str,
    code: str,
    folder: Path,
    kind: str = MAP,
    *,
    opener: Opener | None = None,
    cancel: CancelToken | None = None,
) -> Path:
    """Entry *code*'s map of *kind* from *source*, in *folder* (fetched unless already there).
    :class:`NoMap` when the archive has none, :class:`DownloadError` for anything else."""
    folder.mkdir(parents=True, exist_ok=True)
    target = folder / file_name(source, code, kind)
    if target.is_file():
        return target
    what = f"EMD-{code}" if source == EMDB else code.upper()
    noun = "difference map" if kind == DIFFERENCE else "map"
    try:
        download_file(
            url(source, code, kind), target, purpose=f"{SOURCES[source]} {noun} of {what}",
            opener=opener, cancel=cancel,
        )  # fmt: skip
    except DownloadError as err:
        cause = err.__cause__
        if isinstance(cause, urllib.error.HTTPError) and cause.code == 404:
            raise NoMap(f"{SOURCES[source]} has no {noun} for {what}.") from err
        raise
    return target
