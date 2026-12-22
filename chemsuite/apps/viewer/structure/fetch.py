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
"""Downloading a structure by its ID: a PDB entry, its PDB-REDO model, or an AlphaFold model.

Every file comes through :mod:`chemsuite.core.download`, so it is HTTPS only, audited, and
refused when IT policy turns the network off. Only the ID is sent.

- **RCSB PDB** (``files.rcsb.org``): the entry's mmCIF file. IDs are the classic four
  characters (``1ATP``: a digit, then three letters or digits) or the extended form
  (``pdb_00001atp``).
- **PDB-REDO** (``pdb-redo.eu``): the entry re-refined, and often rebuilt, from its deposited
  data by PDB-REDO (Joosten et al., IUCrJ 2014, 1, 213). Its files are free of copyright for
  any use; users credit PDB-REDO and the original authors (pdb-redo.eu/license). Only entries
  with diffraction data have one.
- **AlphaFold DB** (``alphafold.ebi.ac.uk``), by UniProt accession (``P17612``, or an isoform,
  ``P17612-2``): the API names the current model file, which is read from the same server.
  CC-BY-4.0 (Jumper et al., Nature 2021; Bertoni et al., Nucleic Acids Res. 2025). The model's
  B-factors hold pLDDT, its per-residue confidence (0 to 100), which ``meta`` records
  (:data:`B_HOLDS`) so the viewer opens it colored by confidence.

Where a structure came from, and how to credit it, is kept in ``meta`` (:data:`CREDIT`).
"""

from __future__ import annotations

import gzip
import json
import re
from dataclasses import replace

from chemsuite.core.download import DownloadError, Opener, fetch_bytes
from chemsuite.core.jobs import CancelToken

from . import io
from .model import Structure

RCSB = "rcsb"
PDB_REDO = "pdb_redo"
ALPHAFOLD = "alphafold"
SOURCES = {RCSB: "RCSB PDB", PDB_REDO: "PDB-REDO", ALPHAFOLD: "AlphaFold DB"}

URL = "https://files.rcsb.org/download/{id}.cif.gz"
REDO_URL = "https://pdb-redo.eu/db/{id}/{id}_final.cif"
AFDB_API = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"
AFDB_FILES = "https://alphafold.ebi.ac.uk/files/"  # the only place a model file is read from
API_MAX_BYTES = 1 << 20

#: ``meta`` keys: what the B-factor field holds (:data:`PLDDT` for predicted models), how to
#: credit the structure, and the model version a database gave it
B_HOLDS = "b_factor"
PLDDT = "pLDDT"
CREDIT = "credit"
VERSION = "version"
REDO_CREDIT = (
    "PDB-REDO (Joosten et al., IUCrJ 2014), re-refined from the PDB entry {id} and its "
    "original authors' data"
)
AFDB_CREDIT = (
    "AlphaFold DB, CC-BY-4.0 (Jumper et al., Nature 2021; Bertoni et al., Nucleic Acids Res. 2025)"
)

_CLASSIC = re.compile(r"^[1-9][A-Za-z0-9]{3}$")
_EXTENDED = re.compile(r"^pdb_[0-9]{4}[A-Za-z0-9]{4}$", re.IGNORECASE)
#: UniProt's accession format (uniprot.org/help/accession_numbers), with an isoform's ``-N``
_UNIPROT = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-[0-9]+)?$"
)


def normalise(text: str, source: str = RCSB) -> str | None:
    """The ID as the source writes it (``1ATP``, ``pdb_00001atp``, ``P17612``), or None if it
    is not one."""
    text = text.strip()
    if source == ALPHAFOLD:
        return text.upper() if _UNIPROT.match(text.upper()) else None
    if _CLASSIC.match(text):
        return text.upper()
    if _EXTENDED.match(text):
        if source == PDB_REDO:  # PDB-REDO knows the classic IDs only
            classic = text[-4:]
            return classic.upper() if text[4:8] == "0000" and _CLASSIC.match(classic) else None
        return text.lower()
    return None


def problem(text: str, source: str = RCSB) -> str | None:
    """Why ``text`` is not an ID of ``source`` (None when it is)."""
    accession = source == ALPHAFOLD
    if not text.strip():
        return "Enter a UniProt accession" if accession else "Enter a PDB ID"
    if normalise(text, source) is not None:
        return None
    if accession:
        return f"“{text.strip()}” is not a UniProt accession (such as P17612)"
    return f"“{text.strip()}” is not a PDB ID (four characters, such as 1ATP)"


def fetch(
    code: str,
    source: str = RCSB,
    *,
    opener: Opener | None = None,
    cancel: CancelToken | None = None,
) -> Structure:
    """Download and read ``code`` from ``source``. Raises DownloadError (a ProteinFileError
    when the file cannot be read)."""
    found = normalise(code, source)
    if found is None:
        raise DownloadError(problem(code, source) or "not an ID")
    if source == ALPHAFOLD:
        return _alphafold(found, opener, cancel)
    if source == PDB_REDO:
        return _redo(found, opener, cancel)
    data = fetch_bytes(URL.format(id=found), purpose=f"PDB entry {found}", opener=opener,
                       cancel=cancel)  # fmt: skip
    try:
        text = gzip.decompress(data).decode("utf-8", errors="replace")
    except (OSError, EOFError) as err:
        raise DownloadError(f"{found} did not come back as a gzipped mmCIF file") from err
    structure: Structure = io.parse(text, io.MMCIF)
    return structure


def _redo(code: str, opener: Opener | None, cancel: CancelToken | None) -> Structure:
    url = REDO_URL.format(id=code.lower())
    try:
        data = fetch_bytes(url, purpose=f"PDB-REDO model of {code}", opener=opener,
                           cancel=cancel)  # fmt: skip
    except DownloadError as err:
        if "HTTP 404" in str(err) or "HTTP 500" in str(err):  # its answer for an unknown entry
            raise DownloadError(
                f"PDB-REDO has no model of {code} (it re-refines entries with diffraction data)"
            ) from err
        raise
    structure = _read(data, f"The PDB-REDO model of {code}")
    meta = {**structure.meta, CREDIT: REDO_CREDIT.format(id=code)}
    return replace(structure, meta=meta)


def _alphafold(accession: str, opener: Opener | None, cancel: CancelToken | None) -> Structure:
    try:
        data = fetch_bytes(AFDB_API.format(acc=accession), purpose=f"AlphaFold DB {accession}",
                           opener=opener, cancel=cancel, max_bytes=API_MAX_BYTES)  # fmt: skip
    except DownloadError as err:
        if "HTTP 404" in str(err):
            raise DownloadError(f"AlphaFold DB has no model of {accession}") from err
        raise
    record = _record(data, accession)
    url = record.get("cifUrl")
    if not isinstance(url, str) or not url.startswith(AFDB_FILES):
        raise DownloadError(f"AlphaFold DB named no model file for {accession}")
    model = fetch_bytes(url, purpose=f"AlphaFold DB model of {accession}", opener=opener,
                        cancel=cancel)  # fmt: skip
    structure = _read(model, f"The AlphaFold model of {accession}")
    meta = {**structure.meta, B_HOLDS: PLDDT, CREDIT: AFDB_CREDIT, "method": "Predicted"}
    title = ", ".join(
        str(record[key])
        for key in ("uniprotDescription", "gene", "organismScientificName")
        if isinstance(record.get(key), str) and record[key]
    )
    if title:
        meta["title"] = f"AlphaFold model: {title}"
    if isinstance(record.get("latestVersion"), int):
        meta[VERSION] = str(record["latestVersion"])
    return replace(structure, meta=meta)


def _record(data: bytes, accession: str) -> dict:
    """The API's record of the model of ``accession`` (its own, not an isoform's)."""
    try:
        records = json.loads(data)
    except ValueError as err:  # bad JSON or bad UTF-8
        raise DownloadError(f"AlphaFold DB's answer for {accession} could not be read") from err
    if not isinstance(records, list):
        raise DownloadError(f"AlphaFold DB's answer for {accession} could not be read")
    records = [r for r in records if isinstance(r, dict)]
    if not records:
        raise DownloadError(f"AlphaFold DB has no model of {accession}")
    wanted = f"AF-{accession}-F1"
    return next((r for r in records if r.get("entryId") == wanted), records[0])


def _read(data: bytes, what: str) -> Structure:
    """A plain (or gzipped) mmCIF file."""
    if data[:2] == b"\x1f\x8b":
        try:
            data = gzip.decompress(data)
        except (OSError, EOFError) as err:
            raise DownloadError(f"{what} did not come back as an mmCIF file") from err
    structure: Structure = io.parse(data.decode("utf-8", errors="replace"), io.MMCIF)
    return structure


def name_of(structure: Structure, fallback: str, source: str = RCSB) -> str:
    """The name to show a structure under: its ID, else ``fallback`` (``-REDO`` after a
    PDB-REDO model's, so it stands apart from the entry itself)."""
    name = str(structure.meta.get("id") or fallback).upper()
    return f"{name}-REDO" if source == PDB_REDO else name


def source_label(structure: Structure, code: str, source: str = RCSB) -> str:
    """Where the structure came from, as the document records it (``PDB 1ATP``)."""
    if source == ALPHAFOLD:
        entry = str(structure.meta.get("id") or code)
        version = structure.meta.get(VERSION)
        return f"AlphaFold DB {entry}" + (f" v{version}" if version else "")
    return f"PDB-REDO {code}" if source == PDB_REDO else f"PDB {code}"


def holds_plddt(structure: Structure) -> bool:
    """True when the structure's B-factors are pLDDT (a predicted model's confidence)."""
    return structure.meta.get(B_HOLDS) == PLDDT
