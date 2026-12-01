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
"""Fetching from RCSB, PDB-REDO and AlphaFold DB, through a fake opener (no network)."""

from __future__ import annotations

import gzip
import io
import json
import urllib.error
from email.message import Message
from pathlib import Path

import numpy as np
import pytest

from chemsuite.core.download import DownloadError
from chemsuite.core.settings import POLICY_ENV
from chemsuite.macromolecule.look import colours
from chemsuite.macromolecule.structure import fetch

DATA = Path(__file__).resolve().parents[2] / "data" / "protein"
CRAMBIN = gzip.decompress((DATA / "1crn.cif.gz").read_bytes())
AF_CIF = "https://alphafold.ebi.ac.uk/files/AF-P17612-F1-model_v6.cif"


def record(entry: str = "AF-P17612-F1", url: str = AF_CIF, **more) -> dict:
    return {"entryId": entry, "cifUrl": url, "latestVersion": 6, "gene": "PRKACA",
            "uniprotDescription": "cAMP-dependent protein kinase catalytic subunit alpha",
            "organismScientificName": "Homo sapiens", **more}  # fmt: skip


class Server:
    """Answers each URL from a dict: bytes, or an HTTP status code."""

    def __init__(self, files: dict[str, bytes | int]) -> None:
        self.files = files
        self.asked: list[str] = []

    def __call__(self, request, timeout=None):
        url = request.full_url
        self.asked.append(url)
        found = self.files.get(url, 404)
        if isinstance(found, int):
            raise urllib.error.HTTPError(url, found, "Error", Message(), None)
        return io.BytesIO(found)


@pytest.fixture(autouse=True)
def online(tmp_path, monkeypatch):
    monkeypatch.setenv(POLICY_ENV, str(tmp_path / "none.json"))


def alphafold(records: object, files: dict | None = None) -> Server:
    api = fetch.AFDB_API.format(acc="P17612")
    return Server({api: json.dumps(records).encode(), AF_CIF: CRAMBIN, **(files or {})})


def test_ids_follow_the_source() -> None:
    assert fetch.normalise(" 1atp ") == "1ATP"
    assert fetch.normalise("pdb_00001atp") == "pdb_00001atp"
    assert fetch.normalise("pdb_00001atp", fetch.PDB_REDO) == "1ATP"
    assert fetch.normalise("pdb_12341atp", fetch.PDB_REDO) is None
    assert fetch.normalise("p17612", fetch.ALPHAFOLD) == "P17612"
    assert fetch.normalise("P17612-2", fetch.ALPHAFOLD) == "P17612-2"
    assert fetch.normalise("A0A022YWF9", fetch.ALPHAFOLD) == "A0A022YWF9"
    assert fetch.normalise("1ATP", fetch.ALPHAFOLD) is None
    assert fetch.normalise("P17612", fetch.RCSB) is None
    assert "UniProt accession" in (fetch.problem("1ATP", fetch.ALPHAFOLD) or "")
    assert fetch.problem("", fetch.ALPHAFOLD) == "Enter a UniProt accession"


def test_pdb_redo_reads_the_plain_mmcif_and_credits_it() -> None:
    url = "https://pdb-redo.eu/db/1crn/1crn_final.cif"
    server = Server({url: CRAMBIN})
    structure = fetch.fetch("1CRN", fetch.PDB_REDO, opener=server)
    assert server.asked == [url] and structure.n_atoms == 327
    assert "PDB-REDO" in structure.meta[fetch.CREDIT] and "1CRN" in structure.meta[fetch.CREDIT]
    assert fetch.name_of(structure, "1CRN", fetch.PDB_REDO) == "1CRN-REDO"
    assert fetch.source_label(structure, "1CRN", fetch.PDB_REDO) == "PDB-REDO 1CRN"
    assert not fetch.holds_plddt(structure)


def test_pdb_redo_says_when_it_has_no_model() -> None:
    server = Server({"https://pdb-redo.eu/db/2abc/2abc_final.cif": 500})  # its unknown-entry answer
    with pytest.raises(DownloadError, match="PDB-REDO has no model of 2ABC"):
        fetch.fetch("2abc", fetch.PDB_REDO, opener=server)


def test_alphafold_reads_the_model_the_api_names() -> None:
    isoform = record("AF-P17612-2-F1", AF_CIF.replace("F1", "2-F1"))
    server = alphafold([isoform, record()])
    structure = fetch.fetch("p17612", fetch.ALPHAFOLD, opener=server)
    assert server.asked == [fetch.AFDB_API.format(acc="P17612"), AF_CIF]  # its own, not the isoform
    meta = structure.meta
    assert fetch.holds_plddt(structure) and "CC-BY-4.0" in meta[fetch.CREDIT]
    assert meta["title"].startswith("AlphaFold model: cAMP-dependent") and "PRKACA" in meta["title"]
    assert meta[fetch.VERSION] == "6" and meta["method"] == "Predicted"
    assert fetch.source_label(structure, "P17612", fetch.ALPHAFOLD) == "AlphaFold DB 1CRN v6"


def test_alphafold_refuses_a_file_from_elsewhere() -> None:
    server = alphafold([record(url="https://example.org/AF-P17612-F1-model_v6.cif")])
    with pytest.raises(DownloadError, match="no model file"):
        fetch.fetch("P17612", fetch.ALPHAFOLD, opener=server)
    assert server.asked == [fetch.AFDB_API.format(acc="P17612")]


@pytest.mark.parametrize("answer", [[], {}, "not json"])
def test_alphafold_says_when_it_has_no_model(answer) -> None:
    api = fetch.AFDB_API.format(acc="P17612")
    body = answer.encode() if isinstance(answer, str) else json.dumps(answer).encode()
    with pytest.raises(DownloadError, match="AlphaFold DB"):
        fetch.fetch("P17612", fetch.ALPHAFOLD, opener=Server({api: body}))


def test_alphafold_says_when_it_does_not_know_the_accession() -> None:
    with pytest.raises(DownloadError, match="AlphaFold DB has no model of P17612"):
        fetch.fetch("P17612", fetch.ALPHAFOLD, opener=Server({}))  # the API's 404


def test_confidence_colors_in_alphafold_bands() -> None:
    server = alphafold([record()])
    structure = fetch.fetch("P17612", fetch.ALPHAFOLD, opener=server)
    per_residue = np.array([30.0, 60.0, 80.0, 95.0, 50.0, 90.0, 0.0])
    b = np.full(structure.n_atoms, 99.0)
    first = structure.res_start[: len(per_residue)]
    for residue, value in enumerate(per_residue):
        b[structure.residue_of == residue] = value
    b[first[3]] = 0.0  # an added hydrogen has no pLDDT: its residue's colors it
    from dataclasses import replace

    rgba = colours.colour(replace(structure, b=b), colours.CONFIDENCE)
    want = colours.PLDDT_COLORS[[0, 1, 2, 3, 0, 2]]
    assert np.allclose(rgba[first[:6], :3], want)
    assert np.allclose(rgba[first[6], :3], colours.NO_CONFIDENCE)
    crambin = fetch.io.parse(CRAMBIN.decode(), fetch.io.MMCIF)
    assert np.allclose(colours.colour(crambin, colours.CONFIDENCE)[:, :3], colours.NO_CONFIDENCE)


def test_a_predicted_model_opens_colored_by_confidence() -> None:
    from chemsuite.macromolecule.look.display import Display

    predicted = fetch.fetch("P17612", fetch.ALPHAFOLD, opener=alphafold([record()]))
    assert Display("af", "AF", predicted).scheme == colours.CONFIDENCE
    crambin = fetch.io.parse(CRAMBIN.decode(), fetch.io.MMCIF)
    assert Display("x", "X", crambin).scheme == colours.ELEMENT
