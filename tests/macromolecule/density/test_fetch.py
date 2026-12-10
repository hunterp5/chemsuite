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
"""Fetching deposited maps (a stub opener: no network)."""

from __future__ import annotations

import io
import urllib.error

import pytest

from chemsuite.core.download import DownloadError
from chemsuite.core.settings import POLICY_ENV
from chemsuite.macromolecule.density import fetch


class Opener:
    def __init__(self, body: bytes = b"MAP data", error: int = 0) -> None:
        self.body, self.error = body, error
        self.urls: list[str] = []

    def __call__(self, request, timeout=None):
        self.urls.append(request.full_url)
        if self.error:
            raise urllib.error.HTTPError(request.full_url, self.error, "Not Found", {}, None)
        response = io.BytesIO(self.body)
        response.headers = {"Content-Length": str(len(self.body))}
        return response


@pytest.fixture(autouse=True)
def network(tmp_path, monkeypatch):
    monkeypatch.setenv(POLICY_ENV, str(tmp_path / "no-policy.json"))


def test_ids():
    assert fetch.pdb_id(" 1O08 ") == "1o08" and fetch.pdb_id("pdb_00001o08") is None
    assert fetch.pdb_id("O108") is None
    assert fetch.emdb_number("EMD-3488") == "3488" == fetch.emdb_number("emd3488")
    assert fetch.emdb_number("3488") == "3488" and fetch.emdb_number("EMD-12") is None


def test_urls():
    assert fetch.url(fetch.PDBE, "1o08") == "https://www.ebi.ac.uk/pdbe/entry-files/1o08.ccp4"
    assert fetch.url(fetch.PDBE, "1o08", fetch.DIFFERENCE).endswith("/1o08_diff.ccp4")
    assert fetch.url(fetch.EMDB, "3488") == (
        "https://files.wwpdb.org/pub/emdb/structures/EMD-3488/map/emd_3488.map.gz"
    )


def test_fetched_once_then_kept(tmp_path):
    opener = Opener()
    path = fetch.fetch(fetch.PDBE, "1o08", tmp_path / "maps", opener=opener)
    assert path.name == "1o08.ccp4" and path.read_bytes() == b"MAP data"
    again = fetch.fetch(fetch.PDBE, "1o08", tmp_path / "maps", opener=opener)
    assert again == path and len(opener.urls) == 1


def test_a_404_says_there_is_no_map(tmp_path):
    with pytest.raises(fetch.NoMap, match=r"PDBe \(X-ray\) has no difference map for 4HHB"):
        fetch.fetch(fetch.PDBE, "4hhb", tmp_path, fetch.DIFFERENCE, opener=Opener(error=404))
    with pytest.raises(DownloadError) as other:
        fetch.fetch(fetch.EMDB, "3488", tmp_path, opener=Opener(error=500))
    assert not isinstance(other.value, fetch.NoMap)
    assert not list(tmp_path.glob("*.ccp4")) and not list(tmp_path.glob("*.gz"))
