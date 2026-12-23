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
"""REINVENT's public prior models: which exist, and what each one must hash to.

The priors are AstraZeneca's, Apache-2.0, © 2026, published on Zenodo as record 20701824 (v2,
concept DOI ``10.5281/zenodo.15641296``). They are not shipped with chemsuite: they are fetched
on request into a folder the user can point at, and nothing is ever loaded from them by the app
itself — only by REINVENT, in its own interpreter.

Every file is pinned three ways. The size and md5 are Zenodo's own published values; the SHA-256
is chemsuite's, computed when the files were first fetched and checked (``docs/generate/phase0.md``
§2a), because Zenodo publishes no SHA-256 of its own.

Three of the seven files are recorded here but never fetched: ``pepinvent.prior`` is for peptides,
and the two ``*_transformer_pubchem`` priors write atom-map numbers into their SMILES
(``[CH3:0][CH2:0]c1…``), which would have to be stripped. They are pinned so that a folder filled
in by hand can still be recognized, and so a later phase has the numbers already.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from chemsuite.core.settings import Settings

from .config import PRIORS_TOOL, Generator

#: the Zenodo record the files come from (v2, published 2026-06-15)
RECORD = 20701824
BASE_URL = f"https://zenodo.org/records/{RECORD}/files"
PURPOSE = "REINVENT4 prior models"


@dataclass(frozen=True)
class PriorFile:
    name: str
    size: int
    md5: str
    sha256: str
    #: fetched for the generators phase 1 offers; the rest are recognized but never downloaded
    used: bool = True

    @property
    def url(self) -> str:
        return f"{BASE_URL}/{self.name}?download=1"


PRIORS: tuple[PriorFile, ...] = (
    PriorFile(
        "libinvent.prior",
        94_756_131,
        "fea30c293909216fe183bb0d1b7ca432",
        "03e6cbe8a53e59a4ac3aa6728d041f1957bdd07b5eefdf2cfc5c8591036075af",
    ),
    PriorFile(
        "linkinvent.prior",
        94_754_999,
        "437bef6b6b67a2d940fb1784714e91b0",
        "3b8ac84f77c2c6b40f4c43aaf472f6d798ed906a37fbeb43f6648769b61f454b",
    ),
    PriorFile(
        "pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior",
        81_205_029,
        "97a16081c3b5897b9e900d2f448e0bf6",
        "3bdf03adb4e77f21a1d344adcb8b2e18f06004cf9b9f276e412c5a7c4468ea31",
    ),
    PriorFile(
        "reinvent_pubchem.prior",
        23_528_840,
        "75052d5e93b2470e9c6684d369704f5f",
        "fe8cd1678452ad292a8f93e97cb19a85959b729e17113e157180d5e69ae89ef3",
    ),
    PriorFile(
        "pepinvent.prior",
        79_930_042,
        "550a19d0fa55f087c17d47207d51a899",
        "4dd907a2ae4a2cfeb3d68d3c378e2073c4717f2f690b2e1e3d508f585dd2d823",
        used=False,
    ),
    PriorFile(
        "libinvent_transformer_pubchem.prior",
        80_297_026,
        "347a89797dde6876fbf040c5df4e3b9b",
        "4876dc45f1362d434b03ff4df2ad43f59f7721b93d6bd16f51374c93975bf3f2",
        used=False,
    ),
    PriorFile(
        "linkinvent_transformer_pubchem.prior",
        80_162_056,
        "d4caa92a6e20c9337603738b039f903e",
        "3c79ee1b5e7d48d381d1e24b0ef77cc318b091abd100963cb334ecca63384320",
        used=False,
    ),
)
PRIOR_BY_NAME = {item.name: item for item in PRIORS}
#: what the four generators need, together
NEEDED: tuple[PriorFile, ...] = tuple(item for item in PRIORS if item.used)
APPROX_BYTES = sum(item.size for item in NEEDED)


def priors_folder(settings: Settings, fallback: Path, text: str = "") -> Path:
    """Where the prior files are: the folder set in Settings, else *fallback*.

    *fallback* is the app's own cache folder, which only the Qt side can work out, so it is
    handed in rather than looked up here. *text* wins while a Settings dialog is open.
    """
    raw = (text or "").strip() or settings.tool_paths.get(PRIORS_TOOL, "").strip()
    return Path(raw).expanduser() if raw else fallback


def prior_for(generator: Generator, folder: Path) -> Path:
    """The prior file *generator* samples from, inside *folder*. Not checked for existence."""
    return folder / generator.prior


def missing(folder: Path) -> list[PriorFile]:
    """The priors phase 1 needs that are not in *folder*, or are there at the wrong size.

    Only the size is looked at: hashing 294 MB on every dialog that opens would be felt. The
    hashes are checked once, when a file is downloaded
    (:mod:`chemsuite.apps.table.generate.download`).
    """
    absent = []
    for item in NEEDED:
        path = folder / item.name
        if not path.is_file() or path.stat().st_size != item.size:
            absent.append(item)
    return absent
