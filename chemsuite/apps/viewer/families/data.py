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
"""The shipped family data (``data/<key>.json``, written by ``scripts/build_families.py``).

Each file holds a family's profiles, built from Pfam seed alignments (CC0), its reference
sequence from UniProtKB (CC BY 4.0, credited in ``data/NOTICE.txt``) and its region
definitions. The GPCRs' profile and helices come from GPCRdb's alignment (CC BY 4.0, credited
there too). :data:`SHA256` pins every file and a test checks it.
"""

from __future__ import annotations

import json
from functools import cache
from pathlib import Path

import numpy as np

from ..align import matrices
from .model import KINDS, Family, Profile, RegionDef

DATA = Path(__file__).with_name("data")
FORMAT = 1
#: the families, in the order they are searched and listed, with each file's SHA-256
SHA256 = {
    "kinase": "28f81e4c1e7ab3a89acf3b80274c0fee2c03856a8bf85fe38fc4db638e3369fc",
    "gpcr_a": "07156f6b6510f3adf3f4dde9cd774ece2cd9f12216153622254d70f64dd9f4e7",
    "gpcr_b1": "2cde09ada8b2c89488ce96f7e34c753c464973a2ea85d94238fcb4a1bd0c59cd",
    "gpcr_b2": "25673007d6b78d6176b4f11145bc79f2c9b1a0ed3d6c4d0f0cc5056ba67a3127",
    "gpcr_c": "60b3a387cf1e4293613ef5d2ba25315913b85fffeabb248f7396adc264ec0d4f",
    "gpcr_f": "17e89930b0e4a5ca988a3ad7265892f81a78223e4b85fde87feb79075f6bc146",
    "vft": "a1e4e5026be1cfc26ca35abd571e2de8b13680ca7487fbabba6b159bce7d0ec4",
    "nr_dbd": "29081751f80ccd016f2666f0f5269ae9f87cbbb2868bd43024f6d09a5e294a31",
    "nr_lbd": "9fb6514735d188b774629f6c09b60505469b61778b64e4a0e37f59d1b12e3014",
    "trypsin": "eb5eeaa1528ac7342a04932064c29052ecc56a5bf350d83c9b67f5b82be79b62",
    "papain": "e28d2848b0ddeb47368321e47b80ff6d14c730f4eef964034ac3b4575642c85c",
    "pepsin": "3efb37ecbb007980ff4e7a620b3732c2cc87364d28beefb7133b78fe10e48c61",
    "ras": "4c1a51fae308aaaedb8767f4fddb37326e1fed8cee692d45897df17fffcef29c",
}


@cache
def families() -> tuple[Family, ...]:
    return tuple(load(key) for key in SHA256)


@cache
def load(key: str) -> Family:
    document = json.loads((DATA / f"{key}.json").read_text(encoding="utf-8"))
    if document["format"] != FORMAT:
        raise ValueError(f"{key}.json: format {document['format']}, expected {FORMAT}")
    if document["letters"] != matrices.matrix().letters:
        raise ValueError(f"{key}.json: its letters are not the substitution matrix's")
    regions = []
    for r in document["regions"]:
        if r["kind"] not in KINDS:
            raise ValueError(f"{key}.json: unknown region kind {r['kind']!r}")
        members = tuple(int(n) for n in r.get("members", ()))
        loop = r.get("between")
        between = (str(loop[0]), str(loop[1])) if loop else None
        regions.append(RegionDef(r["key"], r["title"], r["kind"], int(r["first"]), int(r["last"]),
                                 tuple(r["rgb"]), r.get("motif", ""), members,
                                 str(r.get("segment", "")), between,
                                 float(r.get("near", 0.0))))  # fmt: skip
    generic = {str(name): (int(x50), int(before), int(after))
               for name, (x50, before, after) in document.get("generic", {}).items()}  # fmt: skip
    return Family(
        key=document["key"],
        title=document["title"],
        version=document["version"],
        numbering=document["numbering"],
        reference=document["reference"],
        profiles=tuple(_profile(p) for p in document["profiles"]),
        regions=tuple(regions),
        threshold=float(document["threshold"]),
        gap_open=float(document["gap_open"]),
        gap_extend=float(document["gap_extend"]),
        offset=int(document.get("offset", 0)),
        generic=generic,
        reference_name=str(document.get("reference_name", "")),
    )


def _profile(p: dict) -> Profile:
    arrays = {
        "scores": np.asarray(p["scores"], np.float64),
        "insert_open": np.asarray(p["insert_open"], np.float64),
        "delete_occ": np.asarray(p["delete_occ"], np.float64),
        "ref_number": np.asarray(p["ref_number"], np.int64),
    }
    if "insert_extend" in p:
        arrays["insert_extend"] = np.asarray(p["insert_extend"], np.float64)
    width = len(arrays["ref_number"])
    if arrays["scores"].shape[0] != width or len(arrays["insert_open"]) != width + 1:
        raise ValueError(f"profile {p['name']}: its arrays disagree on its width")
    for array in arrays.values():
        array.setflags(write=False)
    return Profile(name=p["name"], lam=float(p["lam"]), k=float(p["k"]), **arrays)
