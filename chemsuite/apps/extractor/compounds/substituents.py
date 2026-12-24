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


"""What a table's words for a substituent mean: Me, CF3, 4-F-Ph, 2-methylpropyl, CH2OMe; what stands
in a ring or chain for an X (CH2, O, N-Me); and a chain that closes a ring (—CH2—CH2—).

A word that could mean two things, or is not known, means nothing here: the compound is then left
for a person to put together.
"""

from __future__ import annotations

import re
from functools import lru_cache

from rdkit import Chem, rdBase

from chemsuite.chem.sketch import abbrev

#: the ways to write a dash and a double bond
_DASHES = re.compile("[\u2010-\u2015\u2212\u2500]")
_DOUBLE = re.compile("[\u2550\ufe66\uff1d]")
_RAISED = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹₀₁₂₃₄₅₆₇₈₉", "01234567890123456789")

#: SMILES whose first atom takes the bond, by the names the abbreviations' table does not have
_NAMED = {
    "f": "F", "cl": "Cl", "br": "Br", "i": "I", "oh": "O", "nh2": "N", "sh": "S", "ch3": "C",
    "fluoro": "F", "chloro": "Cl", "bromo": "Br", "iodo": "I", "hydroxy": "O", "hydroxyl": "O",
    "amino": "N", "methylamino": "NC", "nhme": "NC", "nhet": "NCC", "sulfanyl": "S",
    "isopropyl": "C(C)C", "isobutyl": "CC(C)C", "sec-butyl": "C(C)CC",
    "isopentyl": "CCC(C)C", "neopentyl": "CC(C)(C)C", "pentyl": "CCCCC", "hexyl": "CCCCCC",
    "n-propyl": "CCC", "n-butyl": "CCCC", "n-pentyl": "CCCCC", "n-hexyl": "CCCCCC",
    "cyclobutyl": "C1CCC1", "cyclopentyl": "C1CCCC1", "cbu": "C1CCC1", "c-bu": "C1CCC1",
    "cpent": "C1CCCC1", "c-pent": "C1CCCC1", "chex": "C1CCCCC1", "c-hex": "C1CCCCC1",
    "vinyl": "C=C", "ethenyl": "C=C", "allyl": "CC=C", "prop-2-en-1-yl": "CC=C",
    "ethynyl": "C#C", "propargyl": "CC#C", "prop-2-yn-1-yl": "CC#C",
    "difluoromethyl": "C(F)F", "chf2": "C(F)F", "fluoromethyl": "CF", "ch2f": "CF",
    "difluoromethoxy": "OC(F)F", "ochf2": "OC(F)F", "2,2,2-trifluoroethyl": "CC(F)(F)F",
    "2-hydroxyethyl": "CCO", "2-methoxyethyl": "CCOC", "isopropoxy": "OC(C)C",
    "oipr": "OC(C)C", "propoxy": "OCCC", "tert-butoxy": "OC(C)(C)C", "phenoxy": "Oc1ccccc1",
    "oph": "Oc1ccccc1", "phenethyl": "CCc1ccccc1", "2-phenylethyl": "CCc1ccccc1",
    "2-pyridyl": "c1ccccn1", "pyridin-2-yl": "c1ccccn1", "2-pyridinyl": "c1ccccn1",
    "3-pyridyl": "c1cccnc1", "pyridin-3-yl": "c1cccnc1", "3-pyridinyl": "c1cccnc1",
    "4-pyridyl": "c1ccncc1", "pyridin-4-yl": "c1ccncc1", "4-pyridinyl": "c1ccncc1",
    "2-thienyl": "c1cccs1", "thiophen-2-yl": "c1cccs1", "3-thienyl": "c1ccsc1",
    "thiophen-3-yl": "c1ccsc1", "2-furyl": "c1ccco1", "furan-2-yl": "c1ccco1",
    "3-furyl": "c1ccoc1", "furan-3-yl": "c1ccoc1", "1-naphthyl": "c1cccc2ccccc12",
    "2-naphthyl": "c1ccc2ccccc2c1", "morpholino": "N1CCOCC1", "morpholin-4-yl": "N1CCOCC1",
    "piperidin-1-yl": "N1CCCCC1", "piperidino": "N1CCCCC1", "pyrrolidin-1-yl": "N1CCCC1",
    "piperazin-1-yl": "N1CCNCC1", "azetidin-1-yl": "N1CCC1",
    "c2h5": "CC", "ch=ch2": "C=C", "c≡ch": "C#C", "chme2": "C(C)C", "ch(ch3)2": "C(C)C",
    "cme3": "C(C)(C)C", "c(ch3)3": "C(C)(C)C", "n(ch3)2": "N(C)C", "n(me)2": "N(C)C",
    "meso2": "S(C)(=O)=O", "ch3so2": "S(C)(=O)=O", "pho": "Oc1ccccc1",
    "net2": "N(CC)CC", "n(et)2": "N(CC)CC",
}  # fmt: skip
#: what stands between two atoms, or three when one bond is double: its SMILES, what hangs on its
#: first atom in brackets, and the bonds that atom takes
_BETWEEN = {
    "O": ("O", 2), "0": ("O", 2), "S": ("S", 2), "NH": ("N", 2), "CH2": ("C", 2), "N": ("N", 3),
    "CH": ("C", 3), "CO": ("C(=O)", 2), "C=O": ("C(=O)", 2), "C(O)": ("C(=O)", 2),
    "C(=O)": ("C(=O)", 2),
    "SO": ("S(=O)", 2), "S(O)": ("S(=O)", 2), "SO2": ("S(=O)(=O)", 2), "S(O)2": ("S(=O)(=O)", 2),
    "CF2": ("C(F)(F)", 2), "CMe2": ("C(C)(C)", 2), "C(CH3)2": ("C(C)(C)", 2),
    "NMe": ("N(C)", 2), "CHMe": ("C(C)", 2), "C(Me)2": ("C(C)(C)", 2),
}  # fmt: skip
_ON_ATOM = re.compile(r"(NH?|CH?)-?(?:\((.+)\)|(.+))$")
_RING = re.compile(r"(?P<on>.*?)-?(?P<ring>phenyl|Ph|C6H[2-4])$")
_ON_RING = re.compile(r"-?(?P<at>[2-6](?:,[2-6])*)-(?P<many>di|tri)?-?(?P<what>[A-Za-z(][^,]*?)"
                      r"(?=-[2-6](?:,[2-6])*-|$)")  # fmt: skip
_MANY = {None: 1, "di": 2, "tri": 3}
_ON_METHYL = re.compile(r"(?:\((?P<in>.+)\)|(?P<bare>.+))methyl$")
_ENDS = "^-.+-$"
#: the links a condensed formula begins with, the longer first
_LINKS = re.compile(
    r"(?:C\(CH3\)2|C\(Me\)2|C\(=?O\)|S\(O\)2|CMe2|CHMe|CF2|CH2|CO(?!2)|SO2|NMe|NH|O|S)"
)
_AGAIN = re.compile(r"\((CH2)\)([2-9])")
_HELD = re.compile(r"(CH|N)\(")
_STEREO = re.compile(r"\((?:\d*[RSEZ]\*?(?:,\s*\d*[RSEZ]\*?)*|±|\+|-|rac)\)-?|rac(?:emic)?",
                     re.IGNORECASE)  # fmt: skip


def plain(text: str) -> str:
    """*text* with one kind of dash and double bond, its digits on the line, no spaces beside
    them."""
    text = _DOUBLE.sub("=", _DASHES.sub("-", text)).translate(_RAISED)
    return re.sub(r"\s*([-,=()])\s*", r"\1", " ".join(text.split()))


def is_nothing(text: str) -> bool:
    """Whether a cell says that there is no such position: empty, or a dash."""
    return not plain(text).strip("-/ ")


def is_ring(text: str) -> bool:
    """Whether it is a chain with a bond at each end."""
    return re.match(_ENDS, plain(text)) is not None


def is_stereo(text: str) -> bool:
    """Whether it only says which isomer: (2S,6S), rac."""
    return bool(_STEREO.fullmatch(plain(text)))


@lru_cache(maxsize=5000)
def group(text: str) -> str:
    """The SMILES of a substituent, its first atom taking the single bond; "H" for hydrogen, ""
    when it is not known what is meant."""
    text = plain(text).strip().removeprefix("-")
    if text in ("H", "hydrogen"):
        return "H"
    return _rooted(_known(text) or _on_ring(text) or _on_methyl(text) or _formula(text))


def _known(text: str) -> str:
    short = len(text) <= 3
    if text.islower() and short:  # "f" and "me" are misreadings, or something else
        return ""
    if len(text) == 1 and text not in "FI":  # Z is Cbz, or an isomer
        return ""
    entry = abbrev.find(text)
    if entry is not None and short and text not in (entry.label, entry.left_label, *entry.aliases):
        entry = None
    entry = entry or _BY_NAME.get(text.lower())
    return _NAMED.get(text.lower(), "") if entry is None else _from_star(entry.smiles)


def _from_star(smiles: str) -> str:
    """``*CC`` as ``CC``: every entry of the abbreviations' table begins with its open end."""
    return smiles.removeprefix("*")


def _names(entry: abbrev.Abbreviation) -> list[str]:
    """Its names: "2-methylpropyl", "4-methylbenzenesulfonyl (tosyl)" as two."""
    whole = entry.name.lower()
    aside = re.fullmatch(r"(.+?) \((.+)\)", whole)
    return [aside[1], aside[2]] if aside else [whole]


_BY_NAME = {name: entry for entry in abbrev.TABLE for name in _names(entry)}


def _on_ring(text: str) -> str:
    """Phenyl with what is on it: 4-F-Ph, 3-chloro-4-fluorophenyl, 3,4-(MeO)2-C6H3."""
    match = _RING.match(text)
    if match is None or not match["on"]:
        return ""
    at, on = 0, match["on"]
    places: dict[int, str] = {}
    while at < len(on):
        one = _ON_RING.match(on, at)
        if one is None:
            return ""
        spots = [int(n) for n in one["at"].split(",")]
        what, many = one["what"], _MANY[one["many"]]
        several = re.fullmatch(r"\((.+)\)([23])", what)
        if several is None and len(spots) > 1 and one["many"] is None:
            several = re.fullmatch(r"([A-Z][a-z]?)([23])", what)  # 3,4-Cl2
        if several is not None:
            what, many = several[1], int(several[2])
        held = group(what[1:-1] if what.startswith("(") and what.endswith(")") else what)
        if held in ("", "H") or many != len(spots) or places.keys() & set(spots):
            return ""
        places |= dict.fromkeys(spots, held)
        at = one.end()
    ring = match["ring"]
    if ring.startswith("C6H") and int(ring[3]) != 5 - len(places):
        return ""
    # 9 is the ring's own number: a substituent's begin at 1
    atoms = [f"c({places[n]})" if n in places else "c" for n in range(2, 7)]
    return "c9" + "".join(atoms[:-1]) + (atoms[-1].replace("c", "c9", 1))


def _on_methyl(text: str) -> str:
    """Cyclopropylmethyl, (4-hydroxyphenyl)methyl."""
    match = _ON_METHYL.match(text)
    if match is None:
        return ""
    held = match["in"] or match["bare"]
    if match["bare"] and (held[0].isdigit() or held.endswith("-")):
        return ""  # "2-methyl..." says where a methyl is, not what is on it
    inner = _known(held) or _on_ring(held)
    return f"C{inner}" if inner else ""


def _formula(text: str) -> str:
    """A condensed formula read from its open end: links, then a group that is known, such as
    CH2CH2OMe, CONHMe or SO2-NH-Ph."""
    text = text.removeprefix("-")
    if again := _AGAIN.match(text):
        links, rest = ["C"] * int(again[2]), text[again.end() :]
    elif held := _HELD.match(text):
        end = _closing(text, held.end() - 1)
        found = between(text[: end + 1])
        links, rest = ([found[0]] if found else []), text[end + 1 :]
    elif link := _LINKS.match(text):
        links, rest = [_BETWEEN[link[0]][0]], text[link.end() :]
    else:
        return ""
    more = group(rest) if links and rest else ""
    if not more:
        return ""
    return "".join(links) + ("[H]" if more == "H" else more)


def _closing(text: str, at: int) -> int:
    """Where the bracket opened at *at* closes; the last letter when it does not."""
    depth = 0
    for i in range(at, len(text)):
        depth += (text[i] == "(") - (text[i] == ")")
        if depth == 0:
            return i
    return len(text) - 1


def _rooted(smiles: str) -> str:
    """*smiles* written anew from its first atom, its rings numbered from 1; "" when it is no
    substituent."""
    if not smiles:
        return ""
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(f"*{smiles}")
    if mol is None:
        return ""
    return _from_star(Chem.MolToSmiles(mol, rootedAtAtom=0))


def between(text: str) -> tuple[str, int] | None:
    """What stands in a ring or chain for an X: its SMILES, whose first atom takes all the bonds,
    and how many those are. None when it is not known."""
    text = plain(text).strip("-")
    if text in _BETWEEN:
        return _BETWEEN[text]
    match = _ON_ATOM.match(text)
    if match is None or re.match(r"\d", match[2] or match[3]):
        return None
    held = group(match[2] or match[3])
    if held in ("", "H"):
        return None
    atom, bonds = {"N": ("N", 2), "C": ("C", 3), "CH": ("C", 2)}.get(match[1], ("", 0))
    return (f"{atom}({held})", bonds) if atom else None


def chain(text: str) -> list[str]:
    """The atoms of a chain with a bond at each end, in order, each as the SMILES of what takes
    its two bonds; [] when it is not known."""
    links = []
    for part in _pieces(plain(text)[1:-1]):
        found = between(part)
        if found is None or found[1] != 2:
            return []
        links.append(found[0])
    return links


def _pieces(text: str) -> list[str]:
    """Split at the dashes that are not within brackets."""
    pieces, depth = [""], 0
    for letter in text:
        depth += (letter == "(") - (letter == ")")
        if letter == "-" and depth == 0:
            pieces.append("")
        else:
            pieces[-1] += letter
    return pieces
