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

"""What MolScribe's atom labels stand for: R-groups, abbreviations and condensed formulas.

Ported from MolScribe (Qian et al., J. Chem. Inf. Model. 2023, 63, 1925-1934; MIT,
``data/LICENSE-MolScribe.txt``). Its network writes the labels this table knows, so the table is
MolScribe's and not chemsuite's own (:mod:`chemsuite.chem.sketch.abbrev`).
"""

from __future__ import annotations

import re

RGROUPS = frozenset(
    ("R", *(f"R{n}" for n in range(1, 13)), "Ra", "Rb", "Rc", "Rd", "X", "Y", "Z", "Q", "A", "E",
     "Ar")
)  # fmt: skip

_NUMBERED = re.compile(r"(\d+)\*")


def printed(label: str) -> str:
    """What the picture has for an atom the network labeled *label*: R1 for [1*] and [R1], "" for
    an open end."""
    name = label.strip("[]")
    number = _NUMBERED.fullmatch(name)
    return f"R{number[1]}" if number else name.replace("*", "")


#: names -> SMILES whose first atom takes the bond
_GROUPS = {
    ("NO2", "O2N"): "[N+](=O)[O-]",
    ("CHO", "OHC"): "[CH1](=O)",
    ("CO2Et", "COOEt"): "[C](=O)OCC",
    ("OAc",): "[O]C(=O)C",
    ("NHAc",): "[NH]C(=O)C",
    ("Ac",): "[C](=O)C",
    ("OBz",): "[O]C(=O)c1ccccc1",
    ("Bz",): "[C](=O)c1ccccc1",
    ("OBn",): "[O]Cc1ccccc1",
    ("Bn",): "[CH2]c1ccccc1",
    ("NHBoc",): "[NH1]C(=O)OC(C)(C)C",
    ("NBoc",): "[NH1]C(=O)OC(C)(C)C",
    ("Boc",): "[C](=O)OC(C)(C)C",
    ("Cbm",): "[C](=O)N",
    ("Cbz",): "[C](=O)OCc1ccccc1",
    ("Cy",): "[CH1]1CCCCC1",
    ("Fmoc",): "[C](=O)OCC1c(cccc2)c2c3c1cccc3",
    ("Mes",): "[c]1c(C)cc(C)cc(C)1",
    ("OMs",): "[O]S(=O)(=O)C",
    ("Ms",): "[S](=O)(=O)C",
    ("Ph",): "[c]1ccccc1",
    ("PMB",): "[CH2]c1ccc(OC)cc1",
    ("Py",): "[c]1ncccc1",
    ("SEM",): "[CH2]CSi(C)(C)C",
    ("Suc",): "[C](=O)CCC(=O)O",
    ("TBS",): "[Si](C)(C)C(C)(C)C",
    ("TBZ",): "[C](=S)c1ccccc1",
    ("OTf",): "[O]S(=O)(=O)C(F)(F)F",
    ("Tf",): "[S](=O)(=O)C(F)(F)F",
    ("TFA",): "[C](=O)C(F)(F)F",
    ("TMS",): "[Si](C)(C)C",
    ("Ts",): "[S](=O)(=O)c1ccc(C)cc1",
    ("OMe", "MeO"): "[O]C",
    ("SMe", "MeS"): "[S]C",
    ("NMe", "MeN"): "[NH]C",
    ("Me",): "[CH3]",
    ("OEt", "EtO"): "[O]CC",
    ("Et", "C2H5"): "[CH2]C",
    ("Pr", "nPr", "n-Pr"): "[CH2]CC",
    ("Bu", "nBu", "n-Bu"): "[CH2]CCC",
    ("iPr", "i-Pr"): "[CH1](C)C",
    ("iBu", "i-Bu"): "[CH2]C(C)C",
    ("OiBu",): "[O]CC(C)C",
    ("OtBu",): "[O]C(C)(C)C",
    ("tBu", "t-Bu"): "[C](C)(C)C",
    ("CF3", "F3C"): "[C](F)(F)F",
    ("NCF3", "F3CN"): "[NH]C(F)(F)F",
    ("OCF3", "F3CO"): "[O]C(F)(F)F",
    ("CCl3",): "[C](Cl)(Cl)Cl",
    ("CO2H", "HO2C", "COOH"): "[C](=O)O",
    ("CN", "NC"): "[C]#N",
    ("OCH3", "H3CO"): "[O]C",
    ("SO3H",): "[S](=O)(=O)O",
}
ABBREVIATIONS = {name: smiles for names, smiles in _GROUPS.items() for name in names}

_VALENCES = {
    "H": (1,), "Li": (1,), "Be": (2,), "B": (3,), "C": (4,), "N": (3, 5), "O": (2,), "F": (1,),
    "Na": (1,), "Mg": (2,), "Al": (3,), "Si": (4,), "P": (5, 3), "S": (6, 2, 4), "Cl": (1,),
    "K": (1,), "Ca": (2,), "Br": (1,), "I": (1,),
}  # fmt: skip
_TOKENS = re.compile("|".join(ABBREVIATIONS) + r"|R[0-9]*|[A-Z][a-z]+|[A-Z]|[0-9]+|\(|\)")
_ORDERS = {0: ".", 2: "=", 3: "#"}
#: longer labels, larger formulas and longer searches are misreadings
MAX_LABEL, MAX_PARTS, MAX_TRIALS = 20, 200, 10_000

#: an atom's name, or a group in brackets


def smiles_of(label: str, bonds: int) -> str | None:
    """The SMILES of *label*, an abbreviation or a condensed formula with *bonds* bonds to the
    rest of the molecule, its first atom taking them; None when it makes no sense."""
    if label in ABBREVIATIONS:
        return ABBREVIATIONS[label]
    if len(label) > MAX_LABEL:
        return None
    parts = _spelled_out(_counted(_TOKENS.findall(label)))
    if parts is None:
        return None
    return _Formula().smiles(parts, bonds)[0]


def _counted(tokens: list[str]) -> list[tuple]:
    """C2H4O -> (C, 2), (H, 4), (O, 1); what is in brackets is a list of its own."""
    counted = []
    i = j = 0
    while i < len(tokens):
        if tokens[i] == "(":
            while j < len(tokens) and tokens[j] != ")":
                j += 1
            part = _counted(tokens[i + 1 : j])
        else:
            part = tokens[i]
        j += 1
        number = 1
        if j < len(tokens) and tokens[j].isnumeric():
            number = int(tokens[j])
            j += 1
        counted.append((part, number))
        i = j
    return counted


def _spelled_out(counted: list[tuple]) -> list | None:
    """Every atom in order, a chain's hydrogens or halogens shared among its carbons."""
    parts: list = []
    i = 0
    while i < len(counted):
        part, number = counted[i]
        i += 1
        if number > MAX_PARTS or len(parts) > MAX_PARTS:
            return None
        if part == "C" and number > 1 and i < len(counted):
            beside, among = counted[i]
            i += 1
            if among > MAX_PARTS:
                return None
            each, left = divmod(among, number)
            for _ in range(number):
                parts += ["C", *[beside] * each]
            parts += [beside] * left
        elif isinstance(part, list):
            inner = _spelled_out(part)
            if inner is None:
                return None
            parts += [inner] * number
        else:
            parts += [part] * number
    return parts


class _Formula:
    """The search for a chain of atoms that uses every bond of a condensed formula."""

    def __init__(self) -> None:
        self.trials = 0

    def smiles(self, parts: list, bonds: int, way: int = 0) -> tuple[str | None, int]:
        """The SMILES and the bonds left at its far end, read forward (*way* 1) or backward
        (-1), or whichever works (0)."""
        for direction in (way,) if way else (1, -1):
            start = 0 if direction == 1 else len(parts) - 1
            found = self._add(parts, direction, "", bonds, False, start)
            if found is not None:
                return found
        return None, 0

    def _add(
        self, parts: list, way: int, smiles: str, free: int, begun: bool, at: int
    ) -> tuple[str, int] | None:
        """Put part *at* on the atom the chain ends with, which has *free* bonds."""
        self.trials += 1
        if not 0 <= at < len(parts):
            return smiles, free
        if free <= 0:
            return None
        part = parts[at]
        if isinstance(part, list):  # a group in brackets takes one bond
            added, left = self.smiles(part, 1, way)
            if added is None:
                return None
            if free > 1:
                if left > 0:
                    added = _ORDERS.get(left + 1, "") + added
                return self._add(parts, way, f"{smiles}({added})", free - 1, begun, at + way)
            return self._add(parts, way, smiles + added, left, True, at + way)
        for valence in _VALENCES.get(part, (1,)):
            branch = free > valence
            order = _ORDERS.get(valence if branch else free, "") if begun else ""
            if branch:
                text, left, goes_on = f"{smiles}({order}{_atom(part)})", free - valence, begun
            else:
                text, left, goes_on = f"{smiles}{order}{_atom(part)}", valence - free, True
            found = self._add(parts, way, text, left, goes_on, at + way)
            if found is not None or self.trials > MAX_TRIALS:
                return found
        return None


def _atom(name: str) -> str:
    if name in ABBREVIATIONS:
        return ABBREVIATIONS[name]
    if name in RGROUPS or (name[0] == "R" and name[1:].isdigit()):
        return f"[{name[1:]}*]" if name[1:].isdigit() else "*"
    return f"[{name}]"
