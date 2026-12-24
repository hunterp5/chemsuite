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

from __future__ import annotations

import pytest
from rdkit import Chem

from chemsuite.apps.extractor.compounds.substituents import (
    between,
    chain,
    group,
    is_nothing,
    is_ring,
    is_stereo,
)


@pytest.mark.parametrize(
    ("text", "smiles"),
    [
        ("Me", "*C"),
        ("iPr", "*C(C)C"),
        ("MeO", "*OC"),
        ("2-methylpropyl", "*CC(C)C"),
        ("tert-butoxycarbonyl", "*C(=O)OC(C)(C)C"),
        ("cyclopropylmethyl", "*CC1CC1"),
        ("(4-hydroxyphenyl)methyl", "*Cc1ccc(O)cc1"),
        ("4-F-Ph", "*c1ccc(F)cc1"),
        ("4-ClC6H4", "*c1ccc(Cl)cc1"),
        ("3-chloro-4-fluorophenyl", "*c1ccc(F)c(Cl)c1"),
        ("3,4-(MeO)2-C6H3", "*c1ccc(OC)c(OC)c1"),
        ("2,6-difluorophenyl", "*c1c(F)cccc1F"),
        ("4-(4-F-Ph)-Ph", "*c1ccc(-c2ccc(F)cc2)cc1"),
        ("(CH2)2OMe", "*CCOC"),
        ("CH(OH)CH3", "*C(C)O"),
        ("CONHMe", "*C(=O)NC"),
        ("SO2NHMe", "*S(=O)(=O)NC"),  # not a nitro group between S and H
        ("4-MeSO2-Ph", "*c1ccc(S(C)(=O)=O)cc1"),
        ("2-PhO-Ph", "*c1ccccc1Oc1ccccc1"),
        ("OCF2H", "*OC(F)F"),
        ("CH\u2082CF\u2083", "*CC(F)(F)F"),
    ],
)
def test_what_a_substituent_is(text: str, smiles: str) -> None:
    assert Chem.CanonSmiles(f"*{group(text)}") == Chem.CanonSmiles(smiles)


@pytest.mark.parametrize(
    "text",
    ["", "C", "O", "0", "N", "CH2", "C3H7", "4-F", "3-Cl, 4-F", "2-methyl", "naphthyl", "f", "Co",
     "Z", "(S)-Me", "3,4-difluoro-4-chlorophenyl", "4-F-C6H3", "see text", "0.5"],
)  # fmt: skip
def test_what_could_be_several_things_is_none(text: str) -> None:
    assert group(text) == ""


def test_what_stands_in_a_ring() -> None:
    assert between("CH2") == ("C", 2) and between("N") == ("N", 3) and between("CH") == ("C", 3)
    assert between("0") == ("O", 2)  # O alone is read as a zero
    assert between("N-Me") == between("NMe") == between("N(CH3)") == ("N(C)", 2)
    assert between("CH2CH2") is between("Cl") is between("7") is None


def test_a_chain_between_two_positions() -> None:
    text = "—CH2—CH(CH═CH2)—"
    assert is_ring(text) and not is_ring("—") and not is_ring("tert-butyl")
    assert chain(text) == ["C", "C(C=C)"] and chain("-CH2-?-") == []


def test_what_is_no_substituent() -> None:
    assert is_nothing("—") and is_nothing(" ") and not is_nothing("H")
    assert is_stereo("(2S, 6S)") and is_stereo("(R)") and is_stereo("rac")
    assert not is_stereo("S") and not is_stereo("(4-F)")
