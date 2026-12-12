"""One conformer's bonds graded for showing, shared by the Browser and the viewer."""

from __future__ import annotations

from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.torsions.graded import (
    BASIS,
    COLORS,
    GRADE_NAMES,
    WORST_FIRST,
    grade_conformer,
    signed,
)
from chemsuite.torsions.library import shipped


def test_bonds_come_worst_first_with_a_name_and_a_color_for_each_grade() -> None:
    mol = Chem.AddHs(Chem.MolFromSmiles("CCCCOc1ccccc1C(=O)NCCN(C)C"))
    AllChem.EmbedMolecule(mol, randomSeed=3)
    graded = grade_conformer(mol, -1, shipped())
    assert len(graded) >= 6
    order = [(WORST_FIRST[g.score.grade], -g.score.strain) for g in graded]
    assert order == sorted(order)
    assert all(g.score.grade in GRADE_NAMES and g.score.grade in COLORS for g in graded)
    assert all(g.score.level in BASIS for g in graded)


def test_angles_are_written_on_minus_180_to_180() -> None:
    assert signed(0.0) == 0.0 and signed(180.0) == 180.0 and signed(270.0) == -90.0
