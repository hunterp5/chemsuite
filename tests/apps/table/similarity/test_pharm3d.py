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

"""Screening a table's rows against a 3D pharmacophore (H9)."""

from __future__ import annotations

import json
from dataclasses import replace

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.apps.table.similarity import pharm3d
from chemsuite.apps.table.superpose.model import reference_id_of
from chemsuite.chem.pharmacophore import model as m
from chemsuite.chem.pharmacophore import perceive
from chemsuite.core.jobs import Cancelled, CancelToken
from chemsuite.core.mols import mol_from_blob, mol_to_blob

#: what a row holds: the molecule in 3D, so the screen uses the conformers it is given
LIGAND = "CC(=O)Nc1ccc(O)cc1"
DECOY = "CCCCCCCC"


def embedded(smiles: str, conformers: int = 1, seed: int = 0xF00D) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if not len(AllChem.EmbedMultipleConfs(mol, numConfs=conformers, randomSeed=seed)):
        raise AssertionError(f"{smiles} would not embed")
    return mol


@pytest.fixture(scope="module")
def ligand() -> Chem.Mol:
    return embedded(LIGAND)


@pytest.fixture(scope="module")
def hypothesis(ligand: Chem.Mol) -> m.Hypothesis:
    """Everything the ligand itself can do, which it must then match perfectly."""
    return perceive.hypothesis(ligand, name="Test")


def cell(mol: Chem.Mol) -> bytes:
    return mol_to_blob(mol)


def test_a_row_meets_the_pharmacophore_it_came_from(ligand, hypothesis) -> None:
    """The screen's own gate 1: the molecule a hypothesis was made of fits it exactly, in place."""
    hits = pharm3d.score([cell(ligand)], hypothesis)
    assert len(hits) == 1
    hit = hits[0]
    assert hit.matched_any
    assert hit.score == pytest.approx(1.0)
    assert hit.rmsd == pytest.approx(0.0, abs=1e-6)
    assert hit.matched == len(hypothesis.enabled)
    assert hit.pose is None  # no asset id was given, so no pose was built


def test_something_else_does_not_match(hypothesis) -> None:
    hits = pharm3d.score([cell(embedded(DECOY))], hypothesis)
    assert not hits[0].matched_any
    assert np.isnan(hits[0].score) and np.isnan(hits[0].rmsd)


def test_a_blank_or_unreadable_cell_scores_nothing(hypothesis) -> None:
    hits = pharm3d.score([None, b"", "not a molecule"], hypothesis)
    assert len(hits) == 3
    assert all(not hit.matched_any for hit in hits)


def test_a_flat_row_gets_conformers_of_its_own(hypothesis) -> None:
    """A row with only 2D is embedded first, as the 3D similarity methods do.

    It is screened against a hypothesis that asks for four of the eight, because a conformer
    generated afresh is not the one the hypothesis was built from: with every feature required,
    the same molecule in another conformation is a miss, which is the matcher working.
    """
    flat = Chem.MolFromSmiles(LIGAND)
    assert not flat.GetNumConformers()
    partial = replace(hypothesis, required=4)
    hits = pharm3d.score([cell(flat)], partial, pharm3d.Settings(conformers=20))
    assert hits[0].matched_any
    assert hits[0].matched >= 4
    assert pharm3d.score([cell(flat)], hypothesis, pharm3d.Settings(conformers=20))[0].score != 1.0


def test_the_kept_pose_is_moved_onto_the_pharmacophore_and_names_its_asset(hypothesis) -> None:
    """A pose is written the way a superposed row is: the conformer that matched, moved, naming
    the asset the hypothesis is kept under, so the Browser can draw the two together."""
    moved = Chem.Mol(embedded(LIGAND))
    shift = np.eye(4)
    shift[:3, 3] = (12.0, -4.0, 7.0)
    for conformer in moved.GetConformers():
        positions = conformer.GetPositions() + shift[:3, 3]
        for index, point in enumerate(positions):
            conformer.SetAtomPosition(index, point.tolist())
    hits = pharm3d.score([cell(moved)], hypothesis, asset_id="pharm-1")
    pose = hits[0].pose
    assert pose is not None
    blob, smiles, _delta = pose
    back = mol_from_blob(blob)
    assert reference_id_of(back) == "pharm-1"
    assert smiles
    assert back.GetNumConformers() == 1
    # it was put back where the hypothesis wants it, which is where it was perceived
    wanted = hypothesis.points()
    for feature in perceive.perceive(back):
        apart = np.linalg.norm(wanted - np.array(feature.center), axis=1)
        assert apart.min() < 0.1, f"{feature.kind} landed nowhere the hypothesis wants it"
    assert np.linalg.norm(np.array(back.GetConformer().GetPositions()) - shift[:3, 3]).min() > 1.0


def test_an_exclusion_sphere_rejects_a_row_that_otherwise_fits(ligand, hypothesis) -> None:
    """The pocket's walls count: a sphere on one of the ligand's own atoms turns its own match
    away."""
    xyz = np.array(ligand.GetConformer().GetPositions())
    heavy = [a.GetIdx() for a in ligand.GetAtoms() if a.GetAtomicNum() > 1]
    blocked = m.Hypothesis(
        name=hypothesis.name,
        features=hypothesis.features,
        exclusions=(m.Exclusion.make(xyz[heavy[0]], radius=2.0),),
    )
    assert not pharm3d.score([cell(ligand)], blocked)[0].matched_any
    assert pharm3d.score([cell(ligand)], hypothesis)[0].matched_any


def test_the_columns_a_screen_writes(ligand, hypothesis) -> None:
    hits = pharm3d.score([cell(ligand), cell(embedded(DECOY))], hypothesis)
    columns = pharm3d.columns(hits)
    assert set(columns) == {
        pharm3d.SCORE_COLUMN,
        pharm3d.MATCHED_COLUMN,
        pharm3d.RMSD_COLUMN,
    }
    for values in columns.values():
        assert len(values) == 2
        assert np.isfinite(values[0]) and np.isnan(values[1])


def test_cancelling_keeps_the_rows_that_finished(ligand, hypothesis) -> None:
    """The per-row rule: what a chemist has already paid for is kept."""
    cells = [cell(ligand)] * 12
    token = CancelToken()
    seen = []

    def progress(done: int, total: int) -> None:
        seen.append(done)
        if done >= pharm3d.CHUNK_ROWS:
            token.cancel()

    with pytest.raises(Cancelled) as raised:
        pharm3d.score(cells, hypothesis, progress=progress, cancel=token)
    partial = raised.value.partial
    assert partial is not None
    assert 0 < len(partial) < len(cells)
    assert all(hit.matched_any for hit in partial)


def test_a_hypothesis_that_cannot_place_a_molecule_is_refused(hypothesis) -> None:
    """Three features are what it takes to fix a molecule in space; the dialog says so rather
    than screening a whole table for nothing."""
    with pytest.raises(ValueError, match="three features"):
        pharm3d.check_hypothesis(m.Hypothesis(features=hypothesis.features[:2]))
    with pytest.raises(ValueError, match="no features"):
        pharm3d.check_hypothesis(m.Hypothesis())
    pharm3d.check_hypothesis(hypothesis)


def test_the_cheap_filter_agrees_with_the_screen(ligand, hypothesis) -> None:
    """What H10's library screen filters by, asked of a table cell."""
    assert pharm3d.would_screen(hypothesis, cell(ligand))
    assert not pharm3d.would_screen(hypothesis, None)
    assert not pharm3d.would_screen(hypothesis, cell(embedded("O")))


def test_the_hypothesis_crosses_as_json_and_comes_back_whole(hypothesis) -> None:
    """What the bridge sends the table and what the document keeps are the same JSON.

    The centers are written to 4 decimals (0.1 mAA, far under any tolerance), so the hypothesis
    that comes back is the same to that, and a second crossing changes nothing at all.
    """
    text = json.dumps(hypothesis.to_json())
    back = m.Hypothesis.from_json(json.loads(text))
    assert len(back.enabled) == len(hypothesis.enabled)
    assert [f.kind for f in back.features] == [f.kind for f in hypothesis.features]
    assert back.points() == pytest.approx(hypothesis.points(), abs=1e-4)
    assert json.dumps(back.to_json()) == text
