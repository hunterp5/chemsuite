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
"""A kept alignment's conservation on the 3D view: aligned residues colored in grades, the
rest and the selection left as they were."""

from __future__ import annotations

import numpy as np

from chemsuite.core.assets import Asset, AssetStore, PutAsset
from chemsuite.macromolecule.align.model import MSA, AlignedRow, Alignment
from chemsuite.macromolecule.look import colours
from chemsuite.macromolecule.structure.sequence import chain_sequences
from chemsuite.macromolecule.workspace import conservation
from chemsuite.macromolecule.workspace.session import WorkbenchSession

from .test_session import structure


def _session() -> tuple[WorkbenchSession, Alignment]:
    store = AssetStore()
    crambin = structure("1crn.cif.gz")
    for name in ("ONE", "TWO"):
        store.edit(f"Open {name}",
                   [PutAsset(name, None, Asset(name, "protein", name, crambin, {}))])  # fmt: skip
    session = WorkbenchSession(store)
    letters = chain_sequences(crambin)[0].letters
    n = len(letters)
    # ONE's last residue is left out of the alignment; column 0 pairs ONE's T with a gap
    one = np.r_[np.arange(n - 1), -1, -1].astype(np.int32)
    two = np.r_[-1, np.arange(n)].astype(np.int32)
    rows = (AlignedRow("ONE", "A", one, letters), AlignedRow("TWO", "A", two, letters))
    return session, Alignment(rows, MSA, {}, "ONE · TWO", "a1")


def test_aligned_residues_take_their_columns_grade_and_the_rest_keep_theirs() -> None:
    session, alignment = _session()
    one = session.display("ONE")
    left_out = one.structure.residue_of == one.structure.n_residues - 1
    before = one.colours.copy()
    session.select({"ONE": np.arange(one.structure.n_atoms) < 5})
    was = session.selection()
    count = conservation.colour_by_conservation(session, alignment)
    assert count == 45 + 46
    assert all((was[k] == v).all() for k, v in session.selection().items())  # kept
    rows = conservation.shown_rows(alignment, session)
    grades = colours.conservation_grade(conservation.scores(rows, alignment.width))
    first = one.structure.residue_of == 0  # ONE's residue 0 sits in gapped column 0
    expected = colours.CONSERVATION_GRADES[grades[0]]
    assert np.allclose(one.colours[first, :3], expected)
    assert grades[0] < grades[10]
    assert left_out.any()
    assert np.allclose(one.colours[left_out, :3], before[left_out, :3])
    assert not np.allclose(one.colours[~left_out, :3], before[~left_out, :3])


def test_a_hidden_protein_leaves_too_few_rows() -> None:
    session, alignment = _session()
    session.display("TWO").visible = False
    assert conservation.colour_by_conservation(session, alignment) == 0
    assert [r.row.protein for r in conservation.shown_rows(alignment, session)] == ["ONE"]
