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
"""Saved alignments: kept with ids, saved with the workspace, renamed with a session file, and
a chain edited since it was aligned is noticed."""

from __future__ import annotations

import numpy as np

from chemsuite.core.assets import AssetStore
from chemsuite.macromolecule.align.model import MSA, AlignedRow, Alignment
from chemsuite.macromolecule.structure.sequence import chain_sequences
from chemsuite.macromolecule.workspace import file as session_file
from chemsuite.macromolecule.workspace.alignments import Alignments, resolve
from chemsuite.macromolecule.workspace.workspace import VERSION, MacromoleculeWorkspace

from .test_session import _add


def _pair(a: str = "1ATP", b: str = "COPY") -> Alignment:
    rows = (AlignedRow(a, "E", np.array([0, 1, 2], np.int32), "ABC"),
            AlignedRow(b, "E", np.array([0, -1, 1], np.int32), "AC"))  # fmt: skip
    return Alignment(rows, MSA, {"matrix": "BLOSUM62"}, "PKA")


def test_each_kept_alignment_gets_an_id_of_its_own() -> None:
    kept, heard = Alignments(), []
    kept.changed.connect(lambda: heard.append(1))
    first, second = kept.add(_pair()), kept.add(_pair())
    assert (first.id, second.id) == ("a1", "a2")
    assert kept.rename("a1", "Kinases") and kept.get("a1").title == "Kinases"
    assert kept.remove("a2") and not kept.remove("a2")
    assert [a.id for a in kept] == ["a1"] and len(heard) == 4


def test_alignments_are_saved_with_the_workspace_and_count_as_changes() -> None:
    store = AssetStore()
    _add(store)
    _add(store, "COPY")
    workspace = MacromoleculeWorkspace(store)
    assert workspace.revision == 0
    workspace.alignments.add(_pair())
    assert workspace.revision == 1
    saved = workspace.capture()
    assert saved["alignments"][0]["id"] == "a1"
    again = MacromoleculeWorkspace(store, saved)
    assert again.revision == 0
    assert [row.letters for row in again.alignments.get("a1").rows] == ["ABC", "AC"]


def test_rows_of_a_removed_protein_are_left_out_only_when_saving() -> None:
    store = AssetStore()
    _add(store)
    workspace = MacromoleculeWorkspace(store)
    workspace.alignments.add(_pair())  # COPY is not in the document
    assert len(workspace.alignments.get("a1").rows) == 2  # kept, so an undo brings it back
    assert "alignments" not in (workspace.capture() or {})  # one row left: not saved


def test_a_session_file_renames_the_rows_proteins_and_take_keeps_them() -> None:
    state = {"version": VERSION, "session": {"proteins": {}}, "view": {},
             "alignments": [_pair().to_json() | {"id": "a1"}]}  # fmt: skip
    moved = session_file.remap(state, {"1ATP": "1ATP (2)"})
    assert [r["protein"] for r in moved["alignments"][0]["rows"]] == ["1ATP (2)", "COPY"]
    store = AssetStore()
    _add(store)
    workspace = MacromoleculeWorkspace(store, deferred=False)
    workspace.alignments.add(_pair())
    workspace.take(moved, replace=False)
    assert [a.id for a in workspace.alignments] == ["a1", "a2"]
    workspace.take(moved, replace=True)
    assert len(workspace.alignments) == 1


def test_resolve_finds_the_chain_only_while_it_has_its_letters() -> None:
    store = AssetStore()
    structure = _add(store).payload
    chain = chain_sequences(structure)[0]
    label = structure.chain_label(chain.chain)
    row = AlignedRow("1ATP", label, np.arange(len(chain.residue_at), dtype=np.int32),
                     chain.letters)  # fmt: skip
    assert resolve(row, structure) is not None
    edited = AlignedRow("1ATP", label, row.positions, "W" + chain.letters[1:])
    assert resolve(edited, structure) is None
    assert resolve(AlignedRow("1ATP", "nowhere", row.positions, ""), structure) is None
