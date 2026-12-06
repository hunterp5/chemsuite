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
"""The standalone viewer's document: saved, reopened and "needs saving" (no Qt)."""

from __future__ import annotations

from chemsuite.core.assets import Asset, PutAsset
from chemsuite.workbench.document import UNTITLED, ViewerDocument
from tests.macromolecule.workspace.test_session import _add


def test_a_new_document_is_empty_and_untitled() -> None:
    document = ViewerDocument()
    assert document.empty and not document.modified and document.name == UNTITLED


def test_a_structure_makes_it_modified_and_a_save_clears_that(tmp_path) -> None:
    document = ViewerDocument()
    _add(document.store)
    assert document.modified and not document.empty
    path = tmp_path / "kinase.cspx"
    snapshot = document.capture({"geometry": "AA=="})
    document.write(path, snapshot)
    document.mark_saved(path, snapshot)
    assert not document.modified and document.name == "kinase.cspx"
    back = ViewerDocument.read(path)
    assert list(back.store.assets) == ["1ATP"]
    assert back.window == {"geometry": "AA=="} and back.path == path
    assert not back.modified and not back.empty


def test_how_it_looks_counts_as_a_change(tmp_path) -> None:
    document = ViewerDocument()
    _add(document.store)
    path = tmp_path / "s.cspx"
    snapshot = document.capture()
    document.write(path, snapshot)
    document.mark_saved(path, snapshot)
    document.workspace.set_view({"background": "black"})
    assert document.modified


def test_an_edit_made_while_the_save_runs_still_needs_saving(tmp_path) -> None:
    document = ViewerDocument()
    _add(document.store)
    snapshot = document.capture()  # the save starts...
    _add(document.store, "1CRN", "1crn.cif.gz")  # ...and the user adds a structure meanwhile
    path = tmp_path / "s.cspx"
    document.write(path, snapshot)
    document.mark_saved(path, snapshot)
    assert document.modified
    assert list(ViewerDocument.read(path).store.assets) == ["1ATP"]


def test_only_structures_are_saved(tmp_path) -> None:
    document = ViewerDocument()
    _add(document.store)
    other = Asset("note", "text", "note", b"x", {})
    document.store.edit("Add note", [PutAsset("note", None, other)])
    path = tmp_path / "s.cspx"
    snapshot = document.capture()
    document.write(path, snapshot)
    assert list(ViewerDocument.read(path).store.assets) == ["1ATP"]
