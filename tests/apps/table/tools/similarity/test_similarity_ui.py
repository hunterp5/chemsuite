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

from tests.gui import gui

pytestmark = gui

SMILES = ["CCO", "CCCO", "CCCCO", "c1ccccc1", "Cc1ccccc1", "CCc1ccccc1", "c1ccncc1", "C1CCCCC1", ""]


@pytest.fixture(autouse=True)
def fresh_settings(monkeypatch):
    """Each search dialog remembers its own last run; every test starts without them."""
    from chemsuite.apps.table.tools.similarity import search

    monkeypatch.setattr(search, "_last", {})


@pytest.fixture
def chem(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {
            "ID": [f"C{i}" for i in range(len(SMILES))],
            "SMILES": SMILES,
            "MW": [f"{10 * i}" for i in range(len(SMILES))],
            "logP": [f"{(i % 3) * 2.0}" for i in range(len(SMILES))],
        },
        undoable=False,
    )
    table.convert_column("SMILES", "structure")
    table.convert_column("MW", "number")
    table.convert_column("logP", "number")
    table.history.mark_clean()
    window._install(Workspace(table))
    return window


def _cells(table, name):
    return [table.cell(name, int(o)) for o in table.oids]


def _run(dialog, qtbot):
    assert dialog.problem() == "", dialog.problem()
    dialog.accept()
    qtbot.waitUntil(lambda: not dialog.job.running, timeout=30_000)


def test_similarity_to_a_structure(chem, qtbot) -> None:
    table = chem.workspace.table
    chem.view.setCurrentIndex(chem.workspace.model.index(1, 0))
    dialog = chem.open_tool("similarity_fingerprint")
    assert [e.name for e in dialog.refs.entries()] == ["C1"]  # the current row
    assert dialog.primary.text() == "Compare 9 Rows"
    assert not dialog.refs.section.is_row_visible(dialog.refs.fuse)  # one reference
    dialog.select.setChecked(True)
    dialog.threshold.setValue(0.99)
    _run(dialog, qtbot)
    values = _cells(table, "ECFP4 Tanimoto")
    assert values[1] == "1.000" and values[-1] == ""  # the row itself scores as itself
    assert "Nearest Reference" not in table and "Consensus" not in table
    assert chem.workspace.selection.as_array().tolist() == [int(table.oids[1])]
    assert table.sort_keys[0] == ("ECFP4 Tanimoto", False)
    assert table.history.undo_label == "Fingerprint Search"


def test_references_are_added_typed_and_removed(chem) -> None:
    dialog = chem.open_tool("similarity_fingerprint")
    refs = dialog.refs
    assert not refs.entries() and "Add a reference" in dialog.status.text()
    refs.smiles.setText("not smiles")
    assert not refs.add_button.isEnabled()
    refs.smiles.setText("c1ccncc1")
    refs.add_button.click()
    refs.smiles.setText("CCO")
    refs.smiles.returnPressed.emit()
    assert [e.name for e in refs.entries()] == ["c1ccncc1", "CCO"] and not refs.smiles.text()
    assert refs.section.is_row_visible(refs.fuse)  # several: None, Best or Mean
    assert refs.fusion() == "none"
    refs.list.setCurrentRow(0)
    refs.remove.click()
    assert [e.name for e in refs.entries()] == ["CCO"] and dialog.primary.isEnabled()
    dialog.reject()


def test_similarity_to_the_selected_rows(chem, qtbot) -> None:
    table = chem.workspace.table
    chem.workspace.selection.set(table.oids[[0, 3]].tolist(), "test")
    dialog = chem.open_tool("similarity_fingerprint")
    assert dialog.refs.source.buttons["selection"].text() == "Selected Rows (2)"
    dialog.refs.source.set_value("selection")
    assert not dialog.refs.section.is_row_visible(dialog.refs.list)
    assert dialog.refs.fusion() == "none"  # a few references: a column each, to start
    dialog.refs.set_fusion("max")
    dialog.sort.setChecked(False)
    _run(dialog, qtbot)
    nearest = _cells(table, "Nearest Reference")
    assert nearest[1] == "C0" and nearest[4] == "C3"
    assert nearest[0] == "C3"  # a selected row is not its own nearest neighbor
    assert _cells(table, "ECFP4 Tanimoto")[0] != "1.000"
    # the fingerprints are cached for the next search
    from chemsuite.apps.table.descriptors.fingerprints import cache_for

    assert cache_for(table).get("SMILES", "morgan2", table.oids) is not None
    chem.workspace.selection.set([], "test")
    assert "No rows are selected" in dialog.refs.problem()


def test_unfused_references_score_side_by_side(chem, qtbot) -> None:
    table = chem.workspace.table
    chem.view.setCurrentIndex(chem.workspace.model.index(1, 0))
    dialog = chem.open_tool("similarity_fingerprint")
    dialog.refs.smiles.setText("CCO")
    dialog.refs.add_button.click()
    assert dialog.refs.fusion() == "none"
    _run(dialog, qtbot)
    for name in ("ECFP4 Tanimoto (C1)", "ECFP4 Tanimoto (CCO)"):
        assert name in table
    assert "ECFP4 Tanimoto" not in table and "Nearest Reference" not in table
    assert table.sort_keys[0] == ("ECFP4 Tanimoto (C1)", False)
    again = chem.open_tool("similarity_fingerprint")  # it was never picked, so it follows the count
    assert again.refs.chosen_fusion() is None
    again.reject()


def test_unfused_takes_a_handful_of_references(chem, monkeypatch) -> None:
    from chemsuite.apps.table.tools.similarity import references

    monkeypatch.setattr(references, "MAX_UNFUSED", 3)
    table = chem.workspace.table
    chem.workspace.selection.set(table.oids.tolist(), "test")  # every row: more than 3
    dialog = chem.open_tool("similarity_fingerprint")
    dialog.refs.source.set_value("selection")
    assert dialog.refs.fusion() == "max" and not dialog.refs.problem()  # too many: Best
    dialog.refs.set_fusion("none")
    assert dialog.refs.problem() == "Fuse None takes at most 3 references: choose Best or Mean."
    dialog.reject()


def test_empty_sections_are_left_out(chem, qtbot) -> None:
    chem.view.setCurrentIndex(chem.workspace.model.index(4, 0))
    dialog = chem.open_tool("similarity_fingerprint")
    assert dialog.methods.section.is_row_visible(dialog.methods.metric)
    assert not dialog.more.isVisibleTo(dialog)  # ECFP4 Tanimoto has nothing more to set
    assert dialog.output.isVisibleTo(dialog)
    dialog.methods.metric.setCurrentIndex(dialog.methods.metric.findData("tversky"))
    assert dialog.more.isVisibleTo(dialog)
    dialog.methods.metric.setCurrentIndex(dialog.methods.metric.findData("tanimoto"))
    assert not dialog.more.isVisibleTo(dialog)
    dialog.reject()


def test_each_method_is_its_own_dialog(chem, qtbot) -> None:
    """One method a dialog: its own column, no Consensus, and its own remembered settings."""
    table = chem.workspace.table
    chem.view.setCurrentIndex(chem.workspace.model.index(4, 0))  # toluene
    dialog = chem.open_tool("similarity_pharm2d")
    assert dialog.windowTitle() == "Pharmacophore Search"
    assert dialog.methods.metric.currentData() == "tanimoto"
    _run(dialog, qtbot)
    assert "Pharmacophore 2D Tanimoto" in table
    assert "ECFP4 Tanimoto" not in table and "Consensus" not in table
    assert table.sort_keys[0] == ("Pharmacophore 2D Tanimoto", False)
    assert table.history.undo_label == "Pharmacophore Search"
    # Another metric is another column, and the dialog opens on what it was last run with.
    chem.view.setCurrentIndex(chem.workspace.model.index(4, 0))  # the run sorted the table
    dialog = chem.open_tool("similarity_pharm2d")
    dialog.methods.metric.setCurrentIndex(dialog.methods.metric.findData("dice"))
    _run(dialog, qtbot)
    assert "Pharmacophore 2D Dice" in table
    again = chem.open_tool("similarity_pharm2d")
    assert again.methods.metric.currentData() == "dice"
    again.reject()
    # Each dialog remembers its own run, and never the other's.
    fingerprint = chem.open_tool("similarity_fingerprint")
    assert fingerprint.methods.metric.currentData() == "tanimoto"
    fingerprint.reject()


def test_substructure_search(chem, qtbot) -> None:
    table = chem.workspace.table
    chem.view.setCurrentIndex(chem.workspace.model.index(4, 0))  # toluene
    dialog = chem.open_tool("similarity_substructure")
    methods = dialog.methods
    # MCS costs seconds a row, so it alone offers a prefilter and a time limit.
    assert methods.more.is_row_visible(methods.timeout)
    assert methods.more.is_row_visible(methods.prefilter_rows)
    methods.substructure.setCurrentIndex(methods.substructure.findData("scaffold"))
    assert not methods.more.is_row_visible(methods.timeout)
    assert not methods.more.is_row_visible(methods.prefilter_rows)
    _run(dialog, qtbot)
    assert "Scaffold Match" in table and "Consensus" not in table
    assert _cells(table, "Scaffold Match")[3] == "1.000"  # benzene: the same scaffold
    assert table.sort_keys[0] == ("Scaffold Match", False)
    # the next dialog remembers the method it was run with
    again = chem.open_tool("similarity_substructure")
    assert again.methods.substructure.currentData() == "scaffold"
    again.reject()


def test_3d_keeps_the_aligned_poses_with_their_reference(window, qtbot) -> None:
    from chemsuite.apps.table.superpose.model import REFERENCE_KIND, reference_id_of
    from tests.apps.table.tools.superpose.test_superpose_ui import _install

    chem = _install(window)
    table = chem.workspace.table
    chem.view.setCurrentIndex(chem.workspace.model.index(0, 0))
    dialog = chem.open_tool("similarity_shape")
    assert "no 3D coordinates" in dialog.status.text()  # the SMILES column is flat
    dialog.structure.setCurrentText("Mol 3D")
    dialog.refs.list.setCurrentRow(0)
    dialog.refs.remove.click()
    dialog.refs.add_current_row()
    assert dialog.output.is_row_visible(dialog.poses)
    name = dialog.pose_column.name_field
    assert not dialog.output.is_row_visible(name)  # only with poses kept
    dialog.poses.setChecked(True)
    assert dialog.output.is_row_visible(name)
    assert name.placeholderText() == "Mol 3D superposed"
    _run(dialog, qtbot)
    assert "Shape Tanimoto" in table and "Mol 3D superposed" in table
    assert table.history.undo_label == "3D Shape Search"
    poses = table.column("Mol 3D superposed")
    assert poses.mol(1) is not None and poses.mol(1).GetNumConformers() == 1
    found = {reference_id_of(poses.mol(i)) for i in range(len(table)) if poses.mol(i)}
    assert len(found) == 1  # one reference, kept once
    assert "Pose ΔE (kcal/mol)" not in table  # molfile conformers carry no energies
    asset = table.assets[found.pop()]
    assert asset.kind == REFERENCE_KIND and asset.name == "A"
    assert asset.meta["source"] == "row" and asset.meta["method"] == "shape"
    table.undo()  # the asset goes with the column
    assert "Mol 3D superposed" not in table and not table.assets


def test_screening_a_file_opens_the_hits(chem, qtbot, tmp_path) -> None:
    path = tmp_path / "library.smi"
    path.write_text("CCO one\nCCCO two\nc1ccccc1 three\nCCCCO four\n", encoding="utf-8")
    opened = []
    chem.open_table = lambda table, message="", parts=None: opened.append((table, message))
    dialog = chem.open_tool("similarity_fingerprint")
    dialog.where.set_value("file")
    assert dialog.status.text() == "Choose a library file to screen."
    dialog.path.setText(str(tmp_path / "missing.smi"))
    assert dialog.status.text() == "The file was not found."
    dialog.path.setText(str(path))
    dialog.refs.smiles.setText("CCO")
    dialog.refs.add_typed()
    dialog.top.setValue(2)
    assert dialog.primary.text() == "Screen File"
    _run(dialog, qtbot)
    qtbot.waitUntil(lambda: bool(opened), timeout=10_000)
    hits, message = opened[0]
    assert len(hits) == 2 and "ECFP4 Tanimoto" in hits.column_names
    assert message == "2 hits from 4 compounds of library.smi"
    names = [hits.cell(n, int(o)) for o in hits.oids for n in hits.column_names
             if hits.kind(n) != "structure" and n != "ECFP4 Tanimoto"]  # fmt: skip
    assert names[0] == "one"  # itself first


def test_diverse_subset(chem, qtbot) -> None:
    table = chem.workspace.table
    dialog = chem.open_tool("diverse_subset")
    dialog.count.setValue(3)
    job = dialog.pick()
    qtbot.waitUntil(lambda: not job.running, timeout=20_000)
    ranks = _cells(table, "Diversity Rank")
    assert sorted(r for r in ranks if r) == ["1", "2", "3"]
    assert len(chem.workspace.selection) == 3
    # Numbers, adding to the current selection.
    chem.workspace.selection.set([int(table.oids[0])], "test")
    dialog = chem.open_tool("diverse_subset")
    dialog.features.use_numbers.setChecked(True)
    assert "Tick" in dialog.status.text()
    dialog.features.set_number_columns(["MW"])
    dialog.seeded.setChecked(True)
    dialog.count.setValue(1)
    job = dialog.pick()
    qtbot.waitUntil(lambda: not job.running, timeout=20_000)
    assert _cells(table, "Diversity Rank (2)")[8] == "1"  # MW 80: farthest from MW 0
    assert sorted(r for r in _cells(table, "Diversity Rank") if r) == ["1", "2", "3"]


def _methods(dialog) -> list[str]:
    return [dialog.method.itemData(i) for i in range(dialog.method.count())]


def test_cluster(chem, qtbot) -> None:
    table = chem.workspace.table
    dialog = chem.open_tool("cluster")
    dialog.cutoff.setValue(0.3)
    job = dialog.cluster()
    qtbot.waitUntil(lambda: not job.running, timeout=20_000)
    clusters = _cells(table, "Cluster")
    assert clusters[-1] == "" and clusters[0] != ""
    centers = _cells(table, "Cluster Center")
    assert centers.count("yes") == len({c for c in clusters if c})
    similarity = _cells(table, "Cluster Similarity to Center")
    assert all(similarity[i] == "1.000" for i, c in enumerate(centers) if c)
    assert similarity[-1] == ""
    assert table.history.undo_label == "Cluster"
    # K-means on number columns: the fingerprint-only methods are not offered.
    dialog = chem.open_tool("cluster")
    dialog.features.use_numbers.setChecked(True)
    dialog.features.set_number_columns(["MW", "logP"])
    assert _methods(dialog) == ["kmeans", "hierarchical", "dbscan", "hdbscan"]
    dialog.method.setCurrentIndex(dialog.method.findData("kmeans"))
    dialog.k.setValue(2)
    job = dialog.cluster()
    qtbot.waitUntil(
        lambda: "Cluster Size (2)" in table and not job.running,
        timeout=20_000,
    )
    sizes = [int(s) for s in _cells(table, "Cluster Size (2)") if s]
    assert len(sizes) == 9 and set(sizes) <= {1, 2, 3, 4, 5, 6, 7, 8}
    assert "Cluster Similarity to Center (2)" not in table


def test_cluster_methods_follow_the_mode(chem, qtbot) -> None:
    """Fingerprints and number columns are never blended; each mode offers its own methods
    and settings."""
    dialog = chem.open_tool("cluster")
    section = dialog._method_section
    assert dialog.features.compare is not None  # one or the other, not both
    assert not dialog.features.more.is_row_visible(dialog.features.weight)
    assert _methods(dialog)[:3] == ["butina", "sphere_exclusion", "jarvis_patrick"]
    dialog.method.setCurrentIndex(dialog.method.findData("dbscan"))
    assert section.is_row_visible(dialog.cutoff) and not section.is_row_visible(dialog.radius)
    dialog.method.setCurrentIndex(dialog.method.findData("jarvis_patrick"))
    assert section.is_row_visible(dialog.neighbors) and section.is_row_visible(dialog.shared)
    dialog.shared.setValue(20)
    assert "Shared neighbors" in dialog.status.text()
    dialog.shared.setValue(10)
    # Counts are compared by Euclidean distance: only the matrix methods.
    dialog.method.setCurrentIndex(dialog.method.findData("dbscan"))
    dialog.features.count.setChecked(True)
    assert _methods(dialog) == ["kmeans", "hierarchical", "dbscan", "hdbscan"]
    assert dialog.method.currentData() == "dbscan"  # kept, as it is still offered
    assert section.is_row_visible(dialog.radius) and not section.is_row_visible(dialog.cutoff)
    dialog.method.setCurrentIndex(dialog.method.findData("hierarchical"))
    dialog.linkage.setCurrentIndex(dialog.linkage.findData("ward"))
    assert not dialog.status.text().strip()  # Ward is fine on counts
    dialog.features.count.setChecked(False)
    assert "Ward" in dialog.status.text()
    # Scaffolds: no method, no fingerprint, no columns.
    dialog.features.use_extra.setChecked(True)
    assert section.is_row_visible(dialog.scaffold) and not section.is_row_visible(dialog.method)
    inputs = dialog.features.section
    assert inputs.is_row_visible(dialog.features.structure)
    assert not inputs.is_row_visible(dialog.features.kind)
    assert not inputs.is_row_visible(dialog.features.columns)
    assert not dialog._more.isVisibleTo(dialog)  # nothing in More Options for scaffolds
    assert not dialog.status.text().strip()
    dialog.features.use_fingerprints.setChecked(True)
    assert dialog._more.isVisibleTo(dialog)
    dialog.reject()


def test_cluster_by_scaffold(chem, qtbot) -> None:
    table = chem.workspace.table
    dialog = chem.open_tool("cluster")
    dialog.features.use_extra.setChecked(True)
    dialog.scaffold.setCurrentIndex(dialog.scaffold.findData("generic"))
    job = dialog.cluster()
    qtbot.waitUntil(lambda: "Cluster Scaffold" in table and not job.running, timeout=20_000)
    clusters = _cells(table, "Cluster")
    # the alcohols share "no ring"; benzenes, pyridine and cyclohexane one carbon skeleton
    assert clusters[0] == clusters[1] == clusters[2] and len(set(clusters[3:8])) == 1
    assert clusters[0] != clusters[3] and clusters[-1] == ""
    assert table.kind("Cluster Scaffold") == "structure"
    assert _cells(table, "Cluster Scaffold")[3] == "C1CCCCC1"
    assert _cells(table, "Cluster Center")[3] == "yes"  # benzene: the fewest heavy atoms
    assert "Cluster Similarity to Center" not in table
    # Runs in other modes write other columns, but each run's columns share one number.
    for scaffolds in (False, True):
        dialog = chem.open_tool("cluster")
        dialog.features.use_extra.setChecked(scaffolds)
        rerun = dialog.cluster()
        qtbot.waitUntil(lambda rerun=rerun: not rerun.running, timeout=20_000)
    assert {"Cluster (2)", "Cluster Similarity to Center (2)"} <= set(table.column_names)
    assert {"Cluster (3)", "Cluster Scaffold (3)"} <= set(table.column_names)
    assert "Cluster Scaffold (2)" not in table and "Cluster Similarity to Center (3)" not in table


def test_hierarchical_limit(chem, monkeypatch) -> None:
    from chemsuite.apps.table.chemspace import clustering

    monkeypatch.setattr(clustering, "MAX_HIERARCHICAL", 3)
    dialog = chem.open_tool("cluster")
    dialog.method.setCurrentIndex(dialog.method.findData("hierarchical"))
    assert "up to 3 rows" in dialog.status.text()
    assert not dialog.buttons.button(dialog.buttons.StandardButton.Ok).isEnabled()
    dialog.reject()


def test_cluster_dialog_uses_the_dialog_kit(chem, qtbot) -> None:
    """The kit's shared behavior, through the first dialog built on it."""
    table = chem.workspace.table
    dialog = chem.open_tool("cluster")
    # One label column: the feature rows live in the dialog's Input section.
    assert dialog.features.form is None
    # Help is a tooltip on the field and its label, not text in the dialog.
    assert "tighter clusters" in dialog.cutoff.toolTip()
    # The dialog does not block the window, so the row counts follow the selection live.
    assert not dialog.isModal()
    rows = dialog.rows
    assert rows.buttons["all"].text() == "All (9)"
    rows.set_value("selected")  # nothing selected yet: the footer says so
    assert "No rows are selected" in dialog.status.text() and not dialog.primary.isEnabled()
    chem.workspace.selection.set([int(o) for o in table.oids[:4]], "test")
    assert rows.buttons["selected"].text() == "Selected (4)"
    assert dialog.primary.text() == "Cluster 4 Rows" and dialog.primary.isEnabled()
    # The footer says what will happen, then turns into the problem and blocks the button.
    assert not dialog.status.text().strip() and dialog.primary.isEnabled()
    assert not dialog.warning_mark.isVisibleTo(dialog)
    dialog.features.use_numbers.setChecked(True)
    assert dialog.features.problem() == dialog.status.text()  # nothing to cluster by
    assert dialog.warning_mark.isVisibleTo(dialog) and not dialog.primary.isEnabled()
    dialog.features.use_fingerprints.setChecked(True)
    # Method settings come and go with the method.
    dialog.method.setCurrentIndex(dialog.method.findData("kmeans"))
    assert dialog._method_section.is_row_visible(dialog.k)
    assert not dialog._method_section.is_row_visible(dialog.cutoff)
    # A rerun keeps the earlier result and adds a new column.
    dialog.method.setCurrentIndex(dialog.method.findData("butina"))
    job = dialog.cluster()
    qtbot.waitUntil(lambda: not job.running, timeout=20_000)
    dialog = chem.open_tool("cluster")
    job = dialog.cluster()
    qtbot.waitUntil(lambda: "Cluster (2)" in table.column_names, timeout=20_000)
    assert "Cluster" in table.column_names


def test_older_dialogs_follow_the_selection_and_close_with_the_document(chem) -> None:
    """Dialogs do not block the table, so their selected-row counts stay current."""
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = chem.workspace.table
    dialog = chem.open_tool("diverse_subset")
    assert not dialog.isModal() and not dialog.seeded.isEnabled()
    chem.workspace.selection.set([int(o) for o in table.oids[:3]], "test")
    assert dialog.seeded.isEnabled() and "(3)" in dialog.seeded.text()
    assert dialog.rows.buttons["selected"].text() == "Selected (3)"
    dialog.seeded.setChecked(True)
    chem.workspace.selection.set([], "test")
    assert not dialog.seeded.isEnabled() and not dialog.seeded.isChecked()
    # A new document closes the dialog: it belongs to the old table.
    chem._install(Workspace(Table()))
    assert not dialog.isVisible()
