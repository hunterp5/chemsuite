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
"""The Protein Viewer tool: its window, open, fetch (a stub opener: no network), ligand
rows on request, the table link."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
from PySide6.QtWidgets import QPushButton

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.shell.jobs import VIEWER
from chemsuite.core.settings import POLICY_ENV
from chemsuite.macromolecule.workspace.focus import in_view, on_atoms
from chemsuite.tools.macromolecule import entries, table_host, to_table, tool
from tests.gui import gui, viewer_context

pytestmark = gui
DATA = Path(__file__).resolve().parents[2] / "data" / "protein"


@pytest.fixture(autouse=True)
def network(tmp_path, monkeypatch):
    """Downloads allowed, but the CCD is a stub that knows only 0G6 (and records each ask)."""
    import urllib.error

    from chemsuite.macromolecule.structure import components

    monkeypatch.setenv(POLICY_ENV, str(tmp_path / "no-policy.json"))
    asked: list[str] = []

    def ccd(request, timeout=None):
        import gzip
        import io

        asked.append(request.full_url)
        if request.full_url.endswith("/0G6.cif"):
            return io.BytesIO(gzip.decompress((DATA / "0g6_ccd.cif.gz").read_bytes()))
        raise urllib.error.HTTPError(request.full_url, 404, "Not Found", {}, None)

    monkeypatch.setattr(components, "fetch_bytes", _with_opener(components.fetch_bytes, ccd))
    return asked


@pytest.fixture
def opened(window, qtbot, monkeypatch):
    """1ATP opened from a file into the small ID/pIC50 table."""
    from chemsuite.app.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    job = tool.open_protein(viewer_context(window), [str(DATA / "1atp.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    return window


def wait(qtbot, job) -> None:
    if job is not None:
        qtbot.waitUntil(lambda: not job.running, timeout=30_000)


@pytest.fixture
def with_rows(opened, qtbot):
    """1ATP opened, and its ligand added to the table (Ligand ▸ Ligands to Table)."""
    wait(qtbot, to_table.extract_ligands(viewer_context(opened)))
    return opened


def menu_of(panel, title: str):
    menu = panel.menu_bar.menus()[title]  # the Sequence menu too, pinned at the right
    menu.aboutToShow.emit()
    return menu


def test_the_table_only_opens_the_viewer(window) -> None:
    assert window.tool_action("protein").isEnabled()
    # the table is the way in: what the viewer does (prepare, minimize, dock, rescore) is in
    # its own menus; Prepare, Inspect and Poses are tools only to reopen their saved panels
    assert [t.id for t in entries.TOOLS] == [
        "protein",
        tool.PREPARE_ID,
        tool.INSPECT_ID,
        tool.PHARMACOPHORES_ID,
        tool.SURFACES_ID,
        tool.EDITOR_ID,
        tool.POSES_ID,
        tool.SIMULATIONS_ID,
        tool.SYSTEMS_ID,
        tool.RESTRAINTS_ID,
        tool.TRAJECTORY_ID,
    ]
    assert not [t.id for t in entries.TOOLS if t.menu]
    from chemsuite.macromolecule.ui.md_analysis import AnalysisPanel
    from chemsuite.macromolecule.ui.md_runs import SimulationsPanel
    from chemsuite.macromolecule.ui.md_systems import SystemsPanel
    from chemsuite.macromolecule.ui.pharmacophores import PharmacophorePanel
    from chemsuite.macromolecule.ui.poses import PosesPanel
    from chemsuite.macromolecule.ui.restraints import RestraintsPanel
    from chemsuite.macromolecule.ui.surfaces import SurfacesPanel

    assert SimulationsPanel.tool_id == tool.SIMULATIONS_ID
    assert SystemsPanel.tool_id == tool.SYSTEMS_ID
    assert RestraintsPanel.tool_id == tool.RESTRAINTS_ID
    assert AnalysisPanel.tool_id == tool.TRAJECTORY_ID
    assert PosesPanel.tool_id == tool.POSES_ID
    assert SurfacesPanel.tool_id == tool.SURFACES_ID
    assert PharmacophorePanel.tool_id == tool.PHARMACOPHORES_ID


def test_the_viewer_is_a_button_on_the_menu_bar(window, monkeypatch) -> None:
    bar = window.menuBar()
    if bar.isNativeMenuBar():  # macOS: a menu holding the viewer
        titles = [a.text().replace("&", "") for a in bar.actions()]
        menu = bar.actions()[titles.index("Protein")].menu()
        assert menu.actions() == [window.tool_action("protein")]
        return
    button = window.bar_buttons["Protein"]  # beside Log, at the right end
    assert button.menu() is None  # a button, not a menu
    opened = []
    monkeypatch.setattr(window, "open_tool", lambda t, *a, **k: opened.append(t.id))
    button.click()
    assert opened == ["protein"]


def test_the_viewer_opens_as_its_own_window(window, qtbot, monkeypatch) -> None:
    from chemsuite.app.shell import graphics
    from chemsuite.app.shell.windows import ToolWindow

    monkeypatch.setattr(graphics, "_problem", None)
    window.resize(1400, 900)
    window.show()
    qtbot.waitExposed(window)
    panel = tool.open_viewer(viewer_context(window))
    viewer = panel.window()
    assert isinstance(viewer, ToolWindow) and viewer is not window and viewer.parent() is None
    assert not any(
        d.widget() is panel for d in window.tool_panels.docks
    )  # not a dock: not dockable
    assert viewer.menuBar() is panel.menu_bar and viewer.width() >= window.width() * 0.8
    assert viewer.windowTitle() == f"Protein Viewer — {window.document_name}"
    assert panel.views.currentWidget() is panel.empty  # no structures yet
    assert not panel.empty.findChildren(QPushButton)  # an empty workspace: File ▸ Open…
    # brought forward, not a second one
    assert tool.open_viewer(viewer_context(window)) is panel


def test_the_status_strip_reaches_across_the_viewers_foot(window, qtbot, monkeypatch) -> None:
    """The workbench's status strip is the window's status bar, so it runs the full width below
    a pane docked beside the workbench (a preparation report, the poses of a run) instead of
    stopping where the workbench stops."""
    from PySide6.QtWidgets import QLabel

    from chemsuite.app.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    window.resize(1400, 900)
    window.show()
    qtbot.waitExposed(window)
    ctx = viewer_context(window)
    panel = tool.open_viewer(ctx)
    viewer = panel.window()
    assert viewer.statusBar() is panel.status
    report = QLabel("Prepared")
    report.tool_id = "report"
    ctx.add_panel(report, "Report", beside=panel)
    qtbot.waitUntil(lambda: report.window() is viewer, timeout=5_000)
    viewer.show()
    qtbot.waitExposed(viewer)
    assert panel.width() < viewer.width()  # the pane took part of the window
    assert panel.status.width() == viewer.width()  # the strip did not stop with the panel
    # and what the workbench says still reaches it
    panel.status.setText("Prepared 1CRN")
    assert panel.status.text() == "Prepared 1CRN"


def test_the_viewer_window_closes_with_the_document_and_comes_back(with_rows) -> None:
    window = with_rows
    panel = viewer_context(window).find_panel("protein")
    panel.window().setGeometry(60, 70, 610, 430)
    entry = next(e for e in window.panel_states() if e["tool"] == "protein")
    assert "geometry" in entry
    window._teardown()
    assert not window.tool_panels.windows
    assert viewer_context(window).find_panel("protein") is None
    window.restore_panels([entry])
    again = viewer_context(window).find_panel("protein")
    assert again is not None and again.window().size().width() == 610


def test_the_viewer_menus_open_and_fetch(window, monkeypatch) -> None:
    from chemsuite.macromolecule.ui.menubar import MENUS

    calls: list[str] = []
    from chemsuite.tools.macromolecule import session_files

    monkeypatch.setattr(session_files, "open_files", lambda ctx: calls.append("open"))
    monkeypatch.setattr(tool, "fetch_from_pdb", lambda ctx: calls.append("fetch"))
    panel = tool.open_viewer(viewer_context(window))
    file_menu = menu_of(panel, "File")
    titles = [a.text() for a in file_menu.actions() if a.text()]
    assert titles == ["Open…", "Fetch Structure…", "Open Map…", "Fetch Map…",
                      "Import Pharmacophore…", "Save…", "Save Session…", "Export",
                      "Clear Session…"]  # fmt: skip
    for action in file_menu.actions():
        if action.text() in ("Open…", "Fetch Structure…"):
            action.trigger()
    assert calls == ["open", "fetch"]
    titles = [a.text() for a in panel.menu_bar.actions() if a.menu() is not panel.menu_bar.sequence]
    assert titles == list(MENUS)


def test_opening_adds_the_protein_but_not_its_ligands(opened, qtbot) -> None:
    table = opened.workspace.table
    assert list(table.assets) == ["1ATP"] and len(table.oids) == 3 and "Ligand" not in table
    panel = viewer_context(opened).find_panel("protein")
    assert panel is not None and [d.id for d in panel.session.displays] == ["1ATP"]
    action = next(a for a in menu_of(panel, "Ligand").actions() if a.text() == "Ligands to Table")
    action.trigger()
    qtbot.waitUntil(lambda: "Ligand" in table, timeout=30_000)
    oid = int(table.oids[-1])
    assert table.cell("Protein", oid) == "1ATP" and table.cell("Ligand ID", oid) == "E/ATP 355"
    assert table.kind("Ligand") == "structure" and table.cell("Ligand", oid).startswith("Nc1")
    assert table.cell("Bond Orders", oid) == "File"  # the file's own chemical component tables
    table.undo()
    assert "Ligand" not in table and list(table.assets) == ["1ATP"]
    table.undo()
    assert not table.assets


def test_a_ligand_the_file_does_not_define_comes_from_the_ccd_once(window, qtbot, network):
    ctx = viewer_context(window)
    for _ in range(2):
        job = tool.open_protein(ctx, [str(DATA / "1ppb.cif.gz")])
        qtbot.waitUntil(lambda job=job: not job.running, timeout=30_000)
    wait(qtbot, to_table.extract_ligands(ctx))
    table = window.workspace.table
    oid = int(table.oids[-1])
    assert table.cell("Ligand ID", oid) == "H/0G6 1"
    assert table.cell("Bond Orders", oid) == "CCD (downloaded)"
    assert network == ["https://files.rcsb.org/ligands/download/0G6.cif"]  # then the cache
    assert "guessed" not in table.assets["1PPB"].meta


def test_a_guessed_ligand_is_marked_in_the_tree(window, qtbot, tmp_path, monkeypatch) -> None:
    from chemsuite.app.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    policy = tmp_path / "policy.json"
    policy.write_text(json.dumps({"network_allowed": False}))
    monkeypatch.setenv(POLICY_ENV, str(policy))
    job = tool.open_protein(viewer_context(window), [str(DATA / "1ppb.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    table = window.workspace.table
    assert "Ligand" not in table  # loading leaves the table alone
    assert table.assets["1PPB"].meta["guessed"] == "H/0G6 1"
    tree = viewer_context(window).find_panel("protein").tree
    top = tree.topLevelItem(0)
    item = next(top.child(i) for i in range(top.childCount())
                if top.child(i).text(0).startswith("0G6"))  # fmt: skip
    assert item.text(0).endswith("⚠") and "guessed" in item.toolTip(0)


def test_a_second_copy_gets_its_own_id(opened, qtbot) -> None:
    job = tool.open_protein(viewer_context(opened), [str(DATA / "1atp.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    assert list(opened.workspace.table.assets) == ["1ATP", "1ATP-2"]


def test_an_unreadable_file_says_why(window, qtbot, tmp_path) -> None:
    bad = tmp_path / "broken.pdb"
    bad.write_text("not a protein\n")
    job = tool.open_protein(viewer_context(window), [str(bad)])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    assert "Could not read broken.pdb" not in window.statusBar().currentMessage()
    viewer = tool.open_viewer(viewer_context(window))  # the viewer's news waited for it
    assert "Could not read broken.pdb" in viewer.status.text()
    assert not window.workspace.table.assets


def test_the_current_row_focuses_its_ligand(with_rows) -> None:
    table = with_rows.workspace.table
    panel = viewer_context(with_rows).find_panel("protein")
    ToolContext(with_rows).set_current_oid(int(table.oids[0]))  # a row with no protein
    assert panel.session.focused is None
    ToolContext(with_rows).set_current_oid(int(table.oids[-1]))
    shown = panel.session.display("1ATP")
    assert panel.session.focused_residue() == ("1ATP", 338) and shown.ghost.any()


def test_the_editor_opens_at_its_narrowest_beside_the_viewer(opened, qtbot) -> None:
    from chemsuite.macromolecule.ui.editor import PANE_WIDTH

    editor = tool.show_editor(viewer_context(opened))
    window = editor.window()
    window.resize(1500, 900)
    qtbot.wait(50)
    assert PANE_WIDTH <= editor.width() <= PANE_WIDTH + 10


def test_an_edit_leaves_a_focused_residue_in_focus(with_rows) -> None:
    ctx = viewer_context(with_rows)
    ToolContext(with_rows).set_current_oid(int(with_rows.workspace.table.oids[-1]))
    panel = ctx.find_panel("protein")
    session = panel.session
    on_atoms(session, session.evaluate("protein and resi 72"))
    session.select_text("water and resi 400-410")
    assert panel.delete_selection() > 0
    assert set(session.focus_area) == {"1ATP"} and session.focused is None
    ToolContext(with_rows).set_current_oid(int(with_rows.workspace.table.oids[0]))
    ToolContext(with_rows).set_current_oid(
        int(with_rows.workspace.table.oids[-1])
    )  # another row still moves it
    assert session.focused_residue() is not None and not session.focus_area


def test_extract_ligands_fills_in_proteins_without_rows(with_rows, qtbot) -> None:
    ctx = viewer_context(with_rows)
    assert to_table.extract_ligands(ctx) is None  # 1ATP has its row already
    viewer = tool.open_viewer(viewer_context(with_rows))
    assert viewer.status.text() == "No new ligands to add"
    # the rows added before are the table's news too
    assert with_rows.statusBar().currentMessage() == "Added 1 ligand row"
    table = with_rows.workspace.table
    rows = len(table.oids)
    table.remove_rows([int(table.oids[-1])])
    wait(qtbot, to_table.extract_ligands(ctx))
    assert len(table.oids) == rows


def test_a_ligand_can_be_added_once_from_the_viewer(with_rows) -> None:
    opened = with_rows
    ctx = viewer_context(opened)
    table = opened.workspace.table
    panel = ctx.find_panel("protein")
    shown = panel.session.display("1ATP")
    atp = int(shown.structure.res_seq.tolist().index(355))
    assert to_table.add_ligand(ctx, "1ATP", atp) == 0  # it has its row already
    viewer = tool.open_viewer(viewer_context(opened))
    assert "in the table already" in viewer.status.text()
    table.remove_rows([int(table.oids[-1])])
    rows = len(table.oids)
    panel.commands["ligand"]("1ATP", atp)
    assert len(table.oids) == rows + 1
    assert table.cell("Ligand ID", int(table.oids[-1])) == "E/ATP 355"
    assert to_table.add_ligand(ctx, "NONE", 0) == 0


def test_fetch_downloads_by_id(window, qtbot, monkeypatch) -> None:
    from chemsuite.macromolecule.structure import fetch as pdb
    from chemsuite.tools.macromolecule.dialogs import FetchDialog

    asked: list[str] = []

    def opener(request, timeout=None):
        import io

        asked.append(request.full_url)
        return io.BytesIO((DATA / "1crn.cif.gz").read_bytes())

    monkeypatch.setattr(pdb, "fetch_bytes", _with_opener(pdb.fetch_bytes, opener))
    dialog = FetchDialog(viewer_context(window))
    qtbot.addWidget(dialog)
    assert not dialog.primary.isEnabled()  # no ID yet
    dialog.code.setText("12")
    assert "not a PDB ID" in dialog.status.text()
    dialog.code.setText("1crn")
    assert dialog.primary.text() == "Fetch 1CRN"
    dialog.accept()
    qtbot.waitUntil(lambda: not dialog.job.running, timeout=30_000)
    assert asked == ["https://files.rcsb.org/download/1CRN.cif.gz"]
    assert list(window.workspace.table.assets) == ["1CRN"]


def test_fetch_from_alphafold_db(window, qtbot, monkeypatch) -> None:
    from chemsuite.macromolecule.structure import fetch as pdb
    from chemsuite.tools.macromolecule.dialogs import FetchDialog

    model = "https://alphafold.ebi.ac.uk/files/AF-P69905-F1-model_v6.cif"
    files = {
        pdb.AFDB_API.format(acc="P69905"): json.dumps(
            [{"entryId": "AF-P69905-F1", "cifUrl": model, "latestVersion": 6}]
        ).encode(),
        model: (DATA / "1crn.cif.gz").read_bytes(),  # gzipped: read all the same
    }
    asked: list[str] = []

    def opener(request, timeout=None):
        import io

        asked.append(request.full_url)
        return io.BytesIO(files[request.full_url])

    monkeypatch.setattr(pdb, "fetch_bytes", _with_opener(pdb.fetch_bytes, opener))
    dialog = FetchDialog(viewer_context(window))
    qtbot.addWidget(dialog)
    dialog.code.setText("1ATP")
    dialog.source.setCurrentIndex(dialog.source.findData(pdb.ALPHAFOLD))
    assert dialog.entry.caption(dialog.code).text() == "UniProt Accession"
    assert "not a UniProt accession" in dialog.status.text() and not dialog.primary.isEnabled()
    dialog.code.setText("p69905")
    assert dialog.primary.text() == "Fetch P69905"
    dialog.accept()
    qtbot.waitUntil(lambda: not dialog.job.running, timeout=30_000)
    assert asked == list(files)
    asset = window.workspace.table.assets["1CRN"]
    assert asset.meta["source"] == "AlphaFold DB 1CRN v6" and "CC-BY-4.0" in asset.meta["credit"]
    panel = viewer_context(window).find_panel("protein")
    assert panel.session.display("1CRN").scheme == "confidence"


def test_fetch_says_when_downloads_are_off(window, qtbot, tmp_path, monkeypatch) -> None:
    from chemsuite.tools.macromolecule.dialogs import FetchDialog

    policy = tmp_path / "policy.json"
    policy.write_text(json.dumps({"network_allowed": False}))
    monkeypatch.setenv(POLICY_ENV, str(policy))
    dialog = FetchDialog(viewer_context(window))
    qtbot.addWidget(dialog)
    dialog.code.setText("1ATP")
    assert "turned off" in dialog.status.text() and not dialog.primary.isEnabled()
    dialog.source.setCurrentIndex(dialog.source.count() - 1)  # every source
    dialog.code.setText("P17612")
    assert "turned off" in dialog.status.text() and not dialog.primary.isEnabled()


def test_copy_selection_as_pdb(opened) -> None:
    from PySide6.QtGui import QGuiApplication

    panel = viewer_context(opened).find_panel("protein")
    panel.session.select_text("ligand")
    text = panel.copy_selection("pdb")
    assert text.count("HETATM") == 31 and QGuiApplication.clipboard().text() == text
    assert panel.copy_smiles(panel.session.display("1ATP"), 338).startswith("Nc1")


def test_the_viewer_reopens_from_its_saved_state(opened, qtbot) -> None:
    panel = viewer_context(opened).find_panel("protein")
    panel.session.select_text("chain I")
    panel.session.save_selection("peptide")
    restore = next(t for t in entries.TOOLS if t.id == "protein").restore
    again = restore(ToolContext(opened, VIEWER), panel.state())
    assert again is not panel and again.session.named == panel.session.named


def _with_opener(fetch_bytes, opener):
    def call(url, **kwargs):
        kwargs["opener"] = opener
        return fetch_bytes(url, **kwargs)

    return call


def test_a_second_protein_adds_to_the_ligand_column(with_rows, qtbot) -> None:
    opened = with_rows
    job = tool.open_protein(viewer_context(opened), [str(DATA / "3htb.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    wait(qtbot, to_table.extract_ligands(viewer_context(opened)))
    table = opened.workspace.table
    oid = int(table.oids[-1])
    assert table.cell("Protein", oid) == "3HTB" and table.cell("Ligand", oid).count("\n") == 0


def test_save_selection_writes_pdb_or_mmcif(opened, tmp_path) -> None:
    from chemsuite.macromolecule.structure import io
    from chemsuite.macromolecule.ui.menubar import save_selection

    panel = viewer_context(opened).find_panel("protein")
    panel.session.select_text("ligand")
    for name in ("atp.pdb", "atp.cif"):
        path = save_selection(panel, str(tmp_path / name))
        back = io.read(path)
        assert back.n_atoms == 31 and str(back.res_name[0]) == "ATP"


def _moved_molblock(table, oid: int, by: float) -> str:
    from rdkit import Chem

    mol = Chem.Mol(table.column("Ligand").mol(int(table.slots_of([oid])[0])))
    conformer = mol.GetConformer()
    for i in range(mol.GetNumAtoms()):
        p = conformer.GetAtomPosition(i)
        conformer.SetAtomPosition(i, (p.x + by, p.y, p.z))
    return Chem.MolToMolBlock(mol)


def test_a_row_whose_ligand_moved_shows_as_a_pose(with_rows, qtbot) -> None:
    opened = with_rows
    ctx = viewer_context(opened)
    table = opened.workspace.table
    panel = ctx.find_panel("protein")
    session = panel.session
    atp = int(table.oids[-1])
    ToolContext(opened).set_current_oid(atp)
    assert session.focused_residue() == ("1ATP", 338) and session.pose is None
    # moved in the sketcher, say: the current row's ligand is edited, so the viewer follows
    table.set_cells("Ligand", [atp], [_moved_molblock(table, atp, 0.8)])
    pose = session.pose
    assert pose is not None and session.pose_row == atp and session.focused is None
    assert pose in session.scene.displays and pose.structure.n_atoms == 3070 - 31 + 31
    shown = session.display("1ATP")
    atp_atoms = shown.structure.residue_of == 338
    assert shown.ghost[atp_atoms].all() and not shown.ghost.all()  # the crystal ATP, faded
    assert in_view(session) is not None
    qtbot.waitUntil(lambda: len(pose.interactions().kind) > 0, timeout=30_000)
    # a row with no protein takes the pose away; the moved row brings it back
    ToolContext(opened).set_current_oid(int(table.oids[0]))
    assert session.pose is None and not shown.ghost.any()
    ToolContext(opened).set_current_oid(atp)
    assert session.pose is not None
    # not saved: the current row brings it back when the viewer reopens
    restore = next(t for t in entries.TOOLS if t.id == "protein").restore
    again = restore(ToolContext(with_rows, VIEWER), panel.state())
    assert "pose" not in str(panel.state()) and again.session.pose is not None
    # back where the file has it: the residue itself is focused again
    table.undo()
    assert again.session.pose is None and again.session.focused_residue() == ("1ATP", 338)


def test_the_panels_menu_opens_and_closes_the_viewers_panes(opened, qtbot) -> None:
    panel = viewer_context(opened).find_panel("protein")

    def pane(title: str):
        panels = next(a for a in menu_of(panel, "View").actions() if a.text() == "Panels").menu()
        return next(a for a in panels.actions() if a.text() == title)

    for title in ("Preparation Report", "Inspect", "Poses", "Trajectory Analysis"):
        assert not pane(title).isEnabled(), title  # nothing to show yet
    assert not pane("Restraints").isChecked()
    pane("Restraints").trigger()
    assert pane("Restraints").isChecked()
    assert viewer_context(opened).find_panel(tool.RESTRAINTS_ID) is not None
    pane("Restraints").trigger()
    qtbot.waitUntil(lambda: not pane("Restraints").isChecked())  # its dock is deleted later
    assert viewer_context(opened).find_panel(tool.RESTRAINTS_ID) is None


def test_opening_panes_leaves_the_panels_menu_open(opened, qtbot) -> None:
    from tests.macromolecule.ui import test_toggle_menu as menus

    ctx = viewer_context(opened)
    opened.show()
    menu = menus.opened(ctx.find_panel("protein"), "View", "Panels")
    for title, tool_id in (("Restraints", tool.RESTRAINTS_ID), ("Surfaces", tool.SURFACES_ID)):
        menus.click(qtbot, menu, title)
        qtbot.wait(50)  # the dock is laid out and takes the focus
        assert menu.isVisible() and ctx.find_panel(tool_id, front=False) is not None
    menus.click(qtbot, menu, "Restraints")
    qtbot.waitUntil(lambda: ctx.find_panel(tool.RESTRAINTS_ID, front=False) is None)
    assert menu.isVisible()
    menu.close()


def test_the_surfaces_pane_opens_docked_and_reopens_with_the_document(opened, qtbot) -> None:
    from chemsuite.macromolecule.workspace import surfaces

    ctx = viewer_context(opened)
    panel = ctx.find_panel("protein")
    next(a for a in menu_of(panel, "Display").actions() if a.text() == "Surfaces").trigger()
    pane = ctx.find_panel(tool.SURFACES_ID)
    assert tool.show_surfaces(ctx) is pane  # one pane, brought forward
    kept = surfaces.of_chain(panel.session, "1ATP", 1)
    assert pane.rows.topLevelItemCount() == 1
    pane.choose([kept.key])
    pane.frame()
    entry = next(t for t in entries.TOOLS if t.id == tool.SURFACES_ID)
    assert entry.restore(ToolContext(opened, VIEWER), pane.state()) is pane


def test_a_docked_pane_starts_and_ends_where_the_view_does(opened, qtbot) -> None:
    from PySide6.QtCore import QPoint

    ctx = viewer_context(opened)
    viewer = ctx.find_panel(tool.TOOL_ID)
    window = viewer.window()
    window.resize(1200, 800)
    window.show()
    tool.show_restraints(ctx)
    pane = ctx.find_panel(tool.RESTRAINTS_ID)

    def rows(widget) -> tuple[int, int]:
        top = widget.mapTo(window, QPoint(0, 0)).y()
        return top, top + widget.height()

    title = pane.parentWidget().titleBarWidget()
    qtbot.waitUntil(lambda: rows(title) == rows(viewer.structures.header))
    assert rows(pane)[1] == rows(viewer.views)[1] == rows(viewer.tree)[1]
    assert rows(pane.table)[0] == rows(viewer.tree)[0]
    assert pane.table.width() == pane.width()  # the list runs to the pane's edges


def test_closed_panes_open_again_from_the_panels_menu(opened, qtbot) -> None:
    """The panes a document fills (poses, a report, runs) come back after their ✕, on what the
    document keeps; closing the viewer with them open is quiet."""
    from chemsuite.macromolecule.workspace.md_runs import DONE, MdRunRecord
    from chemsuite.macromolecule.workspace.poses import DockedPoses, Pose
    from chemsuite.macromolecule.workspace.reports import PrepareReport
    from chemsuite.tools.macromolecule import panes

    ctx = viewer_context(opened)
    workspace = tool.macromolecule_workspace(ctx)
    workspace.add_docked(DockedPoses("1ATP", (Pose("a", 1, -7.0, 0.0, 0.0, ""),)))
    workspace.set_report(PrepareReport("1ATP", ()))
    workspace.md_runs.add(MdRunRecord("run-1", "1ATP", "", status=DONE))

    def pane(title: str):
        return next(p for p in panes.panes(ctx) if p.title == title)

    for title, tool_id in (("Poses", tool.POSES_ID), ("Preparation Report", tool.PREPARE_ID),
                           ("Trajectory Analysis", tool.TRAJECTORY_ID)):  # fmt: skip
        for _ in range(2):  # opened, closed, and opened once more
            assert pane(title).available and not pane(title).open
            pane(title).toggle()
            assert pane(title).open and ctx.find_panel(tool_id) is not None
            pane(title).toggle()
            qtbot.waitUntil(lambda t=title: not pane(t).open)
        pane(title).toggle()
    assert ctx.find_panel(tool.POSES_ID).run.protein == "1ATP"
    ctx.find_panel("protein").window().close()
    qtbot.waitUntil(lambda: ctx.find_panel("protein") is None)
    workspace.session().select_text("ligand")  # no menu of the closed window is filled


def test_the_export_menu_holds_the_selection_image_and_pharmacophores(opened) -> None:
    panel = viewer_context(opened).find_panel("protein")
    panel.session.select_text("ligand")
    export = next(a for a in menu_of(panel, "File").actions() if a.text() == "Export").menu()
    actions = {a.text(): a for a in export.actions()}
    assert list(actions) == ["Selection…", "Image…", "Pharmacophore"]
    assert actions["Selection…"].isEnabled()
    assert actions["Image…"].shortcut().toString() == "Ctrl+E"


def test_interactions_to_table(opened, qtbot) -> None:
    """With no ligand rows yet, asking for the interactions adds the ligands first."""
    ctx = viewer_context(opened)
    table = opened.workspace.table
    panel = ctx.find_panel("protein")
    tools = menu_of(panel, "Ligand")
    action = next(a for a in tools.actions() if a.text() == "Interactions to Table")
    assert action.isEnabled()
    action.trigger()
    qtbot.waitUntil(lambda: "Contacts" in table, timeout=30_000)
    atp = int(table.oids[-1])
    touched = table.cell("Contacts", atp).split("; ")
    assert "LYS72 HB" in touched and "LYS168 SB" in touched
    assert table.kind("Metal Contacts") == "number" and table.cell("Metal Contacts", atp) == "4"
    assert table.read(["H-Bonds"], [atp])["H-Bonds"][0] > 0
    assert table.cell("Contacts", int(table.oids[0])) in ("", None)  # no protein: not written
    table.undo()
    assert "Contacts" not in table


def test_removing_a_protein_asks_about_its_rows(with_rows, qtbot, monkeypatch) -> None:
    from PySide6.QtCore import Qt

    opened = with_rows
    ctx = viewer_context(opened)
    table = opened.workspace.table
    panel = ctx.find_panel("protein")
    asked: list[tuple[str, int]] = []
    answer: list[str | None] = [None]

    def ask(_ctx, name, count):
        asked.append((name, count))
        return answer[0]

    monkeypatch.setattr(tool, "_ask_rows", ask)
    atp = int(table.oids[-1])
    ToolContext(opened).set_current_oid(atp)
    assert not tool.remove_protein(ctx, "1ATP")  # cancelled
    assert asked == [("1ATP", 1)] and "1ATP" in table.assets
    answer[0] = tool.DELETE_ROWS
    panel.tree.removeRequested.emit("1ATP")  # the list's Delete…
    assert not table.assets and atp not in table.oids and not panel.session.displays
    assert panel.session.focused is None
    assert table.undo() == "Delete 1ATP"
    assert "1ATP" in table.assets and atp in table.oids
    # keeping the rows: the viewer says the row's protein is gone
    answer[0] = tool.KEEP_ROWS
    panel.tree.setCurrentItem(panel.tree.topLevelItem(0))
    qtbot.keyClick(panel.tree, Qt.Key.Key_Delete)
    assert not table.assets and atp in table.oids
    ToolContext(opened).set_current_oid(atp)
    assert panel.status.text() == "Structure 1ATP is not in this document"
    table.undo()
    assert tool.remove_protein(ctx, "1ATP", tool.KEEP_ROWS) and len(asked) == 3
    assert not tool.remove_protein(ctx, "1ATP")  # not there any more


def test_copied_rows_bring_their_protein(with_rows) -> None:
    opened = with_rows
    new = opened.copy_shown_rows_to_new_document()
    try:
        table = new.workspace.table
        assert list(table.assets) == ["1ATP"] and len(table) == 4
        assert table.assets["1ATP"] is opened.workspace.table.assets["1ATP"]
    finally:
        new.workspace.mark_saved(table.history.checkpoint(), new.workspace.lists.revision)
        new.close()


def test_copying_two_proteins_makes_one_file(opened, qtbot) -> None:
    from chemsuite.macromolecule.structure import io

    job = tool.open_protein(viewer_context(opened), [str(DATA / "1atp.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    panel = viewer_context(opened).find_panel("protein")
    panel.session.select_text("polymer")
    text = panel.copy_selection("cif")
    back = io.parse(text, io.MMCIF)
    assert list(back.chain_name) == ["E", "I", "A", "B"] and text.count("data_") == 1
    assert panel.status.text() == "Chains renamed: 1ATP-2 E → A, 1ATP-2 I → B"


def test_save_writes_every_atom_of_the_shown_structure(opened, tmp_path) -> None:
    from chemsuite.macromolecule.structure import io
    from chemsuite.macromolecule.ui.menubar import save_structures

    panel = viewer_context(opened).find_panel("protein")
    path = save_structures(panel, str(tmp_path / "kinase.pdb"))
    back = io.read(path)
    assert back.n_atoms == panel.session.display("1ATP").structure.n_atoms
    assert not list(tmp_path.glob("*.part"))
    assert action_of(menu_of(panel, "File"), "Save…").isEnabled()


def test_save_writes_the_shown_structures_as_one(opened, qtbot, tmp_path) -> None:
    from chemsuite.macromolecule.structure import io
    from chemsuite.macromolecule.ui.menubar import save_structures

    job = tool.open_protein(viewer_context(opened), [str(DATA / "1atp.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    panel = viewer_context(opened).find_panel("protein")
    one = panel.session.display("1ATP").structure.n_atoms
    back = io.read(save_structures(panel, str(tmp_path / "both.cif")))
    assert back.n_atoms == 2 * one
    assert panel.status.text().startswith("Saved with chains renamed: 1ATP-2 E → A")
    panel.session.display("1ATP-2").visible = False  # only the shown ones
    assert io.read(save_structures(panel, str(tmp_path / "one.cif"))).n_atoms == one


def action_of(menu, text: str):
    return next(a for a in menu.actions() if a.text() == text)


def test_renaming_a_ligand_renames_its_row_in_the_same_step(with_rows) -> None:
    ctx = viewer_context(with_rows)
    table = with_rows.workspace.table
    panel = ctx.find_panel("protein")
    session = panel.session
    oid = int(table.oids[-1])
    assert table.cell("Ligand ID", oid) == "E/ATP 355"
    atp = int(session.display("1ATP").structure.res_seq.tolist().index(355))
    session.rename_residues("1ATP", np.array([atp]), "ANP")
    assert table.cell("Ligand ID", oid) == "E/ANP 355"
    assert session.display("1ATP").structure.residue_label(atp) == "E/ANP 355"
    ToolContext(with_rows).set_current_oid(oid)  # the row still finds its ligand
    assert session.focused_residue() == ("1ATP", atp)
    table.undo()  # one step: the residue and the row together
    assert table.cell("Ligand ID", oid) == "E/ATP 355"
    assert session.display("1ATP").structure.residue_label(atp) == "E/ATP 355"
    atoms = session.display("1ATP").structure.residue_of == atp
    assert session.rows_naming("1ATP", atoms) == 1


# -- the document's protein workspace -------------------------------------------------------------


def _reopen(window, qtbot, path: Path) -> None:
    from chemsuite.app.document.main_window import Workspace
    from chemsuite.core.table import Table

    window._install(Workspace(Table()))
    window.open_path(path)
    qtbot.waitUntil(lambda: window.workspace.path == path, timeout=10_000)
    qtbot.wait(20)


def test_the_workspace_is_saved_with_the_viewer_closed(opened, qtbot, tmp_path) -> None:
    panel = viewer_context(opened).find_panel("protein")
    panel.session.select_text("resn ATP")
    panel.session.save_selection("atp")
    panel.set_background("black")
    panel.window().close()
    qtbot.waitUntil(lambda: viewer_context(opened).find_panel("protein") is None)
    path = tmp_path / "closed.csd"
    assert opened._save_to(path)
    _reopen(opened, qtbot, path)
    assert viewer_context(opened).find_panel("protein") is None
    again = tool.open_viewer(viewer_context(opened))
    assert set(again.session.named) == {"atp"} and again.background == "black"


def test_a_closed_viewers_menus_stop_listening_to_the_session(opened, qtbot) -> None:
    """The menu bar refills itself when the session changes, so that it stops when its window
    closes: a deleted QMenu filled again raises, and the edit that provoked it is lost."""
    ctx = viewer_context(opened)
    panel = ctx.find_panel("protein")
    panel.window().close()
    qtbot.waitUntil(lambda: ctx.find_panel("protein") is None, timeout=5_000)
    assert tool.remove_protein(ctx, "1ATP", tool.KEEP_ROWS)  # fires proteinsChanged
    assert "1ATP" not in opened.workspace.table.assets


def test_a_document_saves_its_workspace_back_unopened(opened, qtbot, tmp_path) -> None:
    from chemsuite.core.document import load_document

    panel = viewer_context(opened).find_panel("protein")
    panel.session.select_text("resn ATP")
    panel.session.save_selection("atp")
    first, second = tmp_path / "first.csd", tmp_path / "second.csd"
    assert opened._save_to(first)
    panel.window().close()
    _reopen(opened, qtbot, first)
    for widget in list(opened.tool_panels.windows):
        widget.close()
    assert opened._save_to(second)
    states = [load_document(p)[1][table_host.WORKSPACE_KEY] for p in (first, second)]
    saved = [state["session"]["named"] for state in states]
    assert saved[0] == saved[1] and "atp" in saved[0]


def test_a_look_change_marks_the_document_modified_but_a_selection_does_not(
    opened, tmp_path
) -> None:
    panel = viewer_context(opened).find_panel("protein")
    assert opened._save_to(tmp_path / "saved.csd")
    assert not opened.workspace.is_modified
    panel.session.select_text("resn ATP")
    assert not opened.workspace.is_modified
    panel.session.colour((1.0, 0.0, 0.0))
    assert opened.workspace.is_modified


def test_the_torsion_mode_and_its_bond_reopen_with_the_document(opened, qtbot, tmp_path) -> None:
    path = tmp_path / "saved.csd"
    assert opened._save_to(path)
    _reopen(opened, qtbot, path)  # the view as saved is what a change is measured from
    panel = viewer_context(opened).find_panel("protein")
    assert not opened.workspace.is_modified
    panel.torsions.set_on(True)
    assert opened.workspace.is_modified  # turning the mode on is a change to save
    bond = ["1ATP", 101, 102]  # (offscreen there is no 3D view to click a collar on)
    panel.torsions.set_state({"torsions": True, "torsion_bond": bond})
    assert opened._save_to(path)
    _reopen(opened, qtbot, path)
    again = viewer_context(opened).find_panel("protein")
    assert again.torsions.on and again.torsions.picked == tuple(bond)


def test_an_older_document_moves_its_viewer_state_into_the_workspace(
    opened, qtbot, tmp_path
) -> None:
    from chemsuite.core.document import load_document, save_document

    panel = viewer_context(opened).find_panel("protein")
    panel.session.select_text("resn ATP")
    panel.session.save_selection("atp")
    old_state = {  # what the viewer window saved before the workspace kept it
        "session": panel.session.state(),
        "columns": [150, 750],
        "sequence": {},
        "background": "grey",
        "depth_cue": False,
    }
    path, older = tmp_path / "now.csd", tmp_path / "older.csd"
    assert opened._save_to(path)
    table, extras = load_document(path)
    extras.pop(table_host.WORKSPACE_KEY)
    extras["panels"] = [{"tool": "protein", "state": old_state}]
    save_document(table, older, extras=extras)
    panel.window().close()
    _reopen(opened, qtbot, older)
    again = viewer_context(opened).find_panel("protein")
    assert set(again.session.named) == {"atp"}
    assert again.background == "grey"  # (the depth cue lives on the 3D view: none offscreen)
    entry = next(e for e in opened.panel_states() if e["tool"] == "protein")
    assert "session" not in entry["state"]
    saved = opened.workspace.extras()[table_host.WORKSPACE_KEY]
    assert saved["session"]["named"] == old_state["session"]["named"]
