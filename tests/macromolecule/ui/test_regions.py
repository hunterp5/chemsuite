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
"""Annotations in the Structures list: the rows under a chain, their swatches, folding, and what
they ask of the viewer."""

from __future__ import annotations

import dataclasses
from pathlib import Path

import numpy as np
import pytest
from PySide6.QtCore import QPoint, Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QStyle, QStyleOptionViewItem

from chemsuite.core.table import Asset, PutAsset, Table
from chemsuite.macromolecule.structure import io
from chemsuite.macromolecule.ui.regions import (
    ALL,
    NONE,
    RESIDUES,
    SHOWS,
    SOME,
    Calls,
    Place,
    place_of,
)
from chemsuite.macromolecule.ui.session import SessionSignals
from chemsuite.macromolecule.ui.tree import StructureTree
from chemsuite.macromolecule.workspace.regions import FamilyRegions
from chemsuite.macromolecule.workspace.session import WorkbenchSession
from tests.gui import gui
from tests.macromolecule.workspace.test_regions import pka

pytestmark = gui

DATA = Path(__file__).resolve().parents[2] / "data" / "protein"


class Viewer:
    """A structures list of PKA (1ATP), with what was found in its chain E; it stands in for
    the bridge and remembers what it was asked."""

    def __init__(self, copies: int = 1) -> None:
        self.table = Table()
        structure = io.read(DATA / "1atp.cif.gz")
        for name in ("1ATP", "2ATP")[:copies]:
            self.table.edit("Open", [PutAsset(name, None, Asset(name, "protein", name, structure,
                                                                {}))])  # fmt: skip
        self.session = WorkbenchSession(self.table)
        self.signals = SessionSignals(self.session)
        self.tree = StructureTree(self.signals)
        self.shown: set[str] = set()
        self.asked: list[tuple[str, str]] = []
        self.look = []
        self.is_stale = False
        self.kept = FamilyRegions()
        self.kept.put("1ATP", pka()[1])
        self.stop = self.tree.annotate(self.kept, self.calls())

    def calls(self) -> Calls:
        def toggle(place: Place, on: bool) -> None:
            self.asked.append(("on" if on else "off", place.region.key))
            (self.shown.add if on else self.shown.discard)(place.region.key)

        def look_changed(callback):
            self.look.append(callback)
            return lambda: self.look.remove(callback)

        def atoms(place: Place) -> np.ndarray:
            mask = np.zeros(self.session.display("1ATP").structure.n_atoms, bool)
            mask[: 20 if place.region is None else 5] = True
            return mask

        return Calls(
            search=lambda: self.asked.append(("search", "")),
            toggle=toggle,
            showing=lambda place: place.region.key in self.shown,
            stale=lambda record: self.is_stale,
            residues=lambda place: "G50–G55" if place.region else "F43–F297",
            atoms=atoms,
            look_changed=look_changed,
            conformation=lambda record, domain: ("DFGin · BLAminus · αC-in", "D1 6.2 Å"),
        )

    @property
    def domain(self):
        return self.tree.annotations.rows()[0]

    def row(self, key: str):
        rows = [self.domain.child(k) for k in range(self.domain.childCount())]
        return next(i for i in rows if place_of(i).region.key == key)

    def swatch(self, item) -> QPoint:
        """The middle of *item*'s swatch, in the viewport."""
        index, option = self.tree.indexFromItem(item), QStyleOptionViewItem()
        self.tree.initViewItemOption(option)
        option.rect = self.tree.visualRect(index)
        self.tree.itemDelegate().initStyleOption(option, index)
        part = QStyle.SubElement.SE_ItemViewItemDecoration
        return self.tree.style().subElementRect(part, option, self.tree).center()


@pytest.fixture
def viewer(qtbot):
    made = Viewer()
    qtbot.addWidget(made.tree)
    yield made
    made.stop()
    assert made.look == []


def test_a_chain_has_its_domain_and_the_domain_its_regions(viewer) -> None:
    domain = viewer.domain
    assert domain.parent().text(0).startswith("Chain E")
    assert domain.text(0) == "Kinase · DFGin · BLAminus · αC-in"
    for fact in ("Protein kinase", "F43–F297", "E ", "identical to PKA", "D1 6.2 Å"):
        assert fact in domain.toolTip(0)
    assert domain.childCount() == 11
    loop = viewer.row("gly_loop")
    assert (loop.text(0), loop.data(0, RESIDUES)) == ("Glycine-rich loop", "G50–G55")
    catalytic = viewer.row("catalytic_loop")
    assert catalytic.text(0).endswith("⚠") and "YRDLKPEN for HRDxxxxN" in catalytic.toolTip(0)
    assert viewer.tree.entry("1ATP") is not None and len(viewer.tree._entries()) == 1


def test_clicking_a_swatch_switches_its_color_and_selects_nothing(viewer, qtbot) -> None:
    viewer.tree.resize(300, 600)
    viewer.tree.show()
    viewer.tree.open_annotations()
    dfg = viewer.row("dfg")
    at = viewer.swatch(dfg)
    QTest.mouseClick(viewer.tree.viewport(), Qt.MouseButton.LeftButton, pos=at)
    assert viewer.asked == [("on", "dfg")] and dfg.data(0, SHOWS) == ALL
    assert viewer.domain.data(0, SHOWS) == SOME
    assert not viewer.session.display("1ATP").selected.any()
    QTest.mouseClick(viewer.tree.viewport(), Qt.MouseButton.LeftButton, pos=at)
    assert viewer.asked[-1] == ("off", "dfg") and dfg.data(0, SHOWS) == NONE
    # the rest of the row selects
    QTest.mouseClick(viewer.tree.viewport(), Qt.MouseButton.LeftButton, pos=at + QPoint(30, 0))
    assert viewer.session.display("1ATP").selected.sum() == 5 and len(viewer.asked) == 2


def test_the_swatches_follow_the_colors(viewer) -> None:
    dfg = viewer.row("dfg")
    viewer.tree.annotations.press(dfg)
    viewer.shown.clear()  # colored by a scheme over it
    for callback in viewer.look:
        callback()
    assert dfg.data(0, SHOWS) == NONE == viewer.domain.data(0, SHOWS)
    assert viewer.asked == [("on", "dfg")]  # reading the colors switches nothing


def test_a_domains_swatch_shows_outer_regions_first_and_hides_inner_first(viewer) -> None:
    viewer.tree.annotations.press(viewer.domain)
    order = [key for _, key in viewer.asked]
    assert order.index("ac_helix") < order.index("ac_glu")
    assert order.index("activation_loop") < order.index("ape")
    assert viewer.domain.data(0, SHOWS) == ALL == viewer.row("ape").data(0, SHOWS)
    viewer.asked.clear()
    viewer.tree.annotations.press(viewer.domain)
    order = [key for _, key in viewer.asked]
    assert order.index("ac_glu") < order.index("ac_helix")
    assert order.index("ape") < order.index("activation_loop")
    assert not viewer.shown


def test_a_row_is_selected_framed_and_marked(viewer, qtbot) -> None:
    shown = viewer.session.display("1ATP")
    viewer.tree.itemClicked.emit(viewer.row("hinge"), 0)
    assert np.flatnonzero(shown.selected).tolist() == list(range(5))
    assert viewer.row("hinge").background(0).style() != Qt.BrushStyle.NoBrush  # all of it
    assert viewer.domain.font(0).bold()  # some of it
    with qtbot.waitSignal(viewer.tree.focusRequested):
        viewer.tree.itemDoubleClicked.emit(viewer.domain, 0)
    assert shown.selected.sum() == 20


def test_the_menu_and_the_keys_never_delete_a_protein(viewer) -> None:
    asked = []
    viewer.tree.removeRequested.connect(asked.append)
    viewer.tree.partRequested.connect(lambda *a: asked.append(a))
    hinge = viewer.row("hinge")
    texts = [a.text() for a in viewer.tree.menu_for(hinge).actions()]
    assert texts == ["Select", "Frame", "Show Color", "", "New Residue Group…"]
    menu = viewer.tree.menu_for(viewer.domain)
    assert [a.text() for a in menu.actions() if a.text()][-1] == "Search Again"
    menu.actions()[-1].trigger()
    assert viewer.asked == [("search", "")]
    viewer.tree.setCurrentItem(hinge)
    QTest.keyClick(viewer.tree, Qt.Key.Key_Delete)
    assert asked == []
    QTest.keyClick(viewer.tree, Qt.Key.Key_Space)
    assert viewer.asked[-1] == ("on", "hinge")


def test_a_chain_changed_since_is_flagged_and_cannot_be_colored(viewer, qtbot) -> None:
    viewer.is_stale = True
    viewer.tree.reload()
    assert viewer.domain.text(0) == "Kinase · sequence changed ⚠"
    assert not viewer.row("dfg").flags() & Qt.ItemFlag.ItemIsEnabled
    viewer.tree.annotations.press(viewer.domain)
    viewer.tree.select_item(viewer.domain)
    with qtbot.assertNotEmitted(viewer.tree.focusRequested):
        viewer.tree.frame_item(viewer.domain)
    assert viewer.asked == [] and not viewer.session.display("1ATP").selected.any()
    enabled = {a.text(): a.isEnabled() for a in viewer.tree.menu_for(viewer.domain).actions()}
    assert not enabled["Show Color"] and enabled["Search Again"]


def test_the_selection_is_marked_with_a_chain_changed_since(viewer) -> None:
    viewer.is_stale = True
    viewer.tree.select_item(viewer.tree.entry("1ATP"))
    viewer.tree.reload()
    assert viewer.tree.entry("1ATP").background(0).style() != Qt.BrushStyle.NoBrush
    assert viewer.domain.background(0).style() == Qt.BrushStyle.NoBrush


def test_rows_stay_open_or_closed_when_the_list_is_filled_again(viewer) -> None:
    assert viewer.domain.parent().isExpanded() and not viewer.domain.isExpanded()
    viewer.tree.open_annotations()
    viewer.tree.reload()
    assert viewer.domain.isExpanded()
    viewer.domain.parent().setExpanded(False)
    viewer.domain.setExpanded(False)
    viewer.tree.reload()
    assert not viewer.domain.isExpanded() and not viewer.domain.parent().isExpanded()


def test_two_domains_in_one_chain_and_a_grouped_protein(qtbot) -> None:
    viewer = Viewer(copies=2)
    qtbot.addWidget(viewer.tree)
    (record,) = pka()[1]
    domain = record.domains[0]
    second = dataclasses.replace(domain, first=domain.first + 5)
    viewer.kept.put("1ATP", [dataclasses.replace(record, domains=(domain, second))])
    viewer.session.groups.make("Kinases", ["1ATP"])
    viewer.tree.reload()
    first, other = viewer.tree.annotations.rows()
    assert first.parent() is other.parent() and place_of(other).domain == 1
    viewer.tree.open_annotations()
    row = first
    while row is not None:  # down from the group
        assert row.isExpanded()
        row = row.parent()
    assert not other.child(0).isHidden()
    assert viewer.tree.group_at(first) == viewer.session.groups.group_of("1ATP")
    viewer.kept.put("1ATP", [])  # searched again: nothing found
    assert viewer.tree.annotations.rows() == []
    viewer.stop()
