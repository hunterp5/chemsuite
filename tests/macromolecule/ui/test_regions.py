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
"""The Family Regions section on its own: the tree, the boxes, the fold, and what it asks of
the viewer."""

from __future__ import annotations

from PySide6.QtCore import Qt

from chemsuite.macromolecule.ui.regions import Calls, Place, RegionsSection
from chemsuite.macromolecule.workspace.regions import FamilyRegions
from tests.gui import gui
from tests.macromolecule.workspace.test_regions import pka

pytestmark = gui


class Viewer:
    """Stands in for the viewer: remembers what it was asked."""

    def __init__(self, stale: bool = False) -> None:
        self.shown: set[str] = set()
        self.asked: list[tuple[str, str]] = []
        self.look = []
        self.is_stale = stale

    def calls(self) -> Calls:
        def toggle(place: Place, on: bool) -> None:
            self.asked.append(("toggle", place.region.key))
            (self.shown.add if on else self.shown.discard)(place.region.key)

        def look_changed(callback):
            self.look.append(callback)
            return lambda: self.look.remove(callback)

        return Calls(
            search=lambda: self.asked.append(("search", "")),
            select=lambda place: self.asked.append(("select", place.region.key)),
            frame=lambda place: self.asked.append(("frame", place.region.key)),
            toggle=toggle,
            showing=lambda place: place.region.key in self.shown,
            stale=lambda record: self.is_stale,
            residues=lambda place: "G50–G55" if place.region.key == "gly_loop" else "",
            look_changed=look_changed,
            conformation=lambda record, domain: ("DFGin · BLAminus · αC-in", "D1 6.2 Å"),
        )


def _panel(viewer: Viewer) -> RegionsSection:
    kept = FamilyRegions()
    kept.put("1ATP", pka()[1])
    return RegionsSection(kept, viewer.calls())


def _item(panel: RegionsSection, key: str):
    return next(
        i for i in panel.region_items() if i.data(0, Qt.ItemDataRole.UserRole).region.key == key
    )


def test_the_tree_lists_each_chains_domain_and_regions(qtbot) -> None:
    panel = _panel(Viewer())
    try:
        assert panel.header.text() == "Family Regions · 1" and not panel.isHidden()
        record = panel.tree.topLevelItem(0)
        assert record.text(0) == "1ATP · E"
        domain = record.child(0)
        assert domain.text(0).startswith("Protein kinase · E ")
        assert domain.text(0).endswith("PKA numbering · DFGin · BLAminus · αC-in")
        assert "D1 6.2 Å" in domain.toolTip(0)
        assert domain.childCount() == 11
        loop = _item(panel, "gly_loop")
        assert (loop.text(0), loop.text(1)) == ("Glycine-rich loop", "G50–G55")
        assert _item(panel, "catalytic_loop").text(2) == "⚠ YRDLKPEN for HRDxxxxN"
    finally:
        panel.close_section()


def test_a_box_shows_a_region_and_the_colors_tick_it(qtbot) -> None:
    viewer = Viewer()
    panel = _panel(viewer)
    try:
        dfg = _item(panel, "dfg")
        dfg.setCheckState(0, Qt.CheckState.Checked)
        assert viewer.asked == [("toggle", "dfg")] and "dfg" in viewer.shown
        viewer.shown.clear()  # colored by a scheme over it
        for callback in viewer.look:
            callback()
        assert dfg.checkState(0) == Qt.CheckState.Unchecked
        assert viewer.asked == [("toggle", "dfg")]  # reading the colors toggles nothing
    finally:
        panel.close_section()
    assert viewer.look == []


def test_clicks_select_and_frame(qtbot) -> None:
    viewer = Viewer()
    panel = _panel(viewer)
    try:
        hinge = _item(panel, "hinge")
        panel.tree.itemClicked.emit(hinge, 0)
        panel.tree.itemDoubleClicked.emit(hinge, 0)
        panel.search.click()
        assert viewer.asked == [("select", "hinge"), ("frame", "hinge"), ("search", "")]
    finally:
        panel.close_section()


def test_show_all_puts_outer_regions_first_and_hide_all_inner_first(qtbot) -> None:
    viewer = Viewer()
    panel = _panel(viewer)
    try:
        panel.show_all.click()
        order = [key for what, key in viewer.asked if what == "toggle"]
        assert order.index("ac_helix") < order.index("ac_glu")
        assert order.index("activation_loop") < order.index("ape")
        assert all(i.checkState(0) == Qt.CheckState.Checked for i in panel.region_items())
        viewer.asked.clear()
        panel.hide_all.click()
        order = [key for what, key in viewer.asked if what == "toggle"]
        assert order.index("ac_glu") < order.index("ac_helix")
        assert order.index("ape") < order.index("activation_loop")
        assert not viewer.shown
    finally:
        panel.close_section()


def test_a_stale_chain_is_flagged_and_cannot_be_colored(qtbot) -> None:
    panel = _panel(Viewer(stale=True))
    try:
        assert panel.tree.topLevelItem(0).text(2) == "⚠ sequence changed"
        assert not any(i.flags() & Qt.ItemFlag.ItemIsEnabled for i in panel.region_items())
        assert not panel.show_all.isEnabled()
    finally:
        panel.close_section()


def test_the_pane_redraws_when_the_regions_change(qtbot) -> None:
    panel = _panel(Viewer())
    try:
        panel.regions.put("1ATP", [])
        assert panel.tree.topLevelItemCount() == 0 and panel.title() == "Family Regions"
        assert panel.isHidden()  # nothing found: no section
    finally:
        panel.close_section()


def test_the_header_folds_the_section(qtbot) -> None:
    panel = _panel(Viewer())
    try:
        panel.header.click()
        assert panel.body.isHidden() and panel.header.arrowType() == Qt.ArrowType.RightArrow
        panel.header.click()
        assert not panel.body.isHidden()
    finally:
        panel.close_section()
