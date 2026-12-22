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
"""The columns picker: Radar's spokes (and Heatmap's columns), ticked in a menu."""

from __future__ import annotations

from tests.gui import gui

pytestmark = gui


def test_ticking_a_column_adds_it_in_order_and_says_so(qapp) -> None:
    from chemsuite.apps.table.plots.columns_picker import ColumnsPicker

    picker = ColumnsPicker(lambda: ["MW", "pIC50", "LogP"])
    heard = []
    picker.changed.connect(lambda: heard.append(list(picker.names)))
    picker.set_names(["LogP", "gone", "MW"])  # a column no longer offered is dropped
    assert picker.names == ["LogP", "MW"] and not heard  # setting tells no one
    picker._menu.aboutToShow.emit()
    actions = {a.text(): a for a in picker._menu.actions()}
    assert actions["LogP"].isChecked() and not actions["pIC50"].isChecked()
    actions["pIC50"].setChecked(True)
    actions["LogP"].setChecked(False)
    assert heard == [["LogP", "MW", "pIC50"], ["MW", "pIC50"]]
    assert picker.text() == "MW, pIC50"
