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
"""The Statistics panel: one tab per analysis, all over the same rows (shown, all or selected).

Tabs recompute when the table, filters or selection change, a moment after the last change,
and only while visible. Each tab lives in its own module; the panel holds the rows they share.
"""

from __future__ import annotations

from typing import Protocol

import numpy as np
from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QComboBox, QHBoxLayout, QLabel, QTabWidget, QVBoxLayout, QWidget

from chemsuite.app.document.tools import ToolContext, ToolPanel
from chemsuite.core.table import Changed
from chemsuite.plotting.data import number_columns, numbers, shown_oids

from .correlation_tab import CorrelationTab
from .fit_tab import FitTab
from .hypothesis_tab import HypothesisTab
from .outlier_tab import OutlierTab
from .summary_tab import SummaryTab

SCOPES = {"shown": "Shown rows", "all": "All rows", "selected": "Selected rows"}
DELAY_MS = 300


class SavedTab(Protocol):
    def state(self) -> dict: ...

    def set_state(self, state: dict) -> None: ...


class StatisticsPanel(ToolPanel):
    tool_id = "statistics"

    def __init__(self, ctx: ToolContext) -> None:
        super().__init__()
        self.ctx = ctx
        self.table = ctx.table
        self.scope = QComboBox()
        for key, title in SCOPES.items():
            self.scope.addItem(title, key)
        self.rows_label = QLabel()
        self.tabs = QTabWidget()
        self.summary = SummaryTab(self)
        self.correlation = CorrelationTab(self)
        self.outliers = OutlierTab(self)
        self.fit = FitTab(self)
        self.tests = HypothesisTab(self)
        for tab, title in (
            (self.summary, "Summary"),
            (self.correlation, "Correlation"),
            (self.outliers, "Outliers"),
            (self.fit, "Curve Fit"),
            (self.tests, "Tests"),
        ):
            self.tabs.addTab(tab, title)
        top = QHBoxLayout()
        top.addWidget(QLabel("Rows:"))
        top.addWidget(self.scope)
        top.addWidget(self.rows_label, 1)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.addLayout(top)
        layout.addWidget(self.tabs, 1)

        self._stale: set[QWidget] = set()
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(DELAY_MS)
        self._timer.timeout.connect(self.refresh)
        self.scope.currentIndexChanged.connect(lambda _i: self.invalidate())
        self.tabs.currentChanged.connect(lambda _i: self.refresh())
        self._unsubscribe_table = self.table.subscribe(self._on_table_event)
        self._unsubscribe_selection = ctx.selection.subscribe(self._on_selection)
        self.columns_changed()
        self.invalidate(now=True)

    # -- rows and values ----------------------------------------------------------------------
    def oids(self) -> np.ndarray:
        scope = self.scope.currentData()
        if scope == "selected":
            return self.ctx.selection.as_array()
        if scope == "all":
            return self.table.oids.copy()
        return shown_oids(self.table)

    def values(self, name: str, oids: np.ndarray | None = None) -> np.ndarray:
        return numbers(self.table, name, self.oids() if oids is None else oids)

    def number_columns(self) -> list[str]:
        return number_columns(self.table)

    def title(self) -> str:
        return "Statistics"

    # -- refreshing ---------------------------------------------------------------------------
    def _on_table_event(self, event: object) -> None:
        if isinstance(event, Changed):
            if event.structural:
                self.columns_changed()
            self.invalidate()

    def _on_selection(self, _oids: frozenset[int], _origin: str) -> None:
        if self.scope.currentData() == "selected":
            self.invalidate()

    def columns_changed(self) -> None:
        for tab in (self.outliers, self.fit, self.tests):
            tab.fill_columns()

    def invalidate(self, *, now: bool = False) -> None:
        """Mark every tab out of date; the visible one recomputes shortly."""
        self._stale = {self.summary, self.correlation, self.outliers, self.fit, self.tests}
        if now:
            self.refresh()
        else:
            self._timer.start()

    def refresh(self) -> None:
        self._timer.stop()
        self.rows_label.setText(f"{len(self.oids()):,} row(s)")
        tab = self.tabs.currentWidget()
        # A panel in a hidden dock tab catches up when shown (window off screen: scripts, tests).
        on_screen = self.isVisible() or not self.window().isVisible()
        if tab in self._stale and on_screen:
            self._stale.discard(tab)
            tab.refresh()

    def showEvent(self, event) -> None:
        super().showEvent(event)
        self.refresh()

    # -- persistence --------------------------------------------------------------------------
    def _parts(self) -> dict[str, SavedTab]:
        return {
            "correlation": self.correlation,
            "outliers": self.outliers,
            "fit": self.fit,
            "tests": self.tests,
        }

    def state(self) -> dict:
        state: dict = {"scope": self.scope.currentData(), "tab": self.tabs.currentIndex()}
        for key, tab in self._parts().items():
            state[key] = tab.state()
        return state

    def set_state(self, state: dict) -> None:
        self.scope.blockSignals(True)
        self.scope.setCurrentIndex(max(0, self.scope.findData(state.get("scope"))))
        self.scope.blockSignals(False)
        for key, tab in self._parts().items():
            saved = state.get(key)
            if isinstance(saved, str):  # before 2026-11-30: the correlation method alone
                saved = {"method": saved}
            if isinstance(saved, dict):
                tab.set_state(saved)
        tab = state.get("tab")
        if isinstance(tab, int) and 0 <= tab < self.tabs.count():
            self.tabs.setCurrentIndex(tab)
        self.invalidate(now=True)

    def close_panel(self) -> None:
        self._timer.stop()
        self._unsubscribe_table()
        self._unsubscribe_selection()
        self.correlation.cancel()
