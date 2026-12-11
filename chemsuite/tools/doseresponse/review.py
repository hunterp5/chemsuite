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
"""The Dose-Response Review pane: the current row's curve, to leave points out of and fix
parameters in (``docs/DOSE_PLAN.md``, E3).

Each edit refits the row and writes its points, fixed parameters and results as one undo
step, the same cells Fit Curves writes. The table keeps the asymptotic CI; the pane also shows
the profile-likelihood CI of the curve on screen (Prism's default), "???" on a side the data
never closes.
"""

from __future__ import annotations

import math
import re
from collections.abc import Callable

from PySide6.QtCore import QTimer
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QCheckBox,
    QDoubleSpinBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from chemsuite.analysis.units import MOLAR
from chemsuite.app.document.tools import ToolContext, ToolPanel
from chemsuite.core.table.events import Changed
from chemsuite.doseresponse.batch import Curve, fit_curve
from chemsuite.doseresponse.model import HILL_BOUND, profile_ci
from chemsuite.doseresponse.points import Points, decode
from chemsuite.doseresponse.report import FIXED, FLAGS, decode_fixed, encode_fixed

from .curve_view import CurveView
from .part import FitSettings
from .results import ID, PART_KEY, result_columns

TOOL_ID = "doseresponse_review"
TITLE = "Dose-Response Review"
POINTS_RE = re.compile(r"^Points \((.+)\)$")
REDRAW_MS = 50
#: the range of a fixed parameter's box
FIXED_RANGE = {"top": (-1e6, 1e6), "bottom": (-1e6, 1e6), "hill": (-HILL_BOUND, HILL_BOUND)}
SUMMARY = ("potency", "ci", "Hill", "Top", "Bottom", "R²", "n", "Flags", "Curve class")


def points_column(names: list[str]) -> str | None:
    """The first column of points Fit Curves writes ("Points (µM)")."""
    for name in names:
        found = POINTS_RE.match(name)
        if found and found.group(1) in MOLAR:
            return name
    return None


def _number(value: float, digits: int = 3) -> str:
    return format(value, f".{digits}g") if math.isfinite(value) else ""


class ReviewPanel(ToolPanel):
    tool_id = TOOL_ID

    def __init__(self, ctx: ToolContext, column: str) -> None:
        super().__init__()
        self.ctx = ctx
        self.column = column
        found = POINTS_RE.match(column)
        self.unit = found.group(1) if found else "µM"
        self.part: FitSettings = ctx.document_part(PART_KEY, FitSettings)
        self.settings, self.naming = self.part.for_unit(self.unit)
        self.oid: int | None = None
        self.points: Points | None = None
        self.fixed: dict[str, float] = {}
        self.curve: Curve | None = None

        layout = QVBoxLayout(self)
        layout.setContentsMargins(8, 8, 8, 8)
        bar = QHBoxLayout()
        self.name = QLabel()
        bold = QFont(self.name.font())
        bold.setBold(True)
        self.name.setFont(bold)
        self.previous = QPushButton("Previous")
        self.next = QPushButton("Next")
        self.flagged = QCheckBox("Flagged only")
        self.flagged.setToolTip("Previous and Next skip curves without flags")
        self.previous.clicked.connect(lambda: self.step(-1))
        self.next.clicked.connect(lambda: self.step(1))
        bar.addWidget(self.name, 1)
        for widget in (self.flagged, self.previous, self.next):
            bar.addWidget(widget)
        layout.addLayout(bar)

        self.view = CurveView()
        self.view.set_labels(self.unit)
        self.view.setMinimumHeight(220)
        self.view.pointClicked.connect(self.toggle)
        self.view.setToolTip("Click a point to leave it out of the fit, or bring it back")
        layout.addWidget(self.view, 1)
        self.problem = QLabel()
        self.problem.setWordWrap(True)
        layout.addWidget(self.problem)

        body = QHBoxLayout()
        summary = QFormLayout()
        self.values: dict[str, QLabel] = {}
        captions = {"potency": self.naming.potency, "ci": "95% CI (profile)"}
        for key in SUMMARY:
            label = QLabel()
            label.setWordWrap(True)
            self.values[key] = label
            summary.addRow(captions.get(key, key), label)
        body.addLayout(summary, 1)
        fixes = QFormLayout()
        self.boxes: dict[str, tuple[QCheckBox, QDoubleSpinBox]] = {}
        for name in ("top", "bottom", "hill"):  # as the Fit Curves dialog lists them
            box = QCheckBox("Fixed at")
            spin = QDoubleSpinBox()
            spin.setRange(*FIXED_RANGE[name])
            spin.setDecimals(2)
            spin.setEnabled(False)
            box.toggled.connect(spin.setEnabled)
            box.toggled.connect(lambda _on: self.fixed_changed())
            spin.editingFinished.connect(self.fixed_changed)
            row = QWidget()
            line = QHBoxLayout(row)
            line.setContentsMargins(0, 0, 0, 0)
            line.addWidget(box)
            line.addWidget(spin, 1)
            fixes.addRow(name.capitalize(), row)
            self.boxes[name] = (box, spin)
        body.addLayout(fixes, 1)
        layout.addLayout(body)

        self._redraw = QTimer(self)
        self._redraw.setSingleShot(True)
        self._redraw.setInterval(REDRAW_MS)
        self._redraw.timeout.connect(lambda: self.show_row(self.ctx.current_oid()))
        self._unsubscribe: Callable[[], None] = ctx.table.subscribe(self._on_table_event)
        self._stop_watching = ctx.watch_current(self.show_row)
        shown = ctx.scope_oids("shown")
        if ctx.current_oid() is None and len(shown):  # a new results window: its first curve
            ctx.set_current_oid(int(shown[0]))
        self.show_row(ctx.current_oid())

    # -- the panel ------------------------------------------------------------------------------
    def state(self) -> dict:
        return {"flagged": self.flagged.isChecked()}

    def close_panel(self) -> None:
        self._redraw.stop()
        self._unsubscribe()
        self._stop_watching()

    def _on_table_event(self, event: object) -> None:
        if isinstance(event, Changed):  # an edit, its undo or redo
            self._redraw.start()

    # -- showing a row --------------------------------------------------------------------------
    def show_row(self, oid: int | None) -> None:
        table = self.ctx.table
        self.oid = oid if oid is not None and oid in table.oids else None
        self.points, self.curve = None, None
        self._navigation()
        if self.oid is None or self.column not in table.column_names:
            self._blank("Choose a row to see its curve.")
            return
        label = ID if ID in table.column_names else None
        self.name.setText(self.ctx.row_labels(label, [self.oid])[0])
        fixed_text = self.ctx.texts(FIXED, [self.oid])[0] if self._has_fixed() else ""
        try:
            points = decode(self.ctx.texts(self.column, [self.oid])[0])
            fixed = decode_fixed(fixed_text)
        except ValueError as err:
            self._blank(f"⚠ {err}")
            return
        self.points, self.fixed = points, fixed
        self.curve = curve = fit_curve(points, self.settings, fixed)
        ci = None
        if curve.drawn and not curve.verdict.qualifier:
            x, y = points.used()
            ci = profile_ci(x, y, curve.fit)
        self.problem.hide()
        self.view.show_curve(points, curve, ci)
        self._summarize(curve, ci)
        self._fill_fixed(curve, fixed)

    def _has_fixed(self) -> bool:
        return FIXED in self.ctx.table.column_names

    def _blank(self, text: str) -> None:
        if self.oid is None:
            self.name.setText("")
        self.view.clear_curve()
        self.problem.setText(text)
        self.problem.show()
        for label in self.values.values():
            label.setText("")
        for box, spin in self.boxes.values():
            box.setEnabled(False)
            spin.setEnabled(False)

    def _summarize(self, curve: Curve, ci: tuple[float, float] | None) -> None:
        fit, verdict = curve.fit, curve.verdict
        shown = curve.drawn
        unit = self.unit
        potency = 10.0**verdict.log_ic50 if math.isfinite(verdict.log_ic50) else math.nan
        text = _number(potency)
        self.values["potency"].setText(f"{verdict.qualifier} {text} {unit}".strip() if text else "")
        interval = ""
        if ci is not None:
            low, high = (_number(10.0**v) if math.isfinite(v) else "???" for v in ci)
            interval = f"{low} – {high} {unit}"
        self.values["ci"].setText(interval)
        for key, value in (("Hill", fit.hill), ("Top", fit.top), ("Bottom", fit.bottom)):
            self.values[key].setText(_number(value) if shown else "")
        self.values["R²"].setText(_number(fit.r2) if shown else "")
        self.values["n"].setText(str(fit.n) if fit.ok else "")
        self.values["Flags"].setText(", ".join(verdict.flags) or "none")
        self.values["Curve class"].setText(verdict.curve_class)

    def _fill_fixed(self, curve: Curve, fixed: dict[str, float]) -> None:
        """The boxes show the row's fixed values, or the fitted ones while free (so ticking
        Fixed holds the current value). Filled quietly: showing a row never writes."""
        fitted = {"top": curve.fit.top, "bottom": curve.fit.bottom, "hill": curve.fit.hill}
        for name, (box, spin) in self.boxes.items():
            box.blockSignals(True)
            spin.blockSignals(True)
            box.setEnabled(self._has_fixed())
            box.setChecked(name in fixed)
            value = fixed.get(name, fitted[name])
            spin.setValue(value if math.isfinite(value) else 0.0)
            spin.setEnabled(name in fixed)
            box.blockSignals(False)
            spin.blockSignals(False)

    # -- editing --------------------------------------------------------------------------------
    def _catch_up(self) -> None:
        """Read the row again if the table changed (an undo) and the redraw is still due, so
        an edit starts from what the table holds."""
        if self._redraw.isActive():
            self._redraw.stop()
            self.show_row(self.ctx.current_oid())

    def toggle(self, index: int) -> None:
        """Leave point *index* out of the fit, or bring it back."""
        self._catch_up()
        if self.points is None or not 0 <= index < len(self.points):
            return
        self.write(self.points.toggled(index), self.fixed, "Leave out point")

    def held(self) -> dict[str, float]:
        return {name: spin.value() for name, (box, spin) in self.boxes.items() if box.isChecked()}

    def fixed_changed(self) -> None:
        held = self.held()  # read before catching up, which refills the boxes
        self._catch_up()
        if self.points is None:
            return
        if held != self.fixed:
            self.write(self.points, held, "Fix parameters")

    def write(self, points: Points, fixed: dict[str, float], label: str) -> None:
        """Refit the current row with *points* and *fixed*; its cells change as one step."""
        oid, table = self.oid, self.ctx.table
        if oid is None:
            return
        curve = fit_curve(points, self.settings, fixed)
        cells = result_columns([curve], [points], [encode_fixed(fixed)], self.naming)
        present = {name: ([oid], column) for name, column in cells.items()
                   if name in table.column_names}  # fmt: skip
        self.ctx.apply_results(present, label=f"{label} ({self.name.text()})",
                               overwrite=set(present))  # fmt: skip
        self.show_row(oid)

    # -- moving between curves --------------------------------------------------------------------
    def _order(self) -> list[int]:
        """The shown rows, in view order; with Flagged only, those with flags."""
        oids = [int(o) for o in self.ctx.scope_oids("shown")]
        if self.flagged.isChecked() and FLAGS in self.ctx.table.column_names:
            flags = self.ctx.texts(FLAGS, oids)
            oids = [o for o, f in zip(oids, flags, strict=True) if f]
        return oids

    def step(self, direction: int) -> None:
        """Move the current row to the next (1) or previous (−1) curve."""
        everything = [int(o) for o in self.ctx.scope_oids("shown")]
        candidates = set(self._order())
        if not candidates:
            return
        if self.oid in everything:
            start = everything.index(self.oid)
            ahead = everything[start + 1 :] if direction > 0 else everything[:start][::-1]
        else:
            ahead = everything if direction > 0 else everything[::-1]
        target = next((o for o in ahead if o in candidates), None)
        if target is not None:
            self.ctx.set_current_oid(target)

    def _navigation(self) -> None:
        many = len(self.ctx.scope_oids("shown")) > 1
        self.previous.setEnabled(many)
        self.next.setEnabled(many)


def open_review(ctx: ToolContext) -> ReviewPanel | None:
    """The pane for this document (the open one, raised), or None with a message when the
    document holds no points."""
    found = ctx.find_panel(TOOL_ID)
    if isinstance(found, ReviewPanel):
        return found
    column = points_column(ctx.table.column_names)
    if column is None:
        ctx.show_message("Review Curves needs a “Points (µM)” column, as Fit Curves writes")
        return None
    panel = ReviewPanel(ctx, column)
    ctx.add_panel(panel, TITLE)
    return panel


def restore(ctx: ToolContext, state: dict) -> ReviewPanel | None:
    panel = open_review(ctx)
    if panel is not None:
        panel.flagged.setChecked(bool(state.get("flagged")))
    return panel
