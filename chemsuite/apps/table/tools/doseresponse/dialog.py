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
"""The Fit Curves dialog: where the points are, how to fit them, and the flag thresholds."""

from __future__ import annotations

import math

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QHeaderView,
    QTableWidget,
    QTableWidgetItem,
)

from chemsuite.apps.table.column_math.units import MOLAR
from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.doseresponse.batch import Settings, fit_set
from chemsuite.apps.table.doseresponse.points import (
    Grouped,
    from_wide,
    group_long,
    header_concentration,
)
from chemsuite.apps.table.doseresponse.quality import Thresholds
from chemsuite.apps.table.doseresponse.report import Naming, settings_json
from chemsuite.apps.table.model.table.columns import REACTION, STRUCTURE
from chemsuite.apps.table.plotdata.data import number_columns, numbers
from chemsuite.core.wording import plural
from chemsuite.ui.widgets.dialogs import RowsChoice, Segmented, ToolDialog
from chemsuite.ui.widgets.dialogs.kit import inline

from .results import PART_KEY, result_table

#: the review pane, opened beside the results
REVIEW_ID = "doseresponse_review"

NO_STRUCTURE = "None"
#: compounds from which the fits go to the worker processes: a fit takes about 2 ms, so below
#: this the processes' start (seconds, the first time) costs more than they save
POOL_MIN = 2000
#: the starting value of each parameter when it is fixed, and its range
FIXED_DEFAULTS = {"top": (100.0, -1e6, 1e6), "bottom": (0.0, -1e6, 1e6), "hill": (1.0, -10, 10)}
FIXED_HELP = {
    "top": "Hold the response at high concentration at this value (100 for % data).",
    "bottom": "Hold the response at low concentration at this value (0 for % data).",
    "hill": "Hold the Hill slope at this value: positive when the response rises with "
    "concentration (% inhibition), negative when it falls (% activity).",
}
NAME, CONCENTRATION = 0, 1


def _guess(columns: list[str], words: tuple[str, ...]) -> str | None:
    return next((c for c in columns if any(w in c.lower() for w in words)), None)


def _spin(value: float, low: float, high: float, decimals: int, suffix: str = "") -> QDoubleSpinBox:
    spin = QDoubleSpinBox()
    spin.setRange(low, high)
    spin.setDecimals(decimals)
    spin.setValue(value)
    spin.setSuffix(suffix)
    return spin


class FitCurvesDialog(ToolDialog):
    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(ctx.parent, "Fit Dose-Response Curves", guide="dose-response")
        self.ctx = ctx
        table = ctx.table
        self.numbers = number_columns(table)
        self.labels = [c for c in table.column_names if table.kind(c) not in (STRUCTURE, REACTION)]
        defaults = Thresholds()

        inputs = self.section("Input")
        self.layout_choice = Segmented((("long", "Long"), ("wide", "Wide")))
        inputs.row(
            "Layout",
            self.layout_choice,
            help="Long: one row per point (compound, concentration, response). Wide: one row "
            "per compound and one response column per concentration.",
        )
        self.id_column = QComboBox()
        self.id_column.addItems(self.labels)
        found = _guess(self.labels, ("id", "compound", "name"))
        if found:
            self.id_column.setCurrentText(found)
        inputs.row("Compound", self.id_column, help="The column naming each compound.")
        self.structure = QComboBox()
        self.structure.addItems([NO_STRUCTURE, *ctx.structure_columns()])
        if ctx.default_structure_column():
            self.structure.setCurrentText(ctx.default_structure_column() or NO_STRUCTURE)
        inputs.row(
            "Structure",
            self.structure,
            help="Copied to the results: each compound's first structure.",
        )
        self.concentration = QComboBox()
        self.concentration.addItems(self.numbers)
        self.response = QComboBox()
        self.response.addItems(self.numbers)
        for box, words in (
            (self.concentration, ("conc", "dose")),
            (self.response, ("resp", "%", "inh", "activ", "signal")),
        ):
            found = _guess(self.numbers, words)
            if found:
                box.setCurrentText(found)
        if self.response.currentText() == self.concentration.currentText() and self.numbers:
            others = [c for c in self.numbers if c != self.concentration.currentText()]
            if others:
                self.response.setCurrentText(others[0])
        inputs.row("Concentration", self.concentration)
        inputs.row("Response", self.response)
        self.wide = QTableWidget(0, 2)
        self.wide.setHorizontalHeaderLabels(["Column", "Concentration (µM)"])
        self.wide.verticalHeader().hide()
        self.wide.verticalHeader().setDefaultSectionSize(self.fontMetrics().height() + 8)
        header = self.wide.horizontalHeader()
        header.setSectionResizeMode(NAME, QHeaderView.ResizeMode.Stretch)
        header.setSectionResizeMode(CONCENTRATION, QHeaderView.ResizeMode.ResizeToContents)
        self.wide.setSelectionMode(QAbstractItemView.SelectionMode.NoSelection)
        self.wide.setMaximumHeight(160)
        inputs.row(
            "Responses",
            self.wide,
            help="Tick the response columns and give each one's concentration (read from the "
            "header when it names one, such as “% inh 10 µM”).",
        )
        self.unit = QComboBox()
        self.unit.addItems(list(MOLAR))
        self.unit.setCurrentText("µM")
        inputs.row("Unit", self.unit, help="The unit of the concentrations.")
        self.rows = inputs.row("Rows", RowsChoice(ctx))
        self._inputs = inputs

        method = self.section("Method")
        self.potency = Segmented((("IC50", "IC50"), ("EC50", "EC50")))
        method.row("Potency", self.potency, help="What the midpoint is called in the results.")
        self.percent = QCheckBox("Responses are %")
        self.percent.setChecked(True)
        method.row(
            "Scale",
            self.percent,
            help="% data (inhibition or activity) is flagged when a free top or bottom lands "
            "far from 100 or 0.",
        )
        self.fixed: dict[str, tuple[QCheckBox, QDoubleSpinBox]] = {}
        for name, (value, low, high) in FIXED_DEFAULTS.items():
            box = QCheckBox("Fixed at")
            spin = _spin(value, low, high, 2)
            box.toggled.connect(spin.setEnabled)
            spin.setEnabled(False)
            self.fixed[name] = (box, spin)
            method.row(name.capitalize(), inline(box, spin, stretch=1), help=FIXED_HELP[name])

        more = self.section("More Options", collapsed=True)
        self.minimum = _spin(defaults.minimum, 0, 1e6, 1)
        more.row(
            "Inactive below",
            self.minimum,
            help="A curve whose response changes less than "
            "this across the tested range is inactive: reported as above the highest "
            "concentration, with no curve drawn.",
        )
        self.poor = _spin(defaults.poor_r2, 0, 1, 2)
        more.row("Poor fit below R²", self.poor)
        self.shallow = _spin(defaults.shallow, 0, 10, 2)
        more.row("Shallow below |Hill|", self.shallow)
        self.steep = _spin(defaults.steep, 0, 10, 2)
        more.row("Steep above |Hill|", self.steep)
        self.wide_ci = _spin(defaults.wide_ci, 0, 10, 1, " log units")
        more.row(
            "Wide CI above",
            self.wide_ci,
            help="A 95% CI wider than this is flagged (1 log unit: 10-fold).",
        )

        self._fill_wide()
        if sum(self._wide_concentration(i) is not None for i in range(self.wide.rowCount())) >= 2:
            self.layout_choice.set_value("wide")
        self.layout_choice.changed.connect(lambda *_: self._layout_changed())
        self._unit = self.unit.currentText()
        self.unit.currentIndexChanged.connect(lambda _i: self._unit_changed())
        for box in (self.id_column, self.concentration, self.response):
            box.currentIndexChanged.connect(lambda _i: self.refresh())
        self.wide.itemChanged.connect(lambda _item: self.refresh())
        self.rows.changed.connect(lambda *_: self.refresh())
        # the layout is not remembered: the table's own headers say which it is
        fields = {
            "unit": self.unit,
            "potency": self.potency,
            "percent": self.percent,
            "minimum": self.minimum,
            "poor": self.poor,
            "shallow": self.shallow,
            "steep": self.steep,
            "wide_ci": self.wide_ci,
        }
        for name, (box, spin) in self.fixed.items():
            fields[f"fix_{name}"] = box
            fields[name] = spin
        self.remember(ctx, "doseresponse", fields)
        self._layout_changed()

    # -- the wide columns --------------------------------------------------------------------
    def _fill_wide(self) -> None:
        """One row per number column, ticked when its header names a concentration."""
        ticked = {name for name, _c in self.wide_columns(only_ticked=True)}
        unit = self.unit.currentText()
        self.wide.blockSignals(True)
        self.wide.setRowCount(len(self.numbers))
        for i, name in enumerate(self.numbers):
            found = header_concentration(name, unit)
            item = QTableWidgetItem(name)
            item.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsUserCheckable)
            on = name in ticked or (not ticked and found is not None)
            item.setCheckState(Qt.CheckState.Checked if on else Qt.CheckState.Unchecked)
            self.wide.setItem(i, NAME, item)
            text = "" if found is None else format(found, ".6g")
            self.wide.setItem(i, CONCENTRATION, QTableWidgetItem(text))
        self.wide.blockSignals(False)
        self.refresh()

    def _unit_changed(self) -> None:
        """Convert the concentrations given, so a typed one keeps its meaning."""
        unit = self.unit.currentText()
        self.wide.setHorizontalHeaderLabels(["Column", f"Concentration ({unit})"])
        scale = MOLAR[self._unit] / MOLAR[unit]
        self._unit = unit
        self.wide.blockSignals(True)
        for i in range(self.wide.rowCount()):
            value = self._wide_concentration(i)
            if value is not None:
                self.wide.item(i, CONCENTRATION).setText(format(value * scale, ".6g"))
        self.wide.blockSignals(False)
        self.refresh()

    def _wide_concentration(self, i: int) -> float | None:
        item = self.wide.item(i, CONCENTRATION)
        try:
            value = float(item.text().replace(",", "")) if item is not None else math.nan
        except ValueError:
            return None
        return value if value > 0 and math.isfinite(value) else None

    def wide_columns(self, *, only_ticked: bool = True) -> list[tuple[str, float | None]]:
        """The (ticked) response columns and each one's concentration (None: not given)."""
        out = []
        for i in range(self.wide.rowCount()):
            item = self.wide.item(i, NAME)
            if item is None:
                continue
            if only_ticked and item.checkState() != Qt.CheckState.Checked:
                continue
            out.append((item.text(), self._wide_concentration(i)))
        return out

    def set_wide_concentration(self, name: str, value: float | None, ticked: bool = True) -> None:
        for i in range(self.wide.rowCount()):
            item = self.wide.item(i, NAME)
            if item is not None and item.text() == name:
                item.setCheckState(Qt.CheckState.Checked if ticked else Qt.CheckState.Unchecked)
                text = "" if value is None else format(value, ".6g")
                self.wide.item(i, CONCENTRATION).setText(text)

    # -- state -------------------------------------------------------------------------------
    def is_wide(self) -> bool:
        return self.layout_choice.value() == "wide"

    def _layout_changed(self) -> None:
        wide = self.is_wide()
        for field in (self.concentration, self.response):
            self._inputs.set_row_visible(field, not wide)
        self._inputs.set_row_visible(self.wide, wide)
        self.refresh()

    def naming(self) -> Naming:
        return Naming(self.potency.value(), self.unit.currentText())

    def held(self) -> dict[str, float]:
        """The parameters fixed for every compound."""
        return {name: spin.value() for name, (box, spin) in self.fixed.items() if box.isChecked()}

    def settings(self) -> Settings:
        thresholds = Thresholds(
            minimum=self.minimum.value(),
            poor_r2=self.poor.value(),
            shallow=self.shallow.value(),
            steep=self.steep.value(),
            wide_ci=self.wide_ci.value(),
        )
        return Settings(percent=self.percent.isChecked(), thresholds=thresholds)

    def problem(self) -> str:
        if not self.labels:
            return "Needs a column naming the compounds."
        if self.is_wide():
            chosen = self.wide_columns()
            if len(chosen) < 2:
                return "Tick at least two response columns."
            missing = [name for name, c in chosen if c is None]
            if missing:
                return f"Give a concentration above 0 for “{missing[0]}”."
            return ""
        if len(self.numbers) < 2:
            return "Needs number columns of concentrations and responses."
        if self.concentration.currentText() == self.response.currentText():
            return "Choose different concentration and response columns."
        return ""

    def verb(self) -> str:
        return "Fit Curves"

    # -- running -----------------------------------------------------------------------------
    def grouped(self) -> tuple[Grouped, list[str] | None]:
        """Each compound's points from the chosen rows, and its first structure (None when no
        structure column is chosen)."""
        ctx = self.ctx
        oids = self.rows.oids()
        ids = ctx.texts(self.id_column.currentText(), oids)
        if self.is_wide():
            chosen = self.wide_columns()
            responses = np.column_stack([numbers(ctx.table, name, oids) for name, _c in chosen])
            grouped = from_wide(ids, responses, [float(c or math.nan) for _n, c in chosen])
        else:
            conc = numbers(ctx.table, self.concentration.currentText(), oids)
            resp = numbers(ctx.table, self.response.currentText(), oids)
            grouped = group_long(ids, conc, resp)
        column = self.structure.currentText()
        if column == NO_STRUCTURE:
            return grouped, None
        first: dict[str, str] = {}
        for name, text in zip(ids, ctx.texts(column, oids), strict=True):
            key = str(name).strip()
            if text and key not in first:
                first[key] = text
        return grouped, [first.get(name, "") for name in grouped.ids]

    def run(self):
        ctx = self.ctx
        grouped, structures = self.grouped()
        if not grouped.ids:
            ctx.show_message("No compound has points to fit")
            return None
        settings, naming, held = self.settings(), self.naming(), self.held()
        count = len(grouped.ids)
        executor = ctx.workers_for(count, POOL_MIN)

        def work(job):
            return fit_set(
                grouped.points,
                settings,
                fixed=[held] * count,
                cancel=job.cancel_token,
                progress=job.report,
                executor=executor,
            )

        def done(curves) -> None:
            table = result_table(grouped.ids, grouped.points, curves, held, naming, structures)
            flagged = sum(1 for c in curves if c.verdict.flags)
            message = f"Fitted {plural(count, 'curve')}; {flagged:,} flagged"
            if grouped.skipped:
                message += f"; {plural(grouped.skipped, 'point')} skipped (blank or not above 0)"
            ctx.open_table(
                table,
                message,
                parts={PART_KEY: settings_json(settings, naming)},
                tools=(REVIEW_ID,),
            )
            ctx.show_message(message)

        return ctx.run(f"Fitting {plural(count, 'curve')}…", work, done)
