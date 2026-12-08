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

"""The dialog for a package that ships ``.csqm`` endpoint models.

Permeability and ADMET ask the user the same three questions — which structures, which rows,
which endpoints — and write the same shape of columns, so the dialog lives here once and each
tool is a subclass that names its own endpoints, model loader and prediction function. What
differs between the two is data, not behavior.

A subclass sets the class attributes marked below and implements :meth:`predict`. Every
attribute the tests and the kit rely on — ``endpoints``, ``outputs``, ``chosen_endpoints``,
``chosen``, ``primary``, ``status`` — is defined here.
"""

from __future__ import annotations

from collections.abc import Sequence
from concurrent.futures import Executor

import numpy as np
from PySide6.QtWidgets import QCheckBox, QComboBox, QVBoxLayout, QWidget

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.widgets.dialogs import RowsChoice, ToolDialog
from chemsuite.core.jobs import CancelToken
from chemsuite.core.wording import plural
from chemsuite.qsar.shipped import Endpoint, Progress, Results

# The columns each endpoint can write, as tools/qsar/columns.py names them. The prediction
# itself is not optional: a run that writes nothing has nothing to say.
from chemsuite.tools.qsar.columns import names_for, values_for
from chemsuite.tools.qsar.work import PARALLEL_FROM

#: output key -> (label in the dialog, tooltip)
#:
#: ``interval`` is one checkbox over two shapes of answer, because one package's endpoints can
#: be regressions and another's classes: it writes the low and high of a regression, and the
#: confidence and the classes that cannot be ruled out of a classification. The label follows
#: the endpoints actually offered (:func:`interval_label`), so a dialog whose endpoints are all
#: classes does not offer a chemist an "Interval" that writes no interval.
OUTPUTS = {
    "interval": (
        "Interval",
        "The range the measured value should fall in, at the model's confidence. Wide where "
        "the model has little to go on, narrow where it has company.",
    ),
    "domain": (
        "Applicability",
        "How far the compound sits from the model's training set, and whether that is further "
        "than the training compounds sit from each other. A prediction outside the domain is "
        "one the interval was never calibrated for.",
    ),
}
DEFAULT_OUTPUTS = ("interval",)

#: what the ``interval`` row is called, and its tooltip, when every endpoint is a classification
CLASS_INTERVAL = (
    "Confidence",
    "How strongly the model prefers the class it chose, and every class it cannot rule out at "
    "its confidence. Both classes at once means it is genuinely unsure, which is more useful "
    "than a forced answer.",
)


def interval_label(endpoints: Sequence[Endpoint]) -> tuple[str, str]:
    """What to call the ``interval`` output for *endpoints*, and its tooltip."""
    if endpoints and all(endpoint.task == "classification" for endpoint in endpoints):
        return CLASS_INTERVAL
    return OUTPUTS["interval"]


class EndpointDialog(ToolDialog):
    """Predict every chosen shipped endpoint over the chosen rows."""

    #: the window title, and the undo label the written columns are grouped under
    label = ""
    #: the user guide anchor
    guide = ""
    #: the package's endpoints, in the order they are offered
    available: tuple[Endpoint, ...] = ()
    #: the ids checked when the dialog opens
    common: tuple[str, ...] = ()
    #: what to call the models when none is installed ("No <noun> model is installed.")
    noun = ""
    #: the job's name while it runs
    running = ""

    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(ctx.parent, self.label, guide=self.guide)
        self.ctx = ctx

        inputs = self.section("Input")
        self.structure = QComboBox()
        self.structure.addItems(ctx.structure_columns())
        default = ctx.default_structure_column()
        if default:
            self.structure.setCurrentText(default)
        inputs.row("Structures", self.structure)
        self.rows = inputs.row("Rows", RowsChoice(ctx))

        self.endpoints: dict[str, QCheckBox] = {}
        method = self.section("Method")
        method.row(
            "Endpoints",
            self._endpoint_boxes(),
            help="Each endpoint is a model of its own, fitted on its own public assay data, "
            "and writes its own columns.",
        )

        output = self.section("Output")
        boxes = QWidget()
        layout = QVBoxLayout(boxes)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        self.outputs: dict[str, QCheckBox] = {}
        for key, (label, tip) in OUTPUTS.items():
            if key == "interval":
                label, tip = interval_label(self.available)
            box = QCheckBox(label)
            box.setToolTip(tip)
            box.setChecked(key in DEFAULT_OUTPUTS)
            box.toggled.connect(lambda *_: self.refresh())
            layout.addWidget(box)
            self.outputs[key] = box
        output.row(
            "Also write",
            boxes,
            help="The prediction is always written. When a name is already taken, every "
            "column of the run gets the same suffix: (2), (3)…",
        )

        self.rows.changed.connect(lambda *_: self.refresh())
        self.refresh()

    # -- what a subclass provides -------------------------------------------------------------
    def installed(self, endpoint: Endpoint) -> bool:
        """Whether this endpoint's archive is there to be loaded."""
        raise NotImplementedError

    def model(self, endpoint: Endpoint):
        """The loaded model for this endpoint."""
        raise NotImplementedError

    def predict(
        self,
        cells: Sequence[bytes | str | None],
        endpoints: Sequence[Endpoint],
        *,
        executor: Executor | None,
        progress: Progress | None,
        cancel: CancelToken | None,
    ) -> Results:
        """Run the package's prediction over *cells*."""
        raise NotImplementedError

    # -- the dialog ---------------------------------------------------------------------------
    def _endpoint_boxes(self) -> QWidget:
        """One checkbox per endpoint, each with what its assay measures in its tooltip."""
        holder = QWidget()
        layout = QVBoxLayout(holder)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        for endpoint in self.available:
            box = QCheckBox(endpoint.title)
            box.setToolTip(endpoint.tip)
            box.setChecked(endpoint.id in self.common and self.installed(endpoint))
            box.setEnabled(self.installed(endpoint))
            box.toggled.connect(lambda *_: self.refresh())
            layout.addWidget(box)
            self.endpoints[endpoint.id] = box
        return holder

    # -- what will happen ---------------------------------------------------------------------
    def chosen_endpoints(self) -> list[Endpoint]:
        """In the package's own order, not the order of the checkboxes."""
        return [e for e in self.available if self.endpoints[e.id].isChecked()]

    def chosen(self) -> list[str]:
        """The optional column groups, plus the prediction, as columns.py names them."""
        return ["prediction", *(key for key, box in self.outputs.items() if box.isChecked())]

    def _rows(self) -> int:
        return len(self.rows.oids())

    def problem(self) -> str:
        if not self.structure.currentText():
            return "There is no structure column to predict from."
        if not self._rows():
            return "There are no rows to predict."
        if not any(self.installed(e) for e in self.available):
            return f"No {self.noun} model is installed."
        if not self.chosen_endpoints():
            return "Choose at least one endpoint."
        return ""

    def verb(self) -> str:
        return f"Predict for {self._rows():,} Rows"

    # -- running ------------------------------------------------------------------------------
    def run(self):
        ctx = self.ctx
        oids = self.rows.oids()
        structures = self.structure.currentText()
        cells = ctx.flat_structure_inputs(structures, oids)
        endpoints = self.chosen_endpoints()
        chosen = self.chosen()
        # the descriptor pool is the only heavy part, and it is worth starting the shared
        # workers only once there are enough rows to pay for them
        executor = ctx.workers_for(len(cells), PARALLEL_FROM)

        def work(job):
            return self.predict(
                cells,
                endpoints,
                executor=executor,
                progress=job.report,
                cancel=job.cancel_token,
            )

        def done(results: Results) -> None:
            self.finish(oids[: len(results)], results, endpoints, chosen)

        return ctx.run(self.running, work, done, keep_partial=True)

    def finish(
        self,
        oids: np.ndarray,
        results: Results,
        endpoints: list[Endpoint],
        chosen: list[str],
    ) -> dict[str, str]:
        """Write the chosen columns for *oids* (the rows *results* covers), as new columns."""
        ctx = self.ctx
        requested: list[str] = []
        flat: list[object] = []
        for endpoint in endpoints:
            model = self.model(endpoint)
            said = results.per_endpoint[endpoint.id].as_prediction()
            requested += names_for(endpoint.column, chosen, endpoint.task)
            flat += values_for(model, said, chosen)

        fresh = ctx.table.unique_names(requested)
        columns = {name: (oids, value) for name, value in zip(fresh, flat, strict=True)}
        written = ctx.apply_results(columns, label=self.label)
        message = (
            f"Predicted {self.noun} for {plural(len(oids), 'row')}, "
            f"{plural(len(endpoints), 'endpoint')}"
        )
        if results.failed:
            message += f"; {plural(results.failed, 'structure')} could not be processed"
        ctx.show_message(message)
        return written
