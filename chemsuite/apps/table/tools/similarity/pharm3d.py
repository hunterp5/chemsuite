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

"""Chemistry ▸ Similarity ▸ Pharmacophore ▸ 3D Screen… (H9).

Not a :class:`~chemsuite.apps.table.tools.similarity.search.SearchDialog`: that class is built
around references and fusing the scores over them, and a pharmacophore is neither a molecule nor
something there can be several of in one run. What it does share is the Output section a chemist
already knows from the other searches — sort, select, keep the aligned poses.

The hypothesis comes from the open viewer (through the bridge, read-only) or from a MOE ``.ph4``
or LigandScout ``.pml`` file, and the one used is kept with the document as an asset, so a saved
document still says what its scores were measured against.
"""

from __future__ import annotations

import json
import uuid
from pathlib import Path

import numpy as np
import shiboken6
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QLineEdit,
    QMenu,
    QPushButton,
    QSpinBox,
)

from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.model.table.columns import NumberColumn, StructureColumn
from chemsuite.apps.table.similarity import pharm3d as engine
from chemsuite.apps.table.similarity import pharmscreen
from chemsuite.apps.table.tools.protein import pharmacophore_refs as refs
from chemsuite.apps.table.tools.shared.poses import DELTA_E, output_name, put
from chemsuite.bridge.protocols import PharmRef
from chemsuite.chem.io.formats import read_filter
from chemsuite.chem.pharmacophore import formats
from chemsuite.chem.pharmacophore.model import Hypothesis
from chemsuite.core.assets import Asset
from chemsuite.core.wording import plural
from chemsuite.ui.widgets.dialogs import (
    Field,
    OutputChoice,
    RowsChoice,
    Segmented,
    ToolDialog,
    column_field,
    inline,
)

VIEWER, FILE = "viewer", "file"
TABLE, LIBRARY = "table", "library"
#: below this many rows the work runs on the job's thread: starting worker processes costs more
POOL_MIN_ROWS = 8
FILE_FILTER = ";;".join((*formats.FILTERS, "All files (*)"))
#: the library files a screen reads, as File ▸ Open reads them
LIBRARY_FILTER = read_filter(reactions=False) + ";;All files (*)"
#: the settings of the last run, remembered for the session
_last: dict = {}


class PharmacophoreScreenDialog(ToolDialog):
    """Score the rows against a 3D pharmacophore, keeping the pose that matched."""

    label = "3D Pharmacophore Screen"

    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(ctx.parent, self.label, guide="pharmacophore-screen")
        self.ctx = ctx
        self._refs: list[PharmRef] = []
        self._chosen: PharmRef | None = None
        self._from_file: Hypothesis | None = None
        self._file_error = ""

        inputs = self.inputs = self.section("Input")
        self.screen = Segmented(((TABLE, "This Table"), (LIBRARY, "A File")))
        inputs.row(
            "Screen in",
            self.screen,
            help="This Table: screen its rows and write the scores as columns. A File: screen a "
            "library (SDF, SMILES, CSV\u2026) without opening it; the best hits open as a new "
            "document.",
        )
        self.structure = QComboBox()
        self.structure.addItems(ctx.structure_columns())
        default = ctx.default_structure_column()
        if default:
            self.structure.setCurrentText(default)
        inputs.row(
            "Structures",
            self.structure,
            help="The rows' structures. A row with 3D conformers is screened as it stands; one "
            "with only 2D gets conformers generated for it.",
        )
        self.rows = inputs.row("Rows", RowsChoice(ctx))
        self.library = QLineEdit()
        self.library.setPlaceholderText("Library file")
        find = QPushButton("Browse\u2026")
        find.setAutoDefault(False)
        find.clicked.connect(self.browse_library)
        self.library_field = inline(self.library, find, stretch=0)
        inputs.row("File", self.library_field)

        source = self.section("Pharmacophore")
        self.where = Segmented(((VIEWER, "From the Viewer"), (FILE, "A File")))
        source.row(
            "Take it from",
            self.where,
            help="From the Viewer: one of the pharmacophores the Protein Viewer keeps, in its "
            "protein's frame. A File: a MOE .ph4 or LigandScout .pml.",
        )
        self.pick = QPushButton("Choose…")
        self.pick.setAutoDefault(False)
        self.pick.setMenu(QMenu(self.pick))
        self.chosen_field = source.row(
            "Pharmacophore",
            self.pick,
            help="Which of the viewer's pharmacophores to screen by.",
        )
        self.path = QLineEdit()
        self.path.setPlaceholderText("Pharmacophore file")
        browse = QPushButton("Browse…")
        browse.setAutoDefault(False)
        browse.clicked.connect(self.browse)
        self.file_field = inline(self.path, browse, stretch=0)
        source.row("File", self.file_field)
        self.source = source

        output = self.output = self.section("Output")
        self.sort = QCheckBox("Best fit first")
        self.sort.setChecked(True)
        output.row("Sort", self.sort, help="Sort the table by the fit score.")
        self.select = QCheckBox("At least")
        self.threshold = QDoubleSpinBox()
        self.threshold.setRange(0.0, 1.0)
        self.threshold.setSingleStep(0.05)
        self.threshold.setValue(0.7)
        self.threshold.setEnabled(False)
        self.select.toggled.connect(self.threshold.setEnabled)
        self.select_field = inline(self.select, self.threshold)
        output.row(
            "Select",
            self.select_field,
            help="Select the rows whose fit reaches this, on a 0–1 scale. A row that did not "
            "match at all is never selected.",
        )
        self.poses = QCheckBox()
        output.row(
            "Keep aligned poses",
            self.poses,
            help="Write the conformer that matched, moved onto the pharmacophore, in a new "
            "structure column.",
        )
        self.pose_column = OutputChoice(
            output,
            lambda: output_name(self.structure.currentText()),
            source=False,
            label="Pose column",
            name_help="The column the poses go in. A name already in the table is numbered "
            "rather than overwritten.",
        )

        self.top = QSpinBox()
        self.top.setRange(0, 1_000_000)
        self.top.setSpecialValueText("Every hit")
        self.top.setValue(pharmscreen.TOP_K)
        output.row(
            "Keep",
            self.top,
            help="The best this many hits of the file, by fit score. A vendor catalog has "
            "millions of compounds and a chemist looks at a few hundred.",
        )
        self.minimum = QDoubleSpinBox()
        self.minimum.setRange(0.0, 1.0)
        self.minimum.setSingleStep(0.05)
        output.row(
            "At least",
            self.minimum,
            help="Keep only compounds whose fit reaches this.",
        )

        more = self.section("More Options", collapsed=True)
        self.conformers = QSpinBox()
        self.conformers.setRange(1, 1000)
        self.conformers.setValue(engine.DEFAULTS.conformers)
        more.row(
            "Conformers",
            self.conformers,
            help="How many conformers to generate for a row that has only 2D. A row that "
            "already has 3D keeps the conformers it has.",
        )
        self.guesses = QSpinBox()
        self.guesses.setRange(1, 1000)
        self.guesses.setValue(engine.DEFAULTS.guesses)
        more.row(
            "Alignments tried",
            self.guesses,
            help="How many ways of placing a conformer on the pharmacophore the matcher tries "
            "before it gives up. More finds a few more matches and costs time in proportion.",
        )

        self.recordable(
            screen_in=self.screen,
            structure=column_field(self.structure, lambda: not self.in_library()),
            rows=self.rows,
            library=Field(self.library.text, self.library.setText, used=self.in_library),
            take_it_from=self.where,
            pharmacophore=Field(
                self._chosen_name, self._set_chosen, used=lambda: not self.in_file()
            ),
            file=Field(self.path.text, self.path.setText, used=self.in_file),
            sort=self.sort,
            select=self.select,
            threshold=self.threshold,
            poses=self.poses,
            pose_column=self.pose_column.name_field,
            keep=self.top,
            at_least=self.minimum,
            conformers=self.conformers,
            guesses=self.guesses,
        )
        self._fill_refs()
        stop = refs.watch_viewer(ctx, self._fill_refs)
        self.destroyed.connect(lambda *_: stop())
        if _last:
            self._restore(_last)
        self.where.changed.connect(lambda _k: self._update())
        self.screen.changed.connect(lambda _k: self._update())
        self.library.textChanged.connect(lambda _t: self.refresh())
        self.structure.currentIndexChanged.connect(lambda _i: self._update())
        self.poses.toggled.connect(lambda _on: self._update())
        self.rows.changed.connect(lambda *_a: self.refresh())
        self.path.textChanged.connect(self._file_changed)
        self._update()

    # -- the hypothesis -----------------------------------------------------------------------
    def in_file(self) -> bool:
        return self.where.value() == FILE

    def _fill_refs(self) -> None:
        """The viewer's pharmacophores; with the viewer closed, what opens it."""
        if not shiboken6.isValid(self):
            return
        self._refs = refs.pharmacophore_refs(self.ctx)
        menu = self.pick.menu()
        menu.clear()
        for ref in self._refs:
            menu.addAction(f"{ref.title} — {ref.summary}", lambda r=ref: self._choose(r))
        if refs.is_closed(self.ctx):
            menu.addAction("Open Protein Viewer", lambda: refs.open_viewer(self.ctx))
        if self._chosen is not None and not any(
            r.protein == self._chosen.protein and r.id == self._chosen.id for r in self._refs
        ):
            self._chosen = None  # the one that was picked has gone with its viewer
        if self._chosen is None and len(self._refs) == 1:
            self._choose(self._refs[0])
        self._update()

    def _chosen_name(self) -> str:
        """The viewer's pharmacophore as a macro keeps it: by title, not by its id, which is
        this document's."""
        return self._chosen.title if self._chosen is not None else ""

    def _set_chosen(self, title: str) -> None:
        found = next((ref for ref in self._refs if ref.title == title), None)
        if found is not None:
            self._choose(found)

    def _choose(self, ref: PharmRef) -> None:
        self._chosen = ref
        self._update()

    def _file_changed(self, _text: str) -> None:
        self._from_file, self._file_error = None, ""
        text = self.path.text().strip()
        if not text:
            self.refresh()
            return
        path = Path(text)
        if not path.is_file():
            self._file_error = "The file was not found."
        elif path.suffix.lower() not in formats.SUFFIXES:
            self._file_error = "That file is neither a .ph4 nor a .pml."
        else:
            try:
                self._from_file = formats.read(path)
            except (ValueError, OSError) as err:
                self._file_error = f"The pharmacophore could not be read: {err}"
        self.refresh()

    def hypothesis(self) -> Hypothesis | None:
        """The pharmacophore to screen by, as the dialog stands."""
        if self.in_file():
            return self._from_file
        if self._chosen is None:
            return None
        return refs.hypothesis_of(self.ctx, self._chosen)

    def source_name(self) -> str:
        """What the kept asset is called."""
        if self.in_file():
            return Path(self.path.text().strip()).stem or "Pharmacophore"
        return self._chosen.title if self._chosen is not None else "Pharmacophore"

    # -- the dialog ---------------------------------------------------------------------------
    def in_library(self) -> bool:
        return self.screen.value() == LIBRARY

    def browse_library(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Library", self.library.text(), LIBRARY_FILTER)
        if path:
            self.library.setText(path)

    def browse(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Pharmacophore", self.path.text(), FILE_FILTER)
        if path:
            self.path.setText(path)

    def _update(self) -> None:
        file = self.in_file()
        self.source.set_row_visible(self.file_field, file)
        self.source.set_row_visible(self.pick, not file)
        self.pick.setText(self._chosen.name if self._chosen is not None else "Choose…")
        library = self.in_library()
        self.inputs.set_row_visible(self.rows, not library)
        self.inputs.set_row_visible(self.library_field, library)
        self.output.set_row_visible(self.top, library)
        self.output.set_row_visible(self.minimum, library)
        self.output.set_row_visible(self.sort, not library)  # a file's hits come best first
        self.output.set_row_visible(self.select_field, not library)
        self.pose_column.set_visible(self.poses.isChecked())
        self.refresh()

    def _restore(self, last: dict) -> None:
        if last.get("library"):
            self.library.setText(last["library"])
        if last.get("screen"):
            self.screen.set_value(last["screen"])
        self.conformers.setValue(last["conformers"])
        self.guesses.setValue(last["guesses"])
        self.sort.setChecked(last["sort"])
        self.poses.setChecked(last["poses"])
        if last["path"]:
            self.path.setText(last["path"])
        self.where.set_value(last["where"])

    def problem(self) -> str:
        if self.in_library():
            text = self.library.text().strip()
            if not text:
                return "Choose a library file to screen."
            if not Path(text).is_file():
                return "That library file was not found."
        elif not self.structure.currentText():
            return "There is no structure column."
        elif not len(self.rows.oids()):
            return "There are no rows to work on."
        if self.in_file():
            if not self.path.text().strip():
                return "Choose a pharmacophore file."
            if self._file_error:
                return self._file_error
        elif self._chosen is None:
            if not self._refs:
                return (
                    "The Protein Viewer has no pharmacophore to screen by. Build one in the "
                    "pocket (Tools ▸ Pharmacophores), or screen by a .ph4 or .pml file."
                )
            return "Choose one of the viewer's pharmacophores."
        found = self.hypothesis()
        if found is None:
            return "That pharmacophore could not be read."
        try:
            engine.check_hypothesis(found)
        except ValueError as err:
            text = str(err)
            return text[:1].upper() + text[1:] + "."
        return ""

    def verb(self) -> str:
        if self.in_library():
            name = Path(self.library.text().strip()).name
            return f"Screen {name}" if name else "Screen a File"
        return f"Screen {len(self.rows.oids()):,} Rows"

    def keep_settings(self) -> None:
        _last.update(
            screen=self.screen.value(),
            where=self.where.value(),
            path=self.path.text().strip(),
            library=self.library.text().strip(),
            conformers=self.conformers.value(),
            guesses=self.guesses.value(),
            sort=self.sort.isChecked(),
            poses=self.poses.isChecked(),
        )

    # -- running ------------------------------------------------------------------------------
    def run(self):
        ctx = self.ctx
        hypothesis = self.hypothesis()
        if hypothesis is not None and self.in_library():
            return self.screen_library(hypothesis)
        if hypothesis is None:  # problem() blocks this; a viewer could still go between the two
            ctx.show_message("That pharmacophore could not be read")
            return None
        settings = engine.Settings(conformers=self.conformers.value(), guesses=self.guesses.value())
        column = self.structure.currentText()
        oids = self.rows.oids()
        cells = ctx.structure_inputs(column, oids)
        keep_poses = self.poses.isChecked()
        asset_id = ctx.table.unique_asset_id(f"pharmacophore-{uuid.uuid4().hex[:8]}")
        pose_column = self.pose_column.name()
        name = self.source_name()

        def work(job):
            return engine.score(
                cells,
                hypothesis,
                settings,
                asset_id=asset_id if keep_poses else None,
                executor=ctx.workers_for(len(cells), POOL_MIN_ROWS),
                progress=job.report,
                cancel=job.cancel_token,
            )

        def done(hits: list[engine.Hit]) -> None:
            self.finish(hits, oids[: len(hits)], hypothesis, name, asset_id, pose_column)

        return ctx.run(
            f"Screening {plural(len(cells), 'row')} by {name}…", work, done, keep_partial=True
        )

    def finish(
        self,
        hits: list[engine.Hit],
        oids: np.ndarray,
        hypothesis: Hypothesis,
        name: str,
        asset_id: str,
        pose_column: str,
    ) -> None:
        ctx = self.ctx
        if not hits:
            ctx.show_message("Nothing was screened")
            return
        values = engine.columns(hits)
        results: dict[str, tuple] = {
            engine.SCORE_COLUMN: (oids, NumberColumn.from_floats(values[engine.SCORE_COLUMN], 3)),
            engine.MATCHED_COLUMN: (
                oids,
                NumberColumn.from_floats(values[engine.MATCHED_COLUMN], 0),
            ),
            engine.RMSD_COLUMN: (oids, NumberColumn.from_floats(values[engine.RMSD_COLUMN], 2)),
        }
        extra = []
        poses = [hit.pose for hit in hits]
        if any(pose is not None for pose in poses):
            blobs = [b"" if pose is None else pose[0] for pose in poses]
            displays = ["" if pose is None else pose[1] for pose in poses]
            results[pose_column] = (oids, StructureColumn.from_parsed(blobs, displays))
            delta_e = np.array(
                [np.nan if pose is None else pose[2] for pose in poses], dtype=np.float64
            )
            if np.isfinite(delta_e).any():
                results[DELTA_E] = (oids, NumberColumn.from_floats(delta_e, 2))
            extra.append(put(asset(asset_id, name, hypothesis)))
        written = ctx.apply_results(results, label=self.label, extra_ops=extra)
        fit = values[engine.SCORE_COLUMN]
        matched = int(np.isfinite(fit).sum())
        message = f"{matched:,} of {plural(len(hits), 'row')} matched {name}"
        scored = written.get(engine.SCORE_COLUMN)
        if scored and self.sort.isChecked():
            ctx.table.set_sort([(scored, False)])
        if self.select.isChecked():
            chosen = oids[np.nan_to_num(fit, nan=-1.0) >= self.threshold.value()]
            ctx.selection.set(chosen.tolist(), "pharmacophore")
            message += f"; selected {len(chosen):,} at ≥ {self.threshold.value():.2f}"
        ctx.show_message(message)

    def screen_library(self, hypothesis: Hypothesis):
        """Screen a file without opening it: the hits come back as a new document, best fit
        first, with the file's own columns beside the screen's."""
        ctx = self.ctx
        path = Path(self.library.text().strip())
        settings = engine.Settings(conformers=self.conformers.value(), guesses=self.guesses.value())
        top, minimum = self.top.value(), self.minimum.value()
        keep_poses = self.poses.isChecked()
        asset_id = ctx.table.unique_asset_id(f"pharmacophore-{uuid.uuid4().hex[:8]}")
        pose_column = self.pose_column.name()
        name = self.source_name()

        def work(job):
            return pharmscreen.screen_file(
                path,
                hypothesis,
                settings,
                top_k=top,
                threshold=minimum,
                asset_id=asset_id if keep_poses else None,
                pose_column=pose_column if keep_poses else "",
                executor=ctx.process_pool(),
                progress=job.report,
                cancel=job.cancel_token,
            )

        def done(hits) -> None:
            read = f"{hits.scanned:,} compounds of {path.name}"
            if hits.canceled:
                read = f"the first {read} (stopped)"
            if not len(hits):
                ctx.show_message(f"Nothing in {read} meets {name}")
                return
            ctx.open_table(hits.table, f"{plural(len(hits), 'hit')} from {read}")

        # progress is through the file, not a count of molecules
        return ctx.run(
            f"Screening {path.name} by {name}\u2026", work, done, keep_partial=True, counted=False
        )


def asset(asset_id: str, name: str, hypothesis: Hypothesis) -> Asset:
    """The hypothesis as the document keeps it, beside the poses that name it."""
    payload = json.dumps(hypothesis.to_json()).encode("utf-8")
    meta = {"features": str(len(hypothesis.enabled)), "made": hypothesis.made}
    return Asset(asset_id, engine.PHARMACOPHORE_KIND, name, payload, meta)
