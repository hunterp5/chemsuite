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


"""File ▸ Export… and Open in Table…: which compounds, and in what kind of file."""

from __future__ import annotations

from collections.abc import Callable

from PySide6.QtWidgets import QWidget

from chemsuite.apps.extractor.workspace.document import Document
from chemsuite.apps.extractor.workspace.export import CSV, SDF, XLSX, Exporter
from chemsuite.core.wording import plural
from chemsuite.ui.widgets.dialogs.kit import Segmented, ToolDialog

ACCEPTED, NOT_REJECTED = "accepted", "not_rejected"
COMPOUNDS_HELP = (
    "Whole compounds only: scaffolds, R-groups and drawings with an open end or no molecule are "
    "left out. Not Rejected adds those you have not reviewed; many of them can be misread."
)
FORMAT_HELP = "An SD file keeps the structures as they are drawn. CSV and Excel hold their SMILES."


class ExportDialog(ToolDialog):
    """*go* is told whether only accepted compounds are wanted and the file's suffix, and says
    whether it began: the dialog stays open when no file was chosen."""

    def __init__(self, parent: QWidget, document: Document, go: Callable[[bool, str], bool],
                 *, to_table: bool = False) -> None:  # fmt: skip
        super().__init__(
            parent, "Open in Table" if to_table else "Export", guide="exporting-compounds"
        )
        self._document, self._go, self._to_table = document, go, to_table
        self._exporter: Exporter | None = None
        self.which = Segmented(((ACCEPTED, "Accepted"), (NOT_REJECTED, "Not Rejected")))
        self.format = Segmented(((SDF, "SD File"), (CSV, "CSV"), (XLSX, "Excel")))
        self.section("Input").row("Compounds", self.which, COMPOUNDS_HELP)
        if not to_table:
            self.section("Output").row("Format", self.format, FORMAT_HELP)
        self.which.changed.connect(lambda _key: self._recount())
        document.watch(self._recount)
        self._recount()

    @property
    def accepted_only(self) -> bool:
        return self.which.value() == ACCEPTED

    def _recount(self) -> None:
        contents = self._document.contents
        if self._exporter is None or self._exporter.findings is not contents.findings:
            self._exporter = Exporter(contents)
        self._count = len(self._exporter.compounds(contents, self.accepted_only))
        self.refresh()

    def problem(self) -> str:
        if self._count:
            return ""
        if self.accepted_only:
            return "No compound is accepted. Accept some, or choose Not Rejected."
        return "There is no whole compound to export."

    def verb(self) -> str:
        said = plural(self._count, "Compound")
        return f"Open {said}" if self._to_table else f"Export {said}"

    def accept(self) -> None:
        if self.problem():
            self.refresh()
        elif self._go(self.accepted_only, SDF if self._to_table else self.format.value()):
            self.done(ToolDialog.DialogCode.Accepted)

    def done(self, result: int) -> None:
        self._document.unwatch(self._recount)
        super().done(result)
