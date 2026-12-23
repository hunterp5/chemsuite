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
"""Fetch Structure…: download a PDB entry, its PDB-REDO model or an AlphaFold model by its ID
and add it to the document."""

from __future__ import annotations

from PySide6.QtWidgets import QComboBox, QLineEdit

from chemsuite.apps.viewer.structure import fetch as pdb
from chemsuite.apps.viewer.structure.io import ProteinFileError
from chemsuite.core.download import DownloadError
from chemsuite.ui.widgets.dialogs import ToolDialog

from .context import ViewerContext

SOURCE_HELP = (
    "RCSB PDB: the deposited entry. PDB-REDO: the entry re-refined from its diffraction data "
    "(credit PDB-REDO and the original authors). AlphaFold DB: a predicted model by UniProt "
    "accession, CC-BY-4.0, its B-factors holding pLDDT confidence"
)
#: per source: the ID field's label, tooltip and placeholder
FIELDS = {
    pdb.RCSB: ("PDB ID", "Four characters, such as 1ATP, or pdb_00001atp", "1ATP"),
    pdb.PDB_REDO: ("PDB ID", "Four characters, such as 1ATP", "1ATP"),
    pdb.ALPHAFOLD: ("UniProt Accession", "Such as P17612, or P17612-2 for an isoform", "P17612"),
}


class FetchDialog(ToolDialog):
    def __init__(self, ctx: ViewerContext) -> None:
        from .window import dialog_parent

        super().__init__(dialog_parent(ctx), "Fetch Structure", guide="macromolecules")
        self.ctx = ctx
        self.entry = entry = self.section("Entry")
        self.source = QComboBox()
        for key, title in pdb.SOURCES.items():
            self.source.addItem(title, key)
        entry.row("Source", self.source, help=SOURCE_HELP)
        self.code = entry.row("PDB ID", QLineEdit(), help=FIELDS[pdb.RCSB][1])
        self.code.textChanged.connect(lambda *_: self.refresh())
        self.source.currentIndexChanged.connect(lambda *_: self._source_changed())
        self.remember(ctx, "fetch_structure", {"source": self.source})
        self._source_changed()

    def chosen(self) -> str:
        return str(self.source.currentData())

    def _source_changed(self) -> None:
        label, help, placeholder = FIELDS[self.chosen()]
        self.entry.caption(self.code).setText(label)
        self.entry.set_help(self.code, help)
        self.code.setPlaceholderText(placeholder)
        self.refresh()

    def problem(self) -> str:
        if not self.ctx.network_allowed():
            return "Downloads are turned off on this computer (IT policy)"
        return pdb.problem(self.code.text(), self.chosen()) or ""

    def verb(self) -> str:
        code = pdb.normalize(self.code.text(), self.chosen())
        return f"Fetch {code}" if code else "Fetch"

    def run(self):
        source = self.chosen()
        return fetch(self.ctx, pdb.normalize(self.code.text(), source) or "", source)


def fetch(ctx: ViewerContext, code: str, source: str = pdb.RCSB):
    """Download *code* from *source* in the background and add it (a message says what went
    wrong)."""
    from .structures import add_protein, ligand_work
    from .window import say

    rows_of = ligand_work(ctx)

    def work(job):
        try:
            structure = pdb.fetch(code, source, cancel=job.cancel_token)
        except (DownloadError, ProteinFileError) as err:
            return None, None, str(err)
        return structure, rows_of(structure, job), ""

    def done(result) -> None:
        structure, rows, error = result
        if structure is None:
            say(ctx, f"Could not fetch {code}: {error}")
        else:
            add_protein(ctx, structure, pdb.name_of(structure, code, source),
                        pdb.source_label(structure, code, source), rows)  # fmt: skip

    return ctx.run(f"Fetching {code}…", work, done)
