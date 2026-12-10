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
"""File ▸ Open Map… and File ▸ Fetch Map…: a density map over one of the document's proteins.

A map is checked by its header before it is kept (``density.read.check``: a file that is not a
map, too large, or damaged is refused with the reason), and an X-ray structure's map must have
the structure's unit cell, or it would be drawn in the wrong place. The map is then kept in the
document's workspace (``workspace.maps``) by path, and the viewer draws it.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtWidgets import QCheckBox, QComboBox, QFileDialog, QLineEdit, QPushButton

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.widgets.dialogs import ToolDialog
from chemsuite.app.widgets.dialogs.kit import inline
from chemsuite.core.download import DownloadError
from chemsuite.macromolecule.density import fetch as archive
from chemsuite.macromolecule.density import grid, read
from chemsuite.macromolecule.structure import store as structure_store
from chemsuite.macromolecule.workspace.maps import DIFFERENCE, LEVEL, MAP, MapRecord

from .prepare.prepare_dialog import proteins, shown_protein
from .tool import dialog_parent, macromolecule_workspace, say

MAP_FILES = "Density maps (*.ccp4 *.mrc *.map *.ccp4.gz *.mrc.gz *.map.gz);;All files (*)"
FOLDER = "density"  # the cache folder fetched maps are kept in


def structure_meta(ctx: ToolContext, protein: str) -> dict[str, str]:
    asset = ctx.table.assets.get(protein)
    if asset is None:
        return {}
    return dict(structure_store.as_structure(asset.payload).meta)


def checked(path: Path, meta: dict[str, str]) -> str:
    """Why the map at *path* cannot be drawn over a structure with *meta*, or empty."""
    try:
        header = read.check(path)
    except read.DensityError as err:
        return str(err)
    cell = grid.model_cell(meta)
    if grid.is_xray(meta) and cell is not None:
        return grid.cell_disagreement(header.cell, cell) or ""
    return ""


def keep(ctx: ToolContext, protein: str, path: Path, name: str, kind: str = MAP,
         source: str = "File", credit: str = "") -> MapRecord:  # fmt: skip
    """Keep the map at *path* over *protein* in the document, drawn at its kind's level."""
    maps = macromolecule_workspace(ctx).maps
    record = MapRecord(
        maps.free_key(), protein, str(path), grid.is_xray(structure_meta(ctx, protein)),
        name=name, kind=kind, source=source, credit=credit, level=LEVEL[kind],
    )  # fmt: skip
    return maps.add(record)


# -- Open Map… ---------------------------------------------------------------------------------
class OpenMapDialog(ToolDialog):
    def __init__(self, ctx: ToolContext, path: str = "") -> None:
        super().__init__(dialog_parent(ctx), "Open Map", guide="density-maps")
        self.ctx = ctx
        inputs = self.section("Input")
        self.file = QLineEdit(path)
        choose = QPushButton("Choose…")
        choose.clicked.connect(self._choose)
        inputs.row("File", inline(self.file, choose, stretch=0),
                   help="A CCP4 or MRC map (.ccp4, .mrc or .map, gzipped or not)")  # fmt: skip
        self.protein = _protein_box(ctx)
        inputs.row("Structure", self.protein, help="The structure the map is drawn over")
        self.file.textChanged.connect(lambda *_: self.refresh())
        self.protein.currentIndexChanged.connect(lambda *_: self.refresh())
        self.refresh()

    def _choose(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Open Map", self.file.text(), MAP_FILES)
        if path:
            self.file.setText(path)

    def problem(self) -> str:
        protein = self.protein.currentData()
        if not isinstance(protein, str):
            return "There are no structures in this document"
        text = self.file.text().strip()
        if not text:
            return "Choose a map file"
        if not Path(text).is_file():
            return "There is no such file"
        return ""

    def verb(self) -> str:
        return "Open"

    def run(self):
        protein = self.protein.currentData()
        if not isinstance(protein, str):
            return None
        return open_map(self.ctx, Path(self.file.text().strip()), protein)


def open_map(ctx: ToolContext, path: Path, protein: str):
    """Check the map at *path* and keep it over *protein* (a message says why not)."""
    meta = structure_meta(ctx, protein)

    def work(_job):
        return checked(path, meta)

    def done(why: str) -> None:
        if why:
            say(ctx, f"Could not open {path.name}: {why}")
            return
        keep(ctx, protein, path, path.name)
        say(ctx, f"Added the map {path.name} over {protein}")

    return ctx.run(f"Reading {path.name}…", work, done)


def open_map_dialog(ctx: ToolContext):
    return ctx.show_dialog(OpenMapDialog(ctx))


# -- Fetch Map… --------------------------------------------------------------------------------
SOURCE_HELP = (
    "PDBe: the 2Fo-Fc map PDBe computes from an X-ray entry's deposited data. EMDB: a cryo-EM "
    "entry's deposited map. Both CC0"
)


class FetchMapDialog(ToolDialog):
    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(dialog_parent(ctx), "Fetch Map", guide="density-maps")
        self.ctx = ctx
        entry = self.entry = self.section("Entry")
        self.protein = _protein_box(ctx)
        entry.row("Structure", self.protein, help="The structure the map is drawn over")
        self.source = QComboBox()
        for key, title in archive.SOURCES.items():
            self.source.addItem(title, key)
        entry.row("Source", self.source, help=SOURCE_HELP)
        self.code = entry.row("PDB ID", QLineEdit())
        self.difference = QCheckBox("Difference map (Fo-Fc)")
        self.difference.setChecked(True)
        entry.row("Also", self.difference,
                  help="PDBe's Fo-Fc map too: green where the model lacks density, red where "
                  "the model has none")  # fmt: skip
        self.protein.currentIndexChanged.connect(lambda *_: self._protein_changed())
        self.source.currentIndexChanged.connect(lambda *_: self._source_changed())
        self.code.textChanged.connect(lambda *_: self.refresh())
        self._protein_changed()

    def chosen(self) -> str:
        return str(self.source.currentData())

    def _meta(self) -> dict[str, str]:
        protein = self.protein.currentData()
        return structure_meta(self.ctx, protein) if isinstance(protein, str) else {}

    def _protein_changed(self) -> None:
        meta = self._meta()
        method = meta.get("method", "").upper()
        source = archive.EMDB if "MICROSCOPY" in method else archive.PDBE
        self.source.setCurrentIndex(self.source.findData(source))
        self._source_changed()

    def _source_changed(self) -> None:
        meta = self._meta()
        pdbe = self.chosen() == archive.PDBE
        self.entry.caption(self.code).setText("PDB ID" if pdbe else "EMDB ID")
        self.entry.set_help(self.code, "Four characters, such as 1O08" if pdbe
                            else "Such as EMD-3488, or 3488")  # fmt: skip
        self.code.setPlaceholderText("1O08" if pdbe else "EMD-3488")
        self.code.setText(meta.get("id", "") if pdbe else meta.get("emdb", ""))
        self.entry.set_row_visible(self.difference, pdbe)
        self.refresh()

    def _code(self) -> str | None:
        text = self.code.text()
        return archive.pdb_id(text) if self.chosen() == archive.PDBE else archive.emdb_number(text)

    def problem(self) -> str:
        if not isinstance(self.protein.currentData(), str):
            return "There are no structures in this document"
        if not self.ctx.network_allowed():
            return "Downloads are turned off on this computer (IT policy)"
        if self._code() is None:
            if self.chosen() == archive.PDBE:
                return "A PDB ID is four characters, such as 1O08"
            return "An EMDB ID is a number, such as EMD-3488"
        return ""

    def verb(self) -> str:
        return "Fetch"

    def run(self):
        protein, code = self.protein.currentData(), self._code()
        if not isinstance(protein, str) or code is None:
            return None
        kinds = [MAP]
        if self.chosen() == archive.PDBE and self.difference.isChecked():
            kinds.append(DIFFERENCE)
        return fetch_map(self.ctx, protein, self.chosen(), code, kinds)


def fetch_map(ctx: ToolContext, protein: str, source: str, code: str, kinds: list[str]):
    """Download entry *code*'s maps of *kinds* from *source*, check them and keep them over
    *protein* (a message says what went wrong)."""
    folder = ctx.cache_folder(FOLDER)
    meta = structure_meta(ctx, protein)

    def work(job):
        found, problems = [], []
        for kind in kinds:
            try:
                path = archive.fetch(source, code, folder, kind, cancel=job.cancel_token)
            except DownloadError as err:
                problems.append(str(err))
                continue
            if why := checked(path, meta):
                problems.append(why)
                continue
            found.append((kind, path))
        return found, problems

    def done(result) -> None:
        found, problems = result
        for kind, path in found:
            keep(ctx, protein, path, _name(source, code, kind), kind,
                 "EMDB" if source == archive.EMDB else "PDBe", archive.CREDITS[source])  # fmt: skip
        if problems:
            say(ctx, " ".join(problems))
        elif found:
            say(ctx, f"Added {', '.join(_name(source, code, k) for k, _p in found)} over {protein}")

    title = f"EMD-{code}" if source == archive.EMDB else code.upper()
    return ctx.run(f"Fetching the map of {title}…", work, done)


def fetch_map_dialog(ctx: ToolContext):
    return ctx.show_dialog(FetchMapDialog(ctx))


def _name(source: str, code: str, kind: str) -> str:
    if source == archive.EMDB:
        return f"EMD-{code}"
    return f"{code.upper()} {'Fo-Fc' if kind == DIFFERENCE else '2Fo-Fc'}"


def _protein_box(ctx: ToolContext) -> QComboBox:
    box = QComboBox()
    for id, name in proteins(ctx):
        box.addItem(name, id)
    chosen = shown_protein(ctx)
    if chosen is not None and box.findData(chosen) >= 0:
        box.setCurrentIndex(box.findData(chosen))
    return box
