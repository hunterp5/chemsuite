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

"""Structures on the clipboard: reading the molfile formats drawing programs put there, and
copying a structure as a molfile plus SMILES text."""

from __future__ import annotations

from PySide6.QtCore import QMimeData
from PySide6.QtGui import QGuiApplication
from rdkit import Chem

from chemsuite.apps.table.model.structure_input import molblock_of
from chemsuite.chem.sketch import chemdraw, convert, reaction
from chemsuite.core.mols import looks_like_molblock, smiles_of, without_hydrogens
from chemsuite.core.reactions import looks_like_rxn_block

#: Clipboard formats that carry a molfile (ChemDraw, MarvinSketch, Biovia Draw and others).
MOLFILE_FORMATS = (
    "chemical/x-mdl-molfile",
    "chemical/x-mdl-molfile-v3000",
    "application/x-mdl-molfile",
    "MDLCT",
)

#: ChemDraw's own clipboard format on Windows, holding a CDX file.
CHEMDRAW_FORMAT = "ChemDraw Interchange Format"
#: Every name a CDX or CDXML drawing is copied under.
CHEMDRAW_FORMATS = (CHEMDRAW_FORMAT, "chemical/x-cdx", "chemical/x-cdxml", "CDXML", "text/xml")


def chemdraw_from_mime(mime: QMimeData | None) -> chemdraw.Read | None:
    """The ChemDraw drawing on the clipboard (CDX, CDXML, or CDXML as text); None when there
    is none, or it is empty or cannot be read."""
    if mime is None:
        return None
    offered = [bytes(mime.data(name).data()) for name in CHEMDRAW_FORMATS if mime.hasFormat(name)]
    if mime.hasText() and "<CDXML" in mime.text()[:4096]:
        offered.append(mime.text().encode("utf-8"))
    for data in offered:
        if not chemdraw.is_chemdraw(data):
            continue
        try:
            found = chemdraw.read(data)
        except chemdraw.ChemDrawError:
            continue
        if not found.sketch.is_empty():
            return found
    return None


def _decode(data: bytes) -> str:
    return data.replace(b"\x00", b"").decode("utf-8", errors="replace")


def _mdlct_to_text(data: bytes) -> str:
    """ChemDraw's Windows "MDLCT" format: each line prefixed by its length byte."""
    lines, i = [], 0
    while i < len(data):
        n = data[i]
        lines.append(data[i + 1 : i + 1 + n].decode("latin-1"))
        i += 1 + n
    return "\n".join(lines)


def structure_text_from_mime(mime: QMimeData | None) -> str:
    """The structure on the clipboard: a molfile if one is offered, else ChemDraw's drawing as
    a molfile, else the plain text."""
    if mime is None:
        return ""
    for fmt in MOLFILE_FORMATS:
        if mime.hasFormat(fmt):
            data = bytes(mime.data(fmt).data())
            text = _mdlct_to_text(data) if fmt == "MDLCT" else _decode(data)
            if looks_like_molblock(text):
                return text
    found = chemdraw_from_mime(mime)
    if found is not None and not (found.sketch.is_reaction or found.sketch.pluses):
        try:
            return convert.to_molblock(found.sketch)
        except convert.SketchError:
            pass  # a valence RDKit refuses: the text may still say what it is
    return mime.text() if mime.hasText() else ""


def rxn_text_from_mime(mime) -> str:
    """An RXN file on the clipboard (as ``chemical/x-mdl-rxnfile`` or as text), else ""."""
    if mime is None:
        return ""
    if mime.hasFormat("chemical/x-mdl-rxnfile"):
        text = bytes(mime.data("chemical/x-mdl-rxnfile").data()).decode("utf-8", "replace")
        if looks_like_rxn_block(text):
            return text
    found = chemdraw_from_mime(mime)
    if found is not None and found.sketch.is_reaction:
        try:  # ChemDraw may offer a molfile too, which has no arrow
            return reaction.to_rxn_block(found.sketch)
        except (reaction.ReactionError, convert.SketchError):
            pass  # not one reaction
    text = mime.text() if mime.hasText() else ""
    return text if looks_like_rxn_block(text) else ""


def clipboard_structure_text() -> str:
    return structure_text_from_mime(QGuiApplication.clipboard().mimeData())


def copy_structure(mol: Chem.Mol | None) -> bool:
    """Put a structure on the clipboard as a molfile (for drawing programs) and SMILES text
    (without hydrogens, as the cell shows it; the molfile keeps them)."""
    if mol is None:
        return False
    mime = QMimeData()
    mime.setData("chemical/x-mdl-molfile", molblock_of(mol).encode())
    mime.setText(smiles_of(without_hydrogens(mol)))
    QGuiApplication.clipboard().setMimeData(mime)
    return True
