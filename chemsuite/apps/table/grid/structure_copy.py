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

"""Copy structures to the clipboard in a chosen format (the structure cell's Copy As menu).

Several structures copy as one text: SMILES, InChI and InChIKey one per line, molfiles as an
SD file (``$$$$`` between records). A molfile copy also offers the ``chemical/x-mdl-molfile``
clipboard format, so a single structure pastes into ChemDraw and other drawing programs as a
drawing. An image copies the first structure as a PNG picture.
"""

from __future__ import annotations

from collections.abc import Sequence

from PySide6.QtCore import QMimeData
from PySide6.QtGui import QGuiApplication, QImage
from rdkit import Chem, rdBase

from chemsuite.apps.table.model.depict import render_png
from chemsuite.apps.table.model.structure_input import molblock_of
from chemsuite.core.mols import as_drawn, smiles_of

#: (key, menu title) in menu order
FORMATS = (
    ("molfile", "Molfile"),
    ("smiles", "SMILES"),
    ("inchi", "InChI"),
    ("inchikey", "InChIKey"),
    ("image", "Image"),
)
IMAGE_SIZE = (600, 450)


def structure_text(mol: Chem.Mol, fmt: str) -> str:
    """*mol* written as *fmt* ("" when RDKit cannot write it in that format)."""
    with rdBase.BlockLogs():
        if fmt == "molfile":
            return molblock_of(mol)
        if fmt == "smiles":
            return smiles_of(mol)
        if fmt == "inchi":
            return Chem.MolToInchi(as_drawn(mol)) or ""
        if fmt == "inchikey":
            return Chem.MolToInchiKey(as_drawn(mol)) or ""
    raise ValueError(f"unknown text format {fmt!r}")


def copy_structures(mols: Sequence[Chem.Mol | None], fmt: str) -> str:
    """Put *mols* on the clipboard as *fmt*; returns a status message."""
    mols = [m for m in mols if m is not None]
    title = dict(FORMATS)[fmt]
    if not mols:
        return "No valid structure to copy"
    if fmt == "image":
        image = QImage.fromData(render_png(mols[0], *IMAGE_SIZE), "PNG")
        QGuiApplication.clipboard().setImage(image)
        return "Copied structure as an image"
    texts = [structure_text(m, fmt) for m in mols]
    missing = sum(1 for t in texts if not t)
    texts = [t for t in texts if t]
    if not texts:
        return f"RDKit could not write this structure as {title}"
    mime = QMimeData()
    if fmt == "molfile":
        records = [t if t.endswith("\n") else t + "\n" for t in texts]
        mime.setText("$$$$\n".join(records) + ("$$$$\n" if len(records) > 1 else ""))
        if len(records) == 1:
            mime.setData("chemical/x-mdl-molfile", records[0].encode())
    else:
        mime.setText("\n".join(texts))
    QGuiApplication.clipboard().setMimeData(mime)
    what = "structure" if len(texts) == 1 else f"{len(texts)} structures"
    skipped = f"; {missing} could not be written" if missing else ""
    return f"Copied {what} as {title}{skipped}"


#: Copy As formats for reaction cells: (key, menu title) in menu order
REACTION_FORMATS = (
    ("rxn", "RXN File"),
    ("reaction-smiles", "Reaction SMILES"),
    ("image", "Image"),
)
REACTION_IMAGE_SIZE = (900, 300)


def copy_reactions(reactions: Sequence[object | None], fmt: str) -> str:
    """Put reactions on the clipboard as *fmt*; returns a status message.

    Reaction SMILES copy one per line. An RXN file copies the first reaction as text and as the
    ``chemical/x-mdl-rxnfile`` clipboard format (ChemDraw, Marvin and Ketcher paste it as a
    drawing); several reactions copy as an RD file's text. An image copies the first.
    """
    from chemsuite.apps.table.model.depict import render_reaction_png
    from chemsuite.chem.io.rdf import rxn_blocks
    from chemsuite.core.reactions import reaction_smiles, reaction_to_blob

    rxns = [r for r in reactions if r is not None]
    title = dict(REACTION_FORMATS)[fmt]
    if not rxns:
        return "No valid reaction to copy"
    what = "reaction" if len(rxns) == 1 else f"{len(rxns)} reactions"
    if fmt == "image":
        png = render_reaction_png(rxns[0], *REACTION_IMAGE_SIZE)
        if png is None:
            return "RDKit could not draw this reaction"
        QGuiApplication.clipboard().setImage(QImage.fromData(png, "PNG"))
        return "Copied reaction as an image"
    mime = QMimeData()
    if fmt == "rxn":
        blobs = [reaction_to_blob(r) for r in rxns]  # type: ignore[arg-type]
        blocks = rxn_blocks((blobs, [""] * len(blobs)))
        if len(blocks) == 1:
            mime.setText(blocks[0] + "\n")
            mime.setData("chemical/x-mdl-rxnfile", (blocks[0] + "\n").encode())
        else:
            mime.setText("$RDFILE 1\n" + "".join(f"$RFMT\n{b}\n" for b in blocks))
    else:
        texts = [reaction_smiles(r) for r in rxns]  # type: ignore[arg-type]
        mime.setText("\n".join(t for t in texts if t))
    QGuiApplication.clipboard().setMimeData(mime)
    return f"Copied {what} as {title}"
