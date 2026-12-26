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
"""A drawing as a file (the Sketcher's File ▸ Open… and Save…): a molfile, SD file or SMILES
for a structure, an RXN file or reaction SMILES for a reaction, and ChemDraw's CDXML and CDX
for either."""

from __future__ import annotations

from pathlib import Path

from chemsuite.chem.sketch import chemdraw, convert, losses, reaction, style
from chemsuite.chem.sketch.model import Sketch

#: file types offered, by suffix (the first is the default)
CHEMDRAW_FILES = {".cdxml": "ChemDraw XML", ".cdx": "ChemDraw"}
STRUCTURE_FILES = {
    ".mol": "MDL Molfile", ".sdf": "SD File", ".smi": "SMILES", **CHEMDRAW_FILES,
}  # fmt: skip
REACTION_FILES = {".rxn": "MDL RXN File", ".smi": "Reaction SMILES", **CHEMDRAW_FILES}
#: what Open… reads
OPEN_SUFFIXES = (".cdxml", ".cdx", ".mol", ".sdf", ".rxn", ".smi")
MAX_BYTES = 50_000_000  # a drawing is far smaller; a mistaken SD file can be gigabytes


def is_reaction(sketch: Sketch) -> bool:
    return bool(sketch.is_reaction or sketch.pluses)


def file_types(sketch: Sketch) -> dict[str, str]:
    """The file types this drawing can be saved as, by suffix."""
    if not sketch.atoms:
        return CHEMDRAW_FILES
    return REACTION_FILES if is_reaction(sketch) else STRUCTURE_FILES


def file_data(sketch: Sketch, suffix: str) -> tuple[bytes, list[str]]:
    """The drawing as a *suffix* file, and what that file cannot hold. Raises as
    :func:`file_text` does."""
    suffix = suffix.lower()
    if suffix not in CHEMDRAW_FILES:
        return file_text(sketch, suffix).encode("utf-8"), style.lost(sketch)
    written = chemdraw.write(sketch)
    data = written.cdx() if suffix == ".cdx" else written.cdxml().encode("utf-8")
    return data, written.lost


def read_file(path: str | Path) -> chemdraw.Read:
    """The drawing in a file, and what it had that is not in the drawing. Raises ``ValueError``
    (ChemDrawError and SketchError are) or ``OSError``."""
    path = Path(path)
    if path.stat().st_size > MAX_BYTES:
        raise ValueError("The file is too large to be one drawing.")
    data = path.read_bytes()
    if path.suffix.lower() in CHEMDRAW_FILES or chemdraw.is_chemdraw(data):
        found = chemdraw.read(data)
    else:
        found = _read_text(data.decode("utf-8-sig", "replace"), path.suffix.lower())
    if found.sketch.is_empty():
        raise ValueError("The file has no structure in it.")
    return found


def _read_text(text: str, suffix: str) -> chemdraw.Read:
    """The first structure or reaction of a text file."""
    text = text.replace("\r\n", "\n")
    if suffix == ".smi":
        records = [line for line in text.splitlines() if line.strip()]
        words = records[0].split() if records else []
        # a name may follow the SMILES; a |...| extension belongs to it
        first = " ".join(words[:2] if words[1:2] and words[1].startswith("|") else words[:1])
    elif suffix == ".rxn":
        records, first = [text], text
    else:
        records = [part for part in text.split("$$$$\n") if part.strip()]
        first = records[0].partition("M  END")[0] + "M  END\n" if records else ""
    sketch = reaction.from_text(first) if reaction.looks_like_reaction(first) else None
    sketch = sketch or (convert.from_text(first) if first.strip() else None)
    if sketch is None:
        raise ValueError("The file has no structure that can be read.")
    lost = losses.of_text(first)
    if len(records) > 1:
        n = len(records) - 1
        lost.append(f"the {n} structures after the first" if n > 1 else "the second structure")
    return chemdraw.Read(sketch, lost)


def file_text(sketch: Sketch, suffix: str) -> str:
    """The drawing as the text of a *suffix* file (one of :func:`file_types`). Raises
    ``ValueError`` for another suffix, and ``SketchError`` or ``ReactionError`` for a drawing
    that cannot be written that way."""
    suffix = suffix.lower()
    if suffix not in file_types(sketch) or suffix in CHEMDRAW_FILES:
        raise ValueError(f"this drawing cannot be saved as {suffix or 'a file with no suffix'}")
    if suffix == ".rxn":
        return reaction.to_rxn_block(sketch)
    if suffix == ".smi":
        if is_reaction(sketch):
            return reaction.to_smiles(sketch) + "\n"
        return convert.to_smiles(sketch) + "\n"
    block = convert.to_molblock(sketch)
    return block + "$$$$\n" if suffix == ".sdf" else block
