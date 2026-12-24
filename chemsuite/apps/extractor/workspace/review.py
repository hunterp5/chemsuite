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

"""What a person made of each structure, and what they should look at first."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from enum import Enum
from functools import lru_cache

from rdkit import Chem, rdBase

from chemsuite.apps.extractor.compounds.join import RowKey
from chemsuite.apps.extractor.compounds.links import CellKey
from chemsuite.apps.extractor.pages.source import Source
from chemsuite.apps.extractor.recognize.found import Box, Findings, Structure
from chemsuite.apps.extractor.recognize.graph import agree
from chemsuite.apps.extractor.recognize.redraw import shape_of, sketch_of
from chemsuite.chem.sketch import convert
from chemsuite.chem.sketch.model import Sketch

#: under this about half of the readings are wrong; over it, one in eleven
SURE = 0.8
#: under this, a reading with little in it is of no structure at all
DOUBTFUL = 0.6
#: and one read with this has next to nothing to do with its picture
HOPELESS = 0.01


class State(Enum):
    UNREVIEWED = "unreviewed"
    ACCEPTED = "accepted"
    REJECTED = "rejected"


class Flag(Enum):
    """Why to look at a structure, the worst first."""

    ATTACHMENT = "Attachment point"
    DISAGREES = "Unlike the patent’s file"
    NO_MOLECULE = "Not a molecule"
    SEVERAL = "Several molecules"
    UNSURE = "Low confidence"
    JUNK = "Perhaps not a structure"


WORST_FIRST = {flag: place for place, flag in enumerate(Flag)}


@dataclass(frozen=True)
class Review:
    state: State = State.UNREVIEWED
    #: what it was changed to, never edited in place; None: it is as it was read
    drawing: Sketch | None = None
    #: the compound it was said to be, "" for none; None: as the document has it
    label: str | None = None


UNTOUCHED = Review()
#: which structure a review is of: searching on does not move it
Key = tuple[int, Box]


def key_of(one: Structure) -> Key:
    return one.place, one.box


@dataclass(frozen=True)
class Settled:
    """A review of a joined compound, which holds while it is this structure."""

    state: State
    smiles: str


@dataclass(frozen=True)
class Contents:
    """All that a document holds, at one moment."""

    source: Source | None = None
    findings: Findings = Findings()
    reviews: Mapping[Key, Review] = field(default_factory=dict)
    #: what the tables' cells were corrected to
    texts: Mapping[CellKey, str] = field(default_factory=dict)
    #: the joined compounds that were reviewed
    settled: Mapping[RowKey, Settled] = field(default_factory=dict)


def drawing_of(one: Structure, review: Review) -> Sketch:
    """The structure as it stands, in a drawing of its own to edit."""
    if review.drawing is not None:
        return review.drawing.copy()
    return Sketch() if one.reading is None else sketch_of(one.reading, shape_of(one))


def smiles_of(drawing: Sketch) -> str:
    """ "" when the drawing is empty or no molecule."""
    try:
        return convert.to_smiles(drawing)
    except convert.SketchError:
        return ""


def flags_of(one: Structure, review: Review) -> tuple[Flag, ...]:
    edited = review.drawing is not None
    if one.reading is None and not edited:
        return ()
    smiles = smiles_of(review.drawing) if edited else one.reading.smiles
    raised = []
    if one.marks:
        raised.append(Flag.ATTACHMENT)
    if one.filed and not _agree(one.filed, smiles):
        raised.append(Flag.DISAGREES)
    if not _is_molecule(smiles):
        raised.append(Flag.NO_MOLECULE)
    if "." in smiles and not one.filed:
        raised.append(Flag.SEVERAL)
    if not edited and one.reading.confidence < SURE:
        raised.append(Flag.UNSURE)
        if _is_junk(one):
            raised.append(Flag.JUNK)
    return tuple(raised)


def _is_junk(one: Structure) -> bool:
    """A curve, a protein's ribbon or lettering: read as loose atoms, or as bare carbons, or as
    nothing that makes sense."""
    if one.marks or one.filed or one.reading.confidence >= DOUBTFUL:
        return False
    bare = not one.reading.bonds or set(one.reading.labels) == {"C"}
    return bare or one.reading.confidence < HOPELESS


@lru_cache(maxsize=20_000)
def _agree(one: str, other: str) -> bool:
    return agree(one, other)


@lru_cache(maxsize=20_000)
def _is_molecule(smiles: str) -> bool:
    with rdBase.BlockLogs():
        return bool(smiles) and Chem.MolFromSmiles(smiles) is not None
