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

"""extractor's document: one article or patent, what was found in it, what a person made of that,
and the file it is saved in."""

from __future__ import annotations

from collections.abc import Callable, Iterable
from dataclasses import dataclass, replace
from pathlib import Path

from chemsuite.apps.extractor.compounds.join import Joined, RowKey
from chemsuite.apps.extractor.compounds.links import CellKey
from chemsuite.apps.extractor.pages.source import Source
from chemsuite.apps.extractor.recognize.found import Findings, Structure
from chemsuite.chem.sketch.model import Sketch
from chemsuite.core.held_file import HeldFile
from chemsuite.core.history import Command, History, Op

from .review import UNTOUCHED, Contents, Key, Review, Settled, State, key_of

#: steps of undo: reviewing is one short step after another
STEPS = 2000
_LABELS = {State.ACCEPTED: "Accept", State.REJECTED: "Reject", State.UNREVIEWED: "Clear Review"}


@dataclass(frozen=True)
class SetReview(Op):
    key: Key
    before: Review
    after: Review

    def apply(self, target: Document) -> None:
        target._put(self.key, self.after)

    def inverse(self) -> SetReview:
        return SetReview(self.key, self.after, self.before)

    @property
    def nbytes(self) -> int:
        drawings = (self.before.drawing, self.after.drawing)
        return 200 + sum(400 * len(d.atoms) for d in drawings if d is not None)


@dataclass(frozen=True)
class SetText(Op):
    key: CellKey
    before: str | None  # None: as it was read
    after: str | None

    def apply(self, target: Document) -> None:
        target._put_text(self.key, self.after)

    def inverse(self) -> SetText:
        return SetText(self.key, self.after, self.before)

    @property
    def nbytes(self) -> int:
        return 200


@dataclass(frozen=True)
class SetSettled(Op):
    key: RowKey
    before: Settled | None
    after: Settled | None

    def apply(self, target: Document) -> None:
        target._put_settled(self.key, self.after)

    def inverse(self) -> SetSettled:
        return SetSettled(self.key, self.after, self.before)

    @property
    def nbytes(self) -> int:
        return 300


class Document:
    def __init__(self) -> None:
        self.source: Source | None = None
        self.findings = Findings()
        self.reviews: dict[Key, Review] = {}
        self.texts: dict[CellKey, str] = {}
        self.settled: dict[RowKey, Settled] = {}
        self.history = History(limit=STEPS)
        self._found_more = False  # since it was saved
        self.file = HeldFile()
        #: which document this is: work begun on an earlier one is not applied to it
        self.generation = 0
        self._watchers: list[Callable[[], None]] = []

    @property
    def name(self) -> str:
        if self.file.path is not None:
            return self.file.path.name
        return self.source.name if self.source is not None else "Untitled"

    @property
    def modified(self) -> bool:
        """Whether there is anything the file does not hold."""
        return self._found_more or not self.history.is_clean

    @property
    def contents(self) -> Contents:
        return Contents(self.source, self.findings, self.reviews, self.texts,
                        self.settled)  # fmt: skip

    def watch(self, changed: Callable[[], None]) -> None:
        """Call *changed* when another article takes its place, it is saved, more is found in it,
        or a structure is reviewed."""
        self._watchers.append(changed)

    def unwatch(self, changed: Callable[[], None]) -> None:
        self._watchers.remove(changed)

    def open(self, contents: Contents, path: Path | None) -> None:
        """Put *contents* in place of what is here; *path* is the ``.csxt`` file they came from."""
        self.generation += 1
        self.source, self.findings = contents.source, contents.findings
        self.reviews = dict(contents.reviews)
        self.texts = dict(contents.texts)
        self.settled = dict(contents.settled)
        self.history.clear()
        self.file.settle(path)
        self._found_more = False
        self._changed()

    def found(self, findings: Findings) -> None:
        """More was found; what is reviewed stays so."""
        self.findings = findings
        self._found_more = True
        self._changed()

    def saved(self, path: Path, contents: Contents, checkpoint: object) -> None:
        """*path* now holds *contents*, written at the history's *checkpoint*; more may have been
        found or done meanwhile."""
        self.file.settle(path)
        self.history.mark_clean(checkpoint)
        self._found_more = contents.findings is not self.findings
        self._changed()

    # -- review --------------------------------------------------------------------------------

    def review_of(self, one: Structure) -> Review:
        return self.reviews.get(key_of(one), UNTOUCHED)

    def set_state(self, structures: Iterable[Structure], state: State) -> None:
        self._do(_LABELS[state], [(one, replace(self.review_of(one), state=state))
                                  for one in structures])  # fmt: skip

    def redraw(self, one: Structure, drawing: Sketch, label: str) -> None:
        """Change what *one* is. It has to be reviewed again: what was accepted is another."""
        changed = replace(self.review_of(one), state=State.UNREVIEWED, drawing=drawing)
        self._do(label, [(one, changed)])

    def relabel(self, one: Structure, label: str | None) -> None:
        """Say which compound *one* is; None puts back what the document has."""
        self._do("Change Compound", [(one, replace(self.review_of(one), label=label))])

    def correct(self, key: CellKey, text: str | None) -> None:
        """Change what a table's cell says; None puts back what was read."""
        before = self.texts.get(key)
        if text != before:
            command = Command("Correct Value", [SetText(key, before, text)])
            self.history.push(command)
            self._run(command)

    def settle(self, compounds: Iterable[Joined], state: State) -> None:
        """Review joined compounds."""
        ops: list[Op] = []
        for one in compounds:
            before = self.settled.get(one.key)
            after = None if state is State.UNREVIEWED else Settled(state, one.smiles)
            if after != before:
                ops.append(SetSettled(one.key, before, after))
        if ops:
            command = Command(_LABELS[state], ops)
            self.history.push(command)
            self._run(command)

    def undo(self) -> Key | RowKey | None:
        """Undo the last step; which structure or joined compound it was about."""
        if not self.history.can_undo:
            return None
        return self._run(self.history.take_undo().inverted())

    def redo(self) -> Key | RowKey | None:
        return self._run(self.history.take_redo()) if self.history.can_redo else None

    def _do(self, label: str, wanted: list[tuple[Structure, Review]]) -> None:
        ops: list[Op] = [SetReview(key_of(one), self.review_of(one), review)
                         for one, review in wanted if review != self.review_of(one)]  # fmt: skip
        if ops:
            command = Command(label, ops)
            self.history.push(command)
            self._run(command)

    def _run(self, command: Command) -> Key | RowKey | None:
        self.reviews = dict(self.reviews)  # who holds the last ones keeps them as they were
        self.texts = dict(self.texts)
        self.settled = dict(self.settled)
        for op in command.ops:
            op.apply(self)
        self._changed()
        first = command.ops[0]
        return first.key if isinstance(first, SetReview | SetSettled) else None

    def _put(self, key: Key, review: Review) -> None:
        if review == UNTOUCHED:
            self.reviews.pop(key, None)
        else:
            self.reviews[key] = review

    def _put_text(self, key: CellKey, text: str | None) -> None:
        if text is None:
            self.texts.pop(key, None)
        else:
            self.texts[key] = text

    def _put_settled(self, key: RowKey, settled: Settled | None) -> None:
        if settled is None:
            self.settled.pop(key, None)
        else:
            self.settled[key] = settled

    def _changed(self) -> None:
        for changed in self._watchers:
            changed()

    def close(self) -> None:
        self.generation += 1  # a page still being drawn has no window to go to
        self._watchers.clear()
        self.file.settle(None)
