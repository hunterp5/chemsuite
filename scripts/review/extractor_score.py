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
"""How much of a document extractor gets right by itself (docs/EXTRACTOR_TRUST_PLAN.md, T0).

What is scored is a record: a compound's number, its structure and each value the tables give it.
The answers are typed from the page, in ``docs/extractor/benchmark/answers``, and never corrected
from extractor's own output. Nothing is reviewed first: what is compared is what Export… would
write with everything that is not rejected.

    python scripts/review/extractor_score.py read [<document>...]
    python scripts/review/extractor_score.py score [--set development] [--wrong] [<document>...]
    python scripts/review/extractor_score.py check [<document>...]

``read`` runs the networks and keeps what they said in ``samples/ocsr/benchmark/networks.sqlite``;
``score`` uses that, and runs them only for a picture they have not seen. ``check`` looks for slips
in the answers themselves.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import re
import sqlite3
import sys
import time
import unicodedata
from collections import defaultdict
from collections.abc import Iterable
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from chemsuite.apps.extractor.compounds.links import same
from chemsuite.apps.extractor.pages import source as sources
from chemsuite.apps.extractor.pages.words import Run
from chemsuite.apps.extractor.recognize import detect, extract, letters, marks, read
from chemsuite.apps.extractor.recognize.graph import smiles_from
from chemsuite.apps.extractor.recognize.models import Networks
from chemsuite.apps.extractor.workspace.export import Exporter
from chemsuite.apps.extractor.workspace.review import Contents

ROOT = Path(__file__).resolve().parents[2]
SAMPLES = ROOT / "samples" / "ocsr"
KEPT = SAMPLES / "benchmark" / "networks.sqlite"
BENCHMARK = ROOT / "docs" / "extractor" / "benchmark"
DOCUMENTS = BENCHMARK / "documents.csv"
ANSWERS = BENCHMARK / "answers"
#: a column that says what a compound is made of, which its structure already says
PART = re.compile(r"(R|X|Y|Z|W|V|Q|L|A|B|n|Ar|HetAr)[\d⁰¹²³⁴⁵⁶⁷⁸⁹a-z'′]{0,3}(\s\(.*\))?$")
#: what the exporter adds to a heading that two tables have
TABLE = re.compile(r"\s\((Table [^()]*|table \d+ on page \d+|untitled table, place \d+)\)$")


# -- what the networks said, kept ----------------------------------------------------------------


class Kept:
    def __init__(self, path: Path) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        self._db = sqlite3.connect(path)
        self._db.execute("CREATE TABLE IF NOT EXISTS said (key TEXT PRIMARY KEY, what BLOB)")
        self.made = 0

    def get(self, module, picture: np.ndarray, more: str, make) -> bytes:
        """What *make* gives, or gave before for this picture and this source of *module*."""
        digest = hashlib.sha256(Path(module.__file__).read_bytes())
        digest.update(repr(picture.shape).encode() + picture.tobytes() + more.encode())
        key = digest.hexdigest()
        row = self._db.execute("SELECT what FROM said WHERE key = ?", (key,)).fetchone()
        if row is not None:
            return row[0]
        self.made += 1
        what = make()
        with self._db:
            self._db.execute("INSERT INTO said VALUES (?, ?)", (key, what))
        return what


def _patch(kept: Kept) -> None:
    """Put keeping versions of the four networks where the whole job looks for them. Each is opened
    only when it is asked something new."""

    class Lazy:
        real: type

        def __init__(self, networks: Networks) -> None:
            self._networks, self._opened = networks, None

        def _open(self):
            if self._opened is None:
                self._opened = self.real(self._networks)
            return self._opened

    class Detector(Lazy):
        real = detect.Detector

        def find(self, picture):
            def make() -> bytes:
                found = self._open().find(picture)
                held = io.BytesIO()
                inside = {f"{i}": one.inside for i, one in enumerate(found)}
                boxes = np.array([one.box for one in found], int).reshape(-1, 4)
                np.savez_compressed(held, boxes=boxes, **inside)
                return held.getvalue()

            what = io.BytesIO(kept.get(detect, picture, "", make))
            with np.load(what, allow_pickle=False) as held:
                return [detect.Region(tuple(int(v) for v in box), held[f"{i}"])
                        for i, box in enumerate(held["boxes"])]  # fmt: skip

    class Letters(Lazy):
        real = letters.Letters

        def find(self, picture, cancel=None):
            def make() -> bytes:
                return json.dumps([asdict(run) for run in self._open().find(picture)]).encode()

            return [Run(one["text"], tuple(one["box"]), one["note"], one["sure"])
                    for one in json.loads(kept.get(letters, picture, "", make))]  # fmt: skip

    class Reader(Lazy):
        real = read.Reader

        def read(self, picture, cancel=None):
            def make() -> bytes:
                return json.dumps(asdict(self._open().read(picture))).encode()

            one = json.loads(kept.get(read, picture, "", make))
            labels, places = tuple(one["labels"]), tuple(map(tuple, one["places"]))
            bonds = tuple(map(tuple, one["bonds"]))
            shape = picture.shape[1] / picture.shape[0]
            # made anew: the rules for it are in graph.py, not in the network
            smiles = smiles_from(list(labels), list(places), list(bonds), shape) if labels else ""
            return read.Reading(labels, places, bonds, smiles, one["confidence"])

    class Marks(Lazy):
        real = marks.Marks

        def find(self, picture, reading):
            def make() -> bytes:
                return json.dumps(self._open().find(picture, reading)).encode()

            seen = repr((reading.labels, reading.places, reading.bonds))
            return [tuple(spot) for spot in json.loads(kept.get(marks, picture, seen, make))]

    extract.Detector, extract.Letters = Detector, Letters
    extract.Reader, extract.Marks = Reader, Marks


# -- the documents and their answers -------------------------------------------------------------


@dataclass(frozen=True)
class Document:
    id: str
    set: str
    kind: str
    file: str


@dataclass
class Record:
    """A compound: from the answers, or as extractor would export it."""

    label: str
    smiles: str
    #: what is said under each heading, as it is compared
    values: dict[str, str] = field(default_factory=dict)
    #: extractor said to look at it, or could not say which compound it is
    flagged: bool = False
    #: an answer whose stereochemistry was not typed (``~``): it is scored flat
    flat: bool = False
    notes: str = ""


def documents(wanted: list[str], which: str = "") -> list[Document]:
    with DOCUMENTS.open(encoding="utf-8", newline="") as handle:
        rows = [Document(r["document"], r["set"], r["kind"], r["file"])
                for r in csv.DictReader(handle)]  # fmt: skip
    return [d for d in rows if (not wanted or d.id in wanted) and (not which or d.set == which)]


def plain(texts: Iterable[str]) -> str:
    """What a cell says, however it is printed: a cell of two lines is one value or two, and
    raised and lowered digits, kinds of dash and spaces do not count."""
    pieces = []
    for text in texts:
        text = unicodedata.normalize("NFKC", text).replace("μ", "u").replace("µ", "u")
        pieces += re.sub(r"[\u2010-\u2015\u2212]", "-", text).casefold().split()
    return " ".join(sorted(piece for piece in pieces if piece != ";"))


def heading(text: str) -> str:
    """Its words in any order: a heading of two levels can be put in a line in two ways. The
    footnote letter a heading is printed with is left on; `as_known` is what takes it off.

    Letters and digits are counted apart, so that a unit printed against its power reads the same
    as one printed with a space: ×10⁻⁶cm/s and ×10⁻⁶ cm/s are the one heading. Nothing is dropped
    for being short, because the digit is often the whole of the difference between two columns
    (SIK1, SIK2, SIK3)."""
    text = unicodedata.normalize("NFKC", TABLE.sub("", text)).replace("μ", "u").replace("µ", "u")
    return " ".join(sorted(re.findall(r"[^\W\d_]+|\d+|%", text.casefold())))


def _variants(head: str) -> set[str]:
    """The heading, and the same with its footnote letter taken off, in either way the letter is
    printed: stuck to the last word (inhibition, inhibitionb) or standing alone after a bracket,
    ``IC50 PDE5 (uM)c``. Neither can be told from the heading's own letters, so every form is kept
    and two headings are the same when any of their forms meet."""
    words = head.split()
    found = {head}
    for i, word in enumerate(words):
        rest = words[:i] + words[i + 1 :]
        if len(word) > 3 and word[-1].isalpha() and word[-2].isalpha():
            found.add(" ".join(sorted([*rest, word[:-1]])))
        elif len(word) == 1 and word.isalpha():
            found.add(" ".join(sorted(rest)))
    return found


def as_known(head: str, known: dict[str, set[str]]) -> str:
    """*head* under the name the answers give it, where the two differ by a footnote letter only.
    The answers are typed without the letter and the page prints it, so a heading read right would
    otherwise count as a value that differs. Where taking a letter off would make *head* two of the
    answers' headings at once, it is left alone rather than guessed at."""
    mine = _variants(head)
    fits = [name for name, theirs in known.items() if mine & theirs]
    return fits[0] if len(fits) == 1 else head


def answers(document: Document) -> dict[str, Record]:
    """One row a value; the structure is on the compound's first row."""
    found: dict[str, Record] = {}
    with (ANSWERS / f"{document.id}.csv").open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            one = found.setdefault(same(row["compound"]), Record(row["compound"], ""))
            if not one.smiles and row["smiles"]:
                one.flat = row["smiles"].startswith("~")
                one.smiles = row["smiles"].lstrip("~")
            if row["value"]:
                head = heading(row["heading"])
                one.values[head] = plain([one.values.get(head, ""), row["value"]])
    return found


def exported(document: Document) -> list[Record]:
    source = sources.read(SAMPLES / document.file)
    contents = Contents(source, extract.extract(source, Networks(SAMPLES / "onnx", 4)))
    sheet = Exporter(contents).sheet(contents, accepted=False)
    notes = sheet.columns.index("Notes")
    records = []
    for one, row in zip(sheet.compounds, sheet.rows, strict=True):
        values = {heading(sheet.columns[i]): plain(row[i].split("; "))
                  for i in sorted(sheet.data)
                  if not PART.match(sheet.columns[i]) and row[i]}  # fmt: skip
        flagged = bool(row[notes]) or not one.label
        records.append(Record(one.label, one.smiles, values, flagged, row[notes]))
    return records


# -- the score -----------------------------------------------------------------------------------


def key(smiles: str, stereo: bool) -> str:
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles)
    return Chem.MolToSmiles(mol, isomericSmiles=stereo) if mol is not None else f"?{smiles}"


@dataclass
class Score:
    known: int = 0
    given: int = 0
    right: int = 0
    exact: int = 0  # right, and its stereochemistry too
    turnable: int = 0  # known compounds whose stereochemistry was typed
    silent: int = 0
    silent_exact: int = 0  # counting wrong stereochemistry as an error
    structures: int = 0  # known compounds whose structure came out, whatever their values
    values: int = 0
    values_right: int = 0

    def __add__(self, other: Score) -> Score:
        mine, theirs = asdict(self), asdict(other)
        return Score(**{name: mine[name] + theirs[name] for name in mine})


def compare(known: dict[str, Record], given: list[Record]) -> tuple[Score, list[str]]:
    score = Score(known=len(known), given=len(given))
    said, settled, drawn, exactly = [], set(), set(), set()
    values: dict[str, dict[str, str]] = defaultdict(dict)
    heads = {head: _variants(head) for one in known.values() for head in one.values}
    for one in given:
        one.values = {as_known(head, heads): text for head, text in one.values.items()}
        name = same(one.label)
        true = known.get(name) if name else None
        if true is not None:
            values[name].update(one.values)
        shaped = true is not None and key(true.smiles, False) == key(one.smiles, False)
        turned = shaped and key(true.smiles, True) == key(one.smiles, True)
        right = shaped and true.values == one.values
        if shaped:
            drawn.add(name)
        # the same compound twice under one number is right once
        right = right and name not in settled
        if right:
            settled.add(name)
        score.right += right
        exact = right and turned and not true.flat
        if exact:
            exactly.add(name)
        score.exact += exact
        score.silent += not right and not one.flagged
        flat_right = right and true is not None and true.flat
        score.silent_exact += not (exact or flat_right) and not one.flagged
        if not (exact or flat_right):
            why = "stereo" if right else "no such compound" if true is None else (
                "twice" if name in settled and shaped else
                "values" if shaped else "structure")  # fmt: skip
            sign = one.notes or "no number" if one.flagged else "SILENT"
            said.append(f"  {one.label or '-':12} {why:17} {sign}\n      given {one.smiles}")
            if true is not None and why in ("stereo", "structure"):
                said.append(f"      true  {true.smiles}")
            if why == "values":
                for head in sorted(set(true.values) | set(one.values)):
                    if true.values.get(head) != one.values.get(head):
                        said.append(f"      {head}: {one.values.get(head, '-')!r} "
                                    f"for {true.values.get(head, '-')!r}")  # fmt: skip
    missed = [r.label for name, r in known.items() if name not in {same(g.label) for g in given}]
    if missed:
        said.append(f"  not found: {', '.join(missed)}")
    score.structures = len(drawn)
    score.turnable = sum(not r.flat for r in known.values())
    score.values = sum(len(r.values) for r in known.values())
    score.values_right = sum(sum(values[name].get(head) == text for head, text in r.values.items())
                             for name, r in known.items())  # fmt: skip
    return score, said


def share(part: int, whole: int) -> str:
    return f"{part}/{whole} ({100 * part / whole:.0f}%)" if whole else "-"


def line(name: str, s: Score) -> str:
    return " | ".join((name, share(s.right, s.known), share(s.right, s.given),
                       share(s.silent, s.given), share(s.exact, s.turnable),
                       share(s.silent_exact, s.given), share(s.structures, s.known),
                       share(s.values_right, s.values)))  # fmt: skip


def score(chosen: list[Document], wrong: bool) -> None:
    print("document | recall | precision | silent errors | recall with stereo | "
          "silent with stereo | structures found | values found")  # fmt: skip
    totals: dict[tuple[str, str], Score] = defaultdict(Score)
    for document in chosen:
        if not (ANSWERS / f"{document.id}.csv").exists():
            print(f"{document.id} | no answers yet")
            continue
        found, said = compare(answers(document), exported(document))
        totals[document.set, document.kind] += found
        print(line(document.id, found), flush=True)
        if wrong:
            print("\n".join(said), flush=True)
    for (which, kind), total in totals.items():
        print(line(f"**{which}, {kind}s**", total))


def check(chosen: list[Document]) -> None:
    """Slips in the answers: what is no molecule, and a compound with two structures."""
    for document in chosen:
        path = ANSWERS / f"{document.id}.csv"
        if not path.exists():
            continue
        shapes: dict[str, str] = {}
        with path.open(encoding="utf-8", newline="") as handle:
            for number, row in enumerate(csv.DictReader(handle), 2):
                name = same(row["compound"])
                if row["smiles"]:
                    with rdBase.BlockLogs():
                        good = Chem.MolFromSmiles(row["smiles"].lstrip("~")) is not None
                    if not good:
                        print(f"{path.name}:{number}: no molecule: {row['smiles']}")
                    if shapes.setdefault(name, row["smiles"]) != row["smiles"]:
                        print(f"{path.name}:{number}: {row['compound']} has two structures")
                elif name not in shapes:
                    print(f"{path.name}:{number}: {row['compound']} has no structure")
        found = answers(document)
        print(f"{document.id}: {len(found)} compounds, "
              f"{sum(len(one.values) for one in found.values())} values")  # fmt: skip


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("step", choices=("read", "score", "check"))
    parser.add_argument("documents", nargs="*")
    parser.add_argument("--set", default="", choices=("", "development", "held-out"))
    parser.add_argument("--wrong", action="store_true", help="print every record that is not right")
    args = parser.parse_args()
    chosen = documents(args.documents, args.set)
    kept = Kept(KEPT)
    _patch(kept)
    if args.step == "check":
        check(chosen)
    elif args.step == "score":
        score(chosen, args.wrong)
    else:
        for document in chosen:
            start, before = time.perf_counter(), kept.made
            found = exported(document)
            print(f"{document.id}: {len(found)} records, {kept.made - before} pictures read, "
                  f"{time.perf_counter() - start:.0f} s", flush=True)  # fmt: skip


if __name__ == "__main__":
    main()
