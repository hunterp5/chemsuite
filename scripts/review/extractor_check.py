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

"""Whether extractor's own recognizers give what the originals gave (docs/extractor/m2-review.md).

The originals' readings were recorded by ``ocsr_bench.py`` and ``ocsr_onnx.py`` in their own
interpreters; this runs the application's code on the same files, from ``samples/ocsr``::

    python scripts/review/extractor_check.py read [--part K/N]
    python scripts/review/extractor_check.py cut [--part K/N] <article>...
    python scripts/review/extractor_check.py marks
    python scripts/review/extractor_check.py whole [--part 0/8] <pdf or zip>...
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
from PIL import Image
from rdkit import Chem, rdBase

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from ocsr_bench import DATA, OUT, read_rows, sample

from chemsuite.apps.extractor.recognize.models import Networks

NETWORKS = Networks(DATA / "onnx", 4)


def picture_of(path: Path) -> np.ndarray:
    return np.asarray(Image.open(path).convert("RGB"))


def shared(rows: list, part: str) -> list:
    share, of = (int(v) for v in part.split("/"))
    return rows[share::of]


def unnumbered(smiles: str) -> str:
    """The original loses the numbers of some R-groups; ours keeps them."""
    plain = re.sub(r"\[\d+\*(:0)?\]", "*", smiles)
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(plain)
    return Chem.MolToSmiles(mol) if mol is not None else plain


def read(part: str) -> None:
    from chemsuite.apps.extractor.recognize.read import Reader

    reader = Reader(NETWORKS)
    known = {(r["set"], r["id"]): r["smiles"] for r in read_rows(OUT / "molscribe.jsonl")}
    todo = [(Path(r["image"]), known[r["set"], r["id"]]) for r in sample()]
    for folder in sorted((OUT / "crops").iterdir()):
        todo += [(folder / r["id"], r["smiles"]) for r in read_rows(folder / "molscribe.jsonl")]
    folder = OUT / "patent_sample"
    todo += [(folder / r["id"], r["smiles"]) for r in read_rows(folder / "molscribe.jsonl")]
    todo = shared(todo, part)
    same, start = 0, time.perf_counter()
    for path, expected in todo:
        found = reader.read(picture_of(path)).smiles or "<invalid>"
        alike = found == expected or unnumbered(found) == unnumbered(expected)
        same += alike
        if not alike:
            print(f"differs {path.parent.name}/{path.name}\n   {expected}\n   {found}", flush=True)
    spent = (time.perf_counter() - start) / max(1, len(todo))
    print(f"read: {same} of {len(todo)} the same, {spent:.2f} s each")


def overlap(one, other) -> float:
    top, end = np.maximum(one[:2], other[:2]), np.minimum(one[2:], other[2:])
    both = float(np.prod(np.clip(end - top, 0, None)))
    one, other = (float(np.prod(np.subtract(b[2:], b[:2]))) for b in (one, other))
    return both / (one + other - both)


def cut(names: list[str], part: str) -> None:
    """Every page's cut-outs beside the original's: their boxes, and their pixels where the
    boxes are the same."""
    from chemsuite.apps.extractor.pages.pdf import Pdf
    from chemsuite.apps.extractor.recognize.cutout import cut_out
    from chemsuite.apps.extractor.recognize.detect import Detector, Region

    detector = None
    folders = sorted((OUT / "crops").iterdir())
    pages = []
    for folder in folders:
        if names and folder.name not in names:
            continue
        known = json.loads((folder / "crops.json").read_text())["crops"]
        with Pdf((DATA / "journals" / f"{folder.name}.pdf").read_bytes()) as pdf:
            pages += [(folder, p, [c for c in known if c["page"] == p + 1])
                      for p in range(pdf.pages)]  # fmt: skip
    totals = np.zeros(4, int)
    spent = np.zeros(2)
    for folder, page, known in shared(pages, part):
        with Pdf((DATA / "journals" / f"{folder.name}.pdf").read_bytes()) as pdf:
            picture = pdf.picture(page)
        start = time.perf_counter()
        kept = folder / f"regions_{page}.npz"  # searching is slow and seldom what changed
        if not kept.exists():
            detector = detector or Detector(NETWORKS)
            made = detector.find(picture)
            held = {f"{i}": region.inside for i, region in enumerate(made)}
            np.savez_compressed(kept, boxes=np.array([r.box for r in made]).reshape(-1, 4), **held)
        with np.load(kept, allow_pickle=False) as held:
            regions = [Region(tuple(int(v) for v in box), held[f"{i}"])
                       for i, box in enumerate(held["boxes"])]  # fmt: skip
        middle = time.perf_counter()
        found = cut_out(picture, regions)
        spent += middle - start, time.perf_counter() - middle
        close = same = 0
        for one in known:
            best = max(found, key=lambda f, one=one: overlap(f.box, one["box"]), default=None)
            share = overlap(best.box, one["box"]) if best else 0.0
            close += share >= 0.9
            if share >= 0.9 and best.box == tuple(one["box"]):
                theirs = picture_of(folder / one["crop"])
                same += float((theirs != best.picture).any(axis=2).mean()) < 0.001
            if share < 0.9:
                print(f"  {folder.name} {one['crop']}: {share:.2f}", flush=True)
        if len(found) != len(known):
            print(f"  {folder.name} page {page + 1}: {len(known)} -> {len(found)}", flush=True)
        totals += len(known), len(found), close, same
    count = max(1, len(shared(pages, part)))
    print(f"cut: {totals[0]} known, {totals[1]} found, {totals[2]} at 0.9, {totals[3]} the same; "
          f"{spent[0] / count:.1f} s a page to find, {spent[1] / count:.1f} to cut")  # fmt: skip


def marks(target: str) -> None:
    """The marks on the held-out pictures against the labels made by eye, and a sheet of what
    each marked drawing becomes: the drawing with the marks and open ends on it."""
    from chemsuite.apps.extractor.recognize.marks import Marks, opened
    from chemsuite.apps.extractor.recognize.read import Reading

    looking = Marks(NETWORKS)
    held = [(OUT / "crops" / row["file"], row["mark"]) for row in
            json.loads((OUT / "attachment_labels.json").read_text()) if row["heldout"]]  # fmt: skip
    held += [(OUT / "patent_marks" / row["file"], row["mark"]) for row in
             json.loads((OUT / "patent_mark_labels.json").read_text())]  # fmt: skip
    known: dict[Path, dict] = {}
    for folder in {path.parent for path, _ in held}:
        known |= {folder / Path(r["id"]).with_suffix(".png").name: r
                  for r in read_rows(folder / "onnx.jsonl")}  # fmt: skip
    counts = np.zeros((2, 2), int)
    shown, unopened = [], 0
    for path, marked in held:
        row, picture = known[path], picture_of(path)
        reading = Reading(tuple(row["labels"]), tuple(map(tuple, row["coords"])),
                          tuple(map(tuple, row["bonds"])), row["smiles"], 0.0)  # fmt: skip
        spots = looking.find(picture, reading)
        counts[int(marked), int(bool(spots))] += 1
        after = opened(reading, spots, picture.shape[1] / picture.shape[0])
        if spots:
            unopened += after is reading
            shown.append((path, picture, spots, reading, after))
    print(f"marks: {counts[1, 1]} of {counts[1].sum()} found, "
          f"{counts[0, 1]} of {counts[0].sum()} false; {unopened} not opened")  # fmt: skip
    _sheet(shown, Path(target))


def _sheet(shown: list, target: Path) -> None:
    """Drawings with their marks (circles) and open ends (squares), one of each distinct result."""
    from PIL import ImageDraw

    from chemsuite.apps.extractor.recognize.pictures import inked
    from chemsuite.apps.extractor.recognize.read import MARGIN

    once = {after.smiles: (path, picture, spots, after)
            for path, picture, spots, _before, after in reversed(shown)}  # fmt: skip
    wide, high, across = 300, 230, 6
    rows = -(-len(once) // across)
    sheet = Image.new("RGB", (wide * across, high * rows), "white")
    draw = ImageDraw.Draw(sheet)
    for number, (smiles, (path, picture, spots, after)) in enumerate(once.items()):
        left, top = number % across * wide, number // across * high
        small = Image.fromarray(picture)
        small.thumbnail((wide - 16, high - 40))
        scale = small.width / picture.shape[1]
        sheet.paste(small, (left + 8, top + 8))
        box = inked(picture)
        size = (box[3] - box[1] + 2 * MARGIN, box[2] - box[0] + 2 * MARGIN)

        def at(place, corner=(box[1] - MARGIN, box[0] - MARGIN), size=size, scale=scale,
               left=left, top=top):  # fmt: skip
            x, y = ((p * s + c) * scale for p, s, c in zip(place, size, corner, strict=True))
            return left + 8 + x, top + 8 + y

        for spot in spots:
            x, y = at(spot)
            draw.ellipse((x - 7, y - 7, x + 7, y + 7), outline="red", width=2)
        for label, place in zip(after.labels, after.places, strict=True):
            if label == "*":
                x, y = at(place)
                draw.rectangle((x - 4, y - 4, x + 4, y + 4), outline="blue", width=2)
        draw.text((left + 6, top + high - 28), path.name[-26:], fill="gray")
        draw.text((left + 6, top + high - 15), smiles[:48], fill="black")
        draw.rectangle((left, top, left + wide - 1, top + high - 1), outline="lightgray")
    sheet.save(target)
    print(f"{len(once)} distinct drawings on {target}")


def whole(paths: list[str], part: str) -> None:
    """Documents from end to end, as the application does it. --part takes a share of the pages
    or drawings. For a patent, how often its own file and the reading agree."""
    from chemsuite.apps.extractor.pages import source as sources
    from chemsuite.apps.extractor.pages.patent import Patent
    from chemsuite.apps.extractor.pages.pdf import Pdf
    from chemsuite.apps.extractor.recognize.extract import extract
    from chemsuite.apps.extractor.recognize.found import Findings
    from chemsuite.apps.extractor.recognize.graph import agree

    for path in map(Path, paths):
        source = sources.read(path)
        if source.kind == sources.PDF:
            with Pdf(source.data) as pdf:
                places = pdf.pages
        else:
            places = len(Patent(source.data).drawings)
        mine = set(shared(list(range(places)), part))
        start = time.perf_counter()
        others = Findings((), frozenset(set(range(places)) - mine))  # taken as searched
        found = extract(source, NETWORKS, others).structures
        spent = time.perf_counter() - start
        filed = [one for one in found if one.filed]
        same = 0
        for one in filed:
            if agree(one.filed, one.reading.smiles):
                same += 1
            else:
                print(f"  {one.place + 1}\n    filed {one.filed}\n    read  {one.reading.smiles}")
        if not filed:
            for one in found:
                print(f"  {one.place + 1} marks {one.marks} {one.reading.smiles}")
        print(f"{path.name}: {len(found)} structures in {len(mine)} of {places} places, "
              f"{sum(one.marks > 0 for one in found)} marked; {same} of {len(filed)} agree; "
              f"{spent:.0f} s", flush=True)  # fmt: skip


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("step", choices=("read", "cut", "marks", "whole"))
    parser.add_argument("paths", nargs="*")
    parser.add_argument("--part", default="0/1")
    args = parser.parse_intermixed_args()
    if args.step == "read":
        read(args.part)
    elif args.step == "cut":
        cut(args.paths, args.part)
    elif args.step == "marks":
        marks(args.paths[0] if args.paths else "marks.png")
    elif args.step == "whole":
        whole(args.paths, args.part)


if __name__ == "__main__":
    main()
