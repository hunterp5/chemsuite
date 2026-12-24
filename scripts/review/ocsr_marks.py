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
"""Finding attachment points that a recognizer reads as carbon (docs/EXTRACTOR_PLAN.md, M0).

A fragment's open end is drawn as a wavy or hatched line across the bond, or as a dashed bond.
MolScribe makes it a methyl, ethyl or isopropyl group, or worse. Looking for a stroke across the end
of each bond it reports found 68% of them on the development documents, because the reading itself
is bent by the mark. So a small network looks at the picture instead: it says where a mark is, at a
quarter of the picture's resolution, whatever the reading was.

It learns only from drawings made here: RDKit draws a fragment, and this draws the mark. The
journals and patents only judge it; whole documents are held out. ``samples/ocsr/out`` holds the
pictures, MolScribe's atoms (``onnx.jsonl``) and labels made by eye::

    env-molscribe/bin/python scripts/review/ocsr_marks.py draw
    env-molscribe/bin/python scripts/review/ocsr_marks.py train
    env-molscribe/bin/python scripts/review/ocsr_marks.py score [--heldout] [--at 0.7]
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import multiprocessing
import random
import re
import sys
from pathlib import Path

import numpy as np
from PIL import Image, ImageChops, ImageDraw, ImageFilter, ImageFont

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ocsr_bench import DATA, OUT, read_rows

DRAWN = OUT / "marks_drawn.npz"
NET = DATA / "onnx" / "marks.onnx"
#: a bond's length in the pictures the network sees, and the side of a training picture
BOND, SIDE = 24.0, 192
#: the picture's resolution over the answer's
STRIDE = 4
#: larger drawing first, then reduced, as a scan or a rendered page is
OVER = 3
COUNT = 20000
#: what stands beside drawings
WORDS = [
    "12a",
    "R1",
    "X",
    "67%",
    "(S)",
    "IC50",
    "or",
    "and",
    "D",
    "MU87",
    "+O",
    "X",
    "HN",
    "NH",
    "F",
    "H",
    "ATP",
    "Tyr-268",
    "2.6",
    "S152",
]


# -- drawings to learn from ----------------------------------------------------------------------


def molecules() -> list[str]:
    """The molecules of the old patent sets, which no judged document is part of."""
    found = []
    for name in ("USPTO", "CLEF"):
        with open(DATA / "real" / "real" / f"{name}.csv") as handle:
            found += [row["SMILES"] for row in csv.DictReader(handle) if "*" not in row["SMILES"]]
    return found


def fragment(smiles: str, rng: random.Random):
    """A piece of the molecule with each cut bond ending in a bare carbon: ``(mol, cut ends)``."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    cuts = [b.GetIdx() for b in mol.GetBonds()
            if not b.IsInRing() and b.GetBondTypeAsDouble() == 1]  # fmt: skip
    if not cuts:
        return None
    picked = rng.sample(cuts, min(len(cuts), rng.choice((1, 1, 1, 2))))
    broken = Chem.FragmentOnBonds(mol, picked)
    pieces = Chem.GetMolFrags(broken, asMols=True, sanitizeFrags=False)
    piece = Chem.RWMol(rng.choice(pieces))
    ends = [a.GetIdx() for a in piece.GetAtoms() if a.GetAtomicNum() == 0]
    if not ends or not 3 <= piece.GetNumAtoms() <= 22:
        return None
    for end in ends:
        atom = piece.GetAtomWithIdx(end)
        atom.SetIsotope(0)
        atom.SetAtomicNum(6)
        atom.SetNoImplicit(False)
    made = piece.GetMol()
    try:
        Chem.SanitizeMol(made)
    except ValueError:
        return None
    return made, ends


def stroke(canvas, points, color: int, width: float) -> None:
    canvas.line([tuple(p) for p in points], fill=color, width=max(1, round(width)), joint="curve")


def wave(center, way, length: float, high: float, turns: float, kind: str) -> np.ndarray:
    """Points along a wavy, zigzag or hatched line through *center* in the direction *way*."""
    side = np.array([-way[1], way[0]])
    t = np.linspace(-0.5, 0.5, 160)
    phase = t * turns * 2 * math.pi
    lift = np.sin(phase) if kind == "wave" else 2 / math.pi * np.arcsin(np.sin(phase))
    if kind == "arcs":
        lift = 2 * np.abs(np.sin(phase / 2)) - 1
    return center + np.outer(t * length, way) + np.outer(lift * high, side)


def lettering(rng, size: float):
    faces = fonts()
    if not faces:
        return ImageFont.load_default(size)
    return ImageFont.truetype(rng.choice(faces), size)


def dashes(canvas, start, end, color: int, width: float, dash: float, gap: float) -> None:
    way = end - start
    length = float(np.hypot(*way))
    way = way / (length + 1e-9)
    at = 0.0
    while at < length:
        stroke(canvas, (start + way * at, start + way * min(length, at + dash)), color, width)
        at += dash + gap


def fonts() -> list[str]:
    """Faces close to those of journals and patents, whichever this computer has."""
    folder = Path("/System/Library/Fonts/Supplemental")
    names = ("Arial", "Arial Bold", "Times New Roman", "Times New Roman Bold", "Verdana")
    return [str(folder / f"{name}.ttf") for name in names if (folder / f"{name}.ttf").exists()]


def relabel(mol, rng):
    """Some ends and ring atoms carry a letter of a general formula, which is no mark."""
    from rdkit import Chem

    made = Chem.RWMol(mol)
    ends = [a for a in made.GetAtoms() if a.GetDegree() == 1 and a.GetAtomicNum() in (6, 8, 9, 17)]
    rings = [a for a in made.GetAtoms() if a.IsInRing() and a.GetDegree() == 2]
    some = rng.sample(ends, min(len(ends), rng.choice((0, 1, 1, 2))))
    some += rng.sample(rings, min(len(rings), rng.choice((0, 0, 1))))
    for atom in some:
        name = rng.choice(("X", "X", "X", "Y", "Z", "R", "R1", "R2", "Ar", "A", "Het", "W", "Q"))
        atom.SetProp("_displayLabel", re.sub(r"(\d)", r"<sub>\1</sub>", name))
    return made.GetMol()


def hashed(canvas, start, end, color: int, width: float, rng) -> None:
    """A stereo bond as bars across it, narrow or widening, few or many."""
    way = end - start
    long = float(np.hypot(*way))
    way = way / (long + 1e-9)
    side = np.array([-way[1], way[0]])
    first, last = rng.uniform(0.01, 0.1), rng.uniform(0.06, 0.16)
    for at in np.linspace(0.08, 1, rng.randint(4, 9)):
        half = side * long * (first + (last - first) * at)
        middle = start + way * long * at
        stroke(canvas, (middle - half, middle + half), color, width)


def distract(canvas, rng, bond: float, size, color: int, width: float) -> None:
    """Things that stand beside structures and are no attachment point."""
    wide, high = size
    spot = lambda: np.array([rng.uniform(0, wide), rng.uniform(0, high)])  # noqa: E731
    kind = rng.choice(("line", "arrow", "box", "text", "text", "bracket", "curve", "circle",
                       "tube", "plot"))  # fmt: skip
    if kind == "line":
        y = rng.choice((0.02, 0.98)) * high
        stroke(canvas, ((0, y), (wide, y)), color, width * rng.uniform(0.5, 2))
    elif kind == "arrow":
        start = spot()
        way = np.array([math.cos(a := rng.uniform(0, 6.3)), math.sin(a)])
        end = start + way * bond * rng.uniform(1, 4)
        stroke(canvas, (start, end), color, width)
        side = np.array([-way[1], way[0]])
        tip = [end, end - bond * (0.3 * way + 0.12 * side), end - bond * (0.3 * way - 0.12 * side)]
        canvas.polygon([tuple(p) for p in tip], fill=color)
    elif kind == "box":
        a = np.array([wide, high]) * rng.uniform(0.01, 0.2)
        b = np.array([wide, high]) - a
        corners = [a, np.array([b[0], a[1]]), b, np.array([a[0], b[1]]), a]
        for one, other in zip(corners, corners[1:], strict=False):
            dashes(canvas, one, other, color, width, 0.18 * bond, 0.14 * bond)
    elif kind == "text":
        said = rng.choice(WORDS)
        canvas.text(
            tuple(spot()), said, fill=color, font=lettering(rng, bond * rng.uniform(0.35, 0.8))
        )
    elif kind == "tube":  # a model's sticks and ribbons
        line = [spot()]
        for _ in range(rng.randint(2, 5)):
            a = rng.uniform(0, 6.3)
            line.append(
                line[-1] + bond * rng.uniform(0.5, 1.3) * np.array([math.cos(a), math.sin(a)])
            )
        thick = bond * rng.uniform(0.12, 0.4)
        stroke(canvas, line, rng.randint(0, 150), thick)
        stroke(canvas, line, rng.randint(80, 220), thick * 0.4)
    elif kind == "plot":  # a noisy trace
        x = np.linspace(0, wide, 160)
        rise = np.exp(-(((x / wide - rng.random()) / 0.05) ** 2))
        y = rng.uniform(0.2, 0.9) * high - bond * rng.uniform(0, 3) * rise
        y = y + np.array([rng.gauss(0, 0.05) for _ in x]) * bond
        stroke(canvas, np.stack((x, y), 1), color, width * 0.7)
    elif kind == "bracket":
        x = 0.02 * wide
        stroke(canvas, ((x + 0.2 * bond, 2), (x, 2), (x, high - 2), (x + 0.2 * bond, high - 2)),
               color, width)  # fmt: skip
    elif kind == "curve":
        x = np.linspace(0, wide, 80)
        y = rng.uniform(0.1, 0.9) * high + bond * np.cumsum([rng.gauss(0, 0.05) for _ in x])
        stroke(canvas, np.stack((x, y), 1), color, width)
    else:
        middle, r = spot(), bond * rng.uniform(0.3, 1.4)
        canvas.ellipse((*(middle - r), *(middle + r)), outline=color, width=round(width))


def one_drawing(task: tuple[int, str]) -> tuple[np.ndarray, list] | None:  # noqa: C901 - a linear recipe
    """A training picture (dark on white) and where its marks are."""
    seed, smiles = task
    rng = random.Random(seed)
    from rdkit import Chem, RDLogger
    from rdkit.Chem.Draw import rdMolDraw2D

    RDLogger.DisableLog("rdApp.*")
    marked = rng.random() < 0.55
    if marked or rng.random() < 0.5:
        made = fragment(smiles, rng)
        if made is None:
            return None
        mol, ends = made
    else:
        mol, ends = Chem.MolFromSmiles(smiles), []
        if mol is None or mol.GetNumAtoms() > 34:
            return None
    if not marked:
        ends = []
        wavy = [b for b in mol.GetBonds() if not b.IsInRing()]
        if wavy and rng.random() < 0.15:  # an undefined center: a wave along the bond
            rng.choice(wavy).SetBondDir(Chem.BondDir.UNKNOWN)
    if rng.random() < 0.4:
        kept = [mol.GetAtomWithIdx(e) for e in ends]
        for atom in kept:
            atom.SetAtomicNum(14)  # out of the way of the letters
        mol = relabel(mol, rng)
        for end in ends:
            mol.GetAtomWithIdx(end).SetAtomicNum(6)
    bond = BOND * OVER * rng.uniform(0.72, 1.35)
    pen = rng.uniform(0.03, 0.11) * bond
    drawer = rdMolDraw2D.MolDraw2DCairo(-1, -1)
    options = drawer.drawOptions()
    options.useBWAtomPalette()
    options.fixedBondLength = bond
    options.scalingFactor = bond
    options.bondLineWidth = max(1, round(pen))
    options.scaleBondWidth = False
    options.rotate = rng.uniform(0, 360) if rng.random() < 0.5 else rng.choice((0, 60, 90, 180))
    options.multipleBondOffset = rng.uniform(0.12, 0.2)
    options.padding = 0.08
    options.addStereoAnnotation = False
    if fonts():
        options.fontFile = rng.choice(fonts())
    options.fixedFontSize = max(6, round(bond * rng.uniform(0.38, 0.62)))
    try:
        rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    except (ValueError, RuntimeError):
        return None
    places = [drawer.GetDrawCoords(i) for i in range(mol.GetNumAtoms())]
    places = np.array([(p.x, p.y) for p in places])
    drawer.FinishDrawing()
    molecule = Image.open(io.BytesIO(drawer.GetDrawingText())).convert("L")
    edge = round(bond)
    size = (molecule.width + 2 * edge, molecule.height + 2 * edge)
    picture = Image.new("L", size, 255)
    picture.paste(molecule, (edge, edge))
    places = places + edge
    canvas = ImageDraw.Draw(picture)
    if rng.random() < 0.35:  # bare ends drawn as hashed stereo bonds
        bare = [a for a in mol.GetAtoms() if a.GetDegree() == 1 and a.GetAtomicNum() == 6
                and a.GetIdx() not in ends and not a.HasProp("_displayLabel")]  # fmt: skip
        for atom in bare[: rng.choice((1, 1, 2))]:
            joined = atom.GetNeighbors()[0]
            if mol.GetBondBetweenAtoms(atom.GetIdx(), joined.GetIdx()).GetBondTypeAsDouble() != 1:
                continue
            if joined.GetAtomicNum() != 6:
                continue
            a, b = places[joined.GetIdx()], places[atom.GetIdx()]
            stroke(canvas, (a + (b - a) * 0.05, b + (b - a) * 0.1), 255, pen + 0.1 * bond)
            hashed(canvas, a, b, 0, pen * rng.uniform(0.6, 1.1), rng)
    marks: list[np.ndarray] = []
    style = rng.choice(("wave", "wave", "wave", "zigzag", "zigzag", "arcs", "dashed", "dashed"))
    upright = style != "dashed" and rng.random() < 0.35
    long, high = rng.uniform(0.55, 1.7) * bond, rng.uniform(0.035, 0.13) * bond
    turns = long / bond * rng.uniform(2.6, 7.5)
    for end in ends:
        beside = mol.GetAtomWithIdx(end).GetNeighbors()[0].GetIdx()
        way = places[end] - places[beside]
        way = way / (np.hypot(*way) + 1e-9)
        if style == "dashed":
            start = places[beside] + way * (0.32 if mol.GetAtomWithIdx(beside).GetAtomicNum() != 6
                                            else 0.0) * bond  # fmt: skip
            stroke(canvas, (start + way * 0.06 * bond, places[end] + way * 0.1 * bond), 255,
                   pen + 0.12 * bond)  # fmt: skip
            tip = places[end] + way * bond * rng.uniform(-0.1, 0.5)
            dash = rng.uniform(0.09, 0.24) * bond
            dashes(canvas, start, tip, 0, pen, dash, dash * rng.uniform(0.5, 1.1))
            marks.append((start + tip) / 2)
            continue
        across = np.array([-way[1], way[0]])
        turn = rng.gauss(0, 0.12)
        if upright and abs(way[0]) > 0.35:
            across, turn = np.array([0.0, 1.0]), rng.choice((0.0, 0.0, 0.3, -0.3))
        turned = np.array([[math.cos(turn), -math.sin(turn)], [math.sin(turn), math.cos(turn)]])
        spot = places[end] - way * bond * (rng.uniform(0.2, 0.5) if rng.random() < 0.2 else 0.0)
        shift = rng.uniform(-0.12, 0.12) * long
        line = wave(spot + across * shift, turned @ across, long, high, turns, style)
        stroke(canvas, line, 0, pen * rng.uniform(0.7, 1.2))
        marks.append(spot)
    for _ in range(rng.choice((0, 0, 1, 1, 2))):
        distract(canvas, rng, bond, size, 0, pen)
    if rng.random() < 0.12:  # dashes beside a bond: delocalized, or a hydrogen bond far from an end
        some = rng.choice(list(mol.GetBonds()))
        a, b = places[some.GetBeginAtomIdx()], places[some.GetEndAtomIdx()]
        off = np.array([-(b - a)[1], (b - a)[0]]) * 0.17
        if some.IsInRing():
            dashes(canvas, a + off, b + off, 0, pen, 0.12 * bond, 0.1 * bond)
    if rng.random() < 0.12:  # an atom or a bond under a highlight
        spot, r = rng.choice(list(places)), bond * rng.uniform(0.3, 0.8)
        shade = Image.new("L", size, 255)
        ImageDraw.Draw(shade).ellipse((*(spot - r), *(spot + r)), fill=rng.randint(110, 235))
        picture = ImageChops.darker(picture, shade)
    small = picture.resize((size[0] // OVER, size[1] // OVER), Image.Resampling.BOX)
    if rng.random() < 0.35:
        small = small.filter(ImageFilter.GaussianBlur(rng.uniform(0.2, 0.9)))
    if rng.random() < 0.3:
        packed = io.BytesIO()
        small.save(packed, "JPEG", quality=rng.randint(25, 85))
        small = Image.open(packed).convert("L")
    ink = 1 - np.asarray(small, np.float32) / 255
    if rng.random() < 0.3:
        ink = (ink > rng.uniform(0.25, 0.5)).astype(np.float32)  # a black and white scan
    spots = [m / OVER for m in marks]
    # a window of the picture, cut anywhere: the marks may stand at its very edge
    made = np.zeros((SIDE, SIDE), np.float32)
    corner = [rng.randint(min(0, s - SIDE), max(0, s - SIDE)) for s in ink.shape]
    if spots and rng.random() < 0.85:
        aim = rng.choice(spots)
        for axis in (0, 1):
            low, high_ = int(aim[1 - axis]) - SIDE + 12, int(aim[1 - axis]) - 12
            corner[axis] = min(max(corner[axis], low), high_)
    y, x = max(0, corner[0]), max(0, corner[1])
    part = ink[y : corner[0] + SIDE, x : corner[1] + SIDE]
    made[y - corner[0] : y - corner[0] + part.shape[0],
         x - corner[1] : x - corner[1] + part.shape[1]] = part  # fmt: skip
    kept = [(m[0] - corner[1], m[1] - corner[0]) for m in spots]
    kept = [m for m in kept if 0 <= m[0] < SIDE and 0 <= m[1] < SIDE]
    return (made * 255).astype(np.uint8), kept


def answer_of(marks: list[tuple[float, float]]) -> np.ndarray:
    """1 at a mark, 0 away from it, and -1 (not judged) between."""
    cells = SIDE // STRIDE
    rows, columns = np.mgrid[0:cells, 0:cells] * STRIDE + STRIDE / 2
    far = np.full((cells, cells), 1e9)
    for x, y in marks:
        far = np.minimum(far, np.hypot(columns - x, rows - y))
    return np.where(far <= 0.3 * BOND, 1, np.where(far <= 0.9 * BOND, -1, 0)).astype(np.int8)


def draw() -> None:
    smiles = molecules()
    rng = random.Random(5)
    tasks = [(i, rng.choice(smiles)) for i in range(int(COUNT * 1.6))]
    with multiprocessing.Pool(4) as pool:
        made = [m for m in pool.imap(one_drawing, tasks, chunksize=64) if m is not None][:COUNT]
    pictures = np.stack([m[0] for m in made])
    answers = np.stack([answer_of(m[1]) for m in made])
    np.savez_compressed(DRAWN, pictures=pictures, answers=answers)
    print(len(made), "pictures,", int((answers == 1).any((1, 2)).sum()), "with a mark")
    sheet = Image.new("L", (SIDE * 8, SIDE * 5), 255)
    for i in range(40):
        shown = Image.fromarray(255 - pictures[i])
        for x, y in made[i][1]:
            ImageDraw.Draw(shown).ellipse((x - 14, y - 14, x + 14, y + 14), outline=120)
        sheet.paste(shown, (SIDE * (i % 8), SIDE * (i // 8)))
    sheet.save(OUT / "pages" / "marks_drawn.png")


# -- the network ---------------------------------------------------------------------------------


def network():
    from torch import nn

    def block(given: int, made: int, step: int = 1, spread: int = 1) -> list:
        return [nn.Conv2d(given, made, 3, step, spread, spread, bias=False),
                nn.BatchNorm2d(made), nn.ReLU()]  # fmt: skip

    return nn.Sequential(
        *block(1, 16), *block(16, 32, 2), *block(32, 32), *block(32, 64, 2), *block(64, 64),
        *block(64, 64, 1, 2), *block(64, 64, 1, 2), *block(64, 64, 1, 3), *block(64, 64),
        nn.Conv2d(64, 1, 1),
    )  # fmt: skip


def train(epochs: int) -> None:
    import torch
    from torch.nn import functional

    held = np.load(DRAWN, allow_pickle=False)
    pictures = torch.from_numpy(held["pictures"])
    answers = torch.from_numpy(held["answers"])
    apart = len(pictures) - 1000
    torch.manual_seed(0)
    device = "mps" if torch.backends.mps.is_available() else "cpu"
    net = network().to(device)
    batch = 48
    steps = epochs * (apart // batch)
    learner = torch.optim.AdamW(net.parameters(), 2e-3, weight_decay=1e-4)
    pace = torch.optim.lr_scheduler.OneCycleLR(learner, 4e-3, total_steps=steps)

    def loss_of(x, y):
        said = net(x)[:, 0]
        judged = (y >= 0).float()
        plain = functional.binary_cross_entropy_with_logits(said, y.clamp(0).float(),
                                                            reduction="none")  # fmt: skip
        focus = (torch.sigmoid(said) - y.clamp(0)).abs() ** 2
        weight = torch.where(y > 0, 4.0, 1.0)
        return (plain * focus * weight * judged).sum() / (y > 0).sum().clamp(1)

    for epoch in range(epochs):
        net.train()
        order = torch.randperm(apart)
        total = 0.0
        for i in range(apart // batch):
            rows = order[i * batch : (i + 1) * batch]
            x, y = pictures[rows].to(device).float()[:, None] / 255, answers[rows].to(device)
            for axis in (1, 2):
                if torch.rand(1) < 0.5:
                    x, y = x.flip(axis + 1), y.flip(axis)
            loss = loss_of(x, y)
            learner.zero_grad()
            loss.backward()
            learner.step()
            pace.step()
            if i % 20 == 0:
                total += loss.item()
        net.eval()
        with torch.no_grad():
            said = torch.cat([net(pictures[a : a + 100].to(device).float()[:, None] / 255).cpu()
                              for a in range(apart, len(pictures), 100)])  # fmt: skip
        best = torch.sigmoid(said).amax((1, 2, 3)).numpy()
        true = (answers[apart:] == 1).any(2).any(1).numpy()
        print(f"{epoch + 1}: loss {total * 20 / (apart // batch):.3f}; drawn pictures: found "
              f"{(best[true] > 0.5).mean():.3f}, false {(best[~true] > 0.5).mean():.3f}",
              flush=True)  # fmt: skip
    net = net.cpu().eval()
    axes = {"ink": {2: "h", 3: "w"}, "marks": {2: "y", 3: "x"}}
    torch.onnx.export(net, (torch.zeros(1, 1, SIDE, SIDE),), str(NET), opset_version=17,
                      input_names=["ink"], output_names=["marks"], dynamic_axes=axes,
                      dynamo=False)  # fmt: skip
    print(f"{NET.name}: {NET.stat().st_size / 1e3:.0f} kB")


# -- judging it ----------------------------------------------------------------------------------


def ink_of(path: Path, row: dict) -> np.ndarray:
    """The picture as the network takes it: ink from 0 to 1, a usual bond ``BOND`` long."""
    color = np.asarray(Image.open(path).convert("RGB"))
    seen = (color != 255).any(2)
    gray = color.mean(2).astype(np.float32)
    down, along = np.flatnonzero(seen.any(1)), np.flatnonzero(seen.any(0))
    size = np.array([along[-1] - along[0] + 11, down[-1] - down[0] + 11], float)
    places = np.array(row["coords"], float).reshape(-1, 2) * size
    lengths = [float(np.hypot(*(places[i] - places[j]))) for i, j, _ in row["bonds"]]
    usual = float(np.median(lengths)) if lengths else max(size) / 3
    scale = BOND / max(usual, 4.0)
    wide, high = (max(8, round(s * scale)) for s in (gray.shape[1], gray.shape[0]))
    small = Image.fromarray(gray).resize((wide, high), Image.Resampling.BOX if scale < 1
                                         else Image.Resampling.BICUBIC)  # fmt: skip
    ink = np.clip(1 - np.asarray(small, np.float32) / 255, 0, 1)
    dark = float(np.percentile(ink[ink > 0.1], 95)) if (ink > 0.1).any() else 1.0
    ink = np.clip(ink / max(dark, 0.2), 0, 1)
    room = [(16, 16 + (-s) % STRIDE) for s in ink.shape]
    return np.pad(ink, room)


def judge(cases: list[tuple[Path, str, bool]], title: str, at: float) -> None:
    import onnxruntime

    net = onnxruntime.InferenceSession(str(NET), providers=["CPUExecutionProvider"])
    read: dict[Path, dict[str, dict]] = {}
    results = []
    for folder, name, marked in cases:
        rows = read.setdefault(folder, {r["id"]: r for r in read_rows(folder / "onnx.jsonl")})
        if name in rows:
            ink = ink_of(folder / name, rows[name])[None, None]
            best = float(net.run(None, {"ink": ink})[0].max())
            results.append((folder.name, name, marked, 1 / (1 + math.exp(-best))))
    true = [r for r in results if r[2]]
    clean = [r for r in results if not r[2]]
    print(f"{title}: {len(results)} of {len(cases)} pictures read")
    for level in sorted({0.3, 0.4, 0.5, 0.6, 0.7, 0.8, at}):
        hits, wrong = sum(r[3] >= level for r in true), sum(r[3] >= level for r in clean)
        shares = 100 * hits / max(1, len(true)), 100 * wrong / max(1, len(clean))
        print(f"  at {level}: found {hits} of {len(true)} ({shares[0]:.1f}%), "
              f"false {wrong} of {len(clean)} ({shares[1]:.1f}%)")  # fmt: skip
    for folder, name, marked, best in results:
        if marked != (best >= at):
            print(f"  {'missed' if marked else 'false '} {folder} {name} {best:.2f}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("step", choices=("draw", "train", "score"))
    parser.add_argument("--epochs", type=int, default=8)
    parser.add_argument("--heldout", action="store_true")
    parser.add_argument("--at", type=float, default=0.7)
    args = parser.parse_args()
    if args.step == "draw":
        draw()
    elif args.step == "train":
        train(args.epochs)
    else:
        labels = json.loads((OUT / "attachment_labels.json").read_text())
        crops = [(OUT / "crops" / Path(r["file"]).parent, Path(r["file"]).name, r["mark"])
                 for r in labels if r["heldout"] == args.heldout]  # fmt: skip
        judge(crops, "journals", args.at)
        if args.heldout:
            labels = json.loads((OUT / "patent_mark_labels.json").read_text())
            folder = OUT / "patent_marks"
            judge([(folder, r["file"], r["mark"]) for r in labels], "patents", args.at)


if __name__ == "__main__":
    main()
