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
"""How well open recognizers read the chemical structures drawn in journals and patents.

The graded images are the real sets published with MolScribe (Qian et al., J. Chem. Inf. Model.
2023, 63, 1925-1934; Hugging Face ``yujieq/MolScribe``, MIT): ``acs`` (journal drawings), and
``USPTO`` and ``CLEF`` (patent drawings), each with the SMILES drawn. Whole pages come from CC BY
articles in NCBI's open-access bucket; they have no answers for structures, so their crops are
looked at by eye.

Everything lives under ``samples/ocsr/`` (local data, not committed). The recognizers run in
interpreters of their own, which run this same file, so it imports nothing of chemsuite::

    env-molscribe/bin/python scripts/review/ocsr_bench.py weights
    env-molscribe/bin/python scripts/review/ocsr_bench.py molscribe [--limit N]
    env-decimer/bin/python scripts/review/ocsr_bench.py decimer [--limit N]
    env-decimer/bin/python scripts/review/ocsr_bench.py segment <pdf>...
    env-molscribe/bin/python scripts/review/ocsr_bench.py crops <folder of pictures>...
    .venv/bin/python scripts/review/ocsr_bench.py score

A run skips the images it has already read. A SMILES matches when RDKit's canonical forms are
equal: *graph* ignores stereo, *exact* does not. A numbered R-group keeps its number and any other
label becomes a plain attachment point, for the answer and the reading alike.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import random
import re
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "samples" / "ocsr"
OUT = DATA / "out"
CHECKPOINT = DATA / "weights" / "swin_base_char_aux_1m680k.pth"
WEIGHTS = CHECKPOINT.with_suffix(".safetensors")
SETTINGS = CHECKPOINT.with_suffix(".json")
#: images read from each set, drawn with a fixed seed
SETS = {"acs": 331, "USPTO": 150, "CLEF": 150}
SEED = 7
LABEL = re.compile(r"\[([^\[\]]+)\]")
NUMBERED = re.compile(r"(?:R|X|Y|Z)?(\d+)\*?")


def sample() -> list[dict[str, str]]:
    """The graded images, the sets interleaved so that a limited run covers them all."""
    drawn = []
    for name, size in SETS.items():
        with open(DATA / "real" / "real" / f"{name}.csv", newline="") as handle:
            rows = list(csv.DictReader(handle))
        chosen = random.Random(SEED).sample(rows, min(size, len(rows)))
        for place, row in enumerate(chosen):
            image = str(DATA / "real" / row["file_path"])
            answer = {"set": name, "id": row["image_id"], "image": image, "smiles": row["SMILES"]}
            drawn.append(((place + 0.5) / len(chosen), answer))
    return [row for _, row in sorted(drawn, key=lambda pair: (pair[0], pair[1]["set"]))]


def read_rows(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text().splitlines()] if path.exists() else []


def read_all(name: str, limit: int | None, read) -> None:
    """Read every graded image with ``read(path) -> dict``, one line written as each is done."""
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / f"{name}.jsonl"
    done = {(row["set"], row["id"]) for row in read_rows(path)}
    todo = [row for row in sample()[:limit] if (row["set"], row["id"]) not in done]
    with open(path, "a") as handle:
        for row in todo:
            start = time.perf_counter()
            found = read(row["image"])
            seconds = round(time.perf_counter() - start, 3)
            line = {"set": row["set"], "id": row["id"], "seconds": seconds, **found}
            handle.write(json.dumps(line) + "\n")
            handle.flush()
    print(f"{name}: {len(todo)} read, {len(done)} already done")


# -- MolScribe -----------------------------------------------------------------------------------


def convert_weights() -> None:
    """The published checkpoint is a pickle: read once by torch's restricted loader, then kept as
    safetensors."""
    import torch
    from safetensors.torch import save_file

    states = torch.load(CHECKPOINT, map_location="cpu", weights_only=True)
    tensors = {
        f"{part}.{key.replace('module.', '')}": value.contiguous().clone()
        for part in ("encoder", "decoder")
        for key, value in states[part].items()
    }
    save_file(tensors, WEIGHTS)
    settings = states["args"] if isinstance(states["args"], dict) else vars(states["args"])
    SETTINGS.write_text(json.dumps(settings, indent=1, default=str))
    print(f"{len(tensors)} tensors, {WEIGHTS.stat().st_size / 1e6:.0f} MB")


def stand_in_torchtext() -> None:
    """MolScribe takes a few layers from OpenNMT, whose start-up imports the retired torchtext for
    text files that are never read here: give it empty classes."""
    import types

    def empty_class(wanted: str) -> type:
        if wanted.startswith("__"):
            raise AttributeError(wanted)
        return type(wanted, (), {})

    for name in ("torchtext", "torchtext.data", "torchtext.data.utils", "torchtext.vocab"):
        module = types.ModuleType(name)
        module.__path__ = []
        module.__getattr__ = empty_class
        sys.modules[name] = module
        parent, _, own = name.rpartition(".")
        if parent:
            setattr(sys.modules[parent], own, module)


def molscribe_model():
    """MolScribe from the safetensors file. Its own loader ignores weights that do not fit; this
    one refuses them."""
    stand_in_torchtext()
    sys.path.insert(0, str(DATA / "MolScribe"))
    import torch
    from molscribe import MolScribe
    from molscribe.dataset import get_transforms
    from molscribe.model import Decoder, Encoder
    from molscribe.tokenizer import get_tokenizer
    from safetensors.torch import load_file

    torch.set_num_threads(4)
    model = MolScribe.__new__(MolScribe)
    args = model._get_args(json.loads(SETTINGS.read_text()))
    tensors = load_file(WEIGHTS)
    model.device = torch.device("cpu")
    model.tokenizer = get_tokenizer(args)
    model.encoder = Encoder(args, pretrained=False)
    args.encoder_dim = model.encoder.n_features
    model.decoder = Decoder(args, model.tokenizer)
    for part in ("encoder", "decoder"):
        states = {k[len(part) + 1 :]: v for k, v in tensors.items() if k.startswith(part + ".")}
        module = getattr(model, part)
        missing, unexpected = module.load_state_dict(states, strict=False)
        # buffers a newer torch or timm no longer saves are computed, not learned
        learned = {name for name, _ in module.named_parameters()}
        if learned & set(missing) or unexpected:
            raise SystemExit(f"{part}: missing {missing[:5]}, unexpected {unexpected[:5]}")
        if missing:
            print(f"{part}: computed buffers not in the file: {missing[:5]}")
        module.eval()
    model.transform = get_transforms(args.input_size, augment=False)
    model.num_workers = 1
    return model


def molscribe_reader():
    model = molscribe_model()

    def read(path: str) -> dict:
        found = model.predict_image_file(path, return_confidence=True)
        return {"smiles": found["smiles"], "confidence": float(found["confidence"])}

    return read


def read_crops(folders: list[Path]) -> None:
    """Read every picture in each folder with MolScribe into its ``molscribe.jsonl``, with the
    label it gave each atom."""
    model = molscribe_model()
    for folder in folders:
        path = folder / "molscribe.jsonl"
        done = {row["id"] for row in read_rows(path)}
        pictures = [p for p in sorted(folder.glob("*.png")) if p.name not in done]
        with open(path, "a") as handle:
            for picture in pictures:
                found = model.predict_image_file(
                    str(picture), return_atoms_bonds=True, return_confidence=True
                )
                labels = [atom["atom_symbol"] for atom in found["atoms"]]
                line = {"id": picture.name, "smiles": found["smiles"], "labels": labels}
                line["confidence"] = float(found["confidence"])
                handle.write(json.dumps(line) + "\n")
        print(f"{folder.name}: {len(pictures)} read", flush=True)


# -- DECIMER -------------------------------------------------------------------------------------


def decimer_home() -> None:
    os.environ.setdefault("PYSTOW_HOME", str(DATA / "weights"))


def decimer_reader():
    decimer_home()
    import DECIMER

    DECIMER.load_models()

    def read(path: str) -> dict:
        smiles, tokens = DECIMER.predict_SMILES(path, confidence=True)
        scores = [float(score) for _, score in tokens]
        return {"smiles": smiles, "confidence": min(scores, default=0.0)}

    return read


def segment(pdfs: list[Path]) -> None:
    """Cut every structure out of each PDF, with its page and box (pixels at 300 dpi)."""
    decimer_home()
    import cv2
    from decimer_segmentation import get_model, segment_chemical_structures_from_file

    get_model()
    for pdf in pdfs:
        folder = OUT / "crops" / pdf.stem
        folder.mkdir(parents=True, exist_ok=True)
        start = time.perf_counter()
        crops, boxes, pages = segment_chemical_structures_from_file(
            str(pdf), return_bboxes=True, return_page_numbers=True
        )
        rows = []
        for index, (crop, box, page) in enumerate(zip(crops, boxes, pages, strict=True)):
            name = f"{index:03d}_p{page}.png"
            cv2.imwrite(str(folder / name), crop)
            rows.append({"crop": name, "page": int(page), "box": [int(v) for v in box]})
        seconds = round(time.perf_counter() - start, 1)
        (folder / "crops.json").write_text(json.dumps({"seconds": seconds, "crops": rows}))
        print(f"{pdf.stem}: {len(rows)} structures in {seconds} s", flush=True)


# -- scoring -------------------------------------------------------------------------------------


def canonical(smiles: str, stereo: bool) -> str | None:
    from rdkit import Chem

    def plain(match: re.Match) -> str:
        if Chem.MolFromSmiles(match.group(0), sanitize=False) is not None:
            return match.group(0)
        number = NUMBERED.fullmatch(match.group(1))
        return f"[{number.group(1)}*]" if number else "*"

    mol = Chem.MolFromSmiles(LABEL.sub(plain, smiles or ""))
    if mol is None or not mol.GetNumAtoms():
        return None
    return Chem.MolToSmiles(mol, isomericSmiles=True) if stereo else graph(mol)


def graph(mol) -> str:
    from rdkit import Chem

    flat = Chem.Mol(mol)
    Chem.RemoveStereochemistry(flat)
    return Chem.MolToSmiles(flat)


def phenyl(smiles: str) -> str:
    """The SMILES with every one-bond lead atom replaced by phenyl."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles or "", sanitize=False)
    lead = Chem.MolFromSmarts("[Pb;D1]")
    if mol is None or not mol.HasSubstructMatch(lead):
        return smiles
    fixed = Chem.ReplaceSubstructs(mol, lead, Chem.MolFromSmiles("c1ccccc1"), replaceAll=True)[0]
    for atom in fixed.GetAtoms():
        atom.SetNoImplicit(False)
        atom.SetNumExplicitHs(atom.GetNumExplicitHs() if atom.GetFormalCharge() else 0)
    return Chem.MolToSmiles(fixed)


def percent(part: int, whole: int) -> str:
    return f"{100 * part / whole:.1f}%" if whole else "n/a"


def score() -> None:
    from rdkit import RDLogger

    RDLogger.DisableLog("rdApp.*")
    answers = {(row["set"], row["id"]): row["smiles"] for row in sample()}
    runs = {
        name: {(row["set"], row["id"]): row for row in read_rows(OUT / f"{name}.jsonl")}
        for name in ("molscribe", "decimer")
    }
    runs = {name: rows for name, rows in runs.items() if rows}
    if "decimer" in runs:  # it writes Ph as lead: scored as read and with that repaired
        runs["decimer, Pb as Ph"] = {
            key: {**row, "smiles": phenyl(row["smiles"])} for key, row in runs["decimer"].items()
        }
    shared = [
        key
        for key, smiles in answers.items()
        if canonical(smiles, True) and all(key in rows for rows in runs.values())
    ]
    unread = sum(canonical(smiles, True) is None for smiles in answers.values())
    print(f"{len(shared)} images graded; {unread} answers RDKit cannot read are left out\n")
    right: dict[str, set] = {}
    print("| set | kind | n | recognizer | graph | exact | s per image |")
    print("|---|---|--:|---|--:|--:|--:|")
    for name, rows in runs.items():
        flat = {k for k in shared if _same(answers[k], rows[k]["smiles"], stereo=False)}
        full = {k for k in shared if _same(answers[k], rows[k]["smiles"], stereo=True)}
        right[name] = flat
        for kind in ("complete", "R-groups"):
            for group in SETS:
                keys = [
                    k
                    for k in shared
                    if k[0] == group
                    and ("*" in canonical(answers[k], True)) == (kind != "complete")
                ]
                if not keys:
                    continue
                seconds = sorted(rows[k]["seconds"] for k in keys)[len(keys) // 2]
                print(
                    f"| {group} | {kind} | {len(keys)} | {name} "
                    f"| {percent(len(flat & set(keys)), len(keys))} "
                    f"| {percent(len(full & set(keys)), len(keys))} | {seconds:.2f} |"
                )
    if len(runs) == 3:
        first, _, second = runs
        agree = {k for k in shared if _same(runs[first][k]["smiles"], runs[second][k]["smiles"])}
        both = len(agree & right[first])
        print(f"\nThey agree on {percent(len(agree), len(shared))} of images; an agreed reading is")
        print(f"right {percent(both, len(agree))} of the time. At least one is right on")
        print(f"{percent(len(right[first] | right[second]), len(shared))}.")


def _same(one: str, other: str, stereo: bool = False) -> bool:
    first = canonical(one, stereo)
    return first is not None and first == canonical(other, stereo)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "step", choices=("weights", "molscribe", "decimer", "segment", "crops", "score")
    )
    parser.add_argument("paths", nargs="*", type=Path)
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    if args.step == "weights":
        convert_weights()
    elif args.step == "molscribe":
        read_all("molscribe", args.limit, molscribe_reader())
    elif args.step == "decimer":
        read_all("decimer", args.limit, decimer_reader())
    elif args.step == "segment":
        segment([pdf.resolve() for pdf in args.paths])
    elif args.step == "crops":
        read_crops([folder.resolve() for folder in args.paths])
    else:
        score()


if __name__ == "__main__":
    main()
