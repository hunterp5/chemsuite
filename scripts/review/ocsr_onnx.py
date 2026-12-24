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
"""Whether MolScribe and DECIMER Segmentation run in ONNX Runtime as they do in torch and
TensorFlow (docs/EXTRACTOR_PLAN.md, M0).

Only the networks become ONNX graphs; what surrounds them is plain Python and numpy. MolScribe is
three: ``encoder`` (picture to the keys and values the decoder attends to), ``step`` (one token,
with its cache) and ``bonds``. The detector is three: ``backbone``, ``boxes`` and ``masks``, with
region proposals, pooling and suppression in numpy. Files go to ``samples/ocsr/onnx``::

    env-molscribe/bin/python scripts/review/ocsr_onnx.py export-reader
    env-molscribe/bin/python scripts/review/ocsr_onnx.py read [--limit N]
    env-molscribe/bin/python scripts/review/ocsr_onnx.py crops <folder of pictures>...
    env-decimer/bin/python scripts/review/ocsr_onnx.py export-detector
    env-decimer/bin/python scripts/review/ocsr_onnx.py detect [--part K/N] <pdf>...
    python scripts/review/ocsr_onnx.py compare
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ocsr_bench import DATA, OUT, decimer_home, molscribe_model, read_all, read_rows

GRAPHS = DATA / "onnx"
LAYERS, HEADS, WIDTH = 6, 8, 256
SOS, EOS, MAX_TOKENS = 1, 2, 500
THREADS = 4


def session(name: str):
    import onnxruntime

    options = onnxruntime.SessionOptions()
    options.intra_op_num_threads = THREADS
    return onnxruntime.InferenceSession(
        str(GRAPHS / f"{name}.onnx"), options, providers=["CPUExecutionProvider"]
    )


# -- MolScribe -----------------------------------------------------------------------------------


def reader_parts(model) -> dict:
    """MolScribe's networks, taken apart where the decoding loop needs them."""
    import torch
    from torch import nn

    text = model.decoder.decoder["chartok_coords"]
    layers = text.decoder.transformer_layers
    head = WIDTH // HEADS

    def split(x):
        return x.view(x.size(0), -1, HEADS, head).transpose(1, 2)

    def attend(attention, query, keys, values):
        scores = torch.matmul(split(attention.linear_query(query)) / math.sqrt(head),
                              keys.transpose(2, 3))  # fmt: skip
        mixed = torch.matmul(torch.softmax(scores, dim=-1), values)
        joined = mixed.transpose(1, 2).contiguous().view(query.size(0), -1, WIDTH)
        return attention.final_linear(joined)

    class Encode(nn.Module):
        def __init__(self) -> None:
            super().__init__()
            self.encoder, self.text = model.encoder, text

        def forward(self, picture):
            features, _ = self.encoder(picture)
            memory = self.text.enc_transform(features)
            attentions = [layer.context_attn for layer in self.text.decoder.transformer_layers]
            return (torch.stack([split(a.linear_keys(memory)) for a in attentions]),
                    torch.stack([split(a.linear_values(memory)) for a in attentions]))  # fmt: skip

    class Step(nn.Module):
        def __init__(self) -> None:
            super().__init__()
            self.text = text
            lookup, position = text.embeddings.make_embedding
            self.lookup = lookup
            # MolScribe decodes without telling the embedding which step it is at, so every
            # token gets the first place's encoding; its weights expect that
            self.register_buffer("place", position.pe[0, 0].clone())

        def forward(self, token, memory_keys, memory_values, past_keys, past_values):
            x = self.lookup(token.view(1, 1, 1)) * math.sqrt(WIDTH) + self.place
            keys, values = [], []
            for i, layer in enumerate(layers):
                normed = layer.layer_norm_1(x)
                own = layer.self_attn
                k = torch.cat((past_keys[i], split(own.linear_keys(normed))), dim=2)
                v = torch.cat((past_values[i], split(own.linear_values(normed))), dim=2)
                keys.append(k)
                values.append(v)
                x = attend(own, normed, k, v) + x
                x = layer.feed_forward(
                    attend(layer.context_attn, layer.layer_norm_2(x),
                           memory_keys[i], memory_values[i]) + x)  # fmt: skip
            hidden = self.text.decoder.layer_norm(x)
            scores = torch.log_softmax(self.text.output_layer(hidden)[:, 0], dim=-1)
            return scores, hidden[:, 0], torch.stack(keys), torch.stack(values)

    class Bonds(nn.Module):
        def __init__(self) -> None:
            super().__init__()
            self.edges = model.decoder.decoder["edges"]

        def forward(self, atoms):
            n = atoms.size(0)
            pairs = torch.cat((atoms.unsqueeze(1).expand(n, n, WIDTH),
                               atoms.unsqueeze(0).expand(n, n, WIDTH)), dim=2)  # fmt: skip
            return torch.softmax(self.edges.mlp(pairs), dim=2)

    return {"encoder": Encode().eval(), "step": Step().eval(), "bonds": Bonds().eval()}


def export_reader() -> None:
    import torch

    model = molscribe_model()
    for layer in model.encoder.transformer.layers:
        layer.use_checkpoint = False
    parts = reader_parts(model)
    GRAPHS.mkdir(exist_ok=True)
    memory = torch.randn(LAYERS, 1, HEADS, 144, WIDTH // HEADS)
    past = torch.randn(LAYERS, 1, HEADS, 3, WIDTH // HEADS)
    plans = {
        "encoder": ((torch.randn(1, 3, 384, 384),), ["picture"], ["keys", "values"], {}),
        "step": (
            (torch.tensor([5]), memory, memory, past, past),
            ["token", "memory_keys", "memory_values", "past_keys", "past_values"],
            ["scores", "hidden", "keys", "values"],
            {"past_keys": {3: "n"}, "past_values": {3: "n"}, "keys": {3: "m"}, "values": {3: "m"}},
        ),
        "bonds": (
            (torch.randn(7, WIDTH),),
            ["atoms"],
            ["bonds"],
            {"atoms": {0: "n"}, "bonds": {0: "n", 1: "n"}},
        ),  # fmt: skip
    }
    for name, (inputs, given, made, axes) in plans.items():
        with torch.no_grad():
            torch.onnx.export(parts[name], inputs, str(GRAPHS / f"{name}.onnx"), opset_version=17,
                              input_names=given, output_names=made, dynamic_axes=axes,
                              dynamo=False)  # fmt: skip
            expected = parts[name](*inputs)
        found = session(name).run(None, {k: v.numpy() for k, v in zip(given, inputs, strict=True)})
        expected = expected if isinstance(expected, tuple) else (expected,)
        worst = max(
            float(np.abs(f - e.numpy()).max()) for f, e in zip(found, expected, strict=True)
        )
        size = (GRAPHS / f"{name}.onnx").stat().st_size / 1e6
        print(f"{name}: {size:.0f} MB, largest difference {worst:.2e}")


def onnx_reader():
    """MolScribe's reading of a picture with its three networks run by ONNX Runtime."""
    import cv2

    model = molscribe_model()  # its picture preparation and vocabulary only
    from molscribe.chemistry import convert_graph_to_smiles
    from molscribe.model import get_edge_prediction

    tokens = model.tokenizer["chartok_coords"]
    masks = np.array([tokens.get_output_mask(i) for i in range(len(tokens))])
    encoder, step, bonds = (session(name) for name in ("encoder", "step", "bonds"))
    empty = np.zeros((LAYERS, 1, HEADS, 0, WIDTH // HEADS), np.float32)

    def read(path: str) -> dict:
        image = cv2.cvtColor(cv2.imread(path), cv2.COLOR_BGR2RGB)
        picture = model.transform(image=image, keypoints=[])["image"].numpy()[None]
        memory_keys, memory_values = encoder.run(None, {"picture": picture})
        keys = values = empty
        token, sequence, hidden = SOS, [], []
        while len(sequence) < MAX_TOKENS:
            scores, state, keys, values = step.run(None, {
                "token": np.array([token]),
                "memory_keys": memory_keys, "memory_values": memory_values,
                "past_keys": keys, "past_values": values})  # fmt: skip
            scores[0][masks[token]] = -10000
            if not sequence:
                scores[0][EOS] = -1e20  # as torch's search: at least one token
            token = int(scores[0].argmax())
            sequence.append(token)
            hidden.append(state[0])
            if token == EOS:
                break
        found = tokens.sequence_to_smiles(sequence)
        edges: list = []
        if found["indices"]:
            edges = bonds.run(None, {"atoms": np.stack([hidden[i] for i in found["indices"]])})[0]
            edges, _ = get_edge_prediction(edges.tolist())
        smiles, _, _ = convert_graph_to_smiles(
            [found["coords"]], [found["symbols"]], [edges], images=[image], num_workers=1
        )
        pairs = [(i, j, kind) for i, row in enumerate(edges) for j, kind in enumerate(row)
                 if i < j and kind]  # fmt: skip
        places = [[round(float(v), 4) for v in xy] for xy in found["coords"]]  # 0 to 1
        return {"smiles": smiles[0], "labels": found["symbols"], "coords": places, "bonds": pairs}

    return read


def read_folders(folders: list[Path]) -> None:
    """Read every picture in each folder into its ``onnx.jsonl``, with atoms and bonds."""
    read = onnx_reader()
    for folder in folders:
        path = folder / "onnx.jsonl"
        done = {row["id"] for row in read_rows(path)}
        with open(path, "a") as handle:
            for picture in sorted(folder.glob("*.png")):
                if picture.name not in done:
                    line = {"id": picture.name, **read(str(picture))}
                    handle.write(json.dumps(line) + "\n")
                    handle.flush()


# -- the detector --------------------------------------------------------------------------------


def detector_model():
    decimer_home()
    from decimer_segmentation import get_model

    return get_model()


def export_detector() -> None:
    import tensorflow as tf
    import tf2onnx

    model = detector_model().keras_model
    GRAPHS.mkdir(exist_ok=True)
    layer = {one.name: one for one in model.layers}
    pyramid = layer["roi_align_classifier"].input[2:]
    cuts = {
        "backbone": (model.inputs[0], [*pyramid, model.outputs[5], model.outputs[6]]),
        "boxes": (layer["roi_align_classifier"].output, [model.outputs[1], model.outputs[2]]),
        "masks": (layer["roi_align_mask"].output, [model.outputs[3]]),
    }
    for name, (given, made) in cuts.items():
        part = tf.keras.Model(given, made)
        side = given.shape[2]
        shape = [1, 1024, 1024, 3] if name == "backbone" else [1, given.shape[1], side, side, 256]
        signature = [tf.TensorSpec(shape, tf.float32, name="given")]
        run = tf.function(lambda x, part=part: part(x, training=False), input_signature=signature)
        path = str(GRAPHS / f"detector_{name}.onnx")
        tf2onnx.convert.from_function(run, signature, opset=17, output_path=path)
        trial = np.random.default_rng(0).normal(0, 20, [d or 5 for d in shape]).astype("float32")
        expected = [np.asarray(x) for x in tf.nest.flatten(part(trial, training=False))]
        found = session(f"detector_{name}").run(None, {"given": trial})
        worst = max(float(np.abs(f - e).max()) for f, e in zip(found, expected, strict=True))
        print(f"{name}: {Path(path).stat().st_size / 1e6:.0f} MB, "
              f"largest difference {worst:.2e}")  # fmt: skip


def suppressed(boxes: np.ndarray, scores: np.ndarray, most: int, overlap: float) -> np.ndarray:
    """The boxes kept by non-maximum suppression, best first."""
    order = np.argsort(-scores, kind="stable")
    area = (boxes[:, 2] - boxes[:, 0]) * (boxes[:, 3] - boxes[:, 1])
    kept: list[int] = []
    while len(order) and len(kept) < most:
        best, rest = order[0], order[1:]
        kept.append(int(best))
        top = np.maximum(boxes[best, :2], boxes[rest, :2])
        end = np.minimum(boxes[best, 2:], boxes[rest, 2:])
        shared = np.prod(np.clip(end - top, 0, None), axis=1)
        union = area[best] + area[rest] - shared
        order = rest[shared <= overlap * union]
    return np.array(kept, np.int64)


def moved(boxes: np.ndarray, deltas: np.ndarray) -> np.ndarray:
    size = boxes[:, 2:] - boxes[:, :2]
    middle = boxes[:, :2] + 0.5 * size + deltas[:, :2] * size
    size = size * np.exp(deltas[:, 2:])
    return np.concatenate((middle - 0.5 * size, middle + 0.5 * size), axis=1)


def filled(crops: np.ndarray, network) -> np.ndarray:
    """*crops* as the network takes them: some take a fixed number, so empty ones are added."""
    wanted = network.get_inputs()[0].shape[1]
    if isinstance(wanted, int) and len(crops) < wanted:
        spare = np.zeros((wanted - len(crops), *crops.shape[1:]), crops.dtype)
        crops = np.concatenate((crops, spare))
    return crops[None]


def pooled(pyramid: list[np.ndarray], boxes: np.ndarray, side: int) -> np.ndarray:
    """Each box (0 to 1) sampled ``side`` x ``side`` from the pyramid level that suits its size,
    bilinearly, as TensorFlow's ``crop_and_resize`` does."""
    size = np.sqrt(np.clip(np.prod(boxes[:, 2:] - boxes[:, :2], axis=1), 1e-12, None))
    level = np.clip(4 + np.round(np.log2(size / (224 / 1024))), 2, 5).astype(int)
    made = np.zeros((len(boxes), side, side, pyramid[0].shape[-1]), np.float32)
    steps = np.linspace(0, 1, side)
    for number, features in enumerate(pyramid, start=2):
        rows = np.flatnonzero(level == number)
        if not len(rows):
            continue
        high, wide = features.shape[1:3]
        y = (boxes[rows, 0:1] + steps * (boxes[rows, 2:3] - boxes[rows, 0:1])) * (high - 1)
        x = (boxes[rows, 1:2] + steps * (boxes[rows, 3:4] - boxes[rows, 1:2])) * (wide - 1)
        y0, x0 = np.floor(y).astype(int), np.floor(x).astype(int)
        y1, x1 = np.minimum(y0 + 1, high - 1), np.minimum(x0 + 1, wide - 1)
        fy = (y - y0)[:, :, None, None].astype(np.float32)
        fx = (x - x0)[:, None, :, None].astype(np.float32)
        plane = features[0]
        at = lambda r, c, plane=plane: plane[r[:, :, None], c[:, None, :]]  # noqa: E731
        top = at(y0, x0) * (1 - fx) + at(y0, x1) * fx
        low = at(y1, x0) * (1 - fx) + at(y1, x1) * fx
        made[rows] = top * (1 - fy) + low * fy
    return made


def onnx_detector(config):
    """``(picture, anchors, window) -> (boxes 0 to 1, scores, masks)`` in numpy and ONNX."""
    backbone, boxes_net, masks_net = (
        session(f"detector_{name}") for name in ("backbone", "boxes", "masks")
    )
    spread = np.asarray(config.RPN_BBOX_STD_DEV, np.float32)

    def detect(picture: np.ndarray, anchors: np.ndarray, window: np.ndarray):
        *pyramid, chance, deltas = backbone.run(None, {"given": picture})
        order = np.argsort(-chance[0, :, 1], kind="stable")[: config.PRE_NMS_LIMIT]
        rois = np.clip(moved(anchors[order], deltas[0, order] * spread), 0, 1)
        kept = suppressed(
            rois, chance[0, order, 1], config.POST_NMS_ROIS_INFERENCE, config.RPN_NMS_THRESHOLD
        )
        rois = rois[kept]
        found, shifts = boxes_net.run(None, {"given": filled(pooled(pyramid, rois, 7), boxes_net)})
        found, shifts = found[0, : len(rois)], shifts[0, : len(rois)]
        good = np.flatnonzero((found.argmax(1) == 1)
                              & (found[:, 1] >= config.DETECTION_MIN_CONFIDENCE))  # fmt: skip
        exact = moved(rois[good], shifts[good, 1] * np.asarray(config.BBOX_STD_DEV, np.float32))
        exact = np.clip(exact, np.tile(window[:2], 2), np.tile(window[2:], 2))
        kept = suppressed(exact, found[good, 1], config.DETECTION_MAX_INSTANCES,
                          config.DETECTION_NMS_THRESHOLD)  # fmt: skip
        if not len(kept):
            return exact[:0], found[:0, 1], None
        masks = masks_net.run(None, {"given": filled(pooled(pyramid, exact[kept], 14), masks_net)})[
            0
        ]
        return exact[kept], found[good, 1][kept], masks[0, :, :, :, 1]

    return detect


def overlap(one: np.ndarray, other: np.ndarray) -> float:
    top, end = np.maximum(one[:2], other[:2]), np.minimum(one[2:], other[2:])
    shared = float(np.prod(np.clip(end - top, 0, None)))
    area = float(np.prod(one[2:] - one[:2]) + np.prod(other[2:] - other[:2])) - shared
    return shared / area if area else 0.0


def detect_pages(pdfs: list[Path], part: str) -> None:
    """Both detectors on every page, 300 dpi, as the original renders them."""
    import pypdfium2
    from decimer_segmentation.mrcnn import utils

    share, of = (int(v) for v in part.split("/"))
    model = detector_model()
    config = model.config
    detect = onnx_detector(config)
    path = OUT / f"detector_{share}_{of}.jsonl"
    done = {(row["pdf"], row["page"]) for row in read_rows(path)}
    pages = [(pdf, page) for pdf in pdfs for page in range(len(pypdfium2.PdfDocument(pdf)))]
    with open(path, "a") as handle:
        for pdf, page in pages[share::of]:
            if (pdf.stem, page + 1) in done:
                continue
            image = pypdfium2.PdfDocument(pdf)[page].render(scale=300 / 72).to_numpy()[..., :3]
            start = time.perf_counter()
            made, masks, molded, windows = model._forward([image])
            middle = time.perf_counter()
            given = np.asarray(molded, np.float32)
            window = utils.norm_boxes(windows[0], molded[0].shape[:2])
            anchors = np.asarray(model.get_anchors(molded[0].shape), np.float32)
            boxes, _, own_masks = detect(given, anchors, window)
            end = time.perf_counter()
            count = int((made[0][:, 4] > 0).sum())
            rows, mask_same = [], []
            for i in range(count):
                best = max(range(len(boxes)), default=None,
                           key=lambda j, i=i: overlap(made[0][i, :4], boxes[j]))  # fmt: skip
                rows.append(0.0 if best is None else overlap(made[0][i, :4], boxes[best]))
                if best is not None:
                    theirs = masks[0][i, :, :, 1] >= 0.5
                    mask_same.append(float((theirs == (own_masks[best] >= 0.5)).mean()))
            line = {"pdf": pdf.stem, "page": page + 1, "tf": count, "onnx": len(boxes),
                    "overlap": rows, "mask": mask_same, "tf_s": round(middle - start, 2),
                    "onnx_s": round(end - middle, 2)}  # fmt: skip
            handle.write(json.dumps(line) + "\n")
            handle.flush()


# -- the verdicts --------------------------------------------------------------------------------


def compare() -> None:
    torch_rows = {(r["set"], r["id"]): r for r in read_rows(OUT / "molscribe.jsonl")}
    onnx_rows = {(r["set"], r["id"]): r for r in read_rows(OUT / "molscribe_onnx.jsonl")}
    shared = torch_rows.keys() & onnx_rows.keys()
    if shared:
        differ = [k for k in shared if torch_rows[k]["smiles"] != onnx_rows[k]["smiles"]]
        times = [
            np.median([rows[k]["seconds"] for k in shared]) for rows in (torch_rows, onnx_rows)
        ]
        print(f"reader: {len(shared) - len(differ)} of {len(shared)} the same "
              f"({100 * (1 - len(differ) / len(shared)):.2f}%); median {times[0]:.2f} s torch, "
              f"{times[1]:.2f} s ONNX")  # fmt: skip
        for key in differ[:10]:
            print("  ", key[1], torch_rows[key]["smiles"], "|", onnx_rows[key]["smiles"])
    pages = [row for path in OUT.glob("detector_*.jsonl") for row in read_rows(path)]
    if pages:
        overlaps = np.array([v for row in pages for v in row["overlap"]])
        masks = np.array([v for row in pages for v in row["mask"]])
        extra = sum(max(0, row["onnx"] - row["tf"]) for row in pages)
        times = [np.median([row[key] for row in pages]) for key in ("tf_s", "onnx_s")]
        print(f"detector: {len(pages)} pages, {len(overlaps)} boxes, {extra} extra")
        print(f"  {100 * (overlaps >= 0.9).mean():.2f}% matched at 0.9; "
              f"{100 * masks.mean():.2f}% of mask pixels the same")  # fmt: skip
        print(f"  median {times[0]:.2f} s TensorFlow, {times[1]:.2f} s ONNX")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    steps = ("export-reader", "read", "crops", "export-detector", "detect", "compare")
    parser.add_argument("step", choices=steps)
    parser.add_argument("paths", nargs="*", type=Path)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--part", default="0/1")
    args = parser.parse_args()
    if args.step == "export-reader":
        export_reader()
    elif args.step == "read":
        read_all("molscribe_onnx", args.limit, onnx_reader())
    elif args.step == "crops":
        read_folders([path.resolve() for path in args.paths])
    elif args.step == "export-detector":
        export_detector()
    elif args.step == "detect":
        detect_pages([path.resolve() for path in args.paths], args.part)
    else:
        compare()


if __name__ == "__main__":
    main()
