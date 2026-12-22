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
"""Fine-tuning a prior on a project's own molecules: the config, the split, and the epochs.

A stock prior knows PubChem. Transfer learning points it at the rows a chemist chose — a series, a
hit list, a chemotype — and writes a model file that sampling and reinforcement learning can use
in its place. Everything here was read off the install rather than the documentation
(``runmodes/TL/validation.py``, ``configs/transfer_learning.toml``), the way the earlier phases
were.

Four things shape the code:

- **Only de novo and Analogs are offered.** Upstream's own example config says transfer learning
  on LibInvent and LinkInvent "may not make much sense", since both leave only part of the
  molecule free, and both would need a two-column input file this does not build.
- **A checkpoint is the size of the prior** (24 MB for de novo, 81 MB for Mol2Mol) and REINVENT
  writes one on every save epoch — and *samples* a batch of molecules there too, whether or not
  anything is listening. So ``save_every`` defaults to about ten over the run, and the runner
  keeps only the checkpoint it chose.
- **Rows are held back for validation**, because REINVENT reports which epoch was best only when
  it is given a validation set, and overfitting a few hundred molecules is easy. The split is
  seeded, so the same rows give the same two files.
- **The per-epoch loss is not on the console** — it goes to TensorBoard, or to a ``[responder]``
  URL REINVENT posts to. Neither is used, so progress here is epochs, and the verdict is
  REINVENT's own closing line (:func:`best_epoch_of`).
"""

from __future__ import annotations

import math
import random
import re
from dataclasses import dataclass, replace
from pathlib import Path

from .config import (
    a_bool,
    a_float,
    an_int,
    generator_for,
    toml_bool,
    toml_string,
    wsl_file,
)

#: the generators a fine-tune is offered for, by key
TUNABLE = ("denovo", "analogs")
#: what the run's files are called inside its folder
TRAINING_FILE = "training.smi"
VALIDATION_FILE = "validation.smi"
MODEL_FILE = "model.prior"
#: REINVENT's sampling batch for its own per-epoch report; its schema refuses less than 100
SAMPLE_BATCH = 100
#: reference molecules for TensorBoard's similarity histogram, which is never written here
REFERENCES = 0
#: how many checkpoints a run should leave, at most: each is the size of the prior
WANTED_SAVES = 10
#: the split is the same every time the same rows are fine-tuned
SPLIT_SEED = 20261202

#: tqdm's bar carries ``Epoch 3|####…`` and CUDA logs ``… used in epoch 3``; either will do
EPOCH_LINE = re.compile(r"epoch\s+(\d+)", re.IGNORECASE)
#: REINVENT's verdict, logged once at the end when there was a validation set
BEST_LINE = re.compile(r"Best validation loss \(([-+0-9.eE]+)\) was at epoch (\d+)")


@dataclass(frozen=True)
class TuneOptions:
    """What a fine-tune does, as a dialog would collect it."""

    generator: str = "denovo"
    epochs: int = 20
    batch_size: int = 50
    #: the fraction of the molecules held back to measure the loss on (0: none)
    validation: float = 0.1
    #: save (and report) every this many epochs; 0 works one out (:func:`save_every`)
    save_every: int = 0
    #: Mol2Mol only: how similar a pair of molecules must be to be trained on
    pair_similarity: float = 0.7
    device: str = "auto"  # auto | cuda | cpu, as the other run types spell it
    randomize: bool = True
    standardize: bool = True

    def to_json(self) -> dict:
        return {
            "generator": self.generator,
            "epochs": int(self.epochs),
            "batch_size": int(self.batch_size),
            "validation": float(self.validation),
            "save_every": int(self.save_every),
            "pair_similarity": float(self.pair_similarity),
            "device": self.device,
            "randomize": bool(self.randomize),
            "standardize": bool(self.standardize),
        }

    @classmethod
    def from_json(cls, raw: object) -> TuneOptions:
        """*raw* as options, falling back to the defaults field by field."""
        blank = cls()
        if not isinstance(raw, dict):
            return blank
        generator = raw.get("generator")
        device = raw.get("device")
        return replace(
            blank,
            generator=generator if generator in TUNABLE else blank.generator,
            epochs=an_int(raw.get("epochs"), blank.epochs),
            batch_size=an_int(raw.get("batch_size"), blank.batch_size),
            validation=a_float(raw.get("validation"), blank.validation),
            save_every=an_int(raw.get("save_every"), blank.save_every),
            pair_similarity=a_float(raw.get("pair_similarity"), blank.pair_similarity),
            device=device if device in ("auto", "cuda", "cpu") else blank.device,
            randomize=a_bool(raw.get("randomize"), blank.randomize),
            standardize=a_bool(raw.get("standardize"), blank.standardize),
        )

    def problem(self) -> str:
        """Why these options cannot be run, or ``""``.

        Checked here rather than at launch: REINVENT validates its config after the run has
        started, so a bad number reads as a crash (``docs/generate/phase0.md`` §3a).
        """
        if self.generator not in TUNABLE:
            return "Only De novo and Analogs can be fine-tuned."
        if self.epochs < 1:
            return "A fine-tune takes at least one epoch."
        if self.batch_size < 1:
            return "An epoch trains on at least one molecule at a time."
        if not 0.0 <= self.validation < 1.0:
            return "The share held back for validation is from 0 to less than 1."
        if self.save_every < 0:
            return "Saving happens every epoch or more rarely, never less often than never."
        if not 0.0 < self.pair_similarity <= 1.0:
            return "The similarity a pair needs is above 0 and at most 1."
        return ""


@dataclass(frozen=True)
class TunePaths:
    """A fine-tune's files, each named for the program that will open it."""

    #: the model being fine-tuned, and the one that will be written
    input_model: str
    output_model: str
    #: the molecules to train on, and those held back (``""`` when none are)
    training: str
    validation: str = ""


def save_every(options: TuneOptions) -> int:
    """How often a checkpoint is written: what was asked for, or about ten over the run.

    Each save costs a file the size of the prior *and* a sampled batch of molecules, which
    REINVENT draws whether or not anything is reporting them, so this is a cost, not a setting to
    leave at 1.
    """
    if options.save_every > 0:
        return options.save_every
    return max(1, math.ceil(max(1, int(options.epochs)) / WANTED_SAVES))


def model_file(folder: Path) -> Path:
    """The model a fine-tune writes when it has finished."""
    return folder / MODEL_FILE


def checkpoint_for(folder: Path, epoch: int) -> Path:
    """The checkpoint REINVENT writes at *epoch* (``<output_model_file>.<epoch>.chkpt``)."""
    return folder / f"{MODEL_FILE}.{epoch}.chkpt"


def checkpoints_in(folder: Path) -> list[Path]:
    """Every checkpoint a run left behind, in epoch order."""
    found = []
    for path in folder.glob(f"{MODEL_FILE}.*.chkpt"):
        number = path.name[len(MODEL_FILE) + 1 : -len(".chkpt")]
        if number.isdigit():
            found.append((int(number), path))
    return [path for _epoch, path in sorted(found)]


def tune_paths(
    options: TuneOptions, folder: Path, priors: Path, wsl: bool, model: str = ""
) -> TunePaths:
    """Where a fine-tune's files are, named for the program that opens each one.

    *model* fine-tunes a model that was itself fine-tuned, rather than the stock prior.
    """
    generator = generator_for(options.generator)
    start = Path(model) if model else priors / generator.prior
    return TunePaths(
        input_model=wsl_file(start, wsl),
        output_model=wsl_file(model_file(folder), wsl),
        training=wsl_file(folder / TRAINING_FILE, wsl),
        validation=(wsl_file(folder / VALIDATION_FILE, wsl) if wants_validation(options) else ""),
    )


def wants_validation(options: TuneOptions) -> bool:
    return options.validation > 0.0


def split(smiles: list[str], options: TuneOptions) -> tuple[list[str], list[str]]:
    """The molecules to train on and those held back, split the same way every time.

    The split is seeded rather than taken in row order: a table is usually sorted by something,
    and holding back its last tenth would hold back one end of a series rather than a sample of
    it. Nothing is held back from fewer than two molecules.
    """
    kept = [text.strip() for text in smiles if text.strip()]
    if not wants_validation(options) or len(kept) < 2:
        return kept, []
    held = min(len(kept) - 1, max(1, round(len(kept) * options.validation)))
    order = list(range(len(kept)))
    random.Random(SPLIT_SEED).shuffle(order)
    chosen = set(order[:held])
    training = [text for index, text in enumerate(kept) if index not in chosen]
    validation = [text for index, text in enumerate(kept) if index in chosen]
    return training, validation


def render_smiles(smiles: list[str]) -> str:
    """A ``.smi`` file: one molecule per line, which is the first column REINVENT reads."""
    return "".join(f"{text}\n" for text in smiles)


def render_toml(options: TuneOptions, paths: TunePaths) -> str:
    """The whole transfer-learning config for *options*.

    Only keys the schema accepts are written (``runmodes/TL/validation.py``), and the device goes
    on the command line as the other run types pass it.
    """
    generator = generator_for(options.generator)
    lines = ['run_type = "transfer_learning"', "", "[parameters]"]
    lines.extend(
        [
            f"input_model_file = {toml_string(paths.input_model)}",
            f"output_model_file = {toml_string(paths.output_model)}",
            f"smiles_file = {toml_string(paths.training)}",
        ]
    )
    if paths.validation:
        lines.append(f"validation_smiles_file = {toml_string(paths.validation)}")
    lines.extend(
        [
            f"num_epochs = {max(1, int(options.epochs))}",
            f"batch_size = {max(1, int(options.batch_size))}",
            f"save_every_n_epochs = {save_every(options)}",
            f"sample_batch_size = {SAMPLE_BATCH}",
            f"num_refs = {REFERENCES}",
            f"standardize_smiles = {toml_bool(options.standardize)}",
            f"randomize_smiles = {toml_bool(options.randomize)}",
        ]
    )
    if generator.strategies:
        # Mol2Mol trains on pairs of molecules, which it builds from the set it is given: how
        # alike two of them have to be is the one knob worth offering.
        lines.extend(
            [
                'pairs.type = "tanimoto"',
                "pairs.upper_threshold = 1.0",
                f"pairs.lower_threshold = {float(options.pair_similarity)}",
                "pairs.min_cardinality = 1",
                "pairs.max_cardinality = 199",
            ]
        )
    return "\n".join(lines) + "\n"


def epoch_of(text: str) -> int:
    """The epoch *text* reports, or 0 when it reports none.

    Two lines carry one: tqdm's own bar, whose description REINVENT sets to ``Epoch 3`` (its
    ``\\r`` updates arrive as lines, because the worker reads its child in text mode), and the
    GPU-memory line a CUDA run logs each epoch.
    """
    found = EPOCH_LINE.search(text)
    return int(found.group(1)) if found else 0


def best_epoch_of(text: str) -> tuple[int, float]:
    """The epoch REINVENT called best and its loss, or ``(0, nan)``.

    Logged once, at the end, and only when the run had a validation set — which is why chemsuite
    holds molecules back by default.
    """
    found = BEST_LINE.search(text)
    if not found:
        return 0, math.nan
    return int(found.group(2)), float(found.group(1))
