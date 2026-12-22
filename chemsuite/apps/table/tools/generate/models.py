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
"""The fine-tuned models a document remembers — by path, because each is 24 to 95 MB.

A fine-tuned model is the one thing chemsuite makes that cannot live inside the document: it is
the size of the prior it came from. So the file stays in the app's cache (or wherever the chemist
copied it to) and the document keeps the path, with enough of the run beside it to know what the
model is: the rows it was trained on, the epochs it ran, and which epoch REINVENT called best.

That means a document opened on the other machine, or after the cache has been cleared, lists a
model whose file has gone. The pane says so and the dialogs refuse it, rather than letting
REINVENT fail halfway into a run.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from PySide6.QtCore import QObject, Signal

from chemsuite.apps.table.generate.tune import TuneOptions

#: the part's key in the document
PART_KEY = "generate_models"


@dataclass
class TunedModel:
    """One fine-tune's model: where its file is, and how the training went."""

    key: str
    title: str
    #: the generator it was fine-tuned from, by key
    #: (:data:`chemsuite.apps.table.generate.tune.TUNABLE`)
    generator: str = "denovo"
    #: the model file, as this machine sees it
    path: str = ""
    #: the run's folder, which keeps the config and the log
    folder: str = ""
    #: :meth:`chemsuite.apps.table.generate.tune.TuneOptions.to_json`
    options: dict[str, Any] = field(default_factory=dict)
    #: molecules trained on, and molecules held back to measure the loss
    trained: int = 0
    held_back: int = 0
    #: epochs run, and the epoch REINVENT called best with its validation loss
    epochs: int = 0
    best_epoch: int = 0
    best_loss: float = math.nan
    #: the model file's size in bytes, as it was when the run finished
    size: int = 0
    made: str = ""
    message: str = ""

    @property
    def file(self) -> Path:
        return Path(self.path)

    @property
    def exists(self) -> bool:
        return bool(self.path) and self.file.is_file()

    def tune_options(self) -> TuneOptions:
        return TuneOptions.from_json(self.options)

    def as_json(self) -> dict[str, Any]:
        return {
            "key": self.key,
            "title": self.title,
            "generator": self.generator,
            "path": self.path,
            "folder": self.folder,
            "options": dict(self.options),
            "trained": int(self.trained),
            "held_back": int(self.held_back),
            "epochs": int(self.epochs),
            "best_epoch": int(self.best_epoch),
            "best_loss": None if not math.isfinite(self.best_loss) else float(self.best_loss),
            "size": int(self.size),
            "made": self.made,
            "message": self.message,
        }

    @classmethod
    def from_json(cls, raw: object) -> TunedModel | None:
        """One model back from a document, or None for anything that is not one."""
        if not isinstance(raw, dict):
            return None
        key = str(raw.get("key", "")).strip()
        if not key:
            return None
        loss = raw.get("best_loss")
        return cls(
            key=key,
            title=str(raw.get("title", "")),
            generator=str(raw.get("generator", "denovo")),
            path=str(raw.get("path", "")),
            folder=str(raw.get("folder", "")),
            options=raw["options"] if isinstance(raw.get("options"), dict) else {},
            trained=_an_int(raw.get("trained")),
            held_back=_an_int(raw.get("held_back")),
            epochs=_an_int(raw.get("epochs")),
            best_epoch=_an_int(raw.get("best_epoch")),
            best_loss=float(loss) if isinstance(loss, (int, float)) else math.nan,
            size=_an_int(raw.get("size")),
            made=str(raw.get("made", "")),
            message=str(raw.get("message", "")),
        )


def _an_int(value: object) -> int:
    return value if isinstance(value, int) and not isinstance(value, bool) else 0


class TunedModels(QObject):
    """The document's fine-tuned models, oldest first.

    A ``QObject``, as the campaigns are, so a dialog's Model row and the pane both follow a model
    being added or removed while they are open.
    """

    #: a model was added, renamed or removed (its key)
    changed = Signal(str)

    def __init__(self, saved: Any = None) -> None:
        super().__init__()
        self._kept: list[TunedModel] = []
        self._revision = 0
        if isinstance(saved, dict):
            for entry in saved.get("models", ()):
                found = TunedModel.from_json(entry)
                if found is not None:
                    self._kept.append(found)

    # -- the part ----------------------------------------------------------------------------
    @property
    def revision(self) -> int:
        return self._revision

    def capture(self) -> dict[str, Any]:
        if not self._kept:
            return {}
        return {"models": [item.as_json() for item in self._kept]}

    def close(self) -> None:
        """The document is closing: the model files are not ours to delete."""

    # -- the models --------------------------------------------------------------------------
    def all(self) -> list[TunedModel]:
        return list(self._kept)

    def for_generator(self, generator: str) -> list[TunedModel]:
        """The models a run of *generator* could start from."""
        return [item for item in self._kept if item.generator == generator]

    def find(self, key: str) -> TunedModel | None:
        return next((item for item in self._kept if item.key == key), None)

    def find_path(self, path: str) -> TunedModel | None:
        wanted = str(path).strip()
        if not wanted:
            return None
        return next((item for item in self._kept if item.path == wanted), None)

    def add(self, model: TunedModel) -> TunedModel:
        self._kept.append(model)
        self._touch(model.key)
        return model

    def rename(self, key: str, title: str) -> None:
        found = self.find(key)
        if found is None or not title.strip():
            return
        found.title = title.strip()
        self._touch(key)

    def forget(self, key: str) -> None:
        """Take a model out of the document. Its file is left alone: it may be in use."""
        self._kept = [item for item in self._kept if item.key != key]
        self._touch(key)

    def _touch(self, key: str) -> None:
        self._revision += 1
        self.changed.emit(key)


def _now() -> str:
    from datetime import datetime

    return datetime.now().isoformat(timespec="seconds")


def new_model(
    key: str,
    title: str,
    options: TuneOptions,
    model: Path,
    folder: Path,
    *,
    trained: int,
    held_back: int,
    epochs: int,
    best_epoch: int,
    best_loss: float,
    size: int,
    message: str = "",
) -> TunedModel:
    """A model a fine-tune has just written, ready to be added to the document."""
    return TunedModel(
        key=key,
        title=title,
        generator=options.generator,
        path=str(model),
        folder=str(folder),
        options=options.to_json(),
        trained=trained,
        held_back=held_back,
        epochs=epochs,
        best_epoch=best_epoch,
        best_loss=best_loss,
        size=size,
        made=_now(),
        message=message,
    )
