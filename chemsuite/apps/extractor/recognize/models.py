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

"""The networks' files: where they are, fetching them, and opening them.

They are too large to ship (695 MB), so they come from a release of chemsuite's on GitHub or from
a folder, once. Every file is checked against its SHA-256 before it is kept. They are ONNX
graphs, which hold no code of their own; how each was made is in ``scripts/review/ocsr_onnx.py``
and ``ocsr_marks.py``, and whose work they are in ``data/NOTICE-models.txt``.
"""

from __future__ import annotations

import hashlib
import os
import shutil
from dataclasses import dataclass
from pathlib import Path

import onnxruntime
from onnxruntime.capi import onnxruntime_pybind11_state as onnx_errors

from chemsuite.core.download import DownloadError, Opener, download_file
from chemsuite.core.jobs import CancelToken, Progress, check

RELEASE = "extractor-weights-1"
URL = f"https://github.com/hunterp5/chemsuite/releases/download/{RELEASE}/"
#: what opening a damaged or foreign file raises: they share no base but Exception
UNREADABLE = (onnx_errors.Fail, onnx_errors.InvalidProtobuf, onnx_errors.InvalidGraph,
              onnx_errors.InvalidArgument, onnx_errors.NoSuchFile, onnx_errors.NotImplemented,
              onnx_errors.RuntimeException, RuntimeError, ValueError)  # fmt: skip
PURPOSE = "extractor's recognition models"
CHUNK = 1 << 20


@dataclass(frozen=True)
class ModelFile:
    name: str
    size: int
    sha256: str


FILES = (
    ModelFile("detector_backbone.onnx", 188_469_710,
              "764bef8d94309f2b7fbf75888bba91801543121ad6f00682b6788ed06bb22b8b"),
    ModelFile("detector_boxes.onnx", 55_646_397,
              "bb5653a571f4a3869f192e66c9bfaddd2fd292b0953f3c687a6ec49860db0893"),
    ModelFile("detector_masks.onnx", 10_512_622,
              "ce8c85a472cc536120ef78c026827a61128aea637db4725f78e27e567cf68152"),
    ModelFile("encoder.onnx", 385_377_653,
              "5ed35d5503f9093b253e3837e31d4f6eb4cdc4e54910e5bcd4c58435bd7814d8"),
    ModelFile("step.onnx", 22_656_622,
              "a420dc0c57fc0ef35102f8294f80472a3822aca1da6e44bbf36fa03d9a2a814a"),
    ModelFile("bonds.onnx", 537_080,
              "c33633610c8d8ca6657cb6c775236f6ce228d27a2f1be3900ff17e23305fab49"),
    ModelFile("marks.onnx", 871_937,
              "85bd83d60f9919fb4790a51c97e35fc842d7728c366a9bdd57db7378157311a3"),
    ModelFile("text_lines.onnx", 9_929_594,
              "090f04abcd9d9a7498bc4ebf677e4cb9bdce1fe4197ddb7e529f1ef44e1ff94f"),
    ModelFile("text.onnx", 21_234_383,
              "6f327246b50388f3c176ae304bd95767ea6dc0c9ae92153ef8cbe210b3c14884"),
)  # fmt: skip


class ModelError(RuntimeError):
    """The networks cannot be fetched or used, and why."""


class Networks:
    """The networks in *folder*, each opened when it is asked for."""

    def __init__(self, folder: Path, threads: int) -> None:
        self.folder = folder
        self.threads = threads

    def session(self, name: str) -> onnxruntime.InferenceSession:
        options = onnxruntime.SessionOptions()
        options.intra_op_num_threads = self.threads
        path = self.folder / f"{name}.onnx"
        try:
            return onnxruntime.InferenceSession(
                str(path), options, providers=["CPUExecutionProvider"]
            )
        except UNREADABLE as error:
            raise ModelError(f"{path.name} cannot be opened: {error}") from error


def missing(folder: Path) -> list[ModelFile]:
    """The files not in *folder* yet. Their contents were checked when they were put there."""
    return [f for f in FILES if not _has(folder / f.name, f.size)]


def _has(path: Path, size: int) -> bool:
    try:
        return path.stat().st_size == size
    except OSError:
        return False


def megabytes(files: list[ModelFile]) -> int:
    return round(sum(file.size for file in files) / 1e6)


def download(
    folder: Path,
    *,
    cancel: CancelToken | None = None,
    progress: Progress | None = None,
    opener: Opener | None = None,
) -> None:
    """Fetch what is missing into *folder*. Raises :class:`ModelError`; a canceled or broken
    download goes on where it stopped."""
    folder.mkdir(parents=True, exist_ok=True)
    todo = missing(folder)
    total, before = sum(f.size for f in todo), 0
    for file in todo:
        check(cancel)
        path = folder / f"{file.name}.new"  # no name of a finished file until it is checked
        try:
            download_file(URL + file.name, path, purpose=PURPOSE, opener=opener, cancel=cancel,
                          report=lambda got, b=before: _tell(progress, b + got, total))  # fmt: skip
        except DownloadError as error:
            raise ModelError(str(error)) from error
        _keep(path, folder, file, cancel)
        before += file.size


def install(
    source: Path,
    folder: Path,
    *,
    cancel: CancelToken | None = None,
    progress: Progress | None = None,
) -> None:
    """Copy what is missing in *folder* from *source*, a folder with the same files."""
    folder.mkdir(parents=True, exist_ok=True)
    todo = missing(folder)
    absent = [f.name for f in todo if not (source / f.name).is_file()]
    if absent:
        raise ModelError(f"That folder has no {', '.join(absent)}.")
    for number, file in enumerate(todo):
        check(cancel)
        _tell(progress, number, len(todo))
        path = folder / f"{file.name}.new"
        try:
            shutil.copyfile(source / file.name, path)
        except OSError as error:
            path.unlink(missing_ok=True)
            raise ModelError(f"{file.name} cannot be copied: {error}") from error
        _keep(path, folder, file, cancel)


def _tell(progress: Progress | None, done: int, total: int) -> None:
    if progress is not None:
        progress(done, total)


def _keep(path: Path, folder: Path, file: ModelFile, cancel: CancelToken | None) -> None:
    """Give a new file its name once it is seen to be the right one; delete it if it is not."""
    digest = hashlib.sha256()
    with open(path, "rb") as held:
        while block := held.read(CHUNK):
            check(cancel)
            digest.update(block)
    if digest.hexdigest() != file.sha256:
        path.unlink()
        raise ModelError(f"{file.name} is not the file it should be, and was not kept.")
    os.replace(path, folder / file.name)
