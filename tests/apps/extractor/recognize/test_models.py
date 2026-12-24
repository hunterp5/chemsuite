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


from __future__ import annotations

import hashlib

import pytest

from chemsuite.apps.extractor.recognize import models


@pytest.fixture
def small(monkeypatch, tmp_path):
    """Two small files in place of the real ones, in a folder."""
    source = tmp_path / "from"
    source.mkdir()
    files = []
    for name in ("a.onnx", "b.onnx"):
        data = name.encode() * 10
        (source / name).write_bytes(data)
        files.append(models.ModelFile(name, len(data), hashlib.sha256(data).hexdigest()))
    monkeypatch.setattr(models, "FILES", tuple(files))
    return source


def test_the_models_are_installed_from_a_folder(small, tmp_path) -> None:
    to = tmp_path / "to"
    assert len(models.missing(to)) == 2
    models.install(small, to)
    assert models.missing(to) == []
    assert sorted(p.name for p in to.iterdir()) == ["a.onnx", "b.onnx"]


def test_a_file_that_is_not_the_right_one_is_not_kept(small, tmp_path) -> None:
    (small / "b.onnx").write_bytes(b"x" * 60)
    with pytest.raises(models.ModelError, match="b.onnx is not the file"):
        models.install(small, tmp_path / "to")
    assert [p.name for p in (tmp_path / "to").iterdir()] == ["a.onnx"]
    (small / "a.onnx").unlink()
    with pytest.raises(models.ModelError, match="no a.onnx"):
        models.install(small, tmp_path / "other")


def test_a_download_is_refused_without_the_network(small, tmp_path, monkeypatch) -> None:
    monkeypatch.setattr("chemsuite.core.download.network_allowed", lambda: False)
    with pytest.raises(models.ModelError):
        models.download(tmp_path / "to")


def test_a_file_that_is_no_network_is_said(tmp_path) -> None:
    (tmp_path / "step.onnx").write_bytes(b"junk")
    with pytest.raises(models.ModelError, match=r"step\.onnx cannot be opened"):
        models.Networks(tmp_path, 1).session("step")
