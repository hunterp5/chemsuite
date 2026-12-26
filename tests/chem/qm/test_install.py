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
import os
import tarfile
from pathlib import Path

import pytest

from chemsuite.chem.qm import install, program
from chemsuite.chem.qm.errors import NotInstalled, QmError


def built(folder: Path, *, binary: str = "bin/xtb", top: str = "xtb-6.7.1") -> Path:
    """An archive shaped like the release's: a top folder of ``bin``, ``lib`` and ``share``."""
    tree = folder / "tree" / top
    (tree / Path(binary).parent).mkdir(parents=True, exist_ok=True)
    (tree / binary).write_text("#!/bin/sh\necho xtb version 6.7.1\n")
    (tree / "lib").mkdir()
    (tree / "lib" / "libxtb.6.dylib").write_text("library")
    (tree / "share" / "xtb").mkdir(parents=True, exist_ok=True)
    (tree / "share" / "xtb" / "param_gfn2-xtb.txt").write_text("parameters")
    archive = folder / "xtb.tar.gz"
    with tarfile.open(archive, "w:gz") as out:
        out.add(tree, arcname=top)
    return archive


def pin(monkeypatch, archive: Path, key=("darwin", "arm64")) -> install.Archive:
    """Pin *archive* as this machine's, so the guard lets it through."""
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    entry = install.Archive(archive.name, archive.stat().st_size, digest)
    monkeypatch.setattr(install, "ARCHIVES", {key: entry})
    monkeypatch.setattr(install, "machine", lambda: key[1])
    monkeypatch.setattr(install.sys, "platform", key[0])
    return entry


def test_only_the_builds_that_were_run_can_be_downloaded() -> None:
    """Windows' and Linux's have not been, so they refuse by design until they are."""
    for key, entry in install.ARCHIVES.items():
        if key[0] == "darwin":
            assert install.archive(key) is entry
            assert len(entry.sha256) == 64
            assert install.megabytes(entry) > 0
        else:
            with pytest.raises(NotInstalled, match="not published yet"):
                install.archive(key)


def test_an_unknown_machine_says_which_one() -> None:
    with pytest.raises(NotInstalled, match="no xtb build for sunos5 sparc"):
        install.archive(("sunos5", "sparc"))


@pytest.mark.parametrize(
    ("reported", "wanted"),
    [("x86_64", "amd64"), ("AMD64", "amd64"), ("aarch64", "arm64"), ("arm64", "arm64")],
)
def test_architectures_are_spelled_one_way(monkeypatch, reported, wanted) -> None:
    monkeypatch.setattr(install.platform, "machine", lambda: reported)
    assert install.machine() == wanted


def test_a_checked_archive_is_unpacked_and_runnable(tmp_path, monkeypatch) -> None:
    archive = built(tmp_path)
    pin(monkeypatch, archive)
    folder = tmp_path / "cache"
    binary = install.install(archive, folder)
    assert binary == folder / "bin" / program.BINARY
    assert binary.is_file()
    assert (folder / "lib" / "libxtb.6.dylib").is_file(), "xtb does not start without it"
    assert (folder / "share" / "xtb" / "param_gfn2-xtb.txt").is_file()
    if os.name != "nt":
        assert os.access(binary, os.X_OK), "a tarball can lose the permission on the way through"
    assert not list(folder.glob("*.new")), "the archive was not left behind"
    assert not (folder / "unpacking").exists()
    # and the program found beside it knows where its parameters are
    found = install.program(folder)
    assert found.parameters == str(folder / "share" / "xtb")
    assert install.installed(folder) == binary


def test_an_archive_that_is_not_the_right_file_is_not_kept(tmp_path, monkeypatch) -> None:
    archive = built(tmp_path)
    entry = pin(monkeypatch, archive)
    wrong = install.Archive(entry.name, entry.size, "00" * 32)
    monkeypatch.setattr(install, "ARCHIVES", {("darwin", "arm64"): wrong})
    folder = tmp_path / "cache"
    with pytest.raises(QmError, match="not the file it should be"):
        install.install(archive, folder)
    assert not list(folder.glob("*.new")), "the bad file was deleted"
    assert install.installed(folder) is None


def test_an_archive_with_no_binary_in_it_is_refused(tmp_path, monkeypatch) -> None:
    archive = built(tmp_path, binary="bin/something-else")
    pin(monkeypatch, archive)
    with pytest.raises(QmError, match="no bin/xtb in it"):
        install.install(archive, tmp_path / "cache")


def test_a_missing_source_says_so(tmp_path, monkeypatch) -> None:
    pin(monkeypatch, built(tmp_path))
    with pytest.raises(QmError, match="There is no file at"):
        install.install(tmp_path / "absent.tar.gz", tmp_path / "cache")


def test_an_xtb_already_there_is_not_fetched_again(tmp_path, monkeypatch) -> None:
    archive = built(tmp_path)
    pin(monkeypatch, archive)
    folder = tmp_path / "cache"
    install.install(archive, folder)

    def refuse(*_args, **_kwargs):  # pragma: no cover - the point is that it is not called
        raise AssertionError("it downloaded again")

    monkeypatch.setattr(install, "download_file", refuse)
    assert install.download(folder) == folder / "bin" / program.BINARY


def test_the_program_offers_to_fetch_when_there_is_none(tmp_path) -> None:
    with pytest.raises(NotInstalled, match="has not been downloaded yet"):
        install.program(tmp_path)


def test_where_the_parameters_are_found(tmp_path) -> None:
    root = tmp_path / "xtb"
    (root / "bin").mkdir(parents=True)
    binary = root / "bin" / "xtb"
    binary.write_text("")
    assert program.beside(binary) == ""  # nothing of its own: the machine's XTBPATH stands
    (root / "share" / "xtb").mkdir(parents=True)
    (root / "share" / "xtb" / "param_gfn2-xtb.txt").write_text("")
    assert program.beside(binary) == str(root / "share" / "xtb")
