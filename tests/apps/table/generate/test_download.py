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
"""Fetching the priors, over a served stand-in rather than the network."""

from __future__ import annotations

import hashlib
import io
import urllib.error
from pathlib import Path

import pytest

from chemsuite.apps.table.generate import priors
from chemsuite.apps.table.generate.download import download_priors
from chemsuite.apps.table.generate.priors import PriorFile
from chemsuite.core.download import DownloadError
from chemsuite.core.jobs import Cancelled, CancelToken

#: two small files in place of the real 294 MB, pinned exactly as the real ones are
BODIES = {"one.prior": b"first model" * 4, "two.prior": b"second model" * 4}


def pinned(name: str) -> PriorFile:
    body = BODIES[name]
    return PriorFile(
        name,
        len(body),
        hashlib.md5(body).hexdigest(),
        hashlib.sha256(body).hexdigest(),
    )


SMALL = tuple(pinned(name) for name in BODIES)


@pytest.fixture(autouse=True)
def small(monkeypatch: pytest.MonkeyPatch) -> tuple[PriorFile, ...]:
    monkeypatch.setattr(priors, "NEEDED", SMALL)
    return SMALL


class _Response(io.BytesIO):
    def __init__(self, body: bytes, status: int = 200) -> None:
        super().__init__(body)
        self.status = status
        self.headers = {"Content-Length": str(len(body))}


class Opener:
    """Serves each prior's recorded body, and records every request."""

    def __init__(self, *, honour_range: bool = True, fail: str = "", corrupt: str = "") -> None:
        self.honour_range = honour_range
        self.fail = fail
        self.corrupt = corrupt
        self.urls: list[str] = []
        self.ranges: list[str] = []

    def body(self, url: str) -> bytes:
        name = next(item.name for item in SMALL if item.name in url)
        if name == self.corrupt:
            return b"x" * len(BODIES[name])  # the right length, the wrong file
        return BODIES[name]

    def __call__(self, request, timeout=None):
        assert timeout
        url = request.full_url
        self.urls.append(url)
        if self.fail and self.fail in url:
            raise urllib.error.HTTPError(url, 503, "busy", {}, None)
        body = self.body(url)
        wanted = request.get_header("Range")
        if wanted and self.honour_range:
            self.ranges.append(wanted)
            start = int(wanted.split("=")[1].split("-")[0])
            return _Response(body[start:], status=206)
        return _Response(body)


class TestFetching:
    def test_both_files_arrive_and_are_kept(self, tmp_path: Path) -> None:
        fetched = download_priors(tmp_path, opener=Opener())
        assert [item.name for item in fetched] == [item.name for item in SMALL]
        for item in SMALL:
            assert (tmp_path / item.name).read_bytes() == BODIES[item.name]

    def test_nothing_is_left_half_written(self, tmp_path: Path) -> None:
        download_priors(tmp_path, opener=Opener())
        assert list(tmp_path.glob("*.part")) == []

    def test_a_file_already_there_is_not_fetched_again(self, tmp_path: Path) -> None:
        first = SMALL[0]
        (tmp_path / first.name).write_bytes(BODIES[first.name])
        opener = Opener()
        fetched = download_priors(tmp_path, opener=opener)
        assert [item.name for item in fetched] == [SMALL[1].name]
        assert not any(first.name in url for url in opener.urls)

    def test_a_full_folder_asks_for_nothing(self, tmp_path: Path) -> None:
        for item in SMALL:
            (tmp_path / item.name).write_bytes(BODIES[item.name])
        opener = Opener()
        assert download_priors(tmp_path, opener=opener) == []
        assert opener.urls == []

    def test_the_folder_is_made_if_it_is_not_there(self, tmp_path: Path) -> None:
        folder = tmp_path / "not" / "yet"
        download_priors(folder, opener=Opener())
        assert (folder / SMALL[0].name).is_file()

    def test_progress_is_reported_in_megabytes(self, tmp_path: Path) -> None:
        seen: list[tuple[int, int]] = []
        download_priors(tmp_path, opener=Opener(), progress=lambda d, t: seen.append((d, t)))
        assert seen
        assert all(done <= total for done, total in seen)


class TestResuming:
    def test_an_interrupted_file_resumes_where_it_stopped(self, tmp_path: Path) -> None:
        first = SMALL[0]
        part = tmp_path / (first.name + ".part")
        part.write_bytes(BODIES[first.name][:5])
        opener = Opener()
        download_priors(tmp_path, opener=opener)
        assert opener.ranges == ["bytes=5-"]
        assert (tmp_path / first.name).read_bytes() == BODIES[first.name]

    def test_a_server_that_ignores_the_range_starts_the_file_again(self, tmp_path: Path) -> None:
        first = SMALL[0]
        (tmp_path / (first.name + ".part")).write_bytes(BODIES[first.name][:5])
        download_priors(tmp_path, opener=Opener(honour_range=False))
        assert (tmp_path / first.name).read_bytes() == BODIES[first.name]


class TestWhenAFileIsNotWhatItClaims:
    def test_a_file_failing_its_checksum_is_deleted(self, tmp_path: Path) -> None:
        first = SMALL[0]
        with pytest.raises(DownloadError, match="published checksum"):
            download_priors(tmp_path, opener=Opener(corrupt=first.name))
        assert not (tmp_path / first.name).exists()
        assert not (tmp_path / (first.name + ".part")).exists()

    def test_the_rest_are_not_fetched_after_one_fails(self, tmp_path: Path) -> None:
        with pytest.raises(DownloadError):
            download_priors(tmp_path, opener=Opener(corrupt=SMALL[0].name))
        assert not (tmp_path / SMALL[1].name).exists()

    def test_a_file_of_the_wrong_length_is_refused(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        # The pin says one length, the server serves another: the check before it is kept.
        monkeypatch.setattr(priors, "NEEDED", (PriorFile("one.prior", 999, "0" * 32, "0" * 64),))
        with pytest.raises(DownloadError):
            download_priors(tmp_path, opener=Opener())
        assert not (tmp_path / "one.prior").exists()

    def test_a_server_error_is_reported_with_the_file_it_was_for(self, tmp_path: Path) -> None:
        with pytest.raises(DownloadError, match="one.prior"):
            download_priors(tmp_path, opener=Opener(fail="one.prior"))


class TestCancelling:
    def test_a_cancel_keeps_the_part_file_for_next_time(self, tmp_path: Path) -> None:
        token = CancelToken()

        def progress(_done: int, _total: int) -> None:
            token.cancel()  # after the first chunk of the first file

        with pytest.raises(Cancelled):
            download_priors(tmp_path, opener=Opener(), cancel=token, progress=progress)
        assert not (tmp_path / SMALL[0].name).exists()
        assert (tmp_path / (SMALL[0].name + ".part")).is_file()

    def test_a_cancel_before_the_first_file_fetches_nothing(self, tmp_path: Path) -> None:
        token = CancelToken()
        token.cancel()
        opener = Opener()
        with pytest.raises(Cancelled):
            download_priors(tmp_path, opener=opener, cancel=token)
        assert opener.urls == []
