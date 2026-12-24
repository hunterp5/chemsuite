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

"""File ▸ New, Open…, Open Recent, Save and Save As…. A window has one article or patent open;
opening another takes its place."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

from PySide6.QtWidgets import QFileDialog

from chemsuite.apps.extractor.pages import source as sources
from chemsuite.apps.extractor.recognize.found import Findings
from chemsuite.apps.extractor.workspace import file as extraction
from chemsuite.core.wording import plural
from chemsuite.ui.widgets.dialogs import ask

if TYPE_CHECKING:
    from .host import ExtractorHost

OPEN_FILTER = (
    f"Articles, patents and extractions (*.pdf *.zip *{extraction.SUFFIX});;"
    f"Articles (*.pdf);;USPTO patents (*.zip);;Extractions (*{extraction.SUFFIX})"
)
Opened = tuple[sources.Source | None, Findings]
SAVE_FILTER = f"Extractions (*{extraction.SUFFIX})"


def may_leave(host: ExtractorHost) -> bool:
    """Ask whether to stop the document's jobs, then whether to save: False when canceled."""
    working = [job for job in host.program.runner.active_jobs if not job.background]
    if working and not ask.confirm(
        host.program.front(), "Stop Jobs",
        f"Stop {plural(len(working), 'job')} of this document?", "Stop",
    ):  # fmt: skip
        return False
    if not host.document.modified:
        return True
    answer = ask.save_changes(host.program.front(), f"“{host.document.name}”")
    return answer == ask.DISCARD or (answer == ask.SAVE and save(host))


def new(host: ExtractorHost) -> bool:
    if not may_leave(host):
        return False
    _replace(host, None, Findings(), None)
    host.say("")
    return True


def ask_and_open(host: ExtractorHost) -> None:
    path, _ = QFileDialog.getOpenFileName(host.program.front(), "Open", "", OPEN_FILTER)
    if path:
        open_files(host, [path])


def open_files(host: ExtractorHost, paths: list[str]) -> None:
    """Open the first of *paths* in the background."""
    if not paths:
        return
    path = Path(paths[0])
    saved = extraction.is_extraction(path)

    def work(_job) -> Opened | str:
        try:
            return extraction.read(path) if saved else (sources.read(path), Findings())
        except (extraction.ExtractionFileError, sources.SourceError, OSError) as error:
            return str(error)  # a file that is not one: said, not a crash box

    def done(found: Opened | str) -> None:
        if isinstance(found, str):
            host.say(f"Could not open {path.name}: {found}")
            return
        if not may_leave(host):
            return
        if saved and not host.document.file.claim(path):
            host.say(f"{path.name} is open in another window")
            return
        _replace(host, *found, path if saved else None)
        others = f"; {plural(len(paths) - 1, 'other file')} not opened" if paths[1:] else ""
        host.say(f"Opened {path.name}{others}")
        host.program.remember_files([path])

    host.program.run(f"Opening {path.name}…", work, done)


def _replace(
    host: ExtractorHost, source: sources.Source | None, findings: Findings, path: Path | None
) -> None:
    for job in host.program.runner.active_jobs:
        job.cancel()
    host.document.open(source, path, findings)


def save(host: ExtractorHost) -> bool:
    path = host.document.file.path
    return save_as(host) if path is None else write(host, path)


def save_as(host: ExtractorHost) -> bool:
    source, path = host.document.source, host.document.file.path
    if source is None:
        return False
    start = path or Path(source.name).with_suffix(extraction.SUFFIX)
    chosen, _ = QFileDialog.getSaveFileName(
        host.program.front(), "Save As", str(start), SAVE_FILTER
    )
    return bool(chosen) and write(host, Path(chosen))


def write(host: ExtractorHost, path: Path) -> bool:
    """Save the document at *path*, and wait for it."""
    if not extraction.is_extraction(path):
        path = path.with_name(path.name + extraction.SUFFIX)
    document = host.document
    if not document.file.claim(path):
        host.say(f"{path.name} is open in another window: save under another name")
        return False
    source, findings, done = document.source, document.findings, []

    def work(job) -> None:
        extraction.save(path, source, findings, job.cancel_token)

    def saved(_result: None) -> None:
        document.saved(path, findings)
        host.say(f"Saved {path.name}")
        host.program.remember_files([path])
        done.append(True)

    host.program.jobs.run(f"Saving {path.name}…", work, saved, wait=True)
    if not done:
        document.file.unclaim()
    return bool(done)
