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

"""Extract ▸ Find Structures, and getting the models it needs."""

from __future__ import annotations

from collections.abc import Callable
from functools import partial
from pathlib import Path
from typing import TYPE_CHECKING

from PySide6.QtWidgets import QFileDialog

from chemsuite.apps.extractor.compounds.links import Links
from chemsuite.apps.extractor.pages.source import SourceError
from chemsuite.apps.extractor.recognize import models
from chemsuite.apps.extractor.recognize.found import Findings
from chemsuite.apps.extractor.recognize.graph import agree
from chemsuite.core.download import network_allowed
from chemsuite.core.jobs.parallel import default_workers
from chemsuite.core.wording import plural
from chemsuite.ui.widgets.dialogs import ask

if TYPE_CHECKING:
    from .host import ExtractorHost

#: the networks gain nothing from more
MOST_THREADS = 4


def folder(host: ExtractorHost) -> Path:
    return host.program.cache_folder(models.RELEASE)


def find(host: ExtractorHost) -> None:
    """Search the document and read what is found, going on from what is there."""
    if host.document.source is None or host.is_finding():
        return
    lacking = models.missing(folder(host))
    if lacking:
        _ask_for_models(host, lacking)
        return
    document = host.document
    source, before = document.source, document.findings
    networks = models.Networks(folder(host), min(MOST_THREADS, default_workers()))

    def work(job) -> Findings | str:
        # imported here: SciPy and the drawing code are not needed to open a window
        from chemsuite.apps.extractor.recognize.extract import extract

        try:
            return extract(source, networks, before, cancel=job.cancel_token, progress=job.report)
        except (models.ModelError, SourceError) as error:
            return str(error)

    def done(found: Findings | str) -> None:
        if isinstance(found, str):
            ask.tell(host.program.front(), "Find Structures", found)
            return
        if found != document.findings:
            document.found(found)
        host.say(summary(found))

    host.finding = host.program.run(f"Finding structures in {source.name}…", work, done,
                                    keep_partial=True)  # fmt: skip


def summary(found: Findings) -> str:
    said = f"Found {plural(len(found.structures), 'structure')}"
    parts = []
    if found.unread:
        parts.append(f"{found.unread} not read yet")
    links = Links(found)
    if named := sum(bool(links.name(i)) for i in range(len(found.structures))):
        parts.append(f"{named} with a compound number")
    if marked := sum(one.marks > 0 for one in found.structures):
        parts.append(f"{marked} with attachment points")
    checked = [one for one in found.structures if one.filed and one.reading is not None]
    if other := sum(not agree(one.filed, one.reading.smiles) for one in checked):
        parts.append(f"{other} unlike the patent's own file")
    return said + (f": {', '.join(parts)}" if parts else "")


def _ask_for_models(host: ExtractorHost, lacking: list[models.ModelFile]) -> None:
    if not network_allowed():
        ask.tell(host.program.front(), "Recognition Models",
                 "The recognition models are not on this computer, and downloads are turned off.",
                 detail="Extract ▸ Install Models from Folder… installs them.")  # fmt: skip
        return
    if ask.confirm(host.program.front(), "Download Recognition Models",
                   f"Download the models that read structures ({models.megabytes(lacking)} MB)?",
                   "Download",
                   detail="They are needed once. Extract ▸ Install Models from Folder… takes them "
                          "from a folder instead."):  # fmt: skip
        _get(host, "Downloading recognition models…", models.download, lambda: find(host))


def install(host: ExtractorHost) -> None:
    """Take the models from a folder: for a computer without the network."""
    chosen = QFileDialog.getExistingDirectory(host.program.front(), "Install Models from Folder")
    if chosen:
        fetch = partial(models.install, Path(chosen))
        _get(host, "Installing recognition models…", fetch, lambda: None)


def _get(
    host: ExtractorHost, label: str, fetch: Callable[..., None], then: Callable[[], None]
) -> None:
    to = folder(host)

    def work(job) -> str:
        try:
            fetch(to, cancel=job.cancel_token, progress=job.report)
        except (models.ModelError, OSError) as error:
            return str(error)
        return ""

    def done(problem: str) -> None:
        if problem:
            ask.tell(host.program.front(), "Recognition Models", problem)
            return
        host.say("The recognition models are ready")
        then()

    host.program.run(label, work, done)
