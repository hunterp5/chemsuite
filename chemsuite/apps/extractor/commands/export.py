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


"""File ▸ Export… and Open in Table…: the compounds as a file, or in a table of their own."""

from __future__ import annotations

import re
import tempfile
import time
from collections.abc import Callable
from contextlib import suppress
from pathlib import Path
from typing import TYPE_CHECKING

from PySide6.QtWidgets import QFileDialog

from chemsuite.apps.extractor.ui.export_dialog import ExportDialog
from chemsuite.apps.extractor.workspace.export import CSV, SDF, XLSX, Exporter, write
from chemsuite.core import suite
from chemsuite.core.jobs import children
from chemsuite.core.wording import plural
from chemsuite.ui.widgets.dialogs import ask

if TYPE_CHECKING:
    from .host import ExtractorHost

FILTERS = {SDF: "SD files (*.sdf)", CSV: "CSV files (*.csv)", XLSX: "Excel workbooks (*.xlsx)"}
#: files handed to the table are deleted when another is, once they are this old
KEEP_S = 7 * 24 * 3600


def ask_and_export(host: ExtractorHost) -> None:
    def go(accepted: bool, suffix: str) -> bool:
        document = host.document
        folder = document.file.path.parent if document.file.path else Path()
        chosen, _ = QFileDialog.getSaveFileName(host.program.front(), "Export",
                                                str(folder / (_stem(host) + suffix)),
                                                FILTERS[suffix])  # fmt: skip
        if not chosen:
            return False
        path = Path(chosen)
        if path.suffix.lower() != suffix:
            path = path.with_name(path.name + suffix)
        _write(host, lambda: path, accepted, f"Exporting {path.name}…",
               lambda _path, count: host.say(f"Exported {plural(count, 'compound')} to {path.name}")
               )  # fmt: skip
        return True

    host.program.show_dialog(ExportDialog(host.program.front(), host.document, go))


def ask_and_open(host: ExtractorHost) -> None:
    def go(accepted: bool, _suffix: str) -> bool:
        name = _stem(host) + SDF
        folder = host.program.cache_folder("extractor-to-table")

        def opened(path: Path, count: int) -> None:
            children.start_sibling(suite.TABLE.module, str(path))
            host.say(f"Opening {plural(count, 'compound')} in the table")

        _write(host, lambda: _room(folder) / name, accepted, "Opening in the table…", opened,
               title=False)  # fmt: skip
        return True

    host.program.show_dialog(ExportDialog(host.program.front(), host.document, go, to_table=True))


def _write(
    host: ExtractorHost, where: Callable[[], Path], accepted: bool, label: str,
    then: Callable[[Path, int], None], *, title: bool = True,
) -> None:  # fmt: skip
    """Write the compounds in the background, then go on with the file and how many it has.
    *title*: the table would show an SD file's titles as a second column of the numbers."""
    contents = host.document.contents

    def work(job) -> tuple[Path, int] | str:
        try:
            path = where()
            sheet = Exporter(contents).sheet(contents, accepted)
            write(path, sheet, job.cancel_token, title=title)
        except OSError as error:  # a full disk, or a file that Excel has open
            return str(error)
        return path, len(sheet.rows)

    def done(made: tuple[Path, int] | str) -> None:
        if isinstance(made, str):
            ask.tell(host.program.front(), "Export", "The file could not be written.", detail=made)
        else:
            then(*made)

    host.program.run(label, work, done)


def _stem(host: ExtractorHost) -> str:
    """The article's or patent's name for a file: a saved document can say anything there."""
    source = host.document.source
    name = "" if source is None else Path(source.name.replace("\\", "/")).stem
    return re.sub(r"[^\w .()-]", "_", name).strip(" .-")[:100] or "compounds"


def _room(folder: Path) -> Path:
    """A new folder in *folder*, which loses the files that are old: only those written here, in
    case someone saved another beside one."""
    folder.mkdir(parents=True, exist_ok=True)
    for old in folder.iterdir():
        if old.is_dir() and time.time() - old.stat().st_mtime > KEEP_S:
            with suppress(OSError):  # still open on Windows, or not empty
                for file in old.glob("*" + SDF):
                    file.unlink()
                old.rmdir()
    return Path(tempfile.mkdtemp(dir=folder))
