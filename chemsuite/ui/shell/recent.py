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
"""Open Recent: a program's list of recent files, kept in the user's settings, and its menu.
*key* is the list's place there: each of the suite's programs has its own."""

from __future__ import annotations

import logging
import os
from collections.abc import Callable, Iterable
from pathlib import Path

from PySide6.QtWidgets import QMenu

from chemsuite.core.settings import Settings, add_recent

from .settings_hub import cache_folder, settings_hub

log = logging.getLogger(__name__)


def remember(key: str, paths: Iterable[str | Path]) -> None:
    """Put *paths* at the top of the list, the last of them first."""
    found = [os.path.abspath(path) for path in paths]
    if not found:
        return

    def change(settings: Settings) -> None:
        for path in found:
            add_recent(settings, path, key)

    try:
        settings_hub().update_quietly(change)
    except OSError as error:  # the file itself was opened or saved: no reason to fail
        log.warning("the recent files could not be saved: %s", error)


def remember_place(key: str, path: Path) -> None:
    """Put *path* at the top of the list, and its folder where the next file dialog starts. Not one
    that another program of the suite left in the cache folder: what is there is deleted."""
    if path.resolve().is_relative_to(cache_folder().resolve()):
        return

    def change(settings: Settings) -> None:
        add_recent(settings, str(path), key)
        settings.files.last_directory = str(path.parent)

    settings_hub().update(change)


def fill(menu: QMenu, key: str, open_path: Callable[[Path], object]) -> None:
    """Fill *menu* with the list; choosing a file calls *open_path*. It looks for each file on
    the disk, so fill it as it opens."""
    menu.clear()
    menu.setToolTipsVisible(True)
    recent = settings_hub().settings.get(key)
    for text in recent:
        path = Path(text)
        name = path.name.replace("&", "&&")
        action = menu.addAction(name)
        action.setToolTip(text)
        action.setStatusTip(text)
        if path.exists():
            action.triggered.connect(lambda _c=False, p=path: open_path(p))
        else:
            action.setEnabled(False)
            action.setText(f"{name} (missing)")
    if not recent:
        menu.addAction("No Recent Files").setEnabled(False)
    menu.addSeparator()
    clear = menu.addAction("Clear Recent")
    clear.setEnabled(bool(recent))
    clear.triggered.connect(lambda: settings_hub().update_quietly(lambda s: s.set(key, [])))
