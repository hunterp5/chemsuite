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

"""The applications of the suite: a fixed list, one short manifest each.

This is all that shared code, and one application, knows of another: plain data, nothing imported.
The tests hold it to what each application really is.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class App:
    id: str
    #: the command that starts it, and the module ``python -m`` runs
    command: str
    module: str
    #: the files it opens as its own documents
    files: tuple[str, ...]
    #: its pages of the Settings window (``settings_hub.PAGES``), in their order
    settings: tuple[str, ...]
    #: the programs its External page sets up (``core.external_tools``)
    external: tuple[str, ...]
    #: the protocol of ``bridge.py`` it answers, and the one it asks of the other side (none:
    #: it has no part in the bridge)
    offers: str = ""
    asks: str = ""


TABLE = App(
    id="table",
    command="chemsuite",
    module="chemsuite.apps.table.main",
    files=(".csd",),
    settings=("general", "appearance", "keyboard", "tools"),
    external=(
        "aizynthfinder_python",
        "aizynthfinder_config",
        "generate_python",
        "generate_wsl_python",
        "generate_priors",
        "xtb",
        "wsl",
    ),
    offers="Bridge",
    asks="ViewerBridge",
)
VIEWER = App(
    id="viewer",
    command="chemsuite-viewer",
    module="chemsuite.apps.viewer.main",
    files=(".cspx",),
    settings=("general", "appearance", "tools"),
    external=("openmm_python", "openmm_wsl_python", "gnina", "gnina_libraries", "xtb", "wsl"),
    offers="ViewerBridge",
    asks="Bridge",
)
EXTRACTOR = App(
    id="extractor",
    command="chemsuite-extractor",
    module="chemsuite.apps.extractor.main",
    files=(".csxt",),
    settings=("general", "appearance"),
    external=(),
)
APPS = (TABLE, VIEWER, EXTRACTOR)
