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

"""The view's pages (the empty page, the 3D view): structure and session files dropped on them
from a file manager open as File ▸ Open… opens them."""

from __future__ import annotations

from chemsuite.apps.viewer.structure import io
from chemsuite.apps.viewer.workspace.file import is_session
from chemsuite.ui.widgets.file_stack import FileStack


class ViewStack(FileStack):
    def takes(self, path: str) -> bool:
        return is_session(path) or io.readable([path])
