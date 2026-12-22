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
"""What more than one tool uses: widgets, row helpers and builders that belong to no one tool.

A tool package imports only itself, this package and the bridge's public modules
(``tests/test_architecture.py``, ``test_tools_import_no_other_tools_internals``). Code another
tool wants moves here rather than being imported from the tool that wrote it.
"""
