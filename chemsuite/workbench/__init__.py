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
"""The standalone Macromolecule Viewer: ``chemsuite-viewer``, an application of its own beside
chemsuite's table window.

It opens and saves session files (``.cspx``) and runs the workbench's structure commands
(:mod:`chemsuite.tools.macromolecule.common`) through a host of its own; what makes table rows
it sends to chemsuite. It never imports the table window, the table or ``app.main``
(``tests/test_import_boundaries.py``).
"""
