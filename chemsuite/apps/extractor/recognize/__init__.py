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

"""Finding the drawings on a page and reading them, with networks in ONNX Runtime. No Qt.

``models`` holds the files of the networks. A page goes through ``detect`` (where the drawings
are) and ``cutout`` (each one whole, without its neighbors); a patent's drawing through ``filed``,
since its ChemDraw file says where each molecule is. ``read`` turns a picture into atoms and
bonds, ``graph`` those into a molecule, and ``marks`` finds the attachment points that ``read``
takes for carbon. ``extract`` does all of it for a document.
"""
