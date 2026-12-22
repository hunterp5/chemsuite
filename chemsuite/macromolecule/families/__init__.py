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
"""What Structure ▸ Annotate finds, Qt-free: a protein chain recognized as a family member
and its landmarks located (docs/FAMILY_PLAN.md).

Each chain is aligned to profiles built from shipped seed alignments (``data/``, written by
``scripts/build_families.py``); a hit's E-value decides membership, and each region, defined in
the family's reference numbering, is read off the alignment. The dynamic programming is
:mod:`chemsuite.macromolecule.align`'s numba kernel, imported only when something is searched.
"""
