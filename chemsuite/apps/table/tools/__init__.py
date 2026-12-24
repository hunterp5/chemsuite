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
"""Tool packages, one folder per menu feature.

Tools are listed here explicitly rather than discovered at run time, so a frozen build
(PyInstaller) sees every import. Each module defines ``TOOL`` (see
:mod:`chemsuite.apps.table.document.tool_api`).
Keep these modules light: heavy imports belong inside the function that opens the tool.
"""

TOOL_MODULES: tuple[str, ...] = (
    "chemsuite.apps.table.tools.sketcher.tool",
    "chemsuite.apps.table.tools.descriptors.tool",
    "chemsuite.apps.table.tools.standardize.tool",
    "chemsuite.apps.table.tools.alerts.tool",
    "chemsuite.apps.table.tools.pka.tool",
    "chemsuite.apps.table.tools.metabolism.tool",
    "chemsuite.apps.table.tools.browser.tool",
    "chemsuite.apps.table.tools.protein.tool",
    "chemsuite.apps.table.tools.conformers.tool",
    "chemsuite.apps.table.tools.superpose.tool",
    # Ligand Strain above the torsion pair, which Fix Bad Torsions has to follow
    "chemsuite.apps.table.tools.strain.tool",
    "chemsuite.apps.table.tools.torsions.tool",
    "chemsuite.apps.table.tools.reactions.tool",
    "chemsuite.apps.table.tools.fragments.tool",
    "chemsuite.apps.table.tools.retro.tool",
    "chemsuite.apps.table.tools.generate.tool",
    "chemsuite.apps.table.tools.plot.tool",
    "chemsuite.apps.table.tools.medchem.tool",
    "chemsuite.apps.table.tools.binning.tool",
    "chemsuite.apps.table.tools.statistics.tool",
    "chemsuite.apps.table.tools.similarity.tool",
    "chemsuite.apps.table.tools.sar.tool",
    "chemsuite.apps.table.tools.qsar.tool",
    "chemsuite.apps.table.tools.mpo.tool",
    "chemsuite.apps.table.tools.selectivity.tool",
    "chemsuite.apps.table.tools.doseresponse.tool",
    "chemsuite.apps.table.tools.space.tool",
    "chemsuite.apps.table.tools.utilities.tool",
    "chemsuite.apps.table.tools.notepad.tool",  # after Calculator, which goes above it
)
