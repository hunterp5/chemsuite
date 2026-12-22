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
"""The redocking control: how far a docked pose landed from the pose it came from.

Docking the protein's own ligand back into its site is the usual check that a run's settings
can reproduce a known answer. The measure is the symmetry-corrected RMSD between the pose and
the crystal ligand **where they stand** (no superposition: both are in the protein's frame),
over heavy atoms, which is what the docking literature reports and what the 2 Å line that
counts a redocking as successful refers to (Trott & Olson, 2010).
"""

from __future__ import annotations

from rdkit import Chem
from rdkit.Chem import rdMolAlign

#: a redocked pose this close to the crystal pose is the usual "right answer" (Å)
SUCCESS_RMSD = 2.0


def pose_rmsd(pose: Chem.Mol, reference: Chem.Mol) -> float | None:
    """Heavy-atom RMSD between *pose* and *reference* as they stand, the best over the
    molecule's own symmetry; None when the two are not the same molecule (or either has no
    conformer), since then there is nothing to compare.
    """
    if pose is None or reference is None:
        return None
    probe, target = Chem.RemoveHs(Chem.Mol(pose)), Chem.RemoveHs(Chem.Mol(reference))
    if not probe.GetNumConformers() or not target.GetNumConformers():
        return None
    if probe.GetNumAtoms() != target.GetNumAtoms():
        return None
    try:  # CalcRMS matches the atoms by symmetry, and does not move either molecule
        return float(rdMolAlign.CalcRMS(probe, target))
    except (RuntimeError, ValueError):  # no atom match: a different molecule
        return None
