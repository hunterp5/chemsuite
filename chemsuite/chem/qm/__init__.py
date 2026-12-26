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

"""The semi-empirical layer: GFN2-xTB on a ligand, as an external program.

A chemist's question this answers and nothing else in chemsuite does: **is this docked pose
physically reasonable, or has it been bent into the site?** :mod:`.strain` works out what a bound
geometry costs the ligand, in kcal/mol, from two GFN2 runs.

The plan, what was decided and what was measured are ``docs/QM_PLAN.md`` and
``docs/qm/x0-review.md``. In short:

- **xtb is the engine**, run as a separate program over files, exactly as gnina and AutoDock Vina
  are (:mod:`chemsuite.apps.viewer.dock`). It is LGPL-3.0-or-later, never imported into the app's
  interpreter, never a pip dependency, and nothing of it ships: it is downloaded on request and
  pinned by SHA-256 (:mod:`.install`), or pointed at in Settings ▸ External.
- **A semi-empirical layer, not a QM stack.** No DFT, no basis sets, no Gaussian, no GAMESS;
  pyscf stays the build-time script ``docs/MD_PLAN.md`` D6 makes it.
- **It refuses rather than guesses.** A molecule with no conformer, with implicit hydrogens, with
  an element GFN has no parameters for, or with unpaired electrons is turned down by name before
  a process starts; so is a run that did not converge. Charge and unpaired electrons are the
  molecule's own, never a default.

This package is Qt-free and shared, because both applications use it: the Protein Viewer on a
docked pose (**Simulation ▸ Ligand Strain…**, X1) and the table on a column of 3D structures
(**Chemistry ▸ 3D ▸ Ligand Strain…**, X2). :mod:`.batch` is the per-row half the table runs and
the viewer's command shares its settings with.

Beside strain the layer holds :mod:`.ensemble` (an ensemble ranked by GFN2, X3) and
:mod:`.tautomers` (which tautomer a compound is in, X5a) — the one number here taken **in ALPB
water** rather than the gas phase, for the reason that module gives.
"""

from __future__ import annotations

from .errors import NotInstalled, QmError
from .program import Program
from .run import (
    GFN1,
    GFN2,
    GFNFF,
    HARTREE_KCAL,
    Constraints,
    Dihedral,
    Options,
    Result,
    optimize,
    single_point,
    version,
)
from .strain import AS_IS, HYDROGENS, PREPARATIONS, RESTRAINED, Strain, local
from .tautomers import NEAR_TIE_KCAL, Form, Tautomers, TautomerSettings

__all__ = [
    "AS_IS",
    "GFN1",
    "GFN2",
    "GFNFF",
    "HARTREE_KCAL",
    "HYDROGENS",
    "NEAR_TIE_KCAL",
    "NotInstalled",
    "Options",
    "PREPARATIONS",
    "Program",
    "Constraints",
    "Dihedral",
    "Form",
    "QmError",
    "RESTRAINED",
    "Result",
    "Strain",
    "TautomerSettings",
    "Tautomers",
    "local",
    "optimize",
    "single_point",
    "version",
]
