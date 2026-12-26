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

"""A stand-in xtb, so the tests of everything that drives it run on a machine that has none.

The driver is tested against a small Python program that prints what xtb prints and writes the
files xtb writes. That is the whole point of the exercise: what can go wrong is the command line,
the environment, the folder discipline and the reading of the output, and every one of those is
wrong in the same way whether the real binary or this one is on the other end. The tests that
need the real thing are marked ``slow`` and skip when it is absent.

Shared, like ``tests/gui.py`` beside it, because two test folders drive xtb: ``tests/chem/qm``
for the layer itself and ``tests/chem/torsions`` for the GFN2 relaxed scan. It imports nothing of
chemsuite but :class:`~chemsuite.chem.qm.program.Program`.
"""

from __future__ import annotations

import os
import stat
import sys
import textwrap
from pathlib import Path

from chemsuite.chem.qm.program import Program

#: what xtb prints around its energy, close enough to the real banner to be read the same way
BANNER = """\
      -----------------------------------------------------------
     |                   =====================                   |
     |                           x T B                           |
      -----------------------------------------------------------

           -------------------------------------------------
          | TOTAL ENERGY              {energy:.12f} Eh   |
          | GRADIENT NORM               0.000123456789 Eh/a0 |
          | HOMO-LUMO GAP               4.123456789012 eV   |
           -------------------------------------------------
"""


def fake_xtb(folder: Path, body: str) -> Program:
    """A program that runs *body* (Python) in place of xtb, in the calculation's own folder."""
    script = folder / "fake_xtb.py"
    script.write_text(
        "import os, sys\nfrom pathlib import Path\n" + textwrap.dedent(body), encoding="utf-8"
    )
    launcher = folder / ("xtb.cmd" if os.name == "nt" else "xtb")
    if os.name == "nt":
        launcher.write_text(f'@"{sys.executable}" "{script}" %*\n', encoding="utf-8")
    else:
        launcher.write_text(
            f'#!/bin/sh\nexec "{sys.executable}" "{script}" "$@"\n', encoding="utf-8"
        )
        launcher.chmod(launcher.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return Program(str(launcher), parameters=str(folder / "share" / "xtb"))
