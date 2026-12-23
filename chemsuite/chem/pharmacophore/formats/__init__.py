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
"""A pharmacophore that travels: MOE ``.ph4`` and LigandScout ``.pml``.

Neither vendor publishes a specification. Both readers and both writers here are **clean-room**
from the facts gathered in ``docs/pharmacophore/h4-formats.md`` — real files, and the source of
readers and writers that are not the vendors' — with every claim's evidence graded there.
Schrödinger's ``phase_convert_MOE`` is All Rights Reserved: its behavior was read, no code
copied. **No vendor round trip has been verified**, and the user guide says so.

Each format drops something of ours, because each vendor's scheme lacks it:

- ``.ph4`` has no halogen-bond type, so :data:`~..model.HALOGEN` features are left out;
- ``.pml`` has no metal feature, so :data:`~..model.METAL` features are left out;
- neither carries a cone's half-angle, a label or an origin, and only ``.pml`` carries a
  feature's weight and its *optional* flag.

A **disabled** feature is written by neither, which is what :class:`~..model.Feature` says it
means. :func:`write` and :func:`write_text` therefore return the notes a caller should show:
one sentence per thing the file could not say.
"""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

from chemsuite.chem.io.formats import atomic_write

from ..model import FROM_FILE, Hypothesis
from . import ph4, pml

#: the formats, by the suffix a file carries
PH4 = "ph4"
PML = "pml"
SUFFIXES = {".ph4": PH4, ".pml": PML}

#: one file-dialog filter per format, in the order a Save dialog offers them
FILTERS = ("MOE pharmacophore (*.ph4)", "LigandScout pharmacophore (*.pml)")
#: a Save dialog's filter
SAVE_FILTER = ";;".join(FILTERS)
#: an Open dialog's: both at once, then each on its own
OPEN_FILTER = ";;".join(("Pharmacophores (*.ph4 *.pml)", *FILTERS))

_WRITERS = {PH4: ph4.write_text, PML: pml.write_text}
_READERS = {PH4: ph4.read_text, PML: pml.read_text}


def format_of(path: str | Path) -> str:
    """Which format *path* names, by its suffix; :exc:`ValueError` for any other."""
    suffix = Path(path).suffix.lower()
    found = SUFFIXES.get(suffix)
    if found is None:
        offered = " or ".join(sorted(SUFFIXES))
        raise ValueError(f"a pharmacophore file is {offered}, not {suffix or Path(path).name}")
    return found


def write_text(hypothesis: Hypothesis, fmt: str) -> tuple[str, tuple[str, ...]]:
    """*hypothesis* as a file of *fmt*, and the notes on what that format could not say."""
    writer = _WRITERS.get(fmt)
    if writer is None:
        raise ValueError(f"unknown pharmacophore format {fmt!r}")
    return writer(hypothesis)


def read_text(text: str, fmt: str) -> Hypothesis:
    """The hypothesis *text* holds; :exc:`ValueError` for anything that is not one."""
    reader = _READERS.get(fmt)
    if reader is None:
        raise ValueError(f"unknown pharmacophore format {fmt!r}")
    return reader(text)


def write(path: str | Path, hypothesis: Hypothesis) -> tuple[str, ...]:
    """Write *hypothesis* to *path*, the format taken from its suffix; returns the notes.

    LF whatever the system, as every text file of this project is, and atomically: a failure
    part way through never leaves a half-written file where the user's was.
    """
    text, notes = write_text(hypothesis, format_of(path))
    with atomic_write(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)
    return notes


def read(path: str | Path) -> Hypothesis:
    """The hypothesis in *path*, the format taken from its suffix, named after the file when the
    file does not name it and with the file as its *source*.

    :exc:`ValueError` when it cannot be read, :exc:`OSError` when it cannot be opened.
    """
    file = Path(path)
    found = read_text(file.read_text(encoding="utf-8", errors="replace"), format_of(file))
    return replace(
        found,
        name=found.name or file.stem,
        made=FROM_FILE,
        source=found.source or file.name,
    )
