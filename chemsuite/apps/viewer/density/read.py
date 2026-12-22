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
"""CCP4 and MRC maps (MRC2014, Cheng et al. 2015, *J Struct Biol* 192:146), read by gemmi
after chemsuite's own check of the header.

gemmi reads every density mode (0 int8, 1 int16, 2 float32, 6 uint16, 12 float16) as float32,
but trusts the header: a lying grid size makes it allocate whatever the header claims (V0 saw
one ask for 238 GiB). So the header is read here first, and a file is refused with a sentence,
before gemmi allocates anything, when it is not a map, is an image or volume stack, would take
more than :data:`CAP` in memory, or is shorter or longer than its header says
(``docs/density/v0-review.md``, gate 7). The size counted is float32 on the larger of the stored
grid (N) and the cell's grid (M), since gemmi's ``setup()`` expands a map to M.

Whether a map wraps (gate 8): a crystal space group (ISPG 2-230) always does; ISPG 1 is either
a P1 crystal or a single cryo-EM volume, so the structure's method decides, and only an X-ray
structure's wraps. A map that wraps is expanded by gemmi to the whole cell (its symmetry
applied); if that still leaves part of the cell unknown, it is kept as its stored box instead,
not wrapping. The box is placed by its start indices, as gemmi places it. Some cryo-EM software
places it by the header's ORIGIN (Å) instead; gemmi ignores ORIGIN, so a map whose ORIGIN is
not zero and not its start times the grid step is refused rather than drawn in the wrong place.
"""

from __future__ import annotations

import gzip
import math
import struct
from dataclasses import dataclass
from pathlib import Path

import gemmi
import numpy as np

from .grid import Map

#: what a map may take in memory, as float32 on the larger of its stored and cell grids
CAP = 1 << 30
HEADER = 1024
MAGIC = b"MAP "
#: bytes per value of each MRC2014 density mode
MODE_BYTES = {0: 1, 1: 2, 2: 4, 6: 2, 12: 2}
FLOAT32 = 4
#: ISPG: 0 is an image stack and 401-630 volume stacks; 1-230 are space groups
SPACE_GROUPS = range(1, 231)


class DensityError(ValueError):
    """A file that is not a map this reads; the message says what was wrong with it."""


@dataclass(frozen=True)
class Header:
    """What a CCP4/MRC file says about itself, its axes in the file's order unless named xyz."""

    n: tuple[int, int, int]  # columns, rows, sections stored
    mode: int
    start: tuple[int, int, int]  # the stored box's first index, columns, rows, sections
    m: tuple[int, int, int]  # the cell's sampling along x, y, z
    cell: tuple[float, float, float, float, float, float]
    axes: tuple[int, int, int]  # the cell axis (1 x, 2 y, 3 z) of columns, rows, sections
    ispg: int
    nsymbt: int  # bytes of symmetry records after the header
    rms: float
    origin: tuple[float, float, float] = (0.0, 0.0, 0.0)  # Å, x, y, z

    @property
    def data_bytes(self) -> int:
        """The file's length, as the header declares it."""
        return HEADER + self.nsymbt + math.prod(self.n) * MODE_BYTES[self.mode]

    @property
    def memory(self) -> int:
        """Bytes in memory once read: float32 on the larger of the stored and cell grids."""
        return max(math.prod(self.n), math.prod(self.m)) * FLOAT32

    def xyz(self, values: tuple[int, int, int]) -> tuple[int, int, int]:
        """*values* given per file axis (columns, rows, sections), put in x, y, z order."""
        out = [0, 0, 0]
        for k, axis in enumerate(self.axes):
            out[axis - 1] = values[k]
        return out[0], out[1], out[2]


def wraps(ispg: int, xray: bool) -> bool:
    """Whether a map with space group number *ispg* repeats with its cell: a crystal space
    group always does, and P1 only for an X-ray structure (a cryo-EM box is also ISPG 1)."""
    return ispg != 1 or xray


def parse_header(head: bytes, name: str) -> Header:
    """The header in *head* (its first 1,024 bytes), or :class:`DensityError` naming *name*."""
    if len(head) < HEADER:
        raise DensityError(f"{name} is not a CCP4 or MRC map: it is shorter than a map's header.")
    if head[208:212] != MAGIC:
        raise DensityError(f"{name} is not a CCP4 or MRC map.")
    order = ">" if head[212:214] == b"\x11\x11" else "<"
    i = struct.unpack(order + "10i", head[:40])
    cell = struct.unpack(order + "6f", head[40:64])
    axes = struct.unpack(order + "3i", head[64:76])
    ispg, nsymbt = struct.unpack(order + "2i", head[88:96])
    origin = struct.unpack(order + "3f", head[196:208])
    (rms,) = struct.unpack(order + "f", head[216:220])
    found = Header(i[0:3], i[3], i[4:7], i[7:10], cell, axes, ispg, nsymbt, rms, origin)
    if found.mode not in MODE_BYTES:
        raise DensityError(f"{name} stores its values in mode {found.mode}, not a density mode.")
    if ispg not in SPACE_GROUPS:
        if ispg == 0 or 401 <= ispg <= 630:
            raise DensityError(f"{name} is a stack of images or volumes, not one map.")
        raise DensityError(f"{name} names space group {ispg}, which does not exist.")
    if min(found.n) < 1 or min(found.m) < 1 or nsymbt < 0:
        raise DensityError(f"{name} is damaged: its header gives an impossible grid.")
    if sorted(axes) != [1, 2, 3]:
        raise DensityError(f"{name} is damaged: its axis order {tuple(axes)} is impossible.")
    if not _cell_ok(cell):
        raise DensityError(f"{name} is damaged: its unit cell is impossible.")
    if not _origin_agrees(found):
        raise DensityError(
            f"{name} gives two different places for its box (its ORIGIN and its start), "
            "so it is not opened."
        )
    if found.memory > CAP:
        raise DensityError(
            f"{name} would take {found.memory / 2**30:,.1f} GiB in memory; "
            f"maps over {CAP / 2**30:g} GiB are not opened."
        )
    return found


def check(path: Path) -> Header:
    """The header of the map at *path*, once it has passed every check that needs no more
    than the header and the file's length; :class:`DensityError` otherwise."""
    name = path.name
    zipped = path.suffix.lower() == ".gz"
    try:
        if zipped:
            with gzip.open(path, "rb") as f:
                head = f.read(HEADER)
            size = _gzip_size(path)
        else:
            with path.open("rb") as f:
                head = f.read(HEADER)
            size = path.stat().st_size
    except (OSError, EOFError) as e:
        raise DensityError(f"{name} could not be read: {_reason(e)}") from e
    found = parse_header(head, name)
    declared = found.data_bytes % (1 << 32) if zipped else found.data_bytes
    if declared != size:
        shown = "the gzip's own count" if zipped else f"{size:,}"
        raise DensityError(
            f"{name} is damaged: its header describes {found.data_bytes:,} bytes "
            f"but the file holds {shown}."
        )
    return found


def read(path: Path, xray: bool) -> Map:
    """The map at *path*, for a structure solved by X-ray diffraction or not (which decides
    whether a P1 map wraps). :class:`DensityError`, with a sentence, for any file it refuses."""
    path = Path(path)
    found = check(path)
    periodic = wraps(found.ispg, xray)
    if periodic:
        made = _setup(path, gemmi.MapSetup.Full)
        values = np.array(made.grid, copy=False)
        whole = Map.of(values, _to_world(made, found.m, (0, 0, 0)), True, found.cell, _group(made))
        if np.isfinite(whole.sigma):
            return whole
        # symmetry leaves part of the cell unknown (NaN): keep the stored box, not wrapping,
        # letting go of the whole cell first so the two are never in memory together
        del made, values, whole
    made = _setup(path, gemmi.MapSetup.ReorderOnly)
    values = np.array(made.grid, copy=False)
    if values.shape != found.xyz(found.n):
        raise DensityError(f"{path.name} could not be read: its axes did not come out as stored.")
    offset = found.xyz(found.start)
    return Map.of(values, _to_world(made, found.m, offset), False, found.cell, _group(made))


def _setup(path: Path, how: gemmi.MapSetup) -> gemmi.Ccp4Map:
    try:
        made = gemmi.read_ccp4_map(str(path))
        made.setup(float("nan"), how)
    except OSError as e:
        raise DensityError(f"{path.name} could not be read: {_reason(e)}") from e
    except (RuntimeError, ValueError, MemoryError) as e:
        raise DensityError(f"{path.name} could not be read: {e}") from e
    return made


def _to_world(
    made: gemmi.Ccp4Map, sampling: tuple[int, int, int], offset: tuple[int, int, int]
) -> np.ndarray:
    """Grid index -> Å: the cell's orthogonalization over its *sampling* (the header's M, x,
    y, z: a box's grid is only its own size), after *offset*."""
    orth = np.array(made.grid.unit_cell.orth.mat.tolist(), np.float64)
    linear = orth / np.asarray(sampling, np.float64)
    out = np.eye(4)
    out[:3, :3] = linear
    out[:3, 3] = linear @ np.asarray(offset, np.float64)
    return out


def _group(made: gemmi.Ccp4Map) -> str:
    group = made.grid.spacegroup
    return group.hm if group is not None else "P 1"


def _cell_ok(cell: tuple[float, ...]) -> bool:
    a, b, c, alpha, beta, gamma = cell
    if not all(math.isfinite(x) for x in cell) or min(a, b, c) <= 0:
        return False
    if not all(0 < x < 180 for x in (alpha, beta, gamma)):
        return False
    ca, cb, cg = (math.cos(math.radians(x)) for x in (alpha, beta, gamma))
    return 1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg > 1e-9


def _origin_agrees(found: Header) -> bool:
    """Whether the header's ORIGIN is zero, or the start indices times the grid step (each
    within half a step), so placing the box by its start is right either way."""
    if not all(math.isfinite(x) for x in found.origin):
        return False
    if not any(found.origin):
        return True
    step = [length / m for length, m in zip(found.cell[:3], found.m, strict=True)]
    start = found.xyz(found.start)
    return all(abs(o - s * d) <= d / 2 for o, s, d in zip(found.origin, start, step, strict=True))


def _gzip_size(path: Path) -> int:
    """The uncompressed length a gzip file records (ISIZE: its last four bytes, modulo 2^32)."""
    with path.open("rb") as f:
        f.seek(0, 2)
        if f.tell() < 18:
            raise EOFError("too short for a gzip file")
        f.seek(-4, 2)
        return struct.unpack("<I", f.read(4))[0]


def _reason(e: Exception) -> str:
    return e.strerror if isinstance(e, OSError) and e.strerror else str(e)
