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

"""The frames a run wrote, and the DCD file they are in.

A trajectory is the one result besides a fine-tuned model that cannot live inside a document: a
nanosecond of a solvated complex is hundreds of megabytes. So the frames stay in a file and the
document keeps a :class:`Trajectory` — the path, and enough about the run to know what the file
holds.

**chemsuite reads the file itself.** The worker writes it with OpenMM's own
``app.DCDFile``, but a saved trajectory has to open on a machine with no OpenMM environment
configured, so :func:`frames` parses the format here, with numpy and the standard library. The
layout is CHARMM's, as ``openmm/app/dcdfile.py`` writes it:

* Fortran unformatted records, each wrapped in a 4-byte length marker, little-endian (CHARMM on
  big-endian hardware is read too, by the marker that does not say 84).
* ``CORD`` and 20 header words: the frame count, the first step, the interval, the step count,
  the timestep in AKMA time (:data:`AKMA_PS` picoseconds), whether a unit cell is stored, and
  CHARMM's version.
* Any number of 80-byte titles (OpenMM writes two).
* The atom count.
* Then per frame the unit cell, when there is one — ``a, cos γ, b, cos β, cos α, c``, the
  lengths in ångströms — and three float32 blocks holding every x, then every y, then every z,
  also in ångströms.

**The atoms are the solvated system's, not the structure's.** Solvation adds waters and ions
that no deposited atom corresponds to, so :attr:`Trajectory.uid` maps each atom of a frame onto
the :class:`~chemsuite.macromolecule.structure.model.Structure` uid it came from, with
:data:`ADDED` for one the run itself put there. Everything that reads frames — the player, RMSF,
interaction occupancy — goes through that map.

A file still being written is read as far as its last complete frame: a run can be watched while
it goes, and one killed mid-frame still opens.
"""

from __future__ import annotations

import struct
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

#: picoseconds in one AKMA time unit: OpenMM stores the timestep divided by this
AKMA_PS = 0.04888821
#: the uid of an atom the run added (solvent, counter-ions): no deposited atom is behind it
ADDED = -1

#: the first record's payload: ``CORD`` and 20 four-byte words
_HEADER_BYTES = 84
#: the unit-cell record's payload: six doubles
_BOX_BYTES = 48
#: one title
_TITLE_BYTES = 80


class TrajectoryError(ValueError):
    """A file that is not a DCD this reads; the message says what was wrong with it."""


@dataclass(frozen=True)
class Header:
    """What a DCD says about itself before its first frame."""

    n_atoms: int
    n_frames: int  # what the header claims; :func:`count_frames` says what is really there
    first_step: int
    interval: int  # steps between frames
    timestep_ps: float
    has_box: bool
    titles: tuple[str, ...] = ()
    little_endian: bool = True

    @property
    def frame_bytes(self) -> int:
        """One frame's size, the unit cell included."""
        box = _BOX_BYTES + 8 if self.has_box else 0
        return box + 3 * (8 + 4 * self.n_atoms)

    @property
    def interval_ps(self) -> float:
        """Simulated time between frames."""
        return self.timestep_ps * self.interval


@dataclass(frozen=True)
class Frames:
    """Coordinates read from a DCD, and the box each frame was in."""

    xyz: np.ndarray  # (k, n, 3) Å
    box: np.ndarray | None = None  # (k, 6): a, cos γ, b, cos β, cos α, c (lengths in Å)

    def __len__(self) -> int:
        return len(self.xyz)

    @property
    def n_atoms(self) -> int:
        return self.xyz.shape[1] if len(self.xyz) else 0

    def lengths(self) -> np.ndarray | None:
        """Each frame's box edge lengths (k, 3) in Å, or None when none was stored."""
        return self.box[:, [0, 2, 5]] if self.box is not None else None


@dataclass(frozen=True)
class Trajectory:
    """A run's frames: where the file is, and what its atoms are.

    *uid* is one :class:`~chemsuite.macromolecule.structure.model.Structure` uid per atom of a
    frame, :data:`ADDED` where the run added the atom. *stripped* says the frames hold the
    complex alone, the solvent box left out.
    """

    path: Path  # where the file is: the cache folder, not the document
    n_atoms: int
    n_frames: int = 0
    interval_ps: float = 0.0
    uid: tuple[int, ...] = ()
    stripped: bool = False
    #: the protein the run started from, as the document names it
    protein: str = ""

    def __post_init__(self) -> None:
        if self.uid and len(self.uid) != self.n_atoms:
            raise TrajectoryError(f"A trajectory of {self.n_atoms} atoms has {len(self.uid)} uids")

    @property
    def missing(self) -> bool:
        """Whether the file has gone (another machine's document, or a cleared cache)."""
        return not self.path.is_file()

    @property
    def length_ps(self) -> float:
        return self.n_frames * self.interval_ps

    def deposited(self) -> np.ndarray:
        """Which atoms of a frame come from the structure (a mask), the added solvent False."""
        if not self.uid:
            return np.ones(self.n_atoms, dtype=bool)
        return np.array(self.uid, dtype=np.int64) != ADDED

    def frames(self, first: int = 0, last: int | None = None) -> Frames:
        """The frames in the file, ``first`` to ``last`` (exclusive; None for all of them)."""
        return frames(self.path, first=first, last=last)

    def to_json(self) -> dict[str, Any]:
        """The record, as a document keeps it. The path is written as text — the file itself
        lives in the cache folder and is not part of the document — so a run made on one
        machine opens on the other, which then reports the file as missing."""
        return {
            "path": str(self.path),
            "n_atoms": self.n_atoms,
            "n_frames": self.n_frames,
            "interval_ps": self.interval_ps,
            "uid": list(self.uid),
            "stripped": self.stripped,
            "protein": self.protein,
        }

    @classmethod
    def from_json(cls, saved: Any) -> Trajectory | None:
        """The trajectory *saved* held, or None when it is not one."""
        if not isinstance(saved, dict) or not isinstance(saved.get("path"), str):
            return None
        n_atoms = saved.get("n_atoms")
        if not _is_int(n_atoms) or n_atoms < 0:
            return None
        uid = saved.get("uid", [])
        if not isinstance(uid, list) or not all(_is_int(u) for u in uid):
            return None
        if uid and len(uid) != n_atoms:
            return None
        frames_written = saved.get("n_frames", 0)
        interval = saved.get("interval_ps", 0.0)
        protein = saved.get("protein", "")
        return cls(
            Path(saved["path"]),
            int(n_atoms),
            int(frames_written) if _is_int(frames_written) and frames_written >= 0 else 0,
            float(interval) if _is_number(interval) and interval >= 0 else 0.0,
            tuple(int(u) for u in uid),
            bool(saved.get("stripped", False)),
            protein if isinstance(protein, str) else "",
        )


def _is_int(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def _is_number(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


# -- reading ------------------------------------------------------------------------------------
def read_header(path: Path | str) -> Header:
    """What *path* says it holds. Raises :class:`TrajectoryError` when it is not a DCD."""
    with open(path, "rb") as f:
        return _read_header(f)[0]


def _read_header(f: Any) -> tuple[Header, int]:
    """The header, and where the first frame begins — both from one pass over *f*, which is
    left at the first frame."""
    start = f.read(_HEADER_BYTES + 8)
    if len(start) < _HEADER_BYTES + 8:
        raise TrajectoryError("Too short to be a DCD file")
    little = struct.unpack("<i", start[:4])[0] == _HEADER_BYTES
    end = "<" if little else ">"
    if struct.unpack(end + "i", start[:4])[0] != _HEADER_BYTES:
        raise TrajectoryError("Not a DCD file: its first record is not 84 bytes")
    if start[4:8] != b"CORD":
        raise TrajectoryError("Not a DCD file: no CORD tag")
    words = struct.unpack(end + "9i", start[8:44])
    (timestep,) = struct.unpack(end + "f", start[44:48])
    rest = struct.unpack(end + "10i", start[48:88])
    if struct.unpack(end + "i", start[88:92])[0] != _HEADER_BYTES:
        raise TrajectoryError("A DCD header that does not end where it says it does")
    titles = _titles(f, end)
    n_atoms = _atom_count(f, end)
    if n_atoms <= 0:
        raise TrajectoryError(f"A DCD of {n_atoms} atoms")
    header = Header(
        n_atoms=n_atoms,
        n_frames=max(words[0], 0),
        first_step=words[1],
        interval=max(words[2], 1),
        timestep_ps=float(timestep) * AKMA_PS,
        has_box=rest[0] == 1,
        titles=titles,
        little_endian=little,
    )
    return header, f.tell()


def _titles(f: Any, end: str) -> tuple[str, ...]:
    (length,) = struct.unpack(end + "i", _exactly(f, 4, "the title record"))
    if length < 4 or (length - 4) % _TITLE_BYTES:
        raise TrajectoryError(f"A DCD title record of {length} bytes")
    payload = _exactly(f, length, "the titles")
    (count,) = struct.unpack(end + "i", payload[:4])
    if count < 0 or 4 + count * _TITLE_BYTES > length:
        raise TrajectoryError(f"A DCD claiming {count} titles")
    _closing(f, length, end, "the titles")
    out = []
    for i in range(count):
        at = 4 + i * _TITLE_BYTES
        out.append(payload[at : at + _TITLE_BYTES].rstrip(b"\x00 ").decode("ascii", "replace"))
    return tuple(out)


def _atom_count(f: Any, end: str) -> int:
    (length,) = struct.unpack(end + "i", _exactly(f, 4, "the atom count"))
    if length != 4:
        raise TrajectoryError(f"A DCD atom-count record of {length} bytes")
    (n_atoms,) = struct.unpack(end + "i", _exactly(f, 4, "the atom count"))
    _closing(f, 4, end, "the atom count")
    return n_atoms


def _exactly(f: Any, n: int, what: str) -> bytes:
    data = f.read(n)
    if len(data) != n:
        raise TrajectoryError(f"A DCD that ends inside {what}")
    return data


def _closing(f: Any, length: int, end: str, what: str) -> None:
    (closing,) = struct.unpack(end + "i", _exactly(f, 4, what))
    if closing != length:
        raise TrajectoryError(f"A DCD record of {length} bytes that ends saying {closing}")


def count_frames(path: Path | str) -> int:
    """How many whole frames *path* holds. The header's own count is not trusted: a run still
    writing has not updated it for the frame it is in, and a killed run never will."""
    with open(path, "rb") as f:
        header, start = _read_header(f)
    return _whole_frames(path, header, start)


def _whole_frames(path: Path | str, header: Header, start: int) -> int:
    return max(Path(path).stat().st_size - start, 0) // header.frame_bytes


def truncate(path: Path | str, n_frames: int) -> None:
    """Cut *path* back to its first *n_frames* frames (a frame half written included), the
    header's frame count and last step put right, so a run can append to it again from there
    (OpenMM's ``DCDFile`` takes its count from the header). Raises :class:`TrajectoryError`
    when the file holds fewer whole frames than that."""
    with open(path, "r+b") as f:
        header, start = _read_header(f)
        if _whole_frames(path, header, start) < n_frames:
            raise TrajectoryError(f"A DCD of fewer than {n_frames} frames")
        end = "<" if header.little_endian else ">"
        f.truncate(start + n_frames * header.frame_bytes)
        f.seek(8)
        f.write(struct.pack(end + "i", n_frames))
        f.seek(20)
        last = header.first_step + max(n_frames - 1, 0) * header.interval
        f.write(struct.pack(end + "i", last))


def frames(
    path: Path | str, *, first: int = 0, last: int | None = None, atoms: np.ndarray | None = None
) -> Frames:
    """The frames in *path*, *first* to *last* (exclusive; None for every one there is).

    *atoms* keeps only those atoms (indices or a mask), which is how a solvated trajectory is
    read for the complex alone without holding the whole box in memory at once.
    """
    if first < 0:
        raise TrajectoryError("A frame to start at is not negative")
    with open(path, "rb") as f:
        header, start = _read_header(f)
        keep = _kept(header.n_atoms, atoms)
        whole = _whole_frames(path, header, start)
        stop = whole if last is None else min(last, whole)
        if stop <= first:
            return Frames(np.zeros((0, keep.size, 3), dtype=np.float32))
        end = "<" if header.little_endian else ">"
        coordinates = np.dtype(end + "f4")
        doubles = np.dtype(end + "f8")
        want = 4 * header.n_atoms
        xyz = np.empty((stop - first, keep.size, 3), dtype=np.float32)
        boxes = np.empty((stop - first, 6), dtype=np.float64) if header.has_box else None
        for k in range(first, stop):
            f.seek(start + k * header.frame_bytes)
            if boxes is not None:
                boxes[k - first] = np.frombuffer(
                    _record(f, _BOX_BYTES, end, "a unit cell"), dtype=doubles
                )
            for axis in range(3):
                block = np.frombuffer(
                    _record(f, want, end, "a coordinate block"), dtype=coordinates
                )
                xyz[k - first, :, axis] = block[keep]
    return Frames(xyz, boxes)


def _record(f: Any, length: int, end: str, what: str) -> bytes:
    """One Fortran record of *length* bytes, both of its markers checked."""
    (marker,) = struct.unpack(end + "i", _exactly(f, 4, what))
    if marker != length:
        raise TrajectoryError(f"A DCD holds {what} of {marker} bytes, not {length}")
    payload = _exactly(f, length, what)
    _closing(f, length, end, what)
    return payload


def _kept(n_atoms: int, atoms: np.ndarray | None) -> np.ndarray:
    """The atom indices to read, from indices or a mask."""
    if atoms is None:
        return np.arange(n_atoms)
    wanted = np.asarray(atoms)
    if wanted.dtype == bool:
        if wanted.size != n_atoms:
            raise TrajectoryError(f"A mask of {wanted.size} atoms for a DCD of {n_atoms}")
        return np.flatnonzero(wanted)
    if wanted.size and (wanted.min() < 0 or wanted.max() >= n_atoms):
        raise TrajectoryError(f"An atom outside the DCD's {n_atoms}")
    return wanted.astype(np.int64)


# -- writing (tests and fixtures; the worker writes with OpenMM's own DCDFile) -------------------
def write_dcd(
    path: Path | str,
    xyz: np.ndarray,
    *,
    interval: int = 1,
    timestep_ps: float = 0.002,
    box: np.ndarray | None = None,
    title: str = "Created by chemsuite",
) -> None:
    """Write *xyz* (k, n, 3) in Å to *path* as a DCD, byte for byte as OpenMM's ``DCDFile``
    does. *box* is (k, 6) — ``a, cos γ, b, cos β, cos α, c`` — or None for no unit cell.

    This is here for the tests and for fixtures. A run's frames are written by the worker, with
    OpenMM's own writer, so that nothing about the file depends on this code being right.
    """
    frames_in = np.asarray(xyz, dtype=np.float64)
    if frames_in.ndim != 3 or frames_in.shape[2] != 3:
        raise TrajectoryError("Frames to write are (k, n, 3)")
    k, n = frames_in.shape[0], frames_in.shape[1]
    cells = None if box is None else np.asarray(box, dtype=np.float64).reshape(-1, 6)
    if cells is not None and len(cells) != k:
        raise TrajectoryError(f"{len(cells)} unit cells for {k} frames")
    header = struct.pack(
        "<i4c9if", _HEADER_BYTES, b"C", b"O", b"R", b"D", k, interval, interval,
        k * interval, 0, 0, 0, 0, 0, float(timestep_ps) / AKMA_PS,
    )  # fmt: skip
    header += struct.pack("<13i", 1 if cells is not None else 0, 0, 0, 0, 0, 0, 0, 0, 0, 24,
                          _HEADER_BYTES, 4 + _TITLE_BYTES, 1)  # fmt: skip
    header += struct.pack("<80s", title.encode("ascii", "replace")[:_TITLE_BYTES])
    header += struct.pack("<4i", 4 + _TITLE_BYTES, 4, n, 4)
    with open(path, "wb") as f:
        f.write(header)
        for i in range(k):
            if cells is not None:
                f.write(struct.pack("<i6di", _BOX_BYTES, *cells[i].tolist(), _BOX_BYTES))
            length = struct.pack("<i", 4 * n)
            for axis in range(3):
                f.write(length)
                f.write(np.ascontiguousarray(frames_in[i, :, axis], dtype="<f4").tobytes())
                f.write(length)
