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

"""Reading DCD frames, which is how a saved run opens with no OpenMM environment at all.

The files here are built in the test — ``write_dcd`` for the ordinary ones and raw bytes for
the awkward ones — so these tests need nothing installed. That the bytes are *right* is held by
``test_worker.py``, which reads back a DCD written by OpenMM itself.
"""

from __future__ import annotations

import struct
from pathlib import Path

import numpy as np
import pytest

from chemsuite.macromolecule.simulate.trajectory import (
    ADDED,
    AKMA_PS,
    Trajectory,
    TrajectoryError,
    count_frames,
    frames,
    read_header,
    write_dcd,
)


def _xyz(k: int = 3, n: int = 5) -> np.ndarray:
    """Frames whose every coordinate says which frame, atom and axis it is."""
    out = np.zeros((k, n, 3), dtype=np.float32)
    for i in range(k):
        for j in range(n):
            for axis in range(3):
                out[i, j, axis] = 100 * i + 10 * j + axis
    return out


def _cells(k: int = 3, edge: float = 30.0) -> np.ndarray:
    """A cubic cell per frame, growing a little, as a barostat's would."""
    return np.array([[edge + i, 0.0, edge + i, 0.0, 0.0, edge + i] for i in range(k)])


def _big_endian(path, xyz: np.ndarray) -> None:
    """The same file the other way round, which is what a DCD from a big-endian machine is."""
    k, n = xyz.shape[0], xyz.shape[1]
    out = struct.pack(">i4c9if", 84, b"C", b"O", b"R", b"D", k, 0, 1, k, 0, 0, 0, 0, 0,
                      0.002 / AKMA_PS)  # fmt: skip
    out += struct.pack(">13i", 0, 0, 0, 0, 0, 0, 0, 0, 0, 24, 84, 84, 1)
    out += struct.pack(">80s", b"big endian")
    out += struct.pack(">4i", 84, 4, n, 4)
    for i in range(k):
        for axis in range(3):
            out += struct.pack(">i", 4 * n)
            out += np.ascontiguousarray(xyz[i, :, axis], dtype=">f4").tobytes()
            out += struct.pack(">i", 4 * n)
    path.write_bytes(out)


def test_frames_written_and_read_back_are_the_same_numbers(tmp_path) -> None:
    path = tmp_path / "run.dcd"
    xyz = _xyz()
    write_dcd(path, xyz, interval=500, timestep_ps=0.002, box=_cells())
    header = read_header(path)
    assert header.n_atoms == 5 and header.n_frames == 3 and header.has_box
    assert header.interval == 500
    assert header.timestep_ps == pytest.approx(0.002, rel=1e-5)
    assert header.interval_ps == pytest.approx(1.0, rel=1e-5)  # 500 steps of 2 fs
    assert header.titles == ("Created by chemsuite",)
    assert count_frames(path) == 3

    got = frames(path)
    assert got.xyz.shape == (3, 5, 3) and got.n_atoms == 5 and len(got) == 3
    assert np.allclose(got.xyz, xyz)
    assert got.box is not None
    assert np.allclose(got.lengths(), [[30, 30, 30], [31, 31, 31], [32, 32, 32]])


def test_a_file_with_no_unit_cell_reads_without_one(tmp_path) -> None:
    path = tmp_path / "vacuum.dcd"
    write_dcd(path, _xyz(2, 4))
    assert not read_header(path).has_box
    got = frames(path)
    assert got.box is None and got.lengths() is None and got.xyz.shape == (2, 4, 3)


def test_a_big_endian_file_reads_the_same(tmp_path) -> None:
    path = tmp_path / "other.dcd"
    xyz = _xyz(2, 4)
    _big_endian(path, xyz)
    header = read_header(path)
    assert not header.little_endian and header.n_atoms == 4 and not header.has_box
    assert np.allclose(frames(path).xyz, xyz)


def test_frames_can_be_read_in_a_range_and_for_some_atoms_only(tmp_path) -> None:
    path = tmp_path / "run.dcd"
    xyz = _xyz(5, 6)
    write_dcd(path, xyz, box=_cells(5))

    middle = frames(path, first=1, last=3)
    assert len(middle) == 2 and np.allclose(middle.xyz, xyz[1:3])
    assert np.allclose(middle.lengths()[:, 0], [31, 32])
    assert len(frames(path, first=3)) == 2  # to the end
    assert len(frames(path, first=2, last=99)) == 3  # past the end is the end

    wanted = np.array([0, 4])
    some = frames(path, atoms=wanted)
    assert some.xyz.shape == (5, 2, 3) and np.allclose(some.xyz, xyz[:, wanted])

    mask = np.zeros(6, dtype=bool)
    mask[[1, 2, 5]] = True
    masked = frames(path, atoms=mask)
    assert masked.xyz.shape == (5, 3, 3) and np.allclose(masked.xyz, xyz[:, mask])


def test_an_empty_range_reads_as_no_frames(tmp_path) -> None:
    path = tmp_path / "run.dcd"
    write_dcd(path, _xyz(3, 4))
    empty = frames(path, first=2, last=2)
    assert len(empty) == 0 and empty.xyz.shape == (0, 4, 3) and empty.n_atoms == 0
    assert len(frames(path, first=9)) == 0
    with pytest.raises(TrajectoryError, match="not negative"):
        frames(path, first=-1)


def test_a_run_still_writing_reads_the_frames_that_are_whole(tmp_path) -> None:
    # the header's count is written once, at the start, and a killed run never fixes it: what
    # matters is how many whole frames the file actually holds
    path = tmp_path / "live.dcd"
    write_dcd(path, _xyz(4, 5), box=_cells(4))
    whole = path.read_bytes()
    header = read_header(path)
    cut = len(whole) - header.frame_bytes // 2
    path.write_bytes(whole[:cut])

    assert read_header(path).n_frames == 4  # still claims four
    assert count_frames(path) == 3  # three are really there
    got = frames(path)
    assert len(got) == 3 and np.allclose(got.xyz, _xyz(4, 5)[:3])


@pytest.mark.parametrize(
    "bytes_, says",
    [
        (b"", "Too short"),
        (b"\x00" * 200, "first record is not 84 bytes"),
        (struct.pack("<i", 84) + b"WORD" + b"\x00" * 200, "no CORD tag"),
    ],
)
def test_a_file_that_is_not_a_dcd_says_so(tmp_path, bytes_, says) -> None:
    path = tmp_path / "junk.dcd"
    path.write_bytes(bytes_)
    with pytest.raises(TrajectoryError, match=says):
        read_header(path)


def test_a_header_that_lies_about_its_own_records_is_refused(tmp_path) -> None:
    path = tmp_path / "run.dcd"
    write_dcd(path, _xyz(1, 3))
    whole = bytearray(path.read_bytes())
    whole[88:92] = struct.pack("<i", 99)  # the header's closing marker
    path.write_bytes(bytes(whole))
    with pytest.raises(TrajectoryError, match="does not end where it says"):
        read_header(path)


def test_an_atom_count_of_zero_is_refused(tmp_path) -> None:
    path = tmp_path / "run.dcd"
    write_dcd(path, _xyz(1, 3))
    whole = bytearray(path.read_bytes())
    # the atom count sits in its own 4-byte record just before the first frame
    at = whole.find(struct.pack("<4i", 4 + 80, 4, 3, 4))
    whole[at + 8 : at + 12] = struct.pack("<i", 0)
    path.write_bytes(bytes(whole))
    with pytest.raises(TrajectoryError, match="A DCD of 0 atoms"):
        read_header(path)


def test_writing_refuses_what_it_cannot_write(tmp_path) -> None:
    with pytest.raises(TrajectoryError, match=r"\(k, n, 3\)"):
        write_dcd(tmp_path / "x.dcd", np.zeros((3, 4)))
    with pytest.raises(TrajectoryError, match="unit cells for"):
        write_dcd(tmp_path / "x.dcd", _xyz(3, 4), box=_cells(2))


def test_asking_for_atoms_a_file_has_not_got_is_refused(tmp_path) -> None:
    path = tmp_path / "run.dcd"
    write_dcd(path, _xyz(2, 4))
    with pytest.raises(TrajectoryError, match="outside the DCD's 4"):
        frames(path, atoms=np.array([0, 9]))
    with pytest.raises(TrajectoryError, match="mask of 6 atoms"):
        frames(path, atoms=np.zeros(6, dtype=bool))


def test_a_record_a_run_wrote_knows_what_it_holds(tmp_path) -> None:
    path = tmp_path / "run.dcd"
    xyz = _xyz(4, 6)
    write_dcd(path, xyz, box=_cells(4))
    run = Trajectory(path, n_atoms=6, n_frames=4, interval_ps=10.0,
                     uid=(1, 2, 3, ADDED, ADDED, ADDED), protein="lysozyme")  # fmt: skip
    assert not run.missing and run.length_ps == 40.0
    assert list(run.deposited()) == [True, True, True, False, False, False]
    assert np.allclose(run.frames(first=1, last=2).xyz, xyz[1:2])

    gone = Trajectory(tmp_path / "nothing.dcd", n_atoms=6)
    assert gone.missing and gone.length_ps == 0.0
    assert list(gone.deposited()) == [True] * 6  # no uids: every atom is the structure's


def test_a_record_whose_uids_do_not_match_its_atoms_is_refused(tmp_path) -> None:
    with pytest.raises(TrajectoryError, match="4 atoms has 2 uids"):
        Trajectory(tmp_path / "run.dcd", n_atoms=4, uid=(1, 2))


def test_a_record_round_trips_through_json(tmp_path) -> None:
    run = Trajectory(tmp_path / "run.dcd", n_atoms=3, n_frames=7, interval_ps=5.0,
                     uid=(1, ADDED, 3), stripped=True, protein="1crn")  # fmt: skip
    again = Trajectory.from_json(run.to_json())
    assert again == run and again.stripped and again.path == run.path
    assert Trajectory.from_json({"path": "x.dcd", "n_atoms": 2}) == Trajectory(Path("x.dcd"), 2)


@pytest.mark.parametrize(
    "saved",
    [
        None,
        [],
        {"n_atoms": 3},  # no path
        {"path": "x.dcd"},  # no atom count
        {"path": "x.dcd", "n_atoms": -1},
        {"path": "x.dcd", "n_atoms": 3, "uid": [1, 2]},  # as many uids as atoms, or none
        {"path": "x.dcd", "n_atoms": 3, "uid": "123"},
    ],
)
def test_a_malformed_saved_record_reads_as_nothing(saved) -> None:
    assert Trajectory.from_json(saved) is None


def test_a_saved_record_takes_defaults_for_what_it_does_not_say() -> None:
    run = Trajectory.from_json({"path": "x.dcd", "n_atoms": 3, "n_frames": "many",
                                "interval_ps": -1.0, "protein": 5})  # fmt: skip
    assert run is not None
    assert run.n_frames == 0 and run.interval_ps == 0.0 and run.protein == ""


def test_a_file_is_cut_back_to_its_first_frames_for_a_run_to_go_on(tmp_path) -> None:
    from chemsuite.macromolecule.simulate.trajectory import truncate

    path = tmp_path / "cut.dcd"
    xyz = np.arange(4 * 3 * 3, dtype=np.float32).reshape(4, 3, 3)
    write_dcd(path, xyz, box=np.full((4, 6), 30.0))
    with open(path, "ab") as f:
        f.write(b"\0" * 20)  # half of a fifth frame
    truncate(path, 2)
    assert count_frames(path) == 2 and read_header(path).n_frames == 2
    np.testing.assert_array_equal(frames(path).xyz, xyz[:2])
    with pytest.raises(TrajectoryError):
        truncate(path, 3)
