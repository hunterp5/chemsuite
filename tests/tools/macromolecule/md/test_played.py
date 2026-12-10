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

"""A run's frames read for playing over its protein: mapped, fitted, strided and grown."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from chemsuite.macromolecule.simulate import trajectory
from chemsuite.macromolecule.simulate.pipeline import SYSTEM
from chemsuite.macromolecule.structure import io
from chemsuite.macromolecule.structure.model import Structure
from chemsuite.macromolecule.workspace.md_runs import DONE, RUNNING, MdRunRecord
from chemsuite.tools.macromolecule.md import played
from chemsuite.tools.macromolecule.md.played import PlayError

DATA = Path(__file__).resolve().parents[3] / "data" / "protein"
#: waters the run added
SOLVENT = 6


@pytest.fixture(scope="module")
def crambin() -> Structure:
    return io.read(DATA / "1crn.cif.gz")


def turn(degrees: float) -> np.ndarray:
    a = np.radians(degrees)
    return np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])


def tumbled(s: Structure, k: int) -> np.ndarray:
    """*k* frames of the solvated system: the structure turned and carried off, then solvent."""
    out = []
    for i in range(k):
        moved = s.xyz(0) @ turn(20.0 * i).T + [30.0 * i, -5.0 * i, 2.0]
        out.append(np.vstack([moved, np.full((SOLVENT, 3), 99.0)]))
    return np.array(out)


def run_folder(tmp_path: Path, s: Structure, xyz: np.ndarray, uid=None, status=DONE):
    """A run's folder holding *xyz*, and the record that points at it."""
    folder = tmp_path / "run"
    folder.mkdir(exist_ok=True)
    uids = list(s.uid.tolist()) + [trajectory.ADDED] * SOLVENT if uid is None else uid
    (folder / SYSTEM).write_text(json.dumps({"atoms": {"uid": uids}}), encoding="utf-8")
    trajectory.write_dcd(folder / "trajectory.dcd", xyz, interval=2500, timestep_ps=0.004)
    return MdRunRecord("run", "1CRN", str(folder), status, spec={"protocol": {"frame_ps": 10.0}})


def test_frames_are_mapped_onto_the_structure_and_fitted_on_it(tmp_path, crambin) -> None:
    record = run_folder(tmp_path, crambin, tumbled(crambin, 3))
    made = played.reader(record, crambin)
    assert made.frame_ps == pytest.approx(10.0, rel=1e-4) and made.stride == 1
    frames = made.more()
    assert frames.shape == (3, crambin.n_atoms, 3)
    np.testing.assert_allclose(frames, np.repeat(crambin.xyz(0)[None], 3, 0), atol=2e-3)
    assert len(made.more()) == 0  # nothing new


def test_the_structures_atoms_the_run_lacked_keep_their_own_places(tmp_path, crambin) -> None:
    left = np.arange(crambin.n_atoms) < 10  # left out of the run
    xyz = tumbled(crambin, 2)[
        :, np.r_[np.flatnonzero(~left), crambin.n_atoms : crambin.n_atoms + SOLVENT]
    ]
    uid = crambin.uid[~left].tolist() + [trajectory.ADDED] * SOLVENT
    frames = played.reader(run_folder(tmp_path, crambin, xyz, uid), crambin).more()
    np.testing.assert_allclose(frames[:, left], np.repeat(crambin.xyz(0)[None, left], 2, 0))
    np.testing.assert_allclose(frames[:, ~left], np.repeat(crambin.xyz(0)[None, ~left], 2, 0),
                               atol=2e-3)  # fmt: skip


def test_a_stripped_run_holds_the_complex_alone(tmp_path, crambin) -> None:
    xyz = tumbled(crambin, 2)[:, : crambin.n_atoms]  # system.json still lists the solvent
    frames = played.reader(run_folder(tmp_path, crambin, xyz), crambin).more()
    np.testing.assert_allclose(frames[1], crambin.xyz(0), atol=2e-3)


def test_a_long_run_keeps_every_sth_frame(tmp_path, crambin, monkeypatch) -> None:
    monkeypatch.setattr(played, "MEMORY", 3 * crambin.n_atoms * 12)
    monkeypatch.setattr(played, "CHUNK", 2)
    made = played.reader(run_folder(tmp_path, crambin, tumbled(crambin, 7)), crambin)
    assert made.stride == 3 and made.frame_ps == pytest.approx(30.0, rel=1e-4)
    assert len(made.more()) == 3  # frames 0, 3 and 6


def test_a_run_still_going_is_strided_for_the_frames_it_will_write(
    tmp_path, crambin, monkeypatch
) -> None:
    monkeypatch.setattr(played, "MEMORY", 10 * crambin.n_atoms * 12)
    record = run_folder(tmp_path, crambin, tumbled(crambin, 2), status=RUNNING)
    going = MdRunRecord("run", "1CRN", record.folder, RUNNING,
                        spec={"protocol": {"produce_ps": 400.0, "frame_ps": 10.0}})  # fmt: skip
    assert played.reader(going, crambin).stride == 4  # 40 frames to come, room for 10
    assert played.reader(record, crambin).stride == 1  # no protocol to go by: what is there


def test_a_run_still_going_grows(tmp_path, crambin) -> None:
    xyz = tumbled(crambin, 5)
    record = run_folder(tmp_path, crambin, xyz[:2], status=RUNNING)
    made = played.reader(record, crambin)
    assert len(made.more()) == 2
    trajectory.write_dcd(record.trajectory, xyz, interval=2500, timestep_ps=0.004)
    assert len(made.more()) == 3 and made.next == 5


def test_a_run_of_atoms_the_structure_no_longer_has_is_refused(tmp_path, crambin) -> None:
    uid = [10**9] + crambin.uid[1:].tolist() + [trajectory.ADDED] * SOLVENT
    record = run_folder(tmp_path, crambin, tumbled(crambin, 1), uid)
    with pytest.raises(PlayError, match="changed since this run"):
        played.reader(record, crambin)
    (Path(record.folder) / "trajectory.dcd").unlink()
    with pytest.raises(PlayError, match="not on this machine"):
        played.reader(record, crambin)
    (Path(record.folder) / "trajectory.dcd").write_bytes(b"")
    (Path(record.folder) / SYSTEM).write_text("{}", encoding="utf-8")
    with pytest.raises(PlayError, match="could not be read"):
        played.reader(record, crambin)


def cells(vectors: np.ndarray) -> np.ndarray:
    """Boxes (k, 3, 3) as a DCD's unit cells (k, 6): a, cos γ, b, cos β, cos α, c."""
    out = []
    for a, b, c in vectors:
        la, lb, lc = (float(np.linalg.norm(v)) for v in (a, b, c))
        out.append([la, a @ b / (la * lb), lb, a @ c / (la * lc), b @ c / (lb * lc), lc])
    return np.array(out)


def whole_run(tmp_path: Path, s: Structure, k: int):
    """A run of *s* in a breathing box whose frames hold its water: each frame the system
    carried off; in the last, a water has crossed into the next cell."""
    from chemsuite.macromolecule.simulate.pipeline import START
    from tests.macromolecule.simulate.test_solvent import DODECAHEDRON, solvated

    system, xyz = solvated(s)
    folder = tmp_path / "whole"
    folder.mkdir()
    (folder / SYSTEM).write_text(json.dumps(system.to_json()), encoding="utf-8")
    np.save(folder / START, xyz.astype(np.float32))
    boxes = np.stack([np.array(DODECAHEDRON) * (1 + i / 100) for i in range(k)])
    frames = np.stack([xyz + [30.0 * i, -5.0 * i, 2.0] for i in range(k)])
    frames[-1, -4:] += boxes[-1, 1]  # the last water (and its charge site) a cell over
    trajectory.write_dcd(folder / "trajectory.dcd", frames, interval=2500, timestep_ps=0.004,
                         box=cells(boxes))  # fmt: skip
    record = MdRunRecord("whole", "1CRN", str(folder), DONE, spec={"protocol": {"frame_ps": 10.0}})
    return record, xyz, boxes


def test_a_whole_box_run_plays_its_solvent_in_each_frame_s_box(tmp_path, crambin) -> None:
    record, xyz, boxes = whole_run(tmp_path, crambin, 3)
    assert played.whole_box(record)
    made = played.reader(record, crambin, solvent=True)
    assert made.boxed and made.solvent is not None
    chunk = made.more_chunk()
    n = crambin.n_atoms
    np.testing.assert_allclose(chunk.positions, np.repeat(crambin.xyz(0)[None], 3, 0), atol=2e-3)
    np.testing.assert_allclose(chunk.vectors, boxes, atol=1e-3)
    assert chunk.water.shape == (3, 10, 3)  # the charge site is not drawn
    for i in range(3):
        np.testing.assert_allclose(chunk.water[i, :7], xyz[n : n + 7], atol=2e-3)
        # the water a box vector away comes back by the frame's own vector, whole
        np.testing.assert_allclose(chunk.water[i, 7:], xyz[n + 7 : n + 10] - boxes[i, 0], atol=2e-3)
    assert len(made.cells.transforms) == 3
    assert len(made.more_chunk().positions) == 0 and len(made.cells.transforms) == 3
    # read without its solvent, the box is still kept
    alone = played.reader(record, crambin)
    assert alone.solvent is None and alone.more_chunk().water is None
    np.testing.assert_allclose(alone.cells.vectors, boxes, atol=1e-3)


def test_a_run_without_its_water_has_no_solvent_to_show(tmp_path, crambin) -> None:
    record = run_folder(tmp_path, crambin, tumbled(crambin, 2)[:, : crambin.n_atoms])
    assert not played.whole_box(record)
    made = played.reader(record, crambin, solvent=True)
    assert made.solvent is None and not made.boxed  # no system to read, no box written
