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

"""The restraints a document keeps for MD (:mod:`chemsuite.macromolecule.workspace.md_restraints`):
kept, changed, saved with the document and drawn."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.macromolecule.workspace.md_restraints import (
    DISTANCE,
    FREEZE,
    HOLD,
    MdRestraints,
    Restraint,
    drawn,
)


def test_restraints_are_kept_changed_and_removed() -> None:
    kept = MdRestraints()
    said: list[str] = []
    kept.changed.connect(said.append)
    hold = kept.add(Restraint("", "1CRN", HOLD, (1, 2, 3), 10.0))
    other = kept.add(Restraint(hold.key, "4HHB", FREEZE, (5,), 100.0))  # a key taken: a new one
    assert hold.key and other.key != hold.key and said == [hold.key, other.key]
    assert kept.of("1CRN") == (hold,) and len(kept) == 2
    assert kept.put(Restraint(hold.key, "1CRN", HOLD, (1, 2, 3), 25.0))
    assert not kept.put(Restraint(hold.key, "1CRN", HOLD, (1, 2, 3), 25.0))  # no change
    assert kept.get(hold.key).k == 25.0
    assert kept.remove(other.key) and not kept.remove(other.key)
    assert [r.key for r in kept] == [hold.key]


def test_restraints_are_saved_for_the_proteins_still_here() -> None:
    kept = MdRestraints()
    kept.add(Restraint("", "1CRN", DISTANCE, (4, 9), 10.0, target=2.9, tolerance=0.3))
    kept.add(Restraint("", "gone", HOLD, (1,), 10.0))
    saved = kept.to_json({"1CRN"})
    assert saved == [{"key": "r1", "protein": "1CRN", "kind": DISTANCE, "uids": [4, 9],
                      "k": 10.0, "target": 2.9, "tolerance": 0.3}]  # fmt: skip
    back = MdRestraints()
    back.load([*saved, {"key": "x", "protein": "1CRN", "kind": "pull", "uids": [1]}, None])
    assert list(back) == [Restraint("r1", "1CRN", DISTANCE, (4, 9), 10.0, 2.9, 0.3)]
    assert back.add(Restraint("", "1CRN", HOLD, (2,), 10.0)).key == "r2"  # past the loaded


@pytest.mark.parametrize(
    "saved",
    [
        {"key": "r1", "protein": "A", "kind": DISTANCE, "uids": [1], "k": 1.0},
        {"key": "r1", "protein": "A", "kind": HOLD, "uids": [], "k": 1.0},
        {"key": "r1", "protein": "A", "kind": HOLD, "uids": [1], "k": -1.0},
        {"key": "r1", "protein": "A", "kind": HOLD, "uids": [1], "k": float("nan")},
        {"key": "", "protein": "A", "kind": HOLD, "uids": [1], "k": 1.0},
        {"key": "r1", "protein": "A", "kind": HOLD, "uids": [True], "k": 1.0},
    ],
)
def test_a_damaged_restraint_is_refused(saved) -> None:
    with pytest.raises(ValueError):
        Restraint.from_json(saved)


class _Structure:
    def __init__(self, uids: list[int]) -> None:
        self.uids = uids

    def indices(self, uids: np.ndarray) -> np.ndarray:
        return np.array([self.uids.index(u) if u in self.uids else -1 for u in uids])


class _Shown:
    def __init__(self, uids: list[int]) -> None:
        self.structure = _Structure(uids)
        self.xyz = np.arange(3.0 * len(uids)).reshape(-1, 3)


class _Session:
    def __init__(self, shown: _Shown) -> None:
        self.display = shown
        self.scene = type("Scene", (), {"displays": [shown]})()

    def shown(self, id: str):
        return self.display if id == "P" else None


def test_restraints_are_drawn_by_the_atoms_drawn_now() -> None:
    kept = MdRestraints()
    kept.add(Restraint("", "P", HOLD, (1, 2), 10.0))
    kept.add(Restraint("", "P", DISTANCE, (1, 3), 10.0, target=3.04))
    kept.add(Restraint("", "P", FREEZE, (9,), 100.0))
    kept.add(Restraint("", "Q", HOLD, (1,), 10.0))  # a protein not drawn
    session = _Session(_Shown([2, 1]))  # 3 and 9 are not in it
    marks = drawn(kept, session)
    assert [(m.kind, len(m.points)) for m in marks] == [(HOLD, 2)]
    assert marks[0].points.tolist() == [[3.0, 4.0, 5.0], [0.0, 1.0, 2.0]]
    session.display = _Shown([2, 1, 3])
    session.scene.displays = [session.display]
    distance = drawn(kept, session)[1]
    assert distance.kind == DISTANCE and distance.text == "→ 3.0 Å"
    session.scene.displays = []  # hidden: nothing is drawn
    assert drawn(kept, session) == []


def test_the_workspace_saves_and_reads_back_its_restraints() -> None:
    from chemsuite.macromolecule.workspace.workspace import MacromoleculeWorkspace

    class _Store:
        assets = {"1CRN": None}

    workspace = MacromoleculeWorkspace(_Store(), None)
    before = workspace.revision
    workspace.md_restraints.add(Restraint("", "1CRN", HOLD, (1, 2), 10.0))
    assert workspace.revision > before
    saved = workspace.capture()
    assert saved["md_restraints"][0]["uids"] == [1, 2]
    again = MacromoleculeWorkspace(_Store(), saved)
    assert [r.uids for r in again.md_restraints] == [(1, 2)] and again.revision == 0
