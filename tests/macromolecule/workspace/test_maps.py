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
"""The density maps a document keeps: saved and read back, damaged entries left out, moved
with their protein by key."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.macromolecule.look import density as looks
from chemsuite.macromolecule.workspace import maps
from chemsuite.macromolecule.workspace.maps import MapRecord, Maps
from chemsuite.macromolecule.workspace.superpose import MoveMaps


def _record(key="m1", protein="1ATP", **changes) -> MapRecord:
    return MapRecord(key, protein, f"C:/maps/{key}.ccp4", True, **changes)


def _turn(degrees: float, shift=(1.0, 2.0, 3.0)) -> np.ndarray:
    t = np.radians(degrees)
    out = np.eye(4)
    out[:2, :2] = [[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]]
    out[:3, 3] = shift
    return out


def test_a_record_round_trips():
    record = _record(
        name="1ATP 2Fo-Fc", kind=maps.DIFFERENCE, source="PDBe", credit="CC0", level=2.5,
        style=looks.TRANSPARENT, color=(0.1, 0.2, 0.3), around=maps.ATOMS,
        atoms=(("1ATP", 5), ("1ATP", 9)), reach=8.0, visible=False,
    ).moved(_turn(30))  # fmt: skip
    assert MapRecord.from_json(record.to_json()) == record
    plain = _record()
    assert "transform" not in plain.to_json() and MapRecord.from_json(plain.to_json()) == plain


@pytest.mark.parametrize("field", ["key", "protein", "path"])
def test_a_record_without_what_it_needs_is_refused(field):
    saved = _record().to_json()
    saved[field] = ""
    with pytest.raises(ValueError):
        MapRecord.from_json(saved)
    with pytest.raises(ValueError):
        MapRecord.from_json(["not", "a", "record"])


def test_every_damaged_field_falls_back():
    saved = _record().to_json() | {
        "xray": "yes", "kind": "fancy", "level": float("nan"), "style": "glitter",
        "color": [2.0, 0.0, 0.0], "around": "everywhere", "atoms": [["1ATP", "five"], 3],
        "reach": -1, "visible": "no", "transform": [1.0] * 15, "name": 7,
    }  # fmt: skip
    back = MapRecord.from_json(saved)
    assert back == MapRecord("m1", "1ATP", "C:/maps/m1.ccp4", False, visible=True)
    assert MapRecord.from_json(saved | {"level": True, "reach": True}).level == maps.LEVEL["map"]


def test_the_store_loads_saves_and_drops_gone_proteins():
    store = Maps()
    store.add(_record("m1", "1ATP"))
    store.add(_record("m2", "GONE"))
    assert store.free_key() == "m3"
    saved = store.to_json({"1ATP"})
    assert [entry["key"] for entry in saved] == ["m1"]
    again = Maps()
    again.load([*saved, {"key": "bad"}, "junk"])
    assert [r.key for r in again] == ["m1"]


def test_a_move_composes_after_the_old_one():
    first, second = _turn(30), _turn(-75, (5.0, 0.0, -2.0))
    record = _record().moved(first).moved(second)
    assert np.allclose(record.matrix, second @ first)


def test_undoing_a_move_leaves_a_removed_map_removed():
    """Superpose, remove the map, undo the superpose: the map stays removed, and the other
    map goes back where it was."""

    class Workspace:
        def __init__(self) -> None:
            self.maps = Maps()

    workspace = Workspace()
    workspace.maps.add(_record("m1"))
    workspace.maps.add(_record("m2"))
    move = MoveMaps(workspace, ("m1", "m2"), _turn(40))
    move.apply(None)
    assert np.allclose(workspace.maps.get("m2").matrix, _turn(40))
    workspace.maps.forget("m1")
    move.inverse().apply(None)
    assert workspace.maps.get("m1") is None
    assert np.allclose(workspace.maps.get("m2").matrix, np.eye(4))


def test_change_and_missing(tmp_path):
    store = Maps()
    file = tmp_path / "m.ccp4"
    file.write_bytes(b"x")
    store.add(MapRecord("m1", "1ATP", str(file), True))
    assert not store.get("m1").missing
    assert store.change("m1", level=2.0) and store.get("m1").level == 2.0
    assert not store.change("m1", level=2.0) and not store.change("m9", level=1.0)
    file.unlink()
    assert store.get("m1").missing
