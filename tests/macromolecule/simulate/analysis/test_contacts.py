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

"""Contacts between two sets of atoms over frames: occupancy, kinds, and the run's waters."""

from __future__ import annotations

from functools import cache
from pathlib import Path

import numpy as np
import pytest

from chemsuite.macromolecule.chem import interactions
from chemsuite.macromolecule.simulate.analysis import contacts, engine
from chemsuite.macromolecule.structure import io
from chemsuite.macromolecule.structure.model import WATER, Structure
from chemsuite.macromolecule.workspace.md_measures import (
    BY_ATOM,
    CONTACT_KINDS,
    CONTACTS,
    AtomSet,
    Measure,
)

DATA = Path(__file__).resolve().parents[3] / "data" / "protein"


@cache
def kinase() -> Structure:
    return io.read(DATA / "1atp.cif.gz")


def sets(s: Structure, a: str, b: str) -> tuple[np.ndarray, np.ndarray]:
    m = Measure("", "1ATP", CONTACTS, "c", (AtomSet(a), AtomSet(b)))
    return engine.resolve(s, m, s.active()).sets


def test_every_kind_a_measure_names_is_one_the_engine_counts() -> None:
    assert set(contacts.KIND_KEYS) == set(CONTACT_KINDS)
    assert contacts.kinds_of("all") == frozenset(contacts.KIND_KEYS.values())
    assert contacts.kinds_of("hbond,salt") == {interactions.HBOND, interactions.SALT_BRIDGE}
    with pytest.raises(ValueError):
        contacts.kinds_of("hbond,glue")


def test_a_ligand_that_leaves_half_the_time_holds_its_contacts_half_the_time() -> None:
    s = kinase()
    atp, protein = sets(s, "resn ATP", "polymer")
    frames = np.repeat(s.xyz(0)[None], 4, axis=0)
    frames[2:, atp] += np.float32(40.0)  # gone, in frames 3 and 4
    held = contacts.held(s, frames, atp, protein, s.active(), contacts.kinds_of("all"))
    assert held.pairs and np.allclose(held.occupancy, 0.5)
    assert held.count().tolist()[2:] == [0.0, 0.0] and held.count()[0] == len(held.pairs)
    assert all(p.a.endswith("ATP 1") or "ATP" in p.a for p in held.pairs)
    assert all("ATP" not in p.b for p in held.pairs)
    occupied = held.by_residue()
    assert occupied and max(occupied.values()) == pytest.approx(0.5)


def test_only_the_kinds_asked_for_and_by_atom() -> None:
    s = kinase()
    atp, protein = sets(s, "resn ATP", "polymer")
    frames = s.xyz(0)[None]
    every = contacts.held(s, frames, atp, protein, s.active(), contacts.kinds_of("all"))
    hbonds = contacts.held(s, frames, atp, protein, s.active(), contacts.kinds_of("hbond"))
    assert hbonds.pairs and {p.kind for p in hbonds.pairs} == {interactions.HBOND}
    assert len(hbonds.pairs) < len(every.pairs)
    atoms = contacts.held(s, frames, atp, protein, s.active(), contacts.kinds_of("hbond"),
                          by_atom=True)  # fmt: skip
    assert len(atoms.pairs) >= len(hbonds.pairs) and atoms.pairs[0].a.count("/") == 2


def test_the_runs_waters_bridge_as_the_structures_own_do() -> None:
    s = kinase()
    atp, near = sets(s, "resn ATP", "polymer")
    wet = contacts.held(s, s.xyz(0)[None], atp, near, s.active(), contacts.kinds_of("water"))
    assert wet.pairs, "1ATP's crystal waters bridge its ATP to the protein"
    # the same waters, taken out of the structure and handed in as a run's
    water = s.res_kind[s.residue_of] == WATER
    dry = s.subset(~water)
    oxygens = s.xyz(0)[water & (s.element == 8)][None]
    atp_dry, near_dry = sets(dry, "resn ATP", "polymer")
    alone = contacts.held(dry, dry.xyz(0)[None], atp_dry, near_dry, dry.active(),
                          contacts.kinds_of("water"))  # fmt: skip
    assert not alone.pairs  # no water, no bridge
    run = contacts.held(dry, dry.xyz(0)[None], atp_dry, near_dry, dry.active(),
                        contacts.kinds_of("water"), water=oxygens)  # fmt: skip
    assert {p.title for p in run.pairs} == {p.title for p in wet.pairs}


def test_the_pool_adds_waters_and_nothing_else() -> None:
    s = kinase()
    pooled = contacts.with_water_pool(s, 3)
    assert pooled.n_atoms == s.n_atoms + 3 and pooled.n_residues == s.n_residues + 3
    assert pooled.n_chains == s.n_chains + 1
    assert (pooled.res_kind[-3:] == WATER).all() and len(set(pooled.uid)) == pooled.n_atoms
    assert pooled.residue_label(s.n_residues).endswith("HOH 1")
    assert contacts.with_water_pool(s, 0) is s


def test_a_contacts_measure_gives_a_count_columns_and_a_table() -> None:
    s = kinase()
    m = Measure("", "1ATP", CONTACTS, "ATP", (AtomSet("resn ATP"), AtomSet("polymer")),
                {"kinds": "hbond,salt", "per": BY_ATOM})  # fmt: skip
    frames = np.repeat(s.xyz(0)[None], 2, axis=0)
    heard: list[tuple[int, int]] = []
    got = engine.analyse(s, frames, 10.0, [engine.resolve(s, m, s.active())],
                         progress=lambda done, total: heard.append((done, total)))  # fmt: skip
    assert heard == [(0, 2), (0, 2), (1, 2)]  # the measure, then frame by frame
    (found,) = got.contacts
    assert got.series[0].column == "ATP (count)"
    columns = got.frame_columns()
    assert found.held.pairs[0].title in columns
    table = got.contact_columns()
    assert table["Measure"][0] == "ATP" and table[engine.OCCUPANCY][0] == 100.0
    assert set(table["Kind"]) <= {"Hydrogen Bond", "Salt Bridge"}
