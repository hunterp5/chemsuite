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
"""Inspect's issues, each with its actions, fixed one at a time, by group or all at once."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.macromolecule.prepare import fixes, repair, templates
from chemsuite.macromolecule.prepare import inspect as inspection
from chemsuite.macromolecule.structure.model import Structure
from tests.macromolecule.conftest import load
from tests.macromolecule.prepare.test_pipeline import GAP_LABEL, _looped, _without


@pytest.fixture(scope="module")
def library() -> templates.Library:
    return templates.Library()


@pytest.fixture
def cut(crambin) -> Structure:
    arg_tip = {"CD", "NE", "CZ", "NH1", "NH2"}
    return _without(_without(crambin, "A/ARG 10", arg_tip), "A/TYR 29", {"CE1", "CZ", "OH"})


def _by_key(found: list[fixes.Problem]) -> dict[str, fixes.Problem]:
    return {p.key: p for p in found}


def _heavy_names(s: Structure, label: str) -> set[str]:
    r = next(r for r in range(s.n_residues) if s.residue_label(r) == label)
    span = s.atoms_of(r)
    return {str(s.name[i]) for i in range(span.start, span.stop) if s.element[i] != 1}


def test_missing_atoms_are_built_one_residue_at_a_time(cut, library) -> None:
    found = _by_key(fixes.issues(cut, library))
    arg, tyr = found["missing:A/ARG 10"], found["missing:A/TYR 29"]
    assert arg.actions == (fixes.BUILD, fixes.LEAVE) and arg.default == fixes.BUILD
    assert "NH1" in arg.text
    made, done = fixes.fix(cut, {arg.key: fixes.BUILD}, library)
    assert [d.key for d in done] == [arg.key] and done[0].done
    assert {"CZ", "NH1", "NH2"} <= _heavy_names(made, "A/ARG 10")
    assert "OH" not in _heavy_names(made, "A/TYR 29")  # not picked: left
    assert set(cut.uid.tolist()) <= set(made.uid.tolist())  # old atoms keep their uids
    left = _by_key(fixes.issues(made, library))
    assert arg.key not in left and tyr.key in left
    same, nothing = fixes.fix(cut, {arg.key: fixes.LEAVE}, library)
    assert same is cut and not nothing


def test_one_alternate_location_is_chosen_and_the_rest_keep_theirs(lysozyme, library) -> None:
    found = [p for p in fixes.issues(lysozyme, library) if p.kind == inspection.ALTLOCS]
    assert len(found) == len({lysozyme.altloc_group[r] for r in lysozyme.default_altlocs})
    first = found[0]
    r = first.residue
    assert first.default == fixes.LETTER + lysozyme.default_altlocs[r]
    other = next(a for a in first.actions if a != first.default)
    made, done = fixes.fix(lysozyme, {first.key: other}, library)
    assert done[0].text == f"Alternate location {other[len(fixes.LETTER) :]} kept"
    mine = made.residue_of == next(k for k in range(made.n_residues)
                                   if made.residue_label(k) == first.label)  # fmt: skip
    assert (made.altloc[mine] == "").all() and (made.occupancy[mine] == 1).all()
    assert (made.altloc != "").sum() < (lysozyme.altloc != "").sum()
    rest = [p for p in fixes.issues(made, library) if p.kind == inspection.ALTLOCS]
    assert [p.key for p in rest] == [p.key for p in found[1:]]  # the others are untouched
    # the occupancy of atoms outside the group is left as the file gives it
    outside = ~np.isin(lysozyme.residue_of, lysozyme.altloc_members(r))
    kept = np.isin(made.uid, lysozyme.uid[outside])
    assert np.array_equal(made.occupancy[kept], lysozyme.occupancy[outside])


def test_two_residues_at_one_place_keep_the_one_picked(library) -> None:
    s = load("1ejg_microhet.cif.gz")
    (p,) = [p for p in fixes.issues(s, library) if p.kind == inspection.ALTLOCS
            and p.label.endswith(" 22")]  # fmt: skip
    letters = [a[len(fixes.LETTER) :] for a in p.actions]
    names = set()
    for letter in letters:
        made, _ = fixes.fix(s, {p.key: fixes.LETTER + letter}, library)
        here = [made.residue_label(r) for r in range(made.n_residues)
                if made.residue_label(r).endswith(" 22") and made.chain_of[r] == 0]  # fmt: skip
        assert len(here) == 1
        names.add(here[0])
    assert len(names) == 2  # PRO 22 for one letter, SER 22 for the other


def test_a_gap_is_built_capped_or_left(lysozyme, library) -> None:
    s = _looped(lysozyme)
    gap = _by_key(fixes.issues(s, library))[f"gap:{GAP_LABEL}"]
    assert gap.actions == (fixes.BUILD, fixes.CAP, fixes.LEAVE) and gap.warn
    built, done = fixes.fix(s, {gap.key: fixes.BUILD}, library)
    assert done[0].done and built.n_residues == s.n_residues + 4
    assert gap.key not in _by_key(fixes.issues(built, library))
    capped, done = fixes.fix(s, {gap.key: fixes.CAP}, library)
    names = [str(capped.res_name[r]) for r in range(capped.n_residues)]
    assert names.count("NME") == 1 and names.count("ACE") == 1 and done[0].done
    assert gap.key not in _by_key(fixes.issues(capped, library))  # capped ends are no gap
    left, done = fixes.fix(s, {gap.key: fixes.LEAVE}, library)
    assert left is s and not done


def test_a_long_or_ligand_side_loop_is_capped_unless_asked(egfr, library) -> None:
    gaps = [p for p in fixes.issues(egfr, library) if p.kind == inspection.GAP]
    assert gaps
    for gap in gaps:
        assert fixes.LEAVE in gap.actions and fixes.CAP in gap.actions
        if fixes.BUILD not in gap.actions:
            assert gap.text.endswith("too long to build") and gap.default == fixes.CAP
        elif gap.text.endswith("near a ligand"):
            assert gap.default == fixes.CAP


def test_a_chain_end_cut_short_takes_a_cap(lysozyme, library) -> None:
    ends = [p for p in fixes.issues(lysozyme, library) if p.kind == fixes.END]
    assert ends and all(p.default == fixes.CAP for p in ends)
    made, done = fixes.fix(lysozyme, {p.key: fixes.CAP for p in ends}, library)
    assert all(d.done for d in done)
    assert not [p for p in fixes.issues(made, library) if p.kind == fixes.END]


def test_a_stub_is_removed_and_leaves_a_gap(crambin, library) -> None:
    s = _without(crambin, "A/THR 21", {"CA", "C", "O", "CB", "OG1", "CG2"})
    found = _by_key(fixes.issues(s, library))
    stub = found["stub:A/THR 21"]
    assert stub.default == fixes.REMOVE and "missing:A/THR 21" not in found
    made, done = fixes.fix(s, {stub.key: fixes.REMOVE}, library)
    assert [d.label for d in done] == ["A/THR 21"]
    assert any(p.kind == inspection.GAP for p in fixes.issues(made, library))
    assert set(repair.remove_stubs(s, only=())[1]) == set()  # only: nothing else goes


def test_fixing_all_at_once_is_fixing_in_order(cut, library) -> None:
    s = _without(cut, "A/THR 21", {"CA", "C", "O", "CB", "OG1", "CG2"})
    found = fixes.issues(s, library)
    every = {p.key: p.default for p in found if p.fixable}
    assert {p.kind for p in found if p.fixable} >= {inspection.MISSING, fixes.STUB}
    forward, _ = fixes.fix(s, every, library)
    backward, _ = fixes.fix(s, dict(reversed(list(every.items()))), library)
    stepwise = s
    for kind in fixes.ORDER:
        picks = {k: a for k, a in every.items() if k.startswith(f"{kind}:")}
        stepwise, _ = fixes.fix(stepwise, picks, library)
    for other in (backward, stepwise):
        assert np.array_equal(forward.uid, other.uid)
        assert np.allclose(forward.coords, other.coords)
    assert not set(every) & {p.key for p in fixes.issues(forward, library)}


def test_shared_sites_are_found_and_removed(kinase, library) -> None:
    from tests.macromolecule.prepare.test_pipeline import _one_site

    s = _one_site(kinase, (0.12, 0.38))
    (shared,) = [p for p in fixes.issues(s, library) if p.kind == fixes.SHARED]
    assert shared.label == "E/MN 351" and shared.default == fixes.REMOVE
    made, done = fixes.fix(s, {shared.key: fixes.REMOVE}, library)
    assert [d.label for d in done] == ["E/MN 351"]
    assert made.n_residues == s.n_residues - 1
