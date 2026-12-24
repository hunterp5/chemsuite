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
"""The whole search on real proteins: the ligand's own site is found where it is bound.

Each structure here is searched with its ligand taken away, as a search does by default, and
what the search must do is put a pocket back where the ligand was. The measure is the field's
**DCA**: how far the pocket's center lies from the nearest ligand atom.
"""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.apps.viewer.ligands import molecules
from chemsuite.apps.viewer.pockets import Options, find_pockets
from chemsuite.apps.viewer.pockets.model import Pocket
from chemsuite.apps.viewer.structure.model import LIGAND, WATER, Structure

#: Å: how near a pocket's center must be to the ligand for the site to count as found
DCA = 4.0


def ligand_xyz(s: Structure) -> np.ndarray:
    """Every atom of every ligand of *s*."""
    residues = molecules.ligand_residues(s)
    assert len(residues), "this structure has no ligand to measure against"
    return np.concatenate([s.xyz(0)[s.atoms_of(int(r))] for r in residues])


def distances(found, xyz: np.ndarray) -> np.ndarray:
    """Each pocket's DCA: its center's distance to the nearest of the points *xyz*."""
    return np.array([np.min(np.linalg.norm(xyz - p.center, axis=1)) for p in found])


def rank_of_site(found, xyz: np.ndarray) -> int:
    """Where the ligand's own site comes in the ranking, counting from one; 0 if no pocket is
    within :data:`DCA` of it."""
    if not len(found):
        return 0
    apart = distances(found, xyz)
    best = int(np.argmin(apart))
    return best + 1 if apart[best] <= DCA else 0


# -- the site is found ---------------------------------------------------------------------
def test_the_ligands_site_is_found_in_lysozyme(lysozyme) -> None:
    """3HTB: 2-propylphenol in the engineered cavity of T4 lysozyme."""
    found = find_pockets(lysozyme)
    assert rank_of_site(found, ligand_xyz(lysozyme)) > 0


def test_the_ligands_site_is_found_in_a_kinase(kinase) -> None:
    """1ATP: ATP in protein kinase A, the site every docking run wants."""
    found = find_pockets(kinase)
    assert rank_of_site(found, ligand_xyz(kinase)) > 0


def test_the_ligands_site_is_found_in_kras(kras_g12c) -> None:
    """6OIM: sotorasib in the switch II pocket, which is cryptic and open here."""
    found = find_pockets(kras_g12c)
    assert rank_of_site(found, ligand_xyz(kras_g12c)) > 0


def test_the_site_is_near_the_top_of_the_ranking(kinase) -> None:
    """Ranking is the half of the problem the gate measures: the site is not merely present."""
    found = find_pockets(kinase)
    assert 0 < rank_of_site(found, ligand_xyz(kinase)) <= 3


# -- a pocket is a pocket, not the whole surface ---------------------------------------------
@pytest.mark.parametrize("name", ["lysozyme", "kinase", "kras_g12c"])
def test_no_pocket_swallows_the_protein(name, request) -> None:
    """The defect that the shared-lining pass caused, measured 2026-12-23: a top pocket lining
    135 to 316 residues, the whole surface welded into one. No pocket may line more than a
    quarter of the protein's residues."""
    s = request.getfixturevalue(name)
    found = find_pockets(s)
    assert len(found)
    most = max(p.measures["lining_residues"] for p in found)
    assert most <= 0.25 * s.n_residues, f"a pocket lines {most:.0f} of {s.n_residues} residues"


def test_a_pocket_holds_the_ligand_it_was_found_without(lysozyme) -> None:
    """The alpha spheres of the site reach the atoms the ligand had there."""
    found = find_pockets(lysozyme)
    xyz = ligand_xyz(lysozyme)
    site = found[rank_of_site(found, xyz) - 1]
    assert site.reaches(xyz).any()


# -- what is searched ------------------------------------------------------------------------
def test_the_ligand_and_its_waters_are_taken_away_first(lysozyme) -> None:
    """No pocket is lined by a ligand or a water atom: the search is of the receptor."""
    found = find_pockets(lysozyme)
    kind = lysozyme.atom_kind
    index = lysozyme.index_of_uid
    for pocket in found:
        kinds = {int(kind[index[int(u)]]) for u in pocket.atom_uids}
        assert LIGAND not in kinds and WATER not in kinds


def test_keeping_the_hetero_atoms_changes_what_is_found(lysozyme) -> None:
    """With the ligand left in, its own site is filled and no longer there to find."""
    xyz = ligand_xyz(lysozyme)
    without = find_pockets(lysozyme)
    with_it = find_pockets(lysozyme, Options(keep_hetero=True))
    assert rank_of_site(without, xyz) > 0
    assert min(distances(with_it, xyz)) > min(distances(without, xyz))


def test_hydrogens_make_no_difference(nmr) -> None:
    """Ubiquitin with its hydrogens and the same structure without them: the same pockets."""
    stripped = nmr.subset(nmr.element != 1)
    with_them = find_pockets(nmr)
    without = find_pockets(stripped)
    assert len(with_them) == len(without)
    for a, b in zip(with_them, without, strict=True):
        assert a.center == pytest.approx(b.center)


# -- the result itself -------------------------------------------------------------------------
def test_two_runs_give_the_same_pockets(lysozyme) -> None:
    first, second = find_pockets(lysozyme), find_pockets(lysozyme)
    assert len(first) == len(second)
    for a, b in zip(first, second, strict=True):
        assert a.measures == b.measures
        assert np.array_equal(a.atom_uids, b.atom_uids)
        assert np.array_equal(a.sphere_xyz, b.sphere_xyz)


def test_the_pockets_are_ranked_best_first(kinase) -> None:
    found = find_pockets(kinase)
    assert [p.score for p in found] == sorted((p.score for p in found), reverse=True)


def test_every_pocket_measures_what_it_should(lysozyme) -> None:
    for pocket in find_pockets(lysozyme):
        assert pocket.spheres >= Options().fewest_spheres
        assert pocket.measures["volume"] > 0.0
        assert 0.0 <= pocket.measures["apolar_share"] <= 1.0
        assert pocket.measures["lining_residues"] >= 1.0
        assert len(pocket.atom_uids) == len(set(pocket.atom_uids.tolist()))


def test_a_pockets_arrays_cannot_be_edited(lysozyme) -> None:
    """A result is shared with whoever asks for it, so it is read-only."""
    pocket = find_pockets(lysozyme)[0]
    with pytest.raises(ValueError, match="read-only"):
        pocket.sphere_xyz[0, 0] = 0.0


def test_the_second_pass_is_on_by_default() -> None:
    """Measured on the 48 of `docs/pockets/p0-review.md`, it is worth 14.6 points of Top-n:
    nothing may turn it off without measuring the set again."""
    options = Options()
    assert options.rejoin > 0.0
    assert options.rejoin_touches > 1
    assert options.state()["rejoin"] == options.rejoin


def test_the_options_come_back_with_the_result(lysozyme) -> None:
    options = Options(fewest_spheres=50)
    assert find_pockets(lysozyme, options).options is options


def test_the_lining_atoms_are_named_by_uid(lysozyme) -> None:
    """Uids, not indices, so an edit elsewhere leaves a pocket on the same atoms."""
    pocket = find_pockets(lysozyme)[0]
    index = lysozyme.index_of_uid
    assert all(int(u) in index for u in pocket.atom_uids)


# -- the edges --------------------------------------------------------------------------------
def test_a_structure_too_small_to_tessellate_has_no_pockets(lysozyme) -> None:
    tiny = lysozyme.subset(np.arange(lysozyme.n_atoms) < 4)
    assert len(find_pockets(tiny)) == 0


def test_a_structure_with_no_receptor_has_no_pockets(lysozyme) -> None:
    only_ligand = lysozyme.subset(lysozyme.atom_kind == LIGAND)
    assert len(find_pockets(only_ligand)) == 0


def test_asking_for_too_many_spheres_finds_nothing(lysozyme) -> None:
    assert len(find_pockets(lysozyme, Options(fewest_spheres=100_000))) == 0


def test_stop_cancels_the_search(lysozyme) -> None:
    class Stopped(Exception):
        pass

    def stop() -> None:
        raise Stopped

    with pytest.raises(Stopped):
        find_pockets(lysozyme, stop=stop)


def test_an_empty_result_is_still_a_result(lysozyme) -> None:
    found = find_pockets(lysozyme, Options(fewest_spheres=100_000))
    assert isinstance(found.found, tuple)
    assert list(found) == []
    with pytest.raises(IndexError):
        _ = found[0]


def test_a_pocket_of_no_spheres_has_an_origin_center() -> None:
    bare = Pocket(
        sphere_xyz=np.zeros((0, 3)),
        sphere_radius=np.zeros(0),
        apolar=np.zeros(0, dtype=bool),
        atom_uids=np.zeros(0, dtype=np.int64),
    )
    assert bare.spheres == 0
    assert bare.center == pytest.approx([0.0, 0.0, 0.0])
    assert not bare.reaches(np.zeros((1, 3))).any()


def test_every_pocket_is_scored_for_druggability(lysozyme) -> None:
    """The three descriptors and the score itself, on every pocket the search returns."""
    found = find_pockets(lysozyme, Options(samples=200, seed=7))
    assert list(found), "this structure has pockets to score"
    for pocket in found:
        measures = pocket.measures
        assert -55.0 <= measures["hydrophobicity"] <= 100.0
        assert 0.0 <= measures["polarity"] <= measures["lining_residues"]
        assert 0.0 <= measures["density_normalized"] <= 1.0
        assert 0.0 <= measures["polarity_normalized"] <= 1.0
        assert 0.0 <= measures["druggability"] <= 1.0


def test_the_score_is_read_against_the_proteins_other_pockets(lysozyme) -> None:
    """Two of the three descriptors are normalized over the pockets of the same protein, so one
    of them is the largest there is and one the smallest (`docs/pockets/p3-review.md`)."""
    found = find_pockets(lysozyme, Options(samples=200, seed=7))
    normalized = [p.measures["density_normalized"] for p in found]
    assert max(normalized) == pytest.approx(1.0)
    assert min(normalized) == pytest.approx(0.0)


def test_the_score_does_not_change_the_ranking(lysozyme) -> None:
    """The order is still the sphere count's, which is what the P0 gates were measured against."""
    found = find_pockets(lysozyme, Options(samples=200, seed=7))
    counts = [p.measures["spheres"] for p in found]
    assert counts == sorted(counts, reverse=True)
