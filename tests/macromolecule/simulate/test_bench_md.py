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

"""Simulation M5b: the gate Prepare's Minimize default waits on (docs/MD_PLAN.md, D0).

Reads what ``scripts/review/md_review.py run`` wrote under ``samples/prepare/out/md``
(hours on the OpenMM worker); skipped without it. Run with ``pytest -m bench -s``.

M5b's wording is "a short explicit-solvent MD on each benchmark complex runs without
instability and keeps the ligand in the pocket", which is three questions: did any run blow up,
did the thermostat hold, and did the ligands stay.

**The thresholds below are provisional**: they are reasoned from what these numbers mean, not
read off a distribution, because no review run has produced one yet. The first full run sets
them from its own numbers, and this note goes with them. After that each is a ratchet, to be
tightened and never loosened without a reason written down.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[3]
REVIEW = ROOT / "scripts" / "review"
NUMBERS = ROOT / "samples" / "prepare" / "out" / "md"

pytestmark = [
    pytest.mark.bench,
    pytest.mark.skipif(not NUMBERS.is_dir(), reason="no md_review.py run to read"),
]

#: kJ/mol/nm left on an atom at the end of a run that did not diverge
#: (:data:`chemsuite.macromolecule.simulate.spec.DIVERGED`)
DIVERGED = 1e5
#: K the review runs at (``MdSpec``'s default, which it does not override)
WANTED_K = 300.0
#: K the thermostat may be off that by, over production's second half
TEMPERATURE_SLACK = 5.0
#: Å a ligand's heavy atoms may move from the minimized pose, the rigid drift taken out. A
#: ligand that has left the pocket moves much further than this; 2–3 Å is a ligand breathing
#: in its site
LIGAND_LIMIT = 3.0
#: the share of entries with a ligand whose ligand stayed within that
LIGAND_WITHIN = 0.90
#: Å of α-carbon movement that says a protein has not unfolded over a short run
PROTEIN_LIMIT = 3.0
PROTEIN_WITHIN = 0.95
#: entries that failed for a defect, rather than being refused by design. A ratchet
DEFECTS = 0
#: the share of the entries with no metal site that must reach a trajectory (123 of 130 on
#: 2026-12-04, before Prepare ionized phosphates by rule). Every refusal the review records
#: is a refusal by design, so a systematic fault at ``solvate`` or ``md`` — a template the
#: solvated system has no form for, say — would file the whole set as "refused by design" and
#: every other check here would pass on an empty set. Only the metal sites should be refused
RAN_SHARE = 0.80
#: D6, stage 1: of the entries with a metal site, the share that must run with each site held
#: by its contacts (the rest refused by name: a metal with no contact to hold, say)
METAL_RAN_SHARE = 0.90
#: Å a held contact may change by over the run (each is free within 0.2 Å of its length)
METAL_DRIFT = 0.5
#: Å inside which no N, O or S but a held contact may be at the end: under the wall's 2.9 Å
#: (``worker_md.METAL_WALL``), so this tests that the shell stayed closed, not the wall's edge
METAL_SHELL = 2.6


@pytest.fixture(scope="module")
def review():
    sys.path.insert(0, str(REVIEW))
    try:
        spec = importlib.util.spec_from_file_location("md_review", REVIEW / "md_review.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
    finally:
        sys.path.remove(str(REVIEW))
    return module


@pytest.fixture(scope="module")
def rows(review) -> list[dict]:
    found = review.load()
    if not found:
        pytest.skip(f"no entry numbers in {NUMBERS}")
    return found


@pytest.fixture(scope="module")
def done(review, rows) -> list[dict]:
    """The entries that ran and were measured."""
    found = review.ran(rows)
    if not found:
        pytest.skip("no entry ran to completion")
    return found


def _produced(row: dict) -> dict:
    return {p["step"]: p for p in row["result"]["phases"]}.get("produce", {})


def test_nothing_failed_for_a_defect(review, rows, done) -> None:
    """A failure that is chemsuite's own, as against one of M5a's refusals by design.

    The review only runs what M5a minimized, so a by-design refusal should not appear at all;
    one that does is classified the way ``test_bench_minimise`` classifies it, so that a
    regression in Prepare is not counted here as an MD failure.
    """
    failed = [r for r in rows if r.get("failed")]
    refused = [r for r in rows if r.get("refused")]
    defects = [(r["id"], r["failed"], str(r.get("reason", ""))[:120]) for r in failed
               if review.mr.failure(r)[0] == "defect"]  # fmt: skip
    print(f"{len(done)} of {len(rows)} ran; {len(refused)} refused, {len(failed)} failed, "
          f"{len(defects)} of those for a defect: {defects[:6]}")  # fmt: skip
    assert len(defects) <= DEFECTS, defects


def test_the_set_ran_rather_than_being_refused_wholesale(review, rows, done) -> None:
    """Every refusal is one chemsuite means, and most of the set reached a trajectory.

    Without this, a fault that refused every entry would leave the other checks measuring a
    handful of runs, or none, and reporting that all is well.
    """
    refused = [r for r in rows if r.get("refused")]
    unnamed = [(r["id"], r["refused"], str(r.get("reason", ""))[:120])
               for r in refused if review._why(r) == "other"]  # fmt: skip
    print(f"{len(done)} of {len(rows)} reached a trajectory; {len(refused)} refused, "
          f"{len(unnamed)} of those for no reason this review knows: {unnamed[:6]}")  # fmt: skip
    assert not unnamed, unnamed
    # a structure refused for its metal is not counted: refusing it is decision 4 of
    # MD_PLAN, not a fault (the user's call, 2026-12-04)
    metal = [r for r in refused if review._why(r) == "metal site"]
    counted = len(rows) - len(metal)
    print(f"{len(done)} of the {counted} with no metal site reached a trajectory")
    assert counted and len(done) / counted >= RAN_SHARE


def test_no_run_diverged(done) -> None:
    blown = [r["id"] for r in done if any("diverged" in w for w in r.get("warnings", []))]
    energies = np.array([_produced(r).get("energy", 0.0) for r in done])
    print(f"{len(done)} runs, {len(blown)} with a NaN: {blown[:10]}")
    assert not blown
    assert np.isfinite(energies).all()  # every production energy is a number
    assert (energies < 0).all()  # and a solvated system's is negative


def test_no_run_ends_with_a_force_that_says_it_is_about_to(done) -> None:
    forces = np.array([_produced(r).get("max_force", 0.0) for r in done])
    over = [r["id"] for r, f in zip(done, forces, strict=True) if f > DIVERGED]
    print(f"largest force left: median {np.median(forces):.1e}, max {forces.max():.1e} kJ/mol/nm")
    assert not over, over


def test_the_thermostat_holds_the_set_temperature(done) -> None:
    got = np.array([_produced(r).get("temperature", 0.0) for r in done])
    off = np.abs(got - WANTED_K)
    print(f"production temperature: {got.mean():.1f} K mean, worst off by {off.max():.1f} K")
    assert (off <= TEMPERATURE_SLACK).all(), [
        (r["id"], round(t, 1))
        for r, o, t in zip(done, off, got, strict=True)
        if o > TEMPERATURE_SLACK
    ]


def test_the_ligands_stay_in_their_pockets(review, done) -> None:
    # a ligand held to a metal (D6, stage 1) does not move freely, so it proves nothing here
    with_ligand = review.free_ligands(done)
    assert with_ligand, "no entry in the set has a ligand"
    moved = np.array([r["worst"]["ligand"] for r in with_ligand])
    left = [(r["id"], round(m, 2))
            for r, m in zip(with_ligand, moved, strict=True) if m > LIGAND_LIMIT]  # fmt: skip
    print(f"ligand RMSD (fitted on the pocket): median {np.median(moved):.2f}, "
          f"95th {np.percentile(moved, 95):.2f}, max {moved.max():.2f} Å; "
          f"{len(left)} over {LIGAND_LIMIT:g} Å: {left[:10]}")  # fmt: skip
    assert np.mean(moved <= LIGAND_LIMIT) >= LIGAND_WITHIN


def test_the_proteins_do_not_unfold(done) -> None:
    moved = np.array([r["worst"]["protein"] for r in done
                      if r.get("worst", {}).get("protein") is not None])  # fmt: skip
    print(f"α-carbon RMSD: median {np.median(moved):.2f}, max {moved.max():.2f} Å")
    assert np.mean(moved <= PROTEIN_LIMIT) >= PROTEIN_WITHIN


def test_solvation_neutralises_every_entry(done) -> None:
    charges = [(r["id"], r["solvated_charge"]) for r in done if r.get("solvated_charge")]
    print(f"{len(done)} solvated, {len(charges)} left with a net charge: {charges[:10]}")
    assert not charges, charges
    waters = np.array([r["waters"] for r in done])
    assert (waters > 0).all()


def test_the_runs_are_fast_enough_to_be_worth_offering(done) -> None:
    # every phase's ps, as ``md_review.score`` counts it: heating and equilibration cost the
    # same per step as production, so production alone over the whole clock reads far too slow
    speeds = np.array([sum(p.get("ps", 0.0) for p in r["result"]["phases"])
                       / max(r["md_s"], 1e-9) * 86.4
                       for r in done if r.get("md_s")])  # fmt: skip
    atoms = np.array([r["solvated_atoms"] for r in done if r.get("md_s")])
    print(f"{speeds.mean():.0f} ns/day mean, {speeds.min():.0f} slowest, "
          f"on {atoms.mean():,.0f} atoms mean")  # fmt: skip
    assert speeds.min() > 0


def test_the_metal_sites_run_held(review, rows) -> None:
    """D6, stage 1: the entries with a metal site run with each site held by its contacts,
    each contact near its length, and nothing else come into a metal's first shell."""
    metal = [r for r in rows if r.get("metal_sites")
             or (r.get("refused") and review._why(r) == "metal site")]  # fmt: skip
    if not metal:
        pytest.skip("no entry with a metal site in this run")
    held = [r for r in metal if r.get("metal_sites") and r.get("motion")]
    holds = [r["metal_hold"] for r in held if r.get("metal_hold")]
    drifted = [(r["id"], round(r["metal_hold"]["worst_drift"], 2)) for r in held
               if r.get("metal_hold", {}).get("worst_drift", 0) > METAL_DRIFT]  # fmt: skip
    crowded = [(r["id"], round(r["metal_hold"]["nearest_other"], 2)) for r in held
               if r.get("metal_hold", {}).get("nearest_other", 9) < METAL_SHELL]  # fmt: skip
    print(f"{len(held)} of {len(metal)} metal entries ran held; {len(holds)} measured; "
          f"drifted {drifted[:6]}; crowded {crowded[:6]}")  # fmt: skip
    assert len(held) / len(metal) >= METAL_RAN_SHARE
    assert not drifted and not crowded


def test_the_modeled_metals_hold(review, rows) -> None:
    """D6, stage 2: every site of an element validated for a model keeps its first shell with
    nothing holding it (``md_review.site_shell``'s four tests). Until an element is validated,
    this only prints how the modeled sites went."""
    from rdkit import Chem

    from chemsuite.macromolecule.simulate.spec import VALIDATED_METALS

    found = review.modeled_sites(rows)
    if not found:
        pytest.skip("no modeled metal site in this run")
    table = Chem.GetPeriodicTable()
    validated = {(model, table.GetElementSymbol(z).upper())
                 for model, zs in VALIDATED_METALS.items() for z in zs}  # fmt: skip
    failing = [(pdb_id, site["label"]) for pdb_id, site, shell in found
               if (site.get("model"), shell["element"]) in validated and not shell["passes"]
               and not shell["ligand"]]  # fmt: skip
    passed = sum(shell["passes"] for _id, _site, shell in found)
    print(f"{passed} of {len(found)} modeled sites kept their shell; validated {validated}; "
          f"failing among them {failing[:6]}")  # fmt: skip
    assert not failing


#: D6, phase C: the structural-zinc set (``md_review run --set zinc --metals polarized``)
ZINC_NUMBERS = ROOT / "samples" / "prepare" / "out" / "md-zinc-polarized"


def test_the_zinc_set_keeps_its_shells_under_the_polarized_model(review) -> None:
    """Every zinc the polarized residues model keeps its first shell (``site_shell``'s four
    tests) once zinc is validated for them; until then this only prints how each site went,
    for the tables the user decides on. Sites the model does not cover run held and are not
    counted."""
    import json

    from chemsuite.macromolecule.simulate.spec import VALIDATED_METALS

    rows = [json.loads(p.read_text()) for p in sorted(ZINC_NUMBERS.glob("*.json"))]
    found = [(i, site, shell) for i, site, shell in review.modeled_sites(rows)
             if site.get("model") == "polarized"]  # fmt: skip
    if not found:
        pytest.skip(f"no polarized zinc site in {ZINC_NUMBERS}")
    for pdb_id, site, shell in found:
        print(
            f"{pdb_id} {site['label']}: kept CN {shell['kept']:.0%}, RMSD {shell['rmsd']:.2f}"
            f", nearest {shell['nearest_end']:.2f}, {'pass' if shell['passes'] else 'FAIL'}"
        )
    if 30 in VALIDATED_METALS.get("polarized", ()):
        assert all(shell["passes"] for _i, _site, shell in found)
