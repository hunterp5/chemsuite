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
"""Simulation M5b: a short explicit-solvent run on the P0 set, measured (docs/MD_PLAN.md, D0).

The gate M5a was accepted under: "a short explicit-solvent MD on each benchmark complex runs
without instability and keeps the ligand in the pocket". This runs it. It runs the entries M5a
minimized (:func:`minimised` reads them from that review's own numbers; the other 82 of the P0
set are refused by design and dynamics cannot change that). Each is prepared and minimised
exactly as ``minimise_review`` does it — the same inputs, variant and settings, so the two
reviews measure the same preparations — then solvated, heated, equilibrated and run for
:data:`PRODUCE_PS`; ``out/md/<ID>.json`` holds what happened::

    python scripts/review/md_review.py run [--redo] [--only ID,ID] [--ps 100]   # hours
    python scripts/review/md_review.py score > samples/prepare/m5b-scores.md

Trajectories are written to ``out/md/<ID>.dcd`` stripped to the complex: the water is what makes
a frame large, and nothing measured here needs it. What is measured is the complex, with its
rigid drift taken out (:mod:`chemsuite.macromolecule.simulate.analyse`) — an unrestrained
complex translates and tumbles, so an unfitted RMSD measures Brownian motion rather than structure.

An entry chemsuite refuses by design (a metal site, a covalent ligand, a glycan) is recorded as
refused, not as a failure: the refusal is the behaviour M5a settled.
"""

from __future__ import annotations

import json
import sys
import time
import traceback

import minimise_review as mr
import numpy as np
import prepare_review as pr

OUT = pr.DATA / "out"

#: ps of production per entry. 100 ps is the short end of M5b's "100 ps – 1 ns": long enough
#: for a loosely bound ligand to leave, short enough to run the whole set in an evening
PRODUCE_PS = 100.0
#: ps between frames, and between reports
FRAME_PS = 5.0
#: Å of padding around the complex; 10 Å keeps a protein from seeing its own image
PADDING = 10.0
#: heavy atoms a ligand needs to count as one: a hydronium (D3O, from neutron entries), a
#: hydroxide, a peroxide or a nitrite diffuses like the solvent, so its leaving says nothing
MIN_LIGAND_HEAVY = 4


#: a modeled metal site (D6, stage 2) keeps its first shell when, over equilibration and
#: production: the crystal's coordination number holds in this share of the samples ...
SHELL_KEPT = 0.90
#: ... no contact stays more than CONTACT_LOST Å past its starting length in CONTACT_LOST_SHARE
#: of them ...
CONTACT_LOST = 0.5
CONTACT_LOST_SHARE = 0.10
#: ... the contacts' lengths stay within this RMSD (Å) of where they started ...
CONTACT_RMSD = 0.3
#: ... and no other N, O or S is inside this (Å) at the end. Proposed for D6, stage 2, to be
#: confirmed on the plain baseline's numbers before any element is validated by them.
METAL_SHELL = 2.6


def _option(name: str, fallback: str = "") -> str:
    """``--name value`` from the command line."""
    if name in sys.argv:
        at = sys.argv.index(name)
        if at + 1 < len(sys.argv):
            return sys.argv[at + 1]
    return fallback


#: where the entries' numbers go: ``--out md-metal-plain`` keeps a measurement apart from the
#: gate's own run, which ``test_bench_md`` reads
NUMBERS = OUT / _option("--out", f"md-{pr.SET}" if pr.SET else "md")


# -- the run -----------------------------------------------------------------------------------
def protocol(produce_ps: float):
    """The run every entry gets: the app's defaults (heating, the staged release of the
    restraints over equilibration, 4 fs on heavier hydrogens), production shortened to
    *produce_ps*. The gate tests what a chemist gets, so nothing else is shortened.

    ``--metals plain`` (or another of ``dynamics.METAL_MODELS``) models every metal site with
    that model, validated or not and a ligand on it or not: D6, stage 2's measurement of what
    a model does with nothing holding the site."""
    from chemsuite.macromolecule.simulate.dynamics import METAL_MODELS, MODEL, MdSpec

    model = _option("--metals")
    if model and model not in METAL_MODELS:
        sys.exit(f"--metals is one of {', '.join(METAL_MODELS)}")
    metals = {"metals": MODEL, "metal_model": model, "model_every_metal": True} if model else {}
    return MdSpec(
        produce_ps=produce_ps,
        frame_ps=min(FRAME_PS, produce_ps),
        report_ps=min(FRAME_PS, produce_ps),
        seed=1,  # a fixed seed, so a rerun of one entry reproduces its numbers
        strip=True,  # the complex alone: nothing measured here needs the water
        **metals,
    )


def _one(worker, pdb_id: str, ccd, ligand_model, produce_ps: float) -> dict:
    """Prepare, minimise, solvate and run one entry; its numbers."""
    from chemsuite.macromolecule.prepare.pipeline import Options, prepare
    from chemsuite.macromolecule.simulate import build
    from chemsuite.macromolecule.simulate.analyse import motion
    from chemsuite.macromolecule.simulate.dynamics import RESTRAIN
    from chemsuite.macromolecule.simulate.minimise import free_atoms, metal_contacts, minimise
    from chemsuite.macromolecule.simulate.solvate import SolvationSpec
    from chemsuite.macromolecule.simulate.spec import (
        EXPLICIT,
        TRANSITION_METALS,
        ForceFieldSpec,
        MinimiseSettings,
    )
    from chemsuite.macromolecule.simulate.trajectory import frames
    from chemsuite.macromolecule.structure.model import LIGAND

    numbers: dict = {"id": pdb_id}
    try:
        options = Options(ph=pr.crystal_ph(pdb_id), weights=pr.FITTED,
                          **pr.VARIANTS["chemsuite"])  # fmt: skip
        done = prepare(mr.read_input(pdb_id), options, ccd, ligand_model=ligand_model)
    except (ValueError, RuntimeError, KeyError) as error:
        return {**numbers, "failed": "prepare", "reason": str(error)}
    s = done.structure
    # a ligand Prepare left as its component draws it (too many microstates, say): CCD draws
    # phosphates neutral, so these are the rows a change to ligand protonation must rerun
    drawn = [f"{f.label}: {f.text}" for f in done.report if f.text.startswith("Kept as drawn")]
    if drawn:
        numbers["kept_as_drawn"] = drawn
    try:
        system = build.system_spec(s, done.states, ccd=ccd)
    except build.BuildError as error:
        return {**numbers, "failed": "build", "reason": str(error)}

    # minimise first, in implicit solvent, exactly as the app does before any dynamics
    settings = MinimiseSettings()
    began = time.perf_counter()
    try:
        relaxed = minimise(worker, s, system, settings.forcefield(), settings.protocol(),
                           built=done.built, platform=settings.platform)  # fmt: skip
    except (build.BuildError, worker.error) as error:
        return {**numbers, "failed": "minimise", "reason": str(error)}
    numbers["minimise_s"] = time.perf_counter() - began
    charged = relaxed.system
    start = np.array(relaxed.result.xyz)
    numbers["atoms"] = charged.n_atoms
    numbers["ligands"] = len(charged.molecules)
    numbers["net_charge"] = charged.net_charge

    water = ForceFieldSpec(protein=settings.forcefield().protein, water="tip3p", solvent=EXPLICIT)
    began = time.perf_counter()
    try:
        solvated, xyz, added = worker.solvate(charged, water, start,
                                              SolvationSpec(padding=PADDING))  # fmt: skip
    except build.BuildError as error:  # a water model that cannot be placed, say
        return {**numbers, "refused": "solvate", "reason": str(error)}
    except worker.error as error:
        return {**numbers, "failed": "solvate", "reason": str(error)}
    numbers.update(
        solvate_s=time.perf_counter() - began,
        solvated_atoms=solvated.n_atoms,
        waters=added.waters,
        ions=added.ions,
        box=list(added.box),
        solvated_charge=solvated.net_charge,
    )

    spec = protocol(produce_ps)
    path = NUMBERS / f"{pdb_id}.dcd"
    began = time.perf_counter()
    # the last report before a failure says which stage it came in, and how far in
    seen: dict = {}

    def report(stage: str, time_ps: float, energy: float, temperature: float) -> None:
        seen.update(stage=stage, time_ps=time_ps, energy=energy, temperature=temperature)

    # each transition metal held by the contacts it has after minimization (D6, stage 1)
    held = metal_contacts(charged, start, free_atoms(charged, done.built), TRANSITION_METALS)
    try:
        result = worker.md(solvated, water, xyz, spec, path, complex_atoms=charged.n_atoms,
                           metal_contacts=held, progress=report)  # fmt: skip
    except build.BuildError as error:
        return {**numbers, "refused": "md", "reason": str(error)}
    except worker.error as error:
        return {**numbers, "failed": "md", "reason": str(error), "last_report": seen}
    numbers["md_s"] = time.perf_counter() - began
    numbers["result"] = result.to_json()
    numbers["warnings"] = result.warnings(spec.temperature)
    if result.metals:
        numbers["metal_sites"] = [site.to_json() for site in result.metals]
        restrained = [site for site in result.metals if site.treatment == RESTRAIN]
        numbers["held_ligands"] = sorted({m for site in restrained for m in site.molecules})
        # the contacts of the held sites alone: a modeled site's are measured by its watch
        labels = {site.label for site in restrained}
        held = [(m, j) for m, j in held if _residue_of(charged, m).label in labels]

    # what moved, the rigid drift taken out. The frames are stripped, so they hold the
    # complex's own atoms and the complex's spec measures them.
    got = frames(path)
    if len(got):
        # the ligands alone: an additive drifting into the water is not a ligand leaving, nor
        # is a species as small as the solvent; one held to a metal is measured on its own
        bound = frozenset(numbers.get("held_ligands", ()))
        ligands = frozenset(
            s.residue_label(r) for r in range(s.n_residues) if int(s.res_kind[r]) == LIGAND
            and int((s.element[s.atoms_of(r)] != 1).sum()) >= MIN_LIGAND_HEAVY
        ) - bound  # fmt: skip
        numbers["ligand_labels"] = sorted(ligands)
        if held:
            numbers["metal_hold"] = _metal_hold(charged, held, got.xyz[-1], xyz)
        if bound:
            moved = motion(charged, got.xyz, xyz[: charged.n_atoms], bound)
            numbers["held_ligand"] = moved.worst(moved.ligand)
        found = motion(charged, got.xyz, xyz[: charged.n_atoms], ligands)
        numbers["motion"] = found.to_json()
        numbers["last"] = {
            name: found.last(series)
            for name, series in (
                ("protein", found.protein),
                ("pocket", found.pocket),
                ("ligand", found.ligand),
            )  # fmt: skip
        }
        numbers["worst"] = {
            name: found.worst(series)
            for name, series in (
                ("protein", found.protein),
                ("pocket", found.pocket),
                ("ligand", found.ligand),
            )  # fmt: skip
        }
    return numbers


def _metal_hold(system, held: list, last: np.ndarray, start: np.ndarray) -> dict:
    """How the held metal sites ended: the largest change in a held contact's length, and the
    nearest N, O or S that is not a contact (the complex's own atoms: the frames are stripped,
    so the solvent's waters are not in them)."""
    element = np.array(system.element)
    change = [abs(float(np.linalg.norm(last[m] - last[j]) - np.linalg.norm(start[m] - start[j])))
              for m, j in held]  # fmt: skip
    drift = max(change)
    m, j = held[int(np.argmax(change))]
    polar = np.flatnonzero(np.isin(element, [7, 8, 16]))
    nearest = float("inf")
    for m in sorted({m for m, _j in held}):
        mine = {j for k, j in held if k == m}
        others = [i for i in polar.tolist() if i not in mine]
        if others:
            nearest = min(nearest, float(np.linalg.norm(last[others] - last[m], axis=1).min()))
    return {"contacts": len(held), "worst_drift": drift, "nearest_other": nearest,
            "worst_contact": f"{_atom_label(system, m)} - {_atom_label(system, j)}"}  # fmt: skip


def _residue_of(system, i: int):
    """The residue of a system spec that holds atom *i*."""
    return next(r for r in system.residues if r.first <= i < r.first + r.count)


def _atom_label(system, i: int) -> str:
    """``A/HIS 57 NE2``: an atom of a system spec, as the viewer names it."""
    return f"{_residue_of(system, i).label} {system.name[i]}"


def site_shell(site: dict) -> dict | None:
    """How a metal site's first shell went (its ``watch``), over equilibration and production:
    the share of samples at the crystal's coordination number, the most gained and lost, the
    contacts' length RMSD, the contacts lost, the nearest other N, O or S at the end and at its
    closest, the first sample where the shell changed, and whether it passes (the constants
    above). None when the site was not watched."""
    watch = site.get("watch") or {}
    stages = watch.get("stages") or []
    at = [k for k, stage in enumerate(stages) if stage != "heat"]
    if not at:
        return None
    crystal = int(site.get("contacts", 0))
    cn = np.array(watch["cn"])[at]
    nearest = np.array(watch["nearest_other"])[at]
    r0 = np.array(watch.get("r0") or [], dtype=float)
    lengths = watch.get("contact_d") or []
    rmsd, lost, past = 0.0, 0, np.zeros(len(at), dtype=bool)
    if len(r0) and lengths:
        d = np.array(lengths, dtype=float)[at]
        rmsd = float(np.sqrt(((d - r0) ** 2).mean()))
        beyond = d - r0 > CONTACT_LOST
        lost = int((beyond.mean(axis=0) >= CONTACT_LOST_SHARE).sum())
        past = beyond.any(axis=1)
    changed = np.flatnonzero((cn != crystal) | past)
    kept = float((cn == crystal).mean())
    passes = (kept >= SHELL_KEPT and not lost and rmsd < CONTACT_RMSD
              and float(nearest[-1]) >= METAL_SHELL)  # fmt: skip
    return {
        "element": site["label"].split("/")[-1].split()[0],
        "crystal_cn": crystal,
        "kept": kept,
        "gained": max(int(cn.max()) - crystal, 0),
        "lost_cn": max(crystal - int(cn.min()), 0),
        "rmsd": rmsd,
        "lost": lost,
        "nearest_end": float(nearest[-1]),
        "nearest_min": float(nearest.min()),
        "first_change": stages[at[int(changed[0])]] if len(changed) else None,
        "passes": bool(passes),
        "ligand": bool(site.get("molecules")),
    }


def modeled_sites(rows: list[dict]) -> list[tuple[str, dict, dict]]:
    """Every modeled metal site the rows ran: (entry, site, :func:`site_shell`)."""
    out = []
    for row in rows:
        for site in row.get("metal_sites", []):
            shell = site_shell(site) if site.get("treatment") == "model" else None
            if shell is not None:
                out.append((row["id"], site, shell))
    return out


def free_ligands(rows: list[dict]) -> list[dict]:
    """The entries with a ligand whose movement is its own (one held to a metal is measured
    apart, as ``held_ligand``)."""
    return [row for row in rows if row.get("worst", {}).get("ligand") is not None]


def minimised() -> list[str]:
    """The entries M5a minimized, which are the ones there is any point running.

    The other 82 of the P0 set are refused by design — hemes, glycans, covalent ligands,
    nonstandard residues (``minimise_review.UNSUPPORTED``) — and that refusal is M5a's settled
    behaviour, not something dynamics can change. Running them again would spend ten minutes of
    ligand pKa each to reach the same refusal, and would land in this review's numbers as
    failures.

    A metal site is **not** among those 82: restraints hold a metal still, so M5a minimized
    4G0C's zinc perfectly well. Dynamics holds each metal by its contacts (D6, stage 1, the
    geometry imposed), and ``score`` reports those entries as a group of their own.
    """
    rows = mr.load()
    if not rows:
        sys.exit(f"Run minimise_review.py first: no numbers in {mr.NUMBERS}")
    return [row["id"] for row in rows if "result" in row]


def run() -> None:
    from chemsuite.macromolecule.structure.components import CcdCache

    NUMBERS.mkdir(parents=True, exist_ok=True)
    produce_ps = float(_option("--ps", str(PRODUCE_PS)))
    only = set(filter(None, _option("--only").split(",")))
    redo = "--redo" in sys.argv
    wanted = minimised()
    todo = [i for i in wanted if (not only or i in only)
            and (redo or not (NUMBERS / f"{i}.json").exists())]  # fmt: skip
    ccd = CcdCache(pr.DATA / "ccd", offline=True)
    ligand_model = pr._ligand_model()
    if sys.platform == "win32":  # no sleep while this process runs (ES_CONTINUOUS | SYSTEM)
        import ctypes

        ctypes.windll.kernel32.SetThreadExecutionState(0x80000001)
    worker = mr._worker()
    print("worker:", worker.hello().versions, flush=True)
    print(f"{len(todo)} of {len(wanted)} minimized entries, {produce_ps:g} ps each", flush=True)
    try:
        for k, pdb_id in enumerate(todo, 1):
            try:
                numbers = _one(worker, pdb_id, ccd, ligand_model, produce_ps)
            except worker.error as error:  # the worker died: note it and start another
                numbers = {"id": pdb_id, "failed": "worker", "reason": str(error)}
                worker.close()
                worker = mr._worker()
            except Exception:  # noqa: BLE001 - a benchmark notes every failure and goes on
                numbers = {"id": pdb_id, "failed": "error", "reason": traceback.format_exc()}
            (NUMBERS / f"{pdb_id}.json").write_text(json.dumps(numbers, indent=1))
            print(f"[{k}/{len(todo)}] {pdb_id}", _line_of(numbers), flush=True)
    finally:
        worker.close()


def _line_of(numbers: dict) -> str:
    """One line about an entry, for the run's own output."""
    if numbers.get("failed") or numbers.get("refused"):
        why = numbers.get("failed") or numbers.get("refused")
        kind = "FAILED" if numbers.get("failed") else "refused"
        return f"{kind} at {why}: {str(numbers.get('reason', ''))[:90]}"
    worst = numbers.get("worst", {})
    phases = {p["step"]: p for p in numbers.get("result", {}).get("phases", [])}
    produce = phases.get("produce", {})
    parts = [
        f"{numbers.get('solvated_atoms', 0):,} atoms",
        f"protein {worst.get('protein') or 0:.2f}",
        f"ligand {worst['ligand']:.2f}" if worst.get("ligand") is not None else "no ligand",
        f"{produce.get('temperature', 0):.0f} K",
        f"{produce.get('max_force', 0):.0e} max force",
        f"{numbers.get('md_s', 0) / 60:.1f} min",
    ]
    # ASCII only: this prints once an entry for hours, and a console on Windows is cp1252,
    # where a single character outside it would end the whole run with a UnicodeEncodeError
    warned = "; ".join(numbers.get("warnings", []))
    return ", ".join(parts) + (f" WARN: {warned}" if warned else "")


# -- scoring -----------------------------------------------------------------------------------
def load() -> list[dict]:
    """Every entry's numbers that a run has written."""
    return [json.loads(p.read_text()) for p in sorted(NUMBERS.glob("*.json"))]


def ran(done: list[dict]) -> list[dict]:
    """The entries that produced a trajectory."""
    return [row for row in done if row.get("result") and row.get("motion")]


def _values(rows: list[dict], where: str, name: str) -> np.ndarray:
    found = [row[where][name] for row in rows if row.get(where, {}).get(name) is not None]
    return np.array(found, dtype=float)


def _spread(values: np.ndarray) -> str:
    if not len(values):
        return "—"
    return (f"{values.mean():.2f} | {np.median(values):.2f} | "
            f"{np.percentile(values, 95):.2f} | {values.max():.2f}")  # fmt: skip


def score() -> None:
    """The run's numbers as a table, with the gate's own questions answered."""
    done = load()
    if not done:
        sys.exit(f"No numbers in {NUMBERS}: run `md_review.py run` first")
    good = ran(done)
    refused = [row for row in done if row.get("refused")]
    failed = [row for row in done if row.get("failed")]
    print("# M5b: a short explicit-solvent run on the P0 set\n")
    print(f"{len(done)} entries: {len(good)} ran, {len(refused)} refused by design, "
          f"{len(failed)} failed.\n")  # fmt: skip

    diverged = [row for row in good if any("diverged" in w for w in row.get("warnings", []))]
    hot = [row for row in good if any("not 300 K" in w for w in row.get("warnings", []))]
    forced = [row for row in good
              if any("is left at the end" in w for w in row.get("warnings", []))]  # fmt: skip
    print("## Stability\n")
    print(f"- diverged (a NaN anywhere): **{len(diverged)}** {[r['id'] for r in diverged][:10]}")
    print(f"- thermostat missed 300 K: **{len(hot)}** {[r['id'] for r in hot][:10]}")
    print(f"- a force over 1e5 kJ/mol/nm left at the end: **{len(forced)}** "
          f"{[r['id'] for r in forced][:10]}")  # fmt: skip
    # every phase's ps over the whole MD wall time: heating and equilibration are simulated at
    # the same cost as production, so production alone over the whole clock reads far too slow
    speeds = np.array([sum(p.get("ps", 0.0) for p in row["result"]["phases"])
                       / max(row["md_s"], 1e-9) * 86.4
                       for row in good if row.get("md_s")])  # fmt: skip
    if len(speeds):
        print(f"- speed: {speeds.mean():.0f} ns/day mean, {speeds.min():.0f} slowest\n")

    print("## How far things moved (Å, the rigid drift taken out)\n")
    print("| what | mean | median | 95th | worst |")
    print("| --- | --- | --- | --- | --- |")
    for name, label in (("protein", "protein (Cα)"), ("pocket", "pocket heavy atoms"),
                        ("ligand", "ligand heavy atoms")):  # fmt: skip
        print(f"| {label} | {_spread(_values(good, 'worst', name))} |")
    print()

    # a ligand held to a metal does not move freely: its numbers are the metal section's
    with_ligand = free_ligands(good)
    for limit in (2.0, 3.0, 5.0):
        left = [row for row in with_ligand if row["worst"]["ligand"] > limit]
        share = 1 - len(left) / len(with_ligand) if with_ligand else 0.0
        print(f"- ligand stayed within {limit:g} Å: **{share:.1%}** "
              f"({len(with_ligand) - len(left)}/{len(with_ligand)})")  # fmt: skip
    print()

    worst = sorted(with_ligand, key=lambda r: -r["worst"]["ligand"])[:15]
    if worst:
        print("## The ligands that moved most\n")
        print("| entry | ligand Å | protein Å | pocket Å | atoms | waters | K |")
        print("| --- | --- | --- | --- | --- | --- | --- |")
        for row in worst:
            produce = {p["step"]: p for p in row["result"]["phases"]}.get("produce", {})
            print(f"| {row['id']} | {row['worst']['ligand']:.2f} | "
                  f"{row['worst'].get('protein') or 0:.2f} | "
                  f"{row['worst'].get('pocket') or 0:.2f} | {row['solvated_atoms']:,} | "
                  f"{row['waters']:,} | {produce.get('temperature', 0):.0f} |")  # fmt: skip
        print()

    _metal_section(good)
    _modeled_section(good)

    if refused:
        print("## Refused by design\n")
        kinds: dict[str, list[str]] = {}
        for row in refused:
            kinds.setdefault(mr.failure(row)[1] if "failed" in row else _why(row), []).append(
                row["id"]
            )
        for why, ids in sorted(kinds.items(), key=lambda pair: -len(pair[1])):
            print(f"- {why}: {len(ids)} ({', '.join(sorted(ids)[:8])})")
        print()

    if failed:
        print("## Failures\n")
        for row in failed:
            print(f"- **{row['id']}** at {row['failed']}: {str(row.get('reason', ''))[:200]}")
        print()

    named = [row for row in done if row["id"] in mr.NAMED]
    if named:
        print("## The plan's named cases\n")
        print("| entry | ligand Å | protein Å | what happened |")
        print("| --- | --- | --- | --- |")
        for row in sorted(named, key=lambda r: r["id"]):
            moved = row.get("worst", {})
            state = (row.get("failed") and f"failed at {row['failed']}") or (
                row.get("refused") and f"refused at {row['refused']}") or "ran"  # fmt: skip
            # an em dash, not 0.00: an entry that was refused or failed moved nothing because
            # nothing ran, and a zero there reads as a perfectly rigid protein
            cells = [
                f"{moved[name]:.2f}" if moved.get(name) is not None else "—"
                for name in ("ligand", "protein")
            ]
            print(f"| {row['id']} | {cells[0]} | {cells[1]} | {state} |")


def _modeled_section(good: list[dict]) -> None:
    """The metal sites run with a model (D6, stage 2), by element and by coordination."""
    found = modeled_sites(good)
    if not found:
        return
    models = sorted({site.get("model", "?") for _id, site, _shell in found})
    print(f"## Metal sites modeled, nothing holding them ({', '.join(models)})\n")
    print(
        "Over equilibration and production. *kept*: samples at the crystal's coordination "
        "number. *passes*: the gate's four tests (`md_review` constants).\n"
    )
    print("| group | sites | passes | kept (median) | gained (max) | lost (max) | "
          "RMSD Å (median) | nearest other Å (min) |")  # fmt: skip
    print("| --- | --- | --- | --- | --- | --- | --- | --- |")
    groups: dict[str, list[dict]] = {}
    for _id, _site, shell in found:
        groups.setdefault(shell["element"], []).append(shell)
        shape = "4 or fewer" if shell["crystal_cn"] <= 4 else "5 or more"
        groups.setdefault(f"{shell['element']}, {shape} contacts", []).append(shell)
        if shell["ligand"]:
            groups.setdefault("a ligand on it", []).append(shell)
    for name in sorted(groups, key=lambda g: (g.split(",")[0], "," in g, g)):
        rows = groups[name]
        print(f"| {name} | {len(rows)} | {sum(r['passes'] for r in rows)} | "
              f"{np.median([r['kept'] for r in rows]):.0%} | "
              f"{max(r['gained'] for r in rows)} | {max(r['lost_cn'] for r in rows)} | "
              f"{np.median([r['rmsd'] for r in rows]):.2f} | "
              f"{min(r['nearest_min'] for r in rows):.2f} |")  # fmt: skip
    print()
    failing = [(i, s, sh) for i, s, sh in found if not sh["passes"]]
    if failing:
        print("Sites that fail, the first change's step in brackets:\n")
        for pdb_id, site, shell in failing[:40]:
            print(f"- {pdb_id} {site['label']}: CN {shell['crystal_cn']} kept "
                  f"{shell['kept']:.0%}, +{shell['gained']}/-{shell['lost_cn']}, "
                  f"RMSD {shell['rmsd']:.2f} Å, {shell['lost']} lost, nearest other "
                  f"{shell['nearest_end']:.2f} Å ({shell['first_change']})")  # fmt: skip
        print()


def _metal_section(good: list[dict]) -> None:
    """The entries whose metal sites ran held (D6, stage 1), as their own section."""
    metal = [row for row in good if row.get("metal_sites")]
    if not metal:
        return
    holds = [row["metal_hold"] for row in metal if row.get("metal_hold")]
    print("## Metal sites held by restraints (D6, stage 1: the geometry imposed)\n")
    print(f"- ran: **{len(metal)}**, {sum(len(r['metal_sites']) for r in metal)} sites")
    if holds:
        print(f"- largest change in a held contact: "
              f"{max(h['worst_drift'] for h in holds):.2f} Å")  # fmt: skip
        print(f"- nearest N, O or S not held, at the end: "
              f"{min(h['nearest_other'] for h in holds):.2f} Å")  # fmt: skip
    for row in metal:
        if row.get("held_ligands"):
            print(f"- {row['id']}: {', '.join(row['held_ligands'])} held to a metal, "
                  f"moved {row.get('held_ligand') or 0:.2f} Å")  # fmt: skip
    for row in metal:
        hold = row.get("metal_hold") or {}
        if hold.get("worst_drift", 0) > 0.5:
            print(f"- {row['id']}: a held contact changed {hold['worst_drift']:.2f} Å "
                  f"({hold.get('worst_contact', '?')})")  # fmt: skip
    print()


def _why(row: dict) -> str:
    """What a refusal was about, in a few words."""
    reason = str(row.get("reason", ""))
    for text, name in mr.UNSUPPORTED:
        if text in reason:
            return name
    if "metal" in reason.lower() or "needs a bonded" in reason:
        return "metal site"
    return "other"


if __name__ == "__main__":
    # ångströms and Cα: `score`'s table is UTF-8, as minimise_review's is. The run's own lines
    # stay ASCII (:func:`_line_of`), since those go to a cp1252 console rather than a file.
    sys.stdout.reconfigure(encoding="utf-8")
    if "score" in sys.argv:
        score()
    elif "run" in sys.argv:
        run()
    else:
        sys.exit(__doc__)
