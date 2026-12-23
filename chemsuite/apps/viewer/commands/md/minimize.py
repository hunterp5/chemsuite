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
"""Minimization in the workbench: a prepared protein relaxed in OpenMM's own interpreter
(:mod:`chemsuite.apps.viewer.simulate`), kept as a **new protein** beside the one it was
made from.

- Structure ▸ Prepare… with Minimize ticked leaves the protein as it was and adds two:
  ``X-prep`` (prepared) and ``X-min`` (prepared, then minimized), in one undoable step.
- Structure ▸ Minimize… relaxes a prepared protein **in place**, as one undoable step, and may
  be run again whenever the structure changes: it is the tool a chemist settles an edit with
  (waters deleted, a ligand grown, a side chain edited), not a step of the preparation.

Each copy names the protein it was made from (``derived_from`` in its meta), and the
workbench shows the copy in its place (:meth:`WorkbenchSession._swap_sources`). Each copy
keeps its own :class:`~chemsuite.apps.viewer.workspace.prepared.PreparedRecord` and report.

A minimization holds the heavy atoms near the coordinates passed in and measures its RMSD from
them, so each run reports its own movement alone. Over several runs the structure can drift
from the deposit, a run at a time: :func:`drift_from` measures how far, against the protein it
was first minimized from, whenever that one is still in the document.

The atoms an edit has added since the preparation are free, as the atoms Prepare built are
(:meth:`~chemsuite.apps.viewer.workspace.prepared.PreparedRecord.new_in`): nothing deposited
says where a newly drawn atom belongs. A residue the edit left carrying hydrogens that disagree
with its recorded form is read from its hydrogens instead (:func:`spec_of`).
"""

from __future__ import annotations

from collections.abc import Callable, Collection, Mapping
from dataclasses import dataclass, replace

import numpy as np

from chemsuite.apps.viewer.simulate import build, config, runner
from chemsuite.apps.viewer.simulate.minimize import Done, minimize
from chemsuite.apps.viewer.simulate.result import Contact
from chemsuite.apps.viewer.simulate.spec import STAGES, MinimizeSettings, SpecError, SystemSpec
from chemsuite.apps.viewer.structure import parts, store
from chemsuite.apps.viewer.structure.components import CcdCache
from chemsuite.apps.viewer.structure.model import WATER, Structure
from chemsuite.apps.viewer.workspace.prepared import Minimization, PreparedRecord, atoms_digest
from chemsuite.apps.viewer.workspace.reports import PrepareReport, Row
from chemsuite.apps.viewer.workspace.session import DERIVED_FROM
from chemsuite.core.assets import Asset, PutAsset
from chemsuite.core.jobs import CancelToken
from chemsuite.ui.shell.settings_hub import settings_hub

from ..context import ViewerContext
from ..structures import KIND, ccd
from ..window import macromolecule_workspace, say

#: an asset's meta key saying what made it, and its values
STAGE = "stage"
PREPARED, MINIMIZED = "prepared", "minimised"
SUFFIX = {PREPARED: "-prep", MINIMIZED: "-min"}
#: what stops a minimization without it being a bug (said in the report, not a crash box)
FAILURES = (build.BuildError, runner.SimulateError, SpecError)

_last = MinimizeSettings()  # remembered for the session


def last_settings() -> MinimizeSettings:
    return _last


def remember(settings: MinimizeSettings) -> None:
    global _last
    _last = settings


# -- the worker ----------------------------------------------------------------------------------
def ready() -> str:
    """Why OpenMM cannot run here, or ``""``. Starts no process."""
    return config.ready_problem(settings_hub().settings)


def simulator() -> runner.Simulator:
    """The warm OpenMM worker (check :func:`ready` first)."""
    where = config.interpreter(settings_hub().settings)
    if where is None:
        raise runner.SimulateError(ready())
    return runner.worker_for(where)


def platforms() -> tuple[str, ...]:
    """The platforms the worker has said work, this session (none until one has run)."""
    where = config.interpreter(settings_hub().settings)
    return runner.platforms_seen(where) if where is not None else ()


# -- the proteins --------------------------------------------------------------------------------
def stage_of(ctx: ViewerContext, protein: str) -> str:
    """What made *protein*: PREPARED, MINIMIZED, or "" for one opened or fetched."""
    asset = ctx.store.assets.get(protein)
    return str(asset.meta.get(STAGE, "")) if asset is not None else ""


def root_of(ctx: ViewerContext, protein: str) -> str:
    """The protein *protein* was first made from (itself, for one opened or fetched): the
    name its copies are called after, so a copy of ``X-prep`` is ``X-min``, not
    ``X-prep-min``."""
    seen = {protein}
    while True:
        asset = ctx.store.assets.get(protein)
        source = str(asset.meta.get(DERIVED_FROM, "")) if asset is not None else ""
        if not source or source in seen:
            break
        seen.add(source)
        protein = source
    for suffix in SUFFIX.values():
        if protein.endswith(suffix) and stage_of(ctx, protein):
            return protein[: -len(suffix)]
    return protein


def copy_id(ctx: ViewerContext, protein: str, stage: str, taken: Collection[str] = ()) -> str:
    """A new id for *protein*'s copy at *stage* (``X-min``, ``X-min-2``…); *taken* holds ids
    claimed in the same step but not yet added."""
    base = root_of(ctx, protein) + SUFFIX[stage]
    used = {*ctx.store.assets, *taken}
    found, n = base, 2
    while found in used:
        found, n = f"{base}-{n}", n + 1
    return found


def copy_op(new: str, source: str, s: Structure, stage: str, meta: Mapping[str, str]) -> PutAsset:
    """Adding *s* as protein *new*, made from *source* at *stage*; *meta* is the original's
    (its file, its ligands' ⚠)."""
    meta = {**meta, DERIVED_FROM: source, STAGE: stage}
    return PutAsset(new, None, Asset(new, KIND, new, s, meta))


#: the report line naming the parts a calculation left out
LEFT_OUT = "Left out"


def has_waters(s: Structure) -> bool:
    return bool((s.atom_kind == WATER).any())


def problem(ctx: ViewerContext, protein: str, settings: MinimizeSettings) -> str:
    """Why Structure ▸ Minimize… cannot run on *protein*, or ``""``."""
    if why := ready():
        return why
    asset = ctx.store.assets.get(protein)
    if asset is None or asset.kind != KIND:
        return "There is no such protein"
    record = macromolecule_workspace(ctx).prepared(protein)
    if record is None:
        return f"Prepare {protein} first"
    s = store.as_structure(asset.payload)
    if why := parts.left_out_problem(asset.meta, s, protein):
        return why
    return settings.problem(has_waters(parts.included(s, parts.excluded(asset.meta, s))))


# -- the work ------------------------------------------------------------------------------------
@dataclass(frozen=True)
class Relaxed:
    """A minimization done: the structure it gave (one model), and what it was."""

    structure: Structure
    done: Done
    settings: MinimizeSettings
    left_out: str = ""  # the parts left out, in words (:func:`.parts.describe`)
    #: residues whose recorded form the hydrogens no longer bear out (:func:`spec_of`)
    reread: tuple[str, ...] = ()


def relax(
    worker: runner.Simulator,
    s: Structure,
    record: PreparedRecord,
    settings: MinimizeSettings,
    ccd: CcdCache | None = None,
    model: int = 0,
    report: Callable[[int, int], None] | None = None,
    cancel: CancelToken | None = None,
    left_out: np.ndarray | None = None,
) -> Relaxed:
    """*s*'s *model* minimized as *record* says it was prepared (on a worker thread), less the
    atoms *left_out*, which keep their places. Raises one of :data:`FAILURES` with what
    stopped it."""
    whole = s
    if left_out is not None and left_out.any():
        s = parts.included(s, left_out)
    system, reread = spec_of(s, record, ccd, cancel)
    names = [stage.name for stage in STAGES]

    def progress(stage: str, _iteration: int, _energy: float) -> None:
        if report is not None and stage in names:
            report(names.index(stage), len(names))

    done = minimize(worker, s, system, settings.forcefield(), settings.protocol(),
                    built=record.built_in(s) | record.new_in(s), model=model,
                    platform=settings.platform, progress=progress, cancel=cancel)  # fmt: skip
    out = whole.with_coords(done.result.coordinates(whole, model))
    said = parts.describe(whole, left_out) if left_out is not None else ""
    return Relaxed(out, done, settings, said, reread)


def spec_of(
    s: Structure,
    record: PreparedRecord,
    ccd: CcdCache | None = None,
    cancel: CancelToken | None = None,
) -> tuple[SystemSpec, tuple[str, ...]]:
    """*s* as a system, with the forms Prepare recorded, and the residues whose form was left
    out of it.

    A residue edited since the preparation can carry hydrogens that disagree with its recorded
    form, which :func:`~.build.system_spec` reports as a mismatch. After a hand edit the
    hydrogens are the truth, so that residue's form is dropped and read from them instead."""
    states = record.states_on(s)
    try:
        return build.system_spec(s, states, ccd=ccd, cancel=cancel), ()
    except build.StateMismatch as disagreed:
        disputed = {problem.label for problem in disagreed.problems}
    kept = {r: form for r, form in states.items() if s.residue_label(r) not in disputed}
    return build.system_spec(s, kept, ccd=ccd, cancel=cancel), tuple(sorted(disputed))


def record_of(new: str, source: str, record: PreparedRecord, relaxed: Relaxed) -> PreparedRecord:
    """The minimized protein's record: the preparation's (as its atoms now stand), and how it
    was minimized. The coordinates are the protein's own, so the result keeps the numbers only.

    A protein minimized again keeps the protein it was *first* minimized from, which is the one
    its geometry can still be measured against (:func:`drift_from`)."""
    result = relaxed.done.result.to_json()
    for heavy in ("uid", "xyz"):
        result.pop(heavy, None)
    if record.minimized is not None:
        source = record.minimized.source
    minimized = Minimization(source, relaxed.settings.forcefield().to_json(),
                             relaxed.done.system.to_json(), result)  # fmt: skip
    return replace(record, protein=new, atoms=atoms_digest(relaxed.structure),
                   minimized=minimized)  # fmt: skip


def _contacts(before: Contact | None, after: Contact | None) -> str:
    """The closest contact's distance before and after, and the atoms it is between now."""
    was, now = (f"{c.distance:.2f}" if c is not None else "none" for c in (before, after))
    text = f"{was} → {now} Å" if after is not None else f"{was} → {now}"
    return f"{text}, {after.a} – {after.b}" if after is not None else text


def drift_from(
    ctx: ViewerContext, protein: str, record: PreparedRecord, s: Structure
) -> Row | None:
    """How far *s*'s held heavy atoms have come from the protein it was first minimized from,
    as a report row; None when that protein is no longer in the document, or is this one.

    A minimization holds the heavy atoms near where they start, so each run measures its own
    movement alone. This is the distance that has built up over all of them."""
    made_from = record.minimized.source if record.minimized is not None else ""
    asset = ctx.store.assets.get(made_from)
    if not made_from or made_from == protein or asset is None or asset.kind != KIND:
        return None
    before = store.as_structure(asset.payload)
    free = record.built_in(s) | record.new_in(s)
    held = (s.element != 1) & ~np.isin(s.uid, np.fromiter(free, dtype=np.int64, count=len(free)))
    found = before.indices(s.uid[held])
    shared = found >= 0
    if not shared.any():
        return None
    moved = np.linalg.norm(s.xyz()[held][shared] - before.xyz()[found[shared]], axis=1)
    return Row(f"Moved from {made_from}", f"{np.sqrt((moved**2).mean()):.2f} Å")


def report_of(
    new: str, relaxed: Relaxed, ph: float, *, again: bool = False, drift: Row | None = None
) -> PrepareReport:
    """What the minimization did, for the report panel: the energies, how far the deposited
    atoms moved, contacts, the force left, the residues that moved most (each a line that
    zooms to it), and what it was run with. With *again*, the protein was minimized before, so
    the movement is this run's alone and *drift* (when there is one) is the distance from the
    protein it was first minimized from."""
    s, result, settings = relaxed.structure, relaxed.done.result, relaxed.settings
    where = {s.residue_label(r): r for r in range(s.n_residues)}
    rows = [Row("Energy", f"{result.energy_before:,.0f} → "
                f"{result.energy_after:,.0f} kJ/mol")]  # fmt: skip
    rows += [Row("Minimized", text, True) for text in result.warnings(settings.rmsd_limit)]
    if relaxed.reread:
        rows.append(Row("Read from the hydrogens", ", ".join(relaxed.reread)))
    moved = f"{result.rmsd:.2f} Å"
    if result.rmsd_pocket is not None:
        moved += f", pocket {result.rmsd_pocket:.2f} Å"
    if result.rmsd_ligand is not None:
        moved += f", ligand {result.rmsd_ligand:.2f} Å"
    rows.append(Row("Moved this run" if again else "RMSD", moved))
    if drift is not None:
        rows.append(drift)
    rows.append(Row("Closest contact",
                    _contacts(result.contact_before, result.contact_after)))  # fmt: skip
    if result.max_force_atom:
        residue = result.max_force_atom.rsplit("/", 1)[0]
        rows.append(Row(residue, f"Max force {result.max_force:,.0f} kJ/mol/nm, "
                        f"{result.max_force_atom.rsplit('/', 1)[-1]}",
                        residue=where.get(residue, -1)))  # fmt: skip
    rows += [
        Row(label, f"Moved {distance:.2f} Å", residue=where.get(label, -1))
        for label, distance in result.moved_most
    ]
    ff = settings.forcefield()
    charges = sorted({model for _label, model, _q in result.charges if model})
    used = f"{ff.protein} + {ff.water} + {ff.small_molecule}, {ff.solvent}"
    if charges:
        used += f"; ligand charges {', '.join(charges)}"
    rows.append(Row("Force field", used))
    versions = dict(result.versions)
    run = f"{result.platform}, {sum(seconds for _n, seconds in result.seconds):.1f} s"
    if versions.get("openmm"):
        run += f", OpenMM {versions['openmm']}"
    rows.append(Row("Run", run))
    if relaxed.left_out:
        rows.append(Row(LEFT_OUT, relaxed.left_out))
    return PrepareReport(new, tuple(rows), ph=ph, net_charge=int(s.charge.sum()))


def failed_row(error: BaseException) -> Row:
    """The ⚠ line a preparation's report gets when its minimization could not be run."""
    text = str(error).splitlines()[0] if str(error) else type(error).__name__
    return Row("Minimized", f"Not minimized: {text}", True)


# -- Structure ▸ Minimize… -------------------------------------------------------------------------
def minimize_protein(ctx: ViewerContext, protein: str, settings: MinimizeSettings):
    """Minimize *protein* (prepared) in the background and add the result as a new protein,
    with its report. Returns the job, or None when it cannot run (:func:`problem`)."""
    from ..prepare.prepare_dialog import show_report

    if problem(ctx, protein, settings):
        return None
    workspace = macromolecule_workspace(ctx)
    record = workspace.prepared(protein)
    s = store.as_structure(ctx.store.assets[protein].payload)
    shown = workspace.session().display(protein)
    model = shown.model if shown is not None else 0
    if s.n_models > 1:
        s = s.with_coords(s.coords[model])
        model = 0
    worker = simulator()
    cache = ccd(ctx)
    remember(settings)

    left_out = parts.excluded(ctx.store.assets[protein].meta, s)

    def work(job) -> Relaxed:
        return relax(worker, s, record, settings, cache, model, job.report, job.cancel_token,
                     left_out)  # fmt: skip

    def done(relaxed: Relaxed) -> None:
        if protein not in ctx.store.assets:
            say(ctx, f"{protein} is no longer in this document")
            return
        again = record.minimized is not None
        if not workspace.session().edit(f"Minimize {protein}", {protein: relaxed.structure}):
            say(ctx, f"{protein} did not take the minimized coordinates")
            return  # nothing was written, so the record must not say it was
        kept = record_of(protein, protein, record, relaxed)
        workspace.set_prepared(kept)
        report = report_of(protein, relaxed, record.ph, again=again,
                           drift=drift_from(ctx, protein, kept, relaxed.structure))  # fmt: skip
        workspace.set_report(report)
        show_report(ctx, report)
        result = relaxed.done.result
        warned = f", {report.warnings} to check" if report.warnings else ""
        say(ctx, f"Minimized {protein}: heavy atoms moved {result.rmsd:.2f} Å{warned}")

    return ctx.run(f"Minimizing {protein}…", work, done)
