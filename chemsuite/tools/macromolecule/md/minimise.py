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
"""Minimisation in the workbench: a prepared protein relaxed in OpenMM's own interpreter
(:mod:`chemsuite.macromolecule.simulate`), kept as a **new protein** beside the one it was
made from.

- Structure ▸ Prepare… with Minimise ticked leaves the protein as it was and adds two:
  ``X-prep`` (prepared) and ``X-min`` (prepared, then minimised), in one undoable step.
- Structure ▸ Minimise… adds ``X-min`` for a protein already prepared.

Each copy names the protein it was made from (``derived_from`` in its meta), and the
workbench shows the copy in its place (:meth:`WorkbenchSession._swap_sources`). Each copy
keeps its own :class:`~chemsuite.macromolecule.workspace.prepared.PreparedRecord` and report.

A minimisation always starts from the *prepared* model. Its restraints and its RMSD are
measured from the coordinates passed in, so minimising a minimised model again would drift
away from the deposit. That is why a minimised protein cannot be prepared or minimised again.
"""

from __future__ import annotations

from collections.abc import Callable, Collection, Mapping
from dataclasses import dataclass, replace

import numpy as np

from chemsuite.app.shell.settings_hub import settings_hub
from chemsuite.core.assets import Asset, PutAsset
from chemsuite.core.jobs import CancelToken
from chemsuite.macromolecule.simulate import build, config, runner
from chemsuite.macromolecule.simulate.minimise import Done, minimise
from chemsuite.macromolecule.simulate.result import Contact
from chemsuite.macromolecule.simulate.spec import STAGES, MinimiseSettings, SpecError
from chemsuite.macromolecule.structure import parts, store
from chemsuite.macromolecule.structure.components import CcdCache
from chemsuite.macromolecule.structure.model import WATER, Structure
from chemsuite.macromolecule.workspace.prepared import Minimisation, PreparedRecord, atoms_digest
from chemsuite.macromolecule.workspace.reports import PrepareReport, Row
from chemsuite.macromolecule.workspace.session import DERIVED_FROM

from ..context import ViewerContext
from ..tool import KIND, ccd, macromolecule_workspace, say

#: an asset's meta key saying what made it, and its values
STAGE = "stage"
PREPARED, MINIMISED = "prepared", "minimised"
SUFFIX = {PREPARED: "-prep", MINIMISED: "-min"}
#: what stops a minimisation without it being a bug (said in the report, not a crash box)
FAILURES = (build.BuildError, runner.SimulateError, SpecError)

_last = MinimiseSettings()  # remembered for the session


def last_settings() -> MinimiseSettings:
    return _last


def remember(settings: MinimiseSettings) -> None:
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
    """What made *protein*: PREPARED, MINIMISED, or "" for one opened or fetched."""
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


def minimised_already(ctx: ViewerContext, protein: str) -> str:
    """The ⚠ for a protein that is minimised already ("" when it is not)."""
    record = macromolecule_workspace(ctx).prepared(protein)
    if stage_of(ctx, protein) != MINIMISED and (record is None or record.minimised is None):
        return ""
    asset = ctx.store.assets.get(protein)
    source = str(asset.meta.get(DERIVED_FROM, "")) if asset is not None else ""
    instead = f": minimize {source} instead" if source in ctx.store.assets else ""
    return f"{protein} is minimized already{instead}"


#: the report line naming the parts a calculation left out
LEFT_OUT = "Left out"


def has_waters(s: Structure) -> bool:
    return bool((s.atom_kind == WATER).any())


def problem(ctx: ViewerContext, protein: str, settings: MinimiseSettings) -> str:
    """Why Structure ▸ Minimise… cannot run on *protein*, or ``""``."""
    if why := ready():
        return why
    if why := minimised_already(ctx, protein):
        return why
    asset = ctx.store.assets.get(protein)
    if asset is None or asset.kind != KIND:
        return "There is no such protein"
    record = macromolecule_workspace(ctx).prepared(protein)
    if record is None:
        return f"Prepare {protein} first"
    s = store.as_structure(asset.payload)
    if not record.matches(s):
        return f"{protein} was edited after it was prepared: prepare it again"
    return settings.problem(has_waters(parts.included(s, parts.excluded(asset.meta, s))))


# -- the work ------------------------------------------------------------------------------------
@dataclass(frozen=True)
class Relaxed:
    """A minimisation done: the structure it gave (one model), and what it was."""

    structure: Structure
    done: Done
    settings: MinimiseSettings
    left_out: str = ""  # the parts left out, in words (:func:`.parts.describe`)


def relax(
    worker: runner.Simulator,
    s: Structure,
    record: PreparedRecord,
    settings: MinimiseSettings,
    ccd: CcdCache | None = None,
    model: int = 0,
    report: Callable[[int, int], None] | None = None,
    cancel: CancelToken | None = None,
    left_out: np.ndarray | None = None,
) -> Relaxed:
    """*s*'s *model* minimised as *record* says it was prepared (on a worker thread), less the
    atoms *left_out*, which keep their places. Raises one of :data:`FAILURES` with what
    stopped it."""
    whole = s
    if left_out is not None and left_out.any():
        s = parts.included(s, left_out)
    system = build.system_spec(s, record.states_on(s), ccd=ccd, cancel=cancel)
    names = [stage.name for stage in STAGES]

    def progress(stage: str, _iteration: int, _energy: float) -> None:
        if report is not None and stage in names:
            report(names.index(stage), len(names))

    done = minimise(worker, s, system, settings.forcefield(), settings.protocol(),
                    built=record.built_in(s), model=model, platform=settings.platform,
                    progress=progress, cancel=cancel)  # fmt: skip
    out = whole.with_coords(done.result.coordinates(whole, model))
    said = parts.describe(whole, left_out) if left_out is not None else ""
    return Relaxed(out, done, settings, said)


def record_of(new: str, source: str, record: PreparedRecord, relaxed: Relaxed) -> PreparedRecord:
    """The minimised protein's record: the preparation's (the same atoms), and how it was
    minimised. The coordinates are the protein's own, so the result keeps the numbers only."""
    result = relaxed.done.result.to_json()
    for heavy in ("uid", "xyz"):
        result.pop(heavy, None)
    minimised = Minimisation(source, relaxed.settings.forcefield().to_json(),
                             relaxed.done.system.to_json(), result)  # fmt: skip
    return replace(record, protein=new, atoms=atoms_digest(relaxed.structure),
                   minimised=minimised)  # fmt: skip


def _contacts(before: Contact | None, after: Contact | None) -> str:
    """The closest contact's distance before and after, and the atoms it is between now."""
    was, now = (f"{c.distance:.2f}" if c is not None else "none" for c in (before, after))
    text = f"{was} → {now} Å" if after is not None else f"{was} → {now}"
    return f"{text}, {after.a} – {after.b}" if after is not None else text


def report_of(new: str, relaxed: Relaxed, ph: float) -> PrepareReport:
    """What the minimisation did, for the report panel: the energies, how far the deposited
    atoms moved, contacts, the force left, the residues that moved most (each a line that
    zooms to it), and what it was run with."""
    s, result, settings = relaxed.structure, relaxed.done.result, relaxed.settings
    where = {s.residue_label(r): r for r in range(s.n_residues)}
    rows = [Row("Energy", f"{result.energy_before:,.0f} → "
                f"{result.energy_after:,.0f} kJ/mol")]  # fmt: skip
    rows += [Row("Minimized", text, True) for text in result.warnings(settings.rmsd_limit)]
    moved = f"{result.rmsd:.2f} Å"
    if result.rmsd_pocket is not None:
        moved += f", pocket {result.rmsd_pocket:.2f} Å"
    if result.rmsd_ligand is not None:
        moved += f", ligand {result.rmsd_ligand:.2f} Å"
    rows.append(Row("RMSD", moved))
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
    """The ⚠ line a preparation's report gets when its minimisation could not be run."""
    text = str(error).splitlines()[0] if str(error) else type(error).__name__
    return Row("Minimized", f"Not minimized: {text}", True)


# -- Structure ▸ Minimise… -------------------------------------------------------------------------
def minimise_protein(ctx: ViewerContext, protein: str, settings: MinimiseSettings):
    """Minimise *protein* (prepared) in the background and add the result as a new protein,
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
        new = copy_id(ctx, protein, MINIMISED)
        meta = ctx.store.assets[protein].meta
        ctx.edit(f"Minimize {protein}", [copy_op(new, protein, relaxed.structure, MINIMISED, meta)])
        workspace.set_prepared(record_of(new, protein, record, relaxed))
        report = report_of(new, relaxed, record.ph)
        workspace.set_report(report)
        show_report(ctx, report)
        result = relaxed.done.result
        warned = f", {report.warnings} to check" if report.warnings else ""
        say(ctx, f"Minimized {protein} as {new}: heavy atoms moved {result.rmsd:.2f} Å"
                         f"{warned}")  # fmt: skip

    return ctx.run(f"Minimizing {protein}…", work, done)
