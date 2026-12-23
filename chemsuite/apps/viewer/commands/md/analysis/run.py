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

"""Analyze in the Trajectory Analysis pane: a run's frames measured as its protein's measures
ask (MD_ANALYSIS_PLAN, T1; MD_PLAN, D4).

The run's frames are read as the player reads them (:mod:`..played`: mapped onto the structure,
fitted on its α-carbons; with its own waters when a Contacts measure counts water bridges and
the run kept its solvent), Skip First and Stride applied, and measured in the background:

- each RMSD, RMSF, distance, angle, dihedral and Contacts by
  :func:`chemsuite.apps.viewer.simulate.analysis.engine.analyze`;
- each Overview (D4's analysis of a ligand: its RMSD, interactions and pose clusters, and RMSF
  colors) by :func:`chemsuite.apps.viewer.simulate.frames_analysis.analyze_frames`.

What comes out is :mod:`.outputs`'s. Nothing is written into the protein: the frames stay beside
it, as when a run plays.

Several runs of one protein are measured together by :func:`analyze_runs` (T4b): each run's
frames are read with a share of the player's memory, every measure runs on each run apart, and
each PCA and cross-correlation once over every run's frames (:func:`engine.ensemble`); what
comes out is :mod:`.outputs_runs`'s.
"""

from __future__ import annotations

import numpy as np

from chemsuite.apps.viewer.ligands import molecules
from chemsuite.apps.viewer.simulate import frames_analysis as fa
from chemsuite.apps.viewer.simulate import trajectory
from chemsuite.apps.viewer.simulate.analysis import engine
from chemsuite.apps.viewer.simulate.analysis.engine import MeasureError, Resolved
from chemsuite.apps.viewer.structure import store
from chemsuite.apps.viewer.structure.model import WATER, Structure
from chemsuite.apps.viewer.workspace.md_measures import ALL_KINDS, CONTACTS, OVERVIEW, Measure
from chemsuite.apps.viewer.workspace.session import SELECTION
from chemsuite.bridge.columns import FRAME_COLUMN, LIGAND_COLUMN, RUN_COLUMN
from chemsuite.core.wording import plural
from chemsuite.ui.shell.jobs import Job

from ...context import ViewerContext
from ...rows import ligand_rows
from ...structures import ccd
from ...window import macromolecule_workspace, say
from .. import played
from ..played import PlayError
from . import outputs, outputs_runs

#: columns a cluster row carries beside a ligand row's own (and RUN_COLUMN, FRAME_COLUMN)
#: named apart from the Cluster tool's own "Cluster" column, which a compound table may hold
CLUSTER_COLUMN, SIZE_COLUMN, SHARE_COLUMN = "MD Cluster", "MD Cluster Size", "MD Share (%)"
#: the fewest heavy atoms a ligand is measured with (the gate's rule)
LIGAND_ATOMS = engine.LIGAND_ATOMS


def ligand_choices(s: Structure) -> list[tuple[int, str]]:
    """The ligands a run's analysis can follow: residue and label."""
    out = []
    for residue in molecules.row_residues(s):
        heavy = int(((s.residue_of == residue) & (s.element != 1)).sum())
        if heavy >= LIGAND_ATOMS:
            out.append((int(residue), s.residue_label(int(residue))))
    return out


def ligand_of(s: Structure, measure: Measure) -> int:
    """The residue an Overview follows: the ligand it names, else the first one (-1: none)."""
    choices = ligand_choices(s)
    named = [r for r, label in choices if label == measure.get("ligand")]
    return named[0] if named else (choices[0][0] if choices else -1)


# -- the run and its structure -------------------------------------------------------------------
def structure_of(ctx: ViewerContext, protein: str) -> tuple[Structure, int] | None:
    """*protein*'s structure, the one shown where there is one (unpacking a reopened document's
    bytes makes a new object, which "edited meanwhile" would take for an edit), and its model."""
    asset = ctx.store.assets.get(protein)
    if asset is None:
        return None
    shown = macromolecule_workspace(ctx).session().display(protein)
    if shown is not None:
        return shown.structure, shown.model
    return store.as_structure(asset.payload), 0


def named_masks(ctx: ViewerContext, protein: str, s: Structure) -> dict[str, np.ndarray]:
    """The session's named selections (and ``$selection``, what is selected now) as masks of
    *s*, for measures whose text names them."""
    session = macromolecule_workspace(ctx).session()
    out = {}
    for name, by_protein in session.named.items():
        mask = np.zeros(s.n_atoms, bool)
        index = s.indices(np.asarray(by_protein.get(protein, []), np.int64))
        mask[index[index >= 0]] = True
        out[name] = mask
    shown = session.display(protein)
    selected = shown.selected if shown is not None and shown.structure is s else None
    out[SELECTION] = selected.copy() if selected is not None else np.zeros(s.n_atoms, bool)
    return out


def resolved(
    ctx: ViewerContext, protein: str, s: Structure, active: np.ndarray, model: int = 0
) -> list[Resolved]:
    """*protein*'s measures read on *s*. Raises :exc:`MeasureError`."""
    named = named_masks(ctx, protein, s)
    measures = macromolecule_workspace(ctx).md_measures.of(protein)
    return [engine.resolve(s, m, active, named, model) for m in measures]


def wants_water(ctx: ViewerContext, record) -> bool:
    """Whether the run's own waters are read: a Contacts measure counts water bridges, or a
    selection is read on every frame (it may hold waters), and the run's frames hold its
    solvent."""
    measures = macromolecule_workspace(ctx).md_measures.of(record.protein)
    counting = any(
        m.kind == CONTACTS and (m.get("kinds") == ALL_KINDS or "water" in m.get("kinds").split(","))
        for m in measures
    )
    return (counting or needs_water(ctx, record.protein)) and played.whole_box(record)


def needs_water(ctx: ViewerContext, protein: str) -> bool:
    """Whether a measure of *protein* reads a selection on every frame: its run's water is read
    even when that means fewer frames, since a count of waters without them would be wrong,
    where a water bridge only goes through the structure's own waters instead."""
    return any(a.dynamic for m in macromolecule_workspace(ctx).md_measures.of(protein)
               for a in m.atoms)  # fmt: skip


def oxygens(solvent: Structure) -> np.ndarray:
    """The water oxygens of a run's solvent (indices into it)."""
    kind = solvent.res_kind[solvent.residue_of]
    return np.flatnonzero((kind == WATER) & (solvent.element == 8))


def written(record) -> int:
    """How many frames of the run are on disk."""
    try:
        return trajectory.count_frames(record.trajectory)
    except (OSError, ValueError):
        return 0


def skip_frames(skip_ns: float, frame_ps: float) -> int:
    """How many frames *skip_ns* of production leaves out, frames *frame_ps* apart."""
    return int(round(skip_ns * 1000.0 / frame_ps)) if frame_ps > 0 else 0


def skipped(record, skip_ns: float) -> int:
    """How many of the run's frames on disk *skip_ns* leaves out."""
    try:
        interval = trajectory.read_header(record.trajectory).interval_ps
    except (OSError, ValueError):
        return 0
    return skip_frames(skip_ns, interval)


def problem(ctx: ViewerContext, key: str, skip_ns: float = 0.0, stride: int = 1) -> str:
    """Why the run *key* cannot be analyzed so, or ""."""
    record = macromolecule_workspace(ctx).md_runs.get(key)
    if record is None:
        return "Choose a run"
    if record.protein not in ctx.store.assets:
        return f"{record.protein} is not in this document"
    if not played.can_play(ctx, key):
        return "This run has no frames on this machine"
    if not macromolecule_workspace(ctx).md_measures.of(record.protein):
        return "Add something to measure"
    if skip_ns > 0 and skipped(record, skip_ns) >= written(record):
        return "Skip First leaves no frame to analyze"
    found = structure_of(ctx, record.protein)
    if found is None:
        return f"{record.protein} is not in this document"
    s, model = found
    try:
        resolved(ctx, record.protein, s, s.active(), model)
    except MeasureError as err:
        return str(err)
    return ""


def run_label(record) -> str:
    """How a run is named in the pane and the tables: ``1ATP · 2026-12-09 17:05``."""
    started = record.started[:16].replace("T", " ")
    return f"{record.protein} · {started}" if started else record.protein


def problem_runs(ctx: ViewerContext, keys, skip_ns: float = 0.0, stride: int = 1) -> str:
    """Why the runs *keys* cannot be analyzed together so, or ""."""
    if not keys:
        return "Tick a run to measure"
    runs = macromolecule_workspace(ctx).md_runs
    if len({record.protein for key in keys if (record := runs.get(key)) is not None}) > 1:
        return "The runs ticked are of different proteins"
    for key in keys:
        found = problem(ctx, key, skip_ns, stride)
        if found:
            record = runs.get(key)
            return found if len(keys) == 1 or record is None else f"{run_label(record)}: {found}"
    return ""


# -- analyzing -----------------------------------------------------------------------------------
def analyze_run(ctx: ViewerContext, key: str, skip_ns: float = 0.0, stride: int = 1) -> Job | None:
    """Measure the run *key* in the background as its protein's measures ask."""
    if problem(ctx, key, skip_ns, stride):
        return None
    workspace = macromolecule_workspace(ctx)
    record = workspace.md_runs.get(key)
    session = workspace.session()
    shown = session.display(record.protein)
    s, model = structure_of(ctx, record.protein)
    active = shown.included.copy() if shown is not None and shown.structure is s else s.active()
    notes: list[str] = []
    try:
        made = played.reader(record, s, model)
        if wants_water(ctx, record):
            wet = played.reader(record, s, model, solvent=True)
            if wet.stride == made.stride or needs_water(ctx, record.protein):
                if wet.stride != made.stride:
                    notes.append(f"one frame in {wet.stride} was read, so that the run's "
                                 "water fits in memory for the selections read on every "
                                 "frame")  # fmt: skip
                made = wet
            else:  # the run's water would cost frames: every measure would see fewer
                notes.append(
                    "the run's water would not fit in memory with every frame, so water "
                    "bridges went through the structure's own waters only"
                )
    except PlayError as err:
        say(ctx, str(err))
        return None
    ran = np.zeros(s.n_atoms, bool)  # atoms the run lacked stand still in every frame
    ran[made.into] = True
    active = active & ran
    try:
        measures = resolved(ctx, record.protein, s, active, model)
    except MeasureError as err:
        say(ctx, str(err))
        return None
    overviews = [(m.measure, ligand_of(s, m.measure)) for m in measures
                 if m.measure.kind == OVERVIEW]  # fmt: skip
    reference = s.xyz(model)
    stride = max(int(stride), 1)
    cache = ccd(ctx)

    def work(job: Job):
        chunk = made.more_chunk()
        frames = chunk.positions
        skip = skip_frames(skip_ns, made.frame_ps)
        if skip >= len(frames):
            raise ValueError("Skip First leaves no frame to analyze")
        picked = frames[skip::stride]
        water = None
        if made.solvent is not None and chunk.water is not None:
            water = chunk.water[skip::stride][:, oxygens(made.solvent.structure)]
        results = engine.analyze(
            s, picked, made.frame_ps, measures, reference=reference, active=active,
            water=water, first=skip, stride=stride,
            progress=job.report, cancel=job.cancel_token,
        )  # fmt: skip
        overviewed = []
        for measure, ligand in overviews:
            found = fa.analyze_frames(
                s, picked, made.frame_ps, ligand=ligand, active=active, first=skip,
                stride=stride, cutoff=float(measure.get("cutoff")), progress=job.report,
                cancel=job.cancel_token,
            )  # fmt: skip
            rows = {}
            if measure.get("clusters"):
                rows = cluster_rows(s, frames, found, ligand, record.protein, key, cache, job)
            overviewed.append((measure, found, rows))
        return results, overviewed

    def done(found) -> None:
        results, overviewed = found
        n = results.n_frames
        said = [f"Analyzed {plural(n, 'frame')} of {record.protein}"]
        now = session.display(record.protein)
        fresh = now is not None and now.structure is s  # edited meanwhile: its residues moved
        said.extend(outputs.show(ctx, record, results, overviewed, fresh=fresh))
        said.extend(notes)
        say(ctx, "; ".join(said))
        from .pane import refresh  # the pane imports this module

        refresh(ctx)
        ctx.with_table(lambda: outputs.open_tables(ctx, record, results, overviewed, fresh=fresh))

    return ctx.run(f"Analyzing the run of {record.protein}…", work, done)


def cluster_rows(s, frames, result, ligand, protein, key, cache, job) -> dict[str, list]:
    """A ligand row per cluster, largest first: its representative pose, the run and frame."""
    out: dict[str, list] = {}
    if ligand < 0:
        return out
    for cluster in result.clusters:
        index = result.frame_index(cluster.center)
        rows = ligand_rows(s.with_coords(frames[index]), protein, [ligand], ccd=cache,
                           cancel=job.cancel_token)  # fmt: skip
        if not rows[LIGAND_COLUMN]:
            continue
        rows.update({
            RUN_COLUMN: [key],
            FRAME_COLUMN: [str(result.frame_number(cluster.center))],
            CLUSTER_COLUMN: [str(cluster.number)],
            SIZE_COLUMN: [str(cluster.size)],
            SHARE_COLUMN: [f"{100.0 * cluster.share:.1f}"],
        })  # fmt: skip
        for name, values in rows.items():
            out.setdefault(name, []).extend(values)
    return out


def _readers(ctx: ViewerContext, records, s: Structure, model: int, notes: list[str]):
    """A reader per run, sharing the player's memory; with each run's water when it is wanted
    and fits. Raises :class:`PlayError`."""
    share = played.MEMORY // len(records)
    out = []
    for record in records:
        made = played.reader(record, s, model, memory=share)
        if wants_water(ctx, record):
            wet = played.reader(record, s, model, solvent=True, memory=share)
            if wet.stride == made.stride or needs_water(ctx, record.protein):
                made = wet
            elif not notes:
                notes.append("the runs' water would not fit in memory with every frame, so "
                             "water bridges went through the structure's own waters "
                             "only")  # fmt: skip
        out.append(made)
    if any(made.stride > 1 for made in out):
        notes.append("every n-th frame was read so that the runs fit in memory together (" +
                     ", ".join(f"every {made.stride}" for made in out) + ")")  # fmt: skip
    return out


def analyze_runs(ctx: ViewerContext, keys, skip_ns: float = 0.0, stride: int = 1) -> Job | None:
    """Measure the runs *keys* of one protein together in the background; one run alone is
    :func:`analyze_run`."""
    keys = list(keys)
    if len(keys) == 1:
        return analyze_run(ctx, keys[0], skip_ns, stride)
    if problem_runs(ctx, keys, skip_ns, stride):
        return None
    workspace = macromolecule_workspace(ctx)
    records = [workspace.md_runs.get(key) for key in keys]
    protein = records[0].protein
    session = workspace.session()
    shown = session.display(protein)
    s, model = structure_of(ctx, protein)
    active = shown.included.copy() if shown is not None and shown.structure is s else s.active()
    notes: list[str] = []
    try:
        readers = _readers(ctx, records, s, model, notes)
    except PlayError as err:
        say(ctx, str(err))
        return None
    for made in readers:  # atoms a run lacked stand still in its frames: left out of all
        ran = np.zeros(s.n_atoms, bool)
        ran[made.into] = True
        active &= ran
    try:
        measures = resolved(ctx, protein, s, active, model)
    except MeasureError as err:
        say(ctx, str(err))
        return None
    overviews = [(m.measure, ligand_of(s, m.measure)) for m in measures
                 if m.measure.kind == OVERVIEW]  # fmt: skip
    reference = s.xyz(model)
    stride = max(int(stride), 1)
    cache = ccd(ctx)
    n = len(records)

    def work(job: Job):
        each, picked_all = [], []
        for r, (record, made) in enumerate(zip(records, readers, strict=True)):
            chunk = made.more_chunk()
            frames = chunk.positions
            skip = skip_frames(skip_ns, made.frame_ps)
            if skip >= len(frames):
                raise ValueError(f"Skip First leaves no frame of {run_label(record)} to analyze")
            picked = frames[skip::stride]
            water = None
            if made.solvent is not None and chunk.water is not None:
                water = chunk.water[skip::stride][:, oxygens(made.solvent.structure)]

            def progress(done, total, r=r):
                job.report(r * total + done, (n + 1) * total)

            results = engine.analyze(
                s, picked, made.frame_ps, measures, reference=reference, active=active,
                water=water, first=skip, stride=stride, progress=progress,
                cancel=job.cancel_token, joint=False,
            )  # fmt: skip
            overviewed = []
            for measure, ligand in overviews:
                found = fa.analyze_frames(
                    s, picked, made.frame_ps, ligand=ligand, active=active, first=skip,
                    stride=stride, cutoff=float(measure.get("cutoff")),
                    cancel=job.cancel_token,
                )  # fmt: skip
                rows = {}
                if measure.get("clusters"):
                    rows = cluster_rows(s, frames, found, ligand, protein, record.key, cache, job)
                overviewed.append((measure, found, rows))
            each.append((results, overviewed))
            picked_all.append(picked)

        def joint_progress(done, total):
            job.report(n * total + done, (n + 1) * total)

        components, correlations = engine.ensemble(s, picked_all, measures, joint_progress,
                                                   job.cancel_token)  # fmt: skip
        each = [(engine.with_scores(results, components, r), items)
                for r, (results, items) in enumerate(each)]  # fmt: skip
        return each, (components, correlations)

    def done(found) -> None:
        each, (components, correlations) = found
        frames = sum(results.n_frames for results, _o in each)
        said = [f"Analyzed {plural(frames, 'frame')} of {n} runs of {protein}"]
        now = session.display(protein)
        fresh = now is not None and now.structure is s
        said.extend(outputs_runs.show(ctx, records, each, components, fresh=fresh))
        said.extend(notes)
        say(ctx, "; ".join(said))
        from .pane import refresh  # the pane imports this module

        refresh(ctx)
        labels = [run_label(r) for r in records]
        ctx.with_table(lambda: outputs_runs.open_tables(
            ctx, records, labels, each, components, correlations, fresh=fresh))  # fmt: skip

    return ctx.run(f"Analyzing {n} runs of {protein}…", work, done)
