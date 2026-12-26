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
"""Docking from the table's ligands into the viewer's Poses panel: Simulation ▸ Dock… and
Rescore Poses….

The docking itself is :mod:`chemsuite.apps.viewer.dock` (Qt-free, table-free). This module is the
bridge: it reads the ligands out of a structure column, gives each one 3D coordinates if the
column holds none, runs the receptor and the ligands past AutoDock Vina in a background job,
and keeps the poses with the protein (:mod:`chemsuite.apps.viewer.workspace.poses`), shown in the
**Poses** panel beside the pocket they were docked into.

Poses reach the table when the chemist asks (:func:`poses_to_table`, the panel's Copy to
Table): each becomes a row linked to its protein, so it follows into its pocket like any
ligand row and plots, filters and SAR work on it as on anything else.

Canceling keeps the ligands that finished: the engine raises ``Canceled(partial)`` and the
dialogs pass ``keep_partial=True`` (docking is per-row work).
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from concurrent.futures import Executor
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np
from rdkit import Chem

from chemsuite.apps.viewer.dock import control as control_tools
from chemsuite.apps.viewer.dock import export, gnina, gnina_config, pdbqt, run, vina
from chemsuite.apps.viewer.dock.box import Box
from chemsuite.apps.viewer.ligands import poses as pose_tools
from chemsuite.apps.viewer.structure.model import Structure
from chemsuite.apps.viewer.workspace.poses import (
    AFFINITY_SCORE,
    CNN_AFFINITY,
    CNN_SCORE,
    DOCKED,
    GNINA,
    RESCORED,
    DockedPoses,
    Pose,
)
from chemsuite.bridge.columns import LIGAND_COLUMN, PROTEIN_COLUMN
from chemsuite.bridge.protocols import Cell
from chemsuite.chem.conformers import defaults
from chemsuite.chem.conformers.etkdg import ConformerSettings, generate, generate_conformers
from chemsuite.chem.io.load import read_named_structures
from chemsuite.core.jobs import Canceled, CancelToken, check
from chemsuite.core.mols import mol_from_blob, mol_from_text, mol_to_blob, named_structures
from chemsuite.core.wording import plural

from ..context import ViewerContext

POSE_COLUMN = "Pose"
AFFINITY_COLUMN = f"{AFFINITY_SCORE} (kcal/mol)"
RMSD_LB_COLUMN = "RMSD l.b."
RMSD_UB_COLUMN = "RMSD u.b."
PARENT_COLUMN = "Docked From"
#: gnina's two numbers, written only for a run whose poses carry them (:func:`pose_rows`)
CNN_SCORE_COLUMN, CNN_AFFINITY_COLUMN = CNN_SCORE, CNN_AFFINITY
#: the columns docking writes, in the order they are added
POSE_COLUMNS = (
    PROTEIN_COLUMN,
    LIGAND_COLUMN,
    POSE_COLUMN,
    AFFINITY_COLUMN,
    RMSD_LB_COLUMN,
    RMSD_UB_COLUMN,
    PARENT_COLUMN,
)
HYDROGEN = 1

#: where a run's ligands come from
TABLE, TEXT, FILE = "table", "text", "file"


@dataclass(frozen=True)
class Control:
    """The protein's own ligand, redocked alongside the run to check its settings.

    *mol* is the ligand in its crystal pose; the run docks a copy of it and measures how far
    the best pose landed from where it started (:mod:`chemsuite.apps.viewer.dock.control`).
    """

    label: str  # the residue, as ``A/ATP 355``
    mol: Chem.Mol

    @property
    def name(self) -> str:
        """What the control's poses are called, so they stand out among the run's ligands."""
        return f"{self.label} (control)"


@dataclass(frozen=True)
class LigandSource:
    """Where a run's ligands come from: the table's rows, pasted text, or a file.

    The table's rows are read through the document; the other two never become rows, so their
    poses carry the name the text or the file gave them and nothing else.
    """

    kind: str = TABLE
    column: str = ""  # TABLE: the structure column
    oids: np.ndarray = field(default_factory=lambda: np.empty(0, dtype=np.int64))
    text: str = ""  # TEXT: the pasted block, one structure a line
    path: str = ""  # FILE: the molecule file to read

    def rows(self) -> bool:
        return self.kind == TABLE


def ligand_reader(
    ctx: ViewerContext, source: LigandSource
) -> Callable[[CancelToken | None], list[tuple[str, Chem.Mol | None]]]:
    """A callable the job uses to read *source*'s molecules, each with its name.

    Everything the document has to answer is asked here, on the window's thread; only the work
    the reading costs — parsing a cell, a pasted line, a whole file — is left to the job.
    """
    if source.rows():
        cells = ctx.bridge.ligands(source.column, source.oids)
        return lambda _cancel: [(name, ligand_mol(cell)) for name, cell in cells]
    if source.kind == TEXT:
        text = source.text
        return lambda _cancel: named_structures(text)
    path = source.path
    return lambda cancel: _file_mols(path, cancel)


def named_mols(
    ctx: ViewerContext, source: LigandSource, cancel: CancelToken | None = None
) -> list[tuple[str, Chem.Mol | None]]:
    """``(name, molecule)`` for everything *source* holds, in its own order, read now.

    A molecule is ``None`` where the cell was blank, the line did not parse or the record could
    not be read: :func:`_dock_job` counts those as skipped rather than docking them.
    """
    return ligand_reader(ctx, source)(cancel)


def _file_mols(path: str, cancel: CancelToken | None) -> list[tuple[str, Chem.Mol | None]]:
    """Every molecule of a molecule file, named by the file's own titles.

    Any format chemsuite opens will do (:func:`chemsuite.chem.io.load.read_named_structures`). A
    text format's cells arrive unparsed, which :func:`ligand_mol` reads as the text it is given.
    """
    stem = Path(path).stem
    found = read_named_structures(path, cancel=cancel)
    return [(name or f"{stem} {n}", ligand_mol(cell)) for n, (name, cell) in enumerate(found, 1)]


def has_hydrogens(s: Structure) -> bool:
    """Has this protein been prepared? Vina types its atoms by the hydrogens on them."""
    return bool((s.element == HYDROGEN).any())


def ligand_mol(cell: Cell) -> Chem.Mol | None:
    """The molecule of a structure cell (None for a blank or unreadable one)."""
    if isinstance(cell, bytes):
        return mol_from_blob(cell) if cell else None
    return mol_from_text(cell) if isinstance(cell, str) else None


def conformer_settings(conformers: int) -> ConformerSettings:
    """How *conformers* conformers are made for a ligand that holds none: Generate Conformers'
    own defaults (`chem/conformers/defaults.py`), so docking and the Conformers tool cannot drift
    apart — CONFORGE where cdpkit is installed, ETKDG otherwise, no energy window."""
    return defaults.default_settings(max(1, int(conformers)))


def dockable(mol: Chem.Mol | None, settings: ConformerSettings, cap: int = 0) -> list[Chem.Mol]:
    """What of *mol* is docked: one molecule a conformer, empty when there is nothing to dock.

    A molecule that already holds 3D coordinates is docked as it stands (a pose, a structure
    column's 3D cell, an SD record, the Conformers tool's work), at most *cap* of its
    conformers — the lowest-energy first, as the generator ordered them — or every one of them
    where *cap* is 0. One that holds none — a SMILES, a flat drawing, a 2D file — is given
    *settings*' conformers by chemsuite's own generator first, rather than handed to Vina flat:
    Vina searches the rotatable bonds but it does not build a 3D structure.

    *cap* is what keeps a run's cost in proportion to its ligands. Every conformer sent is a
    whole Vina search, and Vina turns the rotatable bonds itself, so an ensemble's conformers
    mostly search the same torsions again: docking a 35-conformer ligand took 35 times as long
    as docking it once for a result :func:`_merged` then narrowed to the poses asked for.
    """
    if mol is None:
        return []
    made = single_conformers(mol)
    if made:
        return made[:cap] if cap else made
    if not settings.count:
        return []
    return single_conformers(generate(mol, settings).mol)


#: Below this many ligands the conformers are built in the job's own thread: starting the
#: worker processes costs more than it saves.
POOL_MIN_LIGANDS = 8


def dockable_many(
    mols: Sequence[Chem.Mol | None],
    settings: ConformerSettings,
    cap: int = 0,
    *,
    executor: Executor | None = None,
    progress: Callable[[int, int], None] | None = None,
    cancel: CancelToken | None = None,
) -> list[list[Chem.Mol]]:
    """What of each molecule of *mols* is docked, in order: a list of one-conformer molecules
    for each, empty where there is nothing to dock.

    :func:`dockable`'s policy for a whole run at once — a molecule that already holds 3D
    coordinates is taken as it stands, at most *cap* of its conformers, and the rest are given
    *settings*' conformers — but the generating is done together, in *executor*'s worker
    processes, and it reports progress and stops on *cancel*.

    The processes are why this exists. CONFORGE and ETKDG are long C calls that hold the GIL,
    which the GUI thread needs too, so building a run's conformers one molecule at a time in
    the job's own thread froze the window (see
    :meth:`~..context.ViewerContext.workers_for`).

    Raises :class:`~chemsuite.core.jobs.Canceled` with no partial result: a cancel here comes
    before anything has been docked, so there is nothing yet worth keeping.
    """
    out: list[list[Chem.Mol]] = [[] for _ in mols]
    needed: list[int] = []
    cells: list[bytes] = []
    for i, mol in enumerate(mols):
        check(cancel)
        if mol is None:
            continue
        held = single_conformers(mol)
        if held:
            out[i] = held[:cap] if cap else held
        elif settings.count:
            needed.append(i)
            cells.append(mol_to_blob(mol))
    if not cells:
        return out
    try:
        batch = generate_conformers(cells, settings, executor=executor, progress=progress,
                                    cancel=cancel)  # fmt: skip
    except Canceled:
        raise Canceled() from None
    for k, blob in enumerate(batch.blobs):
        if blob:
            out[needed[k]] = single_conformers(mol_from_blob(blob))
    return out


def docked_poses(
    protein: str,
    results: Sequence[run.Docked],
    names: Sequence[str],
    *,
    rescore: bool = False,
    skipped: int = 0,
    scoring: str = "",
    flexible: Sequence[str] = (),
    control: str = "",
    control_rmsd: float = -1.0,
) -> DockedPoses:
    """What a run produced, in the form the document keeps."""
    poses = [
        Pose(
            names[docked.index] if docked.index < len(names) else "",
            pose.rank,
            pose.affinity,
            pose.rmsd_lb,
            pose.rmsd_ub,
            Chem.MolToMolBlock(pose.mol),
            pose.sidechains,
            cnn_score=pose.cnn_score,
            cnn_affinity=pose.cnn_affinity,
        )
        for docked in results
        for pose in docked.poses
    ]
    failed = sum(1 for d in results if d.error)
    kind = RESCORED if rescore else DOCKED
    return DockedPoses(
        protein,
        tuple(poses),
        kind,
        failed,
        skipped,
        scoring,
        flexible=tuple(flexible),
        control=control,
        control_rmsd=control_rmsd,
    )


def scoring_name(options: run.Settings) -> str:
    """What a run with these options was scored by, as the document saves it: Vina's own
    function (``vina``, ``vinardo``), or :data:`~...workspace.poses.GNINA` for either engine
    run of gnina, whose affinity is its ``minimizedAffinity``."""
    return GNINA if isinstance(options, gnina.Options) else options.scoring


def gnina_program(options: run.Settings) -> tuple[gnina.Program | None, str]:
    """The gnina these options need and why it cannot run: ``(None, "")`` for Vina's own.

    Read where the job is started, not inside it: Settings ▸ External is the window's to
    answer. The problem is carried rather than raised so the job reports it as its own failure;
    the dialogs do not offer the engine until it is set up, so it is the guard behind them and
    not a line a chemist usually sees.
    """
    if not isinstance(options, gnina.Options):
        return None, ""
    from chemsuite.ui.shell.settings_hub import settings_hub

    settings = settings_hub().settings
    return gnina_config.program(settings), gnina_config.ready_problem(settings)


def score_column(score: str = AFFINITY_SCORE) -> str:
    """The table column a run scored as *score* (``DockedPoses.score_name``) writes its number
    in: an MM/GBSA ΔE never shares a column with an affinity, since the two are not the same
    quantity and a chemist sorting on one must not be sorting on both."""
    return f"{score} (kcal/mol)"


def pose_rows(
    protein: str, poses: Sequence[Pose], score: str = AFFINITY_SCORE
) -> dict[str, list[str]]:
    """Every pose as a row: the protein it is in, the pose, and its scores.

    Gnina's two network numbers are two more columns, written only where some pose carries
    them: a Vina run has no network behind it and writes the columns it always did.
    """
    affinity = score_column(score)
    cnn = any(pose.cnn_score is not None or pose.cnn_affinity is not None for pose in poses)
    rows: dict[str, list[str]] = {}
    for name in POSE_COLUMNS:
        rows[affinity if name == AFFINITY_COLUMN else name] = []
        if cnn and name == AFFINITY_COLUMN:  # the network's numbers sit beside the affinity
            rows[CNN_SCORE_COLUMN] = []
            rows[CNN_AFFINITY_COLUMN] = []
    for pose in poses:
        rows[PROTEIN_COLUMN].append(protein)
        rows[LIGAND_COLUMN].append(pose.molblock)
        rows[POSE_COLUMN].append(str(pose.rank))
        rows[affinity].append(f"{pose.affinity:.2f}")
        if cnn:  # a pose of the run that has neither keeps an empty cell
            rows[CNN_SCORE_COLUMN].append(_cnn_text(pose.cnn_score, 3))
            rows[CNN_AFFINITY_COLUMN].append(_cnn_text(pose.cnn_affinity, 2))
        rows[RMSD_LB_COLUMN].append(f"{pose.rmsd_lb:.2f}")
        rows[RMSD_UB_COLUMN].append(f"{pose.rmsd_ub:.2f}")
        rows[PARENT_COLUMN].append(pose.ligand)
    return rows


def _cnn_text(value: float | None, decimals: int) -> str:
    """One of gnina's numbers as a cell; "" for a pose that has none, never 0."""
    return "" if value is None else f"{value:.{decimals}f}"


def poses_to_table(
    ctx: ViewerContext, protein: str, poses: Sequence[Pose], score: str = AFFINITY_SCORE
) -> int:
    """Copy *poses* into the table, one row each. Returns how many were copied."""
    from ..window import say_rows

    if not poses:
        return 0
    rows = pose_rows(protein, poses, score)
    ctx.bridge.add_rows(rows, f"Copy {plural(len(poses), 'pose')} of {protein}",
                        structures=(LIGAND_COLUMN,))  # fmt: skip
    say_rows(ctx, f"{plural(len(poses), 'pose')} copied to the table")
    return len(poses)


def single_conformers(mol: Chem.Mol | None) -> list[Chem.Mol]:
    """*mol*'s 3D conformers, one molecule each (empty when it has none, or is None)."""
    posed = pose_tools.pose_of(mol)
    if posed is None:
        return []
    out = []
    for conformer in posed.GetConformers():
        if not conformer.Is3D():
            continue
        one = Chem.Mol(posed)
        one.RemoveAllConformers()
        one.AddConformer(Chem.Conformer(conformer), assignId=True)
        out.append(one)
    return out


def ligand_inputs(
    mols: Sequence[Chem.Mol | None],
    names: Sequence[str],
    oids: np.ndarray,
    conformers: int,
    *,
    executor: Executor | None = None,
    progress: Callable[[int, int], None] | None = None,
    cancel: CancelToken | None = None,
) -> tuple[list[export.LigandInput], int]:
    """The ligand files a save should write, and how many rows had no structure.

    A row sends at most *conformers* of what it carries — the Conformers tool's work, or a
    pose; a row with none, or with a flat drawing, gets *conformers* made for it, on Generate
    Conformers' own defaults (`chem/conformers/defaults.py`: CONFORGE where cdpkit is installed, no
    energy window). Vina searches the rotatable bonds itself, so more than one is worth sending
    only where the geometry it holds fixed differs — the pucker of a saturated ring. A run
    inside chemsuite sends the same thing (:func:`dockable`).
    """
    settings = conformer_settings(conformers)
    built = dockable_many(mols, settings, max(1, int(conformers)), executor=executor,
                          progress=progress, cancel=cancel)  # fmt: skip
    out: list[export.LigandInput] = []
    skipped = 0
    for i, made in enumerate(built):
        name = names[i] if i < len(names) else ""
        row = int(oids[i]) if i < len(oids) else -1
        if not made:
            skipped += 1
            continue
        for k, one in enumerate(made, 1):
            out.append(export.LigandInput(one, name, row, k, len(made)))
    return out, skipped


def save_input(
    ctx: ViewerContext,
    protein: str,
    structure: Structure | None,
    source: LigandSource,
    box: Box,
    options: vina.Options,
    folder: str,
    *,
    receptor: bool = True,
    ligands: bool = True,
    conformers: int = 1,
    flexres: Sequence[int] = (),
    control: Control | None = None,
):
    """Write this docking run into *folder* to run at the command line, as a job.

    *receptor* and *ligands* say how much is written: the config alone (the search box and the
    conditions), the receptor beside it, or the ligands too with the manifest and the run
    scripts (:mod:`chemsuite.apps.viewer.dock.export`). A *control* is written as one more
    ligand, so the saved run checks itself as the one inside chemsuite does.
    """
    read = ligand_reader(ctx, source) if ligands else None
    oids = source.oids if source.rows() else np.empty(0, dtype=np.int64)

    def work(job):
        receptor_pdbqt = None
        dropped: tuple[str, ...] = ()
        flex_pdbqt = ""
        if receptor and structure is not None:
            made = pdbqt.receptor(structure, flexres=flexres)
            receptor_pdbqt, dropped, flex_pdbqt = made.pdbqt, made.dropped, made.flexible
        inputs, skipped = ([], 0)
        if read is not None:
            got = read(job.cancel_token)
            if control is not None:
                got = [*got, (control.name, Chem.Mol(control.mol))]
            mols = [mol for _name, mol in got]
            labels = [name for name, _mol in got]
            inputs, skipped = ligand_inputs(
                mols,
                labels,
                oids,
                conformers,
                executor=ctx.workers_for(len(mols), POOL_MIN_LIGANDS),
                progress=job.report,
                cancel=job.cancel_token,
            )
        saved = export.save(folder, box, options, receptor_pdbqt, inputs, flex_pdbqt,
                            cancel=job.cancel_token, progress=job.report)  # fmt: skip
        return saved, skipped, dropped

    def done(result) -> None:
        from ..window import say

        if result is None:
            return
        saved, skipped, dropped = result
        if saved.ligands and saved.rows:
            message = (f"{plural(saved.ligands, 'ligand file')} from "
                       f"{plural(saved.rows, 'row')} saved to {saved.folder}")  # fmt: skip
        elif saved.ligands:  # pasted or read from a file: they came from no row
            message = f"{plural(saved.ligands, 'ligand file')} saved to {saved.folder}"
        else:
            message = f"Saved to {saved.folder}"
        if saved.failed:
            message += f"; {plural(len(saved.failed), 'ligand')} could not be written"
        if skipped:
            message += f"; {plural(skipped, SKIPPED_AS.get(source.kind, 'row'))} had no structure"
        if dropped:
            message += f". Left out of the receptor: {', '.join(dropped)}"
        say(ctx, message)

    title = f"Saving docking files for {protein}…" if protein else "Saving docking files…"
    return ctx.run(title, work, done)


def dock_rows(
    ctx: ViewerContext,
    protein: str,
    structure: Structure,
    column: str,
    oids: np.ndarray,
    box: Box | None,
    options: run.Settings,
    rescore: bool = False,
    conformers: int = 1,
    flexres: Sequence[int] = (),
    control: Control | None = None,
):
    """Dock (or rescore) the ligands of *column* at *oids* against *protein*, as a job.

    Returns the job, or None when there is nothing to dock.
    """
    if not len(oids):
        return None
    source = LigandSource(TABLE, column=column, oids=np.asarray(oids))
    return dock_ligands(ctx, protein, structure, source, box, options, rescore, conformers,
                        flexres, control)  # fmt: skip


#: what a source's skipped inputs are called in the message a run ends with
SKIPPED_AS = {TABLE: "row", TEXT: "line", FILE: "record"}


def dock_ligands(
    ctx: ViewerContext,
    protein: str,
    structure: Structure,
    source: LigandSource,
    box: Box | None,
    options: run.Settings,
    rescore: bool = False,
    conformers: int = 1,
    flexres: Sequence[int] = (),
    control: Control | None = None,
):
    """Dock (or rescore) everything *source* holds against *protein*, as a job.

    Returns the job, or None when the source holds nothing to dock. The source is read inside
    the job, so a long file does not hold up the dialog. A ligand with no 3D coordinates of its
    own is given *conformers* conformers there (:func:`dockable`).
    """
    if source.rows() and not len(source.oids):
        return None
    if source.kind == TEXT and not source.text.strip():
        return None
    if source.kind == FILE and not source.path:
        return None
    return _dock_job(ctx, protein, structure, ligand_reader(ctx, source), box, options,
                     rescore, SKIPPED_AS.get(source.kind, "row"), conformers, flexres,
                     control)  # fmt: skip


def rescore_kept(
    ctx: ViewerContext,
    protein: str,
    structure: Structure,
    poses: Sequence[Pose],
    options: run.Settings,
    flexres: Sequence[int] = (),
):
    """Score the poses already kept with *protein* where they stand, as a job.

    Returns the job, or None when there are no poses.
    """
    if not poses:
        return None
    kept = list(poses)
    return _dock_job(ctx, protein, structure,
                     lambda _cancel: [(p.ligand, mol_from_text(p.molblock)) for p in kept],
                     None, options, True, "pose", 1, flexres)  # fmt: skip


def _dock_job(
    ctx: ViewerContext,
    protein: str,
    structure: Structure,
    ligands: Callable[[CancelToken | None], list[tuple[str, Chem.Mol | None]]],
    box: Box | None,
    options: run.Settings,
    rescore: bool,
    skipped_as: str = "row",
    conformers: int = 1,
    flexres: Sequence[int] = (),
    control: Control | None = None,
):
    """The background run behind docking and rescoring: *ligands* is read in the job (reading
    and embedding structures is work), and the poses are kept with the protein.

    *ligands* names each molecule as it reads it, since a file's names are not known until it
    has been read.

    Each ligand goes to the engine as one job a conformer (:func:`dockable`), and what comes
    back is gathered into one result for the ligand (:func:`_merged`): the chemist asked for a
    ligand's best poses, not for each conformer's.

    **Which engine docks is the *options*' own kind** (``dock.run.Settings``): the bundled
    Vina's, or gnina's, which also needs the program to run — read here, on the window's
    thread, from Settings ▸ External rather than inside the job.
    """
    label = "Rescoring poses…" if rescore else f"Docking into {protein}…"
    program, engine_problem = gnina_program(options)
    cache = ctx.cache_folder("vina")
    control_name = control.name if control is not None else ""
    # a rescore scores poses where they already stand, so it never builds a conformer: one is
    # made only for an input that has no 3D coordinates at all
    settings = conformer_settings(1 if rescore else conformers)
    # a rescore scores every pose it is given where it stands, so an ensemble's conformers are
    # each a pose to score and none is dropped; a docking run sends at most `conformers` of
    # them, since each one costs a whole Vina search (:func:`dockable`)
    cap = 0 if rescore else max(1, int(conformers))

    def work(job):
        if program is None and engine_problem:  # gnina asked for, and not set up
            raise gnina.GninaError(engine_problem)
        receptor = pdbqt.receptor(structure, flexres=flexres)
        read = ligands(job.cancel_token)
        if control is not None:  # docked with the rest, in its own crystal pose
            read = [*read, (control_name, Chem.Mol(control.mol))]
        names = [name for name, _mol in read]
        # The conformers of every ligand that needs them, in worker processes: in the job's
        # own thread this held the GIL and froze the window (:func:`dockable_many`).
        made = dockable_many(
            [mol for _name, mol in read],
            settings,
            cap,
            executor=ctx.workers_for(len(read), POOL_MIN_LIGANDS),
            progress=job.report,
            cancel=job.cancel_token,
        )
        # a blank cell, a line or record that would not parse, is skipped rather than docked
        usable: list[tuple[int, Chem.Mol]] = []
        skipped = 0
        for i, ones in enumerate(made):
            if not ones:
                skipped += 1
            usable.extend((i, one) for one in ones)
        job.report(0, len(usable))
        many = run.rescore_many if rescore else run.dock_many
        try:
            results = many(receptor, [mol for _i, mol in usable], box, options,
                           progress=job.report, cancel=job.cancel_token, cache=cache,
                           program=program)  # fmt: skip
        except Canceled as stop:  # the ligands that finished are still worth their rows
            kept = _merged(canceled_partial(stop), usable, options.poses, options)
            measured = control_rmsd(kept, names, control)
            raise Canceled((receptor, kept, skipped, names, measured)) from stop
        merged = _merged(results, usable, options.poses, options)
        return receptor, merged, skipped, names, control_rmsd(merged, names, control)

    def done(result) -> None:
        from ..window import say

        if result is None:
            return
        receptor, results, skipped, names, control_rmsd = result
        flexible = tuple(structure.residue_label(r) for r in flexres)
        run_poses = docked_poses(protein, results, names, rescore=rescore, skipped=skipped,
                                 scoring=scoring_name(options), flexible=flexible,
                                 control=control.label if control is not None else "",
                                 control_rmsd=control_rmsd)  # fmt: skip
        poses = len(run_poses.poses)
        if poses:
            show_poses(ctx, run_poses)
        failed = run_poses.failed
        message = f"{plural(poses, 'pose')} from {plural(len(results) - failed, 'ligand')}"
        if failed:
            message += f"; {failed} could not be docked"
        if skipped:
            message += f"; {plural(skipped, skipped_as)} had no structure"
        if run_poses.control_pose:
            message += f". Control: {run_poses.control_pose}"
        if receptor.dropped:
            left = ", ".join(receptor.dropped)
            message += f". Left out of the receptor: {left}"
        say(ctx, message)

    return ctx.run(label, work, done, keep_partial=True)


def control_rmsd(
    results: Sequence[run.Docked], names: Sequence[str], control: Control | None
) -> float:
    """How far the control's best pose landed from the pose it came from, in Å; -1 when the
    run had no control, or it produced no pose to measure."""
    if control is None:
        return -1.0
    for docked in results:
        if names[docked.index] != control.name or not docked.poses:
            continue
        best = min(docked.poses, key=lambda pose: pose.rank)
        measured = control_tools.pose_rmsd(best.mol, control.mol)
        return -1.0 if measured is None else measured
    return -1.0


def _merged(
    results: Sequence[run.Docked],
    usable: Sequence[tuple[int, Chem.Mol]],
    keep: int,
    options: run.Settings | None = None,
) -> list[run.Docked]:
    """One result a ligand, with its ``index`` back on the input it came from.

    The engine counted only the conformers it was given, several of which can belong to one
    ligand (and blank inputs were not sent at all), so the poses of a ligand's conformers are
    gathered here and ranked afresh, at most *keep* of them: the chemist asked for that many
    poses of the ligand. They are sorted as *options*' own engine sorts poses
    (:func:`~...dock.run.best_first`) — Vina's energy, or gnina's ``--pose_sort_order``, which
    is the network's score and not the energy at all. A ligand fails only when every one of
    its conformers did, and then it carries the first error.

    Vina reports each pose's RMSD against the best pose of its own run, so where a ligand was
    docked as several conformers those numbers are each within one conformer's run.
    """
    order: list[int] = []
    poses: dict[int, list[vina.Pose]] = {}
    errors: dict[int, str] = {}
    for docked in results:
        if docked.index >= len(usable):
            continue
        row = usable[docked.index][0]
        if row not in poses:
            order.append(row)
            poses[row], errors[row] = [], ""
        poses[row].extend(docked.poses)
        if docked.error and not errors[row]:
            errors[row] = docked.error
    out: list[run.Docked] = []
    for row in order:
        best = run.best_first(poses[row], options)[: max(1, keep)]
        ranked = tuple(replace(pose, rank=k) for k, pose in enumerate(best, 1))
        out.append(run.Docked(row, ranked, "" if ranked else errors[row]))
    return out


def docking_problem(structure: Structure | None) -> str:
    """Why this protein cannot be docked into, or ``""``."""
    if structure is None:
        return "There is no such protein in this document"
    if not has_hydrogens(structure):
        return "This protein has no hydrogens: prepare it first (Structure ▸ Prepare…)"
    return ""


def canceled_partial(err: Canceled) -> list[run.Docked]:
    """The ligands a canceled run finished."""
    partial = err.partial
    return list(partial) if isinstance(partial, list) else []


# -- the poses panel ----------------------------------------------------------------------------
def show_poses(ctx: ViewerContext, run_poses: DockedPoses):
    """Keep *run_poses* with the document, beside its protein's earlier runs, and show it in
    the Poses panel."""
    from ..window import macromolecule_workspace

    kept = macromolecule_workspace(ctx).add_docked(run_poses)
    return show_runs(ctx, kept.protein, kept.number)


def show_runs(ctx: ViewerContext, protein: str, number: int | None = None):
    """Open the Poses panel on *protein*'s runs, run *number* shown (None: the newest), or
    fill the open one. It docks in the viewer's window, beside the pocket. None when the
    protein has no runs."""
    from chemsuite.apps.viewer.ui.poses import PosesPanel

    from ..window import TOOL_ID, macromolecule_workspace

    runs = macromolecule_workspace(ctx).runs(protein)
    if not runs:
        return None
    panel = ctx.find_panel(PosesPanel.tool_id)
    if isinstance(panel, PosesPanel):
        panel.fill(runs, number)
        return panel
    # the protein is read from the panel when asked, not captured now: a later run into
    # another protein fills this same panel
    panel = PosesPanel(
        runs,
        show=lambda pose: show_pose(ctx, panel.run.protein, pose),
        to_table=lambda poses: ctx.with_table(
            lambda: poses_to_table(ctx, panel.run.protein, poses, panel.run.score_name)
        ),
        remove=lambda run: remove_run(ctx, panel, run),
    )
    panel.fill(runs, number)

    def changed(moved: str) -> None:
        """A protein's runs changed (moved with their protein, or that undone): refill."""
        shown = panel.run
        if shown is None or shown.protein != moved:
            return
        now = macromolecule_workspace(ctx).runs(moved)
        if now:
            panel.fill(now, shown.number)

    stop = macromolecule_workspace(ctx).runsChanged.connect(changed)
    panel.destroyed.connect(lambda *_: stop())
    ctx.add_panel(panel, panel.title(), beside=ctx.find_panel(TOOL_ID))
    return panel


def remove_run(ctx: ViewerContext, panel, run: DockedPoses) -> bool:
    """Forget *run* (Remove Run): the panel shows the protein's next newest, or closes when
    none are left."""
    from ..window import macromolecule_workspace, say

    if not macromolecule_workspace(ctx).drop_docked(run.protein, run.number):
        return False
    if show_runs(ctx, run.protein) is None:
        panel.close_panel()
        dock = panel.parent()
        if dock is not None:
            dock.close()
    say(ctx, f"Removed run {run.number} of {run.protein}")
    return True


def open_poses(ctx: ViewerContext, state: dict):
    """Reopen the Poses panel with the document (the runs were saved with the protein
    workspace), on the run it showed."""
    protein = state.get("protein")
    if not isinstance(protein, str):
        return None
    number = state.get("run")
    return show_runs(ctx, protein, number if isinstance(number, int) else None)


def show_pose(ctx: ViewerContext, protein: str, pose: Pose) -> bool:
    """Draw *pose* in *protein*'s pocket (a pose was chosen in the panel)."""
    from ..window import macromolecule_workspace

    mol = mol_from_text(pose.molblock)
    if mol is None:
        return False
    session = macromolecule_workspace(ctx).session()
    return session.show_pose(protein, mol, sidechains=pose.sidechains)
