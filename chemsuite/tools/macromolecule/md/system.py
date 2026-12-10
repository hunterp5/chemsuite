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

"""Tools ▸ Build System…: a prepared protein minimized and put in a box of water with ions,
kept with the document to look at and then simulate (MD_PLAN, System Builder).

The build is :func:`chemsuite.macromolecule.simulate.pipeline.build_system` on the warm OpenMM
worker (``minimise.simulator``), as a minimization is. Its record is kept from the moment it starts
(``MacromoleculeWorkspace.md_systems``), its files in the cache folder beside the runs'.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass
from datetime import datetime
from typing import Any

import numpy as np

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.shell.jobs import Job
from chemsuite.macromolecule.simulate import build, pipeline
from chemsuite.macromolecule.simulate.pipeline import BuiltSystem
from chemsuite.macromolecule.simulate.solvate import (
    DODECAHEDRON,
    IONIC_STRENGTH,
    PADDING,
    SolvationSpec,
)
from chemsuite.macromolecule.simulate.spec import (
    FF14SB,
    GBN2,
    SAGE,
    TIP3P,
    ForceFieldSpec,
    MinimiseSettings,
    SpecError,
)
from chemsuite.macromolecule.structure import parts, store
from chemsuite.macromolecule.structure.model import Structure
from chemsuite.macromolecule.workspace.md_systems import (
    BUILDING,
    FAILED,
    READY,
    MdSystemRecord,
)

from ..tool import ccd, macromolecule_workspace, say
from . import minimise


@dataclass(frozen=True)
class BuildSettings:
    """What the chemist chooses for a system: the box, its ions, the force fields."""

    shape: str = DODECAHEDRON
    padding: float = PADDING  # Å of water around the complex, unless *box* is given
    box: tuple[float, float, float] | None = None  # Å, the edges outright
    positive: str = "Na+"
    negative: str = "Cl-"
    salt_mm: float = IONIC_STRENGTH * 1000.0  # beside the counter-ions
    neutralize: bool = True
    protein_ff: str = FF14SB
    water: str = TIP3P
    small_molecule: str = SAGE
    minimize: bool = True  # minimized in implicit solvent before it goes in the box
    platform: str = ""  # where the minimization runs ("" the fastest that works)

    def solvation(self) -> SolvationSpec:
        """Raises :class:`~chemsuite.macromolecule.simulate.spec.SpecError` for a box that
        cannot be built."""
        return SolvationSpec(
            padding=self.padding, box=self.box, shape=self.shape, positive=self.positive,
            negative=self.negative, ionic_strength=self.salt_mm / 1000.0,
            neutralize=self.neutralize,
        )  # fmt: skip

    def forcefield(self) -> ForceFieldSpec:
        """The run's force fields (explicit solvent is set when it is built)."""
        return ForceFieldSpec(protein=self.protein_ff, small_molecule=self.small_molecule,
                              water=self.water)  # fmt: skip

    def problem(self) -> str:
        """Why these settings build no system, or ``""``."""
        try:
            self.solvation()
            self.forcefield()
        except SpecError as err:
            return str(err)
        return ""

    def to_json(self) -> dict[str, Any]:
        return {
            "forcefield": self.forcefield().to_json(),
            "solvation": self.solvation().to_json(),
            "minimize": self.minimize,
        }

    @classmethod
    def from_json(cls, saved: Any) -> BuildSettings:
        """The settings a system was built with (its record's ``spec``); defaults for what is
        missing or not understood."""
        d = cls()
        if not isinstance(saved, dict):
            return d
        try:
            box = SolvationSpec.from_json(saved.get("solvation", {}))
        except SpecError:
            box = SolvationSpec()
        try:
            ff = ForceFieldSpec.from_json(saved.get("forcefield"))
        except SpecError:
            ff = d.forcefield()
        minimize = saved.get("minimize")
        return cls(box.shape, box.padding, box.box, box.positive, box.negative,
                   box.ionic_strength * 1000.0, box.neutralize, ff.protein, ff.water,
                   ff.small_molecule, minimize if isinstance(minimize, bool) else True)  # fmt: skip


_last = BuildSettings()  # remembered for the session


def last_settings() -> BuildSettings:
    return _last


def remember(settings: BuildSettings) -> None:
    global _last
    _last = settings


def fingerprint(s: Structure) -> str:
    """What tells one version of a structure from another: its atoms and where they are."""
    digest = hashlib.sha1(np.ascontiguousarray(s.uid, dtype=np.int64).tobytes())
    digest.update(np.round(np.asarray(s.coords, dtype=np.float64), 3).astype(np.float32).tobytes())
    return digest.hexdigest()[:16]


def _structure(ctx: ToolContext, protein: str) -> tuple[Structure, int]:
    """*protein* as it is simulated: the model shown, its excluded parts left out."""
    asset = ctx.table.assets[protein]
    s = store.as_structure(asset.payload)
    shown = macromolecule_workspace(ctx).session().display(protein)
    model = shown.model if shown is not None else 0
    if s.n_models > 1:
        s = s.with_coords(s.coords[model])
        model = 0
    return parts.included(s, parts.excluded(asset.meta, s)), model


def stale(ctx: ToolContext, record: MdSystemRecord) -> bool:
    """Whether *record* was built from another version of its protein than the one here."""
    if record.protein not in ctx.table.assets:
        return True
    s, _model = _structure(ctx, record.protein)
    return bool(record.source) and record.source != fingerprint(s)


def problem(ctx: ToolContext, protein: str, settings: BuildSettings) -> str:
    """Why Tools ▸ Build System… cannot build *protein*, or ``""``: what stops a run stops a
    build too (OpenMM not set up, not prepared, edited since)."""
    from .simulate import SimulateSettings
    from .simulate import problem as run_problem

    if why := run_problem(ctx, protein, SimulateSettings()):
        return why
    return settings.problem()


def new_key(protein: str) -> str:
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S-%f")
    safe = "".join(c if c.isalnum() or c in "-_" else "_" for c in protein)
    return f"{stamp}-{safe}"


def build_system(ctx: ToolContext, protein: str, settings: BuildSettings) -> Job | None:
    """Build *protein*'s system in the background, its record kept with the document.
    Returns the job, or None when it cannot be built."""
    if problem(ctx, protein, settings):
        return None
    remember(settings)
    workspace = macromolecule_workspace(ctx)
    prepared = workspace.prepared(protein)
    if prepared is None:
        return None
    s, model = _structure(ctx, protein)
    cache = ccd(ctx)
    key = new_key(protein)
    folder = ctx.cache_folder("md") / "systems" / key
    record = workspace.md_systems.add(MdSystemRecord(
        key, protein, str(folder), BUILDING, spec=settings.to_json(), source=fingerprint(s),
        made=datetime.now().isoformat(timespec="seconds"),
    ))  # fmt: skip
    minimizing = MinimiseSettings(protein=settings.protein_ff, solvent=GBN2,
                                  platform=settings.platform)  # fmt: skip

    def work(job: Job) -> BuiltSystem:
        system = build.system_spec(s, prepared.states_on(s), ccd=cache, cancel=job.cancel_token)
        return pipeline.build_system(
            minimise.simulator(), s, system, folder, built=prepared.built_in(s),
            model=model, settings=minimizing, solvation=settings.solvation(),
            forcefield=settings.forcefield(), minimize=settings.minimize,
            cancel=job.cancel_token,
        )  # fmt: skip

    def done(made: BuiltSystem) -> None:
        workspace.md_systems.put(record.ended_as(READY, built=made.to_json()))
        say(ctx, f"Built {protein}'s system: {made.added.words(made.solvation)}")

    def failed(error: object) -> None:
        text = str(error).splitlines()[0] if str(error) else type(error).__name__
        workspace.md_systems.put(record.ended_as(FAILED, error=text))

    def cancelled() -> None:
        workspace.md_systems.put(record.ended_as(FAILED, error="Stopped"))

    job = ctx.run(f"Building {protein}'s system…", work, done)
    job.failed.connect(failed)
    job.cancelled.connect(cancelled)
    return job


def built(record: MdSystemRecord) -> BuiltSystem | None:
    """The system *record* names, read from its folder (None when it is not ready here)."""
    return pipeline.read_built(record.folder) if record.ready else None


def forget_system(ctx: ToolContext, key: str) -> bool:
    """Forget a built system; its files stay in the cache folder."""
    return macromolecule_workspace(ctx).md_systems.forget(key)


def ready() -> str:
    """Why no system can be built now, or ``""`` (OpenMM not set up)."""
    return minimise.ready()
