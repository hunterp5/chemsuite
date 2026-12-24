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
"""A document's protein workspace: its session and how its view was left, saved with it.

There is one per document, whether or not the viewer's window is open:

- Opening a document keeps the saved state as it is (no protein is decoded or drawn) until the
  viewer first asks for the :meth:`MacromoleculeWorkspace.session`; a document saved before then
  saves that state back untouched.
- Closing the viewer keeps the session, so the window opens again as it was left.
- :attr:`MacromoleculeWorkspace.revision` changes with whatever is worth saving, so the document
  knows it needs saving.

The saved form (:meth:`capture`) is versioned: ``{"version": 1, "session": …, "view": …,
"reports": …, "poses": …, "reviews": …, "prepared": …, "alignments": …}``, ``view`` holding
the background, depth cue and camera, ``reports`` each protein's last preparation report
(:mod:`.reports`), ``poses`` each protein's docking runs (:mod:`.poses`), ``reviews`` each
preparation still being reviewed (:mod:`.reviews`), ``prepared`` what each preparation left
besides the structure (:mod:`.prepared`), ``alignments`` the alignments made
(:mod:`.alignments`) and ``pharmacophores`` those kept in the proteins' frames
(:mod:`.pharmacophores`), ``md_runs`` the molecular dynamics runs made (:mod:`.md_runs`),
``md_systems`` the solvated systems built for them (:mod:`.md_systems`) and
``md_restraints`` the restraints kept for them (:mod:`.md_restraints`), ``md_measures`` what
is measured in their runs (:mod:`.md_measures`) and ``family_regions`` the family regions found
in them (:mod:`.regions`), ``pockets`` the pockets found in them (:mod:`.pockets`), and
``maps`` the density maps shown over them (:mod:`.maps`; the last thirteen were added later, so
each is optional and an older chemsuite simply ignores it). A state from a newer chemsuite is
kept as it was and saved back unchanged rather than half read.
"""

from __future__ import annotations

import logging
from collections.abc import Callable, Mapping
from dataclasses import replace
from typing import Any

from chemsuite.core.assets import AssetHost

from .alignments import Alignments
from .events import Event
from .maps import Maps
from .md_measures import MdMeasures, Measure
from .md_restraints import MdRestraints, Restraint
from .md_runs import MdRuns
from .md_systems import MdSystems
from .pharmacophores import Kept, Pharmacophores
from .pockets import FoundPockets
from .poses import DockedPoses, runs_from_json
from .prepared import PreparedRecord
from .regions import FamilyRegions
from .reports import PrepareReport
from .reviews import Review
from .session import WorkbenchSession

log = logging.getLogger(__name__)

VERSION = 1
#: the view settings a workspace keeps for its window (camera moves and the torsion bond picked
#: are not changes to save; turning the torsion mode on or off is)
VIEW_KEYS = ("background", "depth_cue", "camera", "torsions", "torsion_bond")
SAVED_VIEW_KEYS = ("background", "depth_cue", "torsions")


class MacromoleculeWorkspace:
    def __init__(
        self,
        store: AssetHost,
        saved: Any = None,
        *,
        deferred: bool = True,
        relabel: Callable[[str, Mapping[str, str], str], None] | None = None,
        count_named: Callable[[str, Any], int] | None = None,
    ) -> None:
        self.store = store
        self._deferred = deferred
        self._relabel = relabel
        self._count_named = count_named
        self._session: WorkbenchSession | None = None
        self._pending: dict = {}  # the session's saved state, until the session is made
        #: background, depth cue and camera, as the viewer left them
        self.view: dict = {}
        #: each protein's last preparation report, by protein id
        self.reports: dict[str, PrepareReport] = {}
        #: each protein's docking runs, oldest first, by protein id
        self.poses: dict[str, list[DockedPoses]] = {}
        #: each preparation being reviewed and not yet applied, by protein id
        self.reviews: dict[str, Review] = {}
        #: what each protein's preparation (and minimization) left beside it, by protein id
        self.records: dict[str, PreparedRecord] = {}
        #: the alignments made, in order
        self.alignments = Alignments()
        self.alignments.changed.connect(self._count)
        #: the pharmacophores kept, in the order they were made
        self.pharmacophores = Pharmacophores()
        self.pharmacophores.changed.connect(self._count)
        #: the MD runs made, in the order they were started (their frames are in the cache)
        self.md_runs = MdRuns()
        self.md_runs.changed.connect(lambda _key: self._count())
        #: the solvated systems built, ready to simulate (their files are in the cache)
        self.md_systems = MdSystems()
        self.md_systems.changed.connect(lambda _key: self._count())
        #: the restraints every MD run of their protein is held by
        self.md_restraints = MdRestraints()
        self.md_restraints.changed.connect(lambda _key: self._count())
        #: what is measured in the MD runs of each protein (Trajectory Analysis)
        self.md_measures = MdMeasures()
        self.md_measures.changed.connect(lambda _key: self._count())
        #: the family regions found in each protein's chains (Structure ▸ Annotate)
        self.family_regions = FamilyRegions()
        self.family_regions.changed.connect(lambda _protein: self._count())
        #: the pockets found in each protein (Structure ▸ Find Pockets…)
        self.pockets = FoundPockets()
        self.pockets.changed.connect(lambda _protein: self._count())
        #: the density maps shown over the proteins (their files stay where they are)
        self.maps = Maps()
        self.maps.changed.connect(lambda _key: self._count())
        #: emitted with a protein id when its docking runs change (kept, removed or moved)
        self.runsChanged = Event()
        #: while the viewer is open: its view settings now
        self.view_source: Callable[[], dict] | None = None
        #: the viewer's window and panes, as saved; not a change worth saving by itself
        self.layout: list = []
        #: while the viewer is a program of its own: its window and panes now
        self.layout_source: Callable[[], list] | None = None
        self._newer: Any = None  # a state from a newer chemsuite, kept as it was
        self._changes = 0  # changes not counted by the session (the view, an adopted state)
        self._load(saved)

    def _load(self, saved: Any) -> None:
        if saved is None:
            return
        if not isinstance(saved, dict) or not isinstance(saved.get("version"), int):
            log.warning("ignored a damaged protein workspace")
            return
        if saved["version"] > VERSION:
            log.warning("kept a protein workspace from a newer chemsuite as it was")
            self._newer = saved
            return
        session = saved.get("session")
        self._pending = dict(session) if isinstance(session, dict) else {}
        view = saved.get("view")
        self.view = {k: view[k] for k in VIEW_KEYS if isinstance(view, dict) and k in view}
        layout = saved.get("window")
        self.layout = list(layout) if isinstance(layout, list) else []
        for protein, report in dict(saved.get("reports") or {}).items():
            made = PrepareReport.from_json(report)
            if made is not None and isinstance(protein, str):
                self.reports[protein] = made
        for protein, runs in dict(saved.get("poses") or {}).items():
            made = runs_from_json(runs)
            if made and isinstance(protein, str):
                self.poses[protein] = made
        self.pharmacophores.load(saved.get("pharmacophores"))
        for protein, pending in dict(saved.get("reviews") or {}).items():
            review = Review.from_json(pending)
            if review is not None and isinstance(protein, str):
                self.reviews[protein] = review
        for protein, record in dict(saved.get("prepared") or {}).items():
            made = PreparedRecord.from_json(record)
            if made is not None and isinstance(protein, str):
                self.records[protein] = made
        self.alignments.load(saved.get("alignments"))
        self.md_runs.load(saved.get("md_runs"))
        self.md_systems.load(saved.get("md_systems"))
        self.md_restraints.load(saved.get("md_restraints"))
        self.md_measures.load(saved.get("md_measures"))
        self.family_regions.load(saved.get("family_regions"))
        self.pockets.load(saved.get("pockets"))
        self.maps.load(saved.get("maps"))
        self._changes = 0

    def _count(self) -> None:
        self._changes += 1

    # -- the session --------------------------------------------------------------------------
    @property
    def started(self) -> bool:
        return self._session is not None

    def session(self) -> WorkbenchSession:
        """The workspace's session, made (and its saved state put back) when first asked for."""
        if self._session is None:
            session = WorkbenchSession(
                self.store,
                deferred=self._deferred,
                relabel=self._relabel,
                count_named=self._count_named,
            )
            if self._pending:
                session.set_state(self._pending)
            session.revision = 0
            self._session = session
            self._pending = {}
        return self._session

    # -- preparation reports ------------------------------------------------------------------
    def report(self, protein: str) -> PrepareReport | None:
        """What the last preparation of *protein* did, if it was prepared."""
        return self.reports.get(protein)

    def set_report(self, report: PrepareReport) -> None:
        """Keep what a preparation did (replacing that protein's last report)."""
        self.reports[report.protein] = report
        self._changes += 1

    def drop_report(self, protein: str) -> bool:
        """Forget *protein*'s report (its preparation was undone, or the protein went)."""
        if self.reports.pop(protein, None) is None:
            return False
        self._changes += 1
        return True

    # -- what a preparation left besides the structure ----------------------------------------
    def prepared(self, protein: str) -> PreparedRecord | None:
        """The record of *protein*'s last preparation (or minimization), if it has one. Check
        :meth:`PreparedRecord.matches` before using it: the protein may have been edited."""
        return self.records.get(protein)

    def set_prepared(self, record: PreparedRecord) -> None:
        self.records[record.protein] = record
        self._changes += 1

    def drop_prepared(self, protein: str) -> bool:
        if self.records.pop(protein, None) is None:
            return False
        self._changes += 1
        return True

    # -- docked poses -------------------------------------------------------------------------
    def runs(self, protein: str) -> tuple[DockedPoses, ...]:
        """*protein*'s docking runs, oldest first."""
        return tuple(self.poses.get(protein, ()))

    def docked(self, protein: str, number: int | None = None) -> DockedPoses | None:
        """*protein*'s run numbered *number* (None: its latest), if there is one."""
        runs = self.poses.get(protein, [])
        if number is None:
            return runs[-1] if runs else None
        return next((run for run in runs if run.number == number), None)

    def add_docked(self, run: DockedPoses) -> DockedPoses:
        """Keep a docking run beside *run.protein*'s earlier ones; returns it numbered."""
        runs = self.poses.setdefault(run.protein, [])
        run = replace(run, number=max((kept.number for kept in runs), default=0) + 1)
        runs.append(run)
        self._changes += 1
        self.runsChanged.emit(run.protein)
        return run

    def replace_docked(self, run: DockedPoses) -> bool:
        """Put *run* where the run with its number already is, keeping its place in the list.

        For work that adds to a run rather than making one — a strain measured on poses that are
        already kept. A run whose number is gone (its protein closed, the run removed while the
        job was out) is not put back: the chemist asked for it to go.
        """
        runs = self.poses.get(run.protein, [])
        where = next((i for i, kept in enumerate(runs) if kept.number == run.number), -1)
        if where < 0:
            return False
        runs[where] = run
        self._changes += 1
        self.runsChanged.emit(run.protein)
        return True

    def drop_docked(self, protein: str, number: int | None = None) -> bool:
        """Forget *protein*'s run numbered *number* (None: all of its runs)."""
        runs = self.poses.get(protein, [])
        kept = [run for run in runs if number is not None and run.number != number]
        if len(kept) == len(runs):
            return False
        if kept:
            self.poses[protein] = kept
        else:
            del self.poses[protein]
        self._changes += 1
        self.runsChanged.emit(protein)
        return True

    def put_runs(self, protein: str, runs: tuple[DockedPoses, ...]) -> None:
        """Set *protein*'s runs as they are (an undoable edit that moved them, or its undo)."""
        if runs:
            self.poses[protein] = list(runs)
        else:
            self.poses.pop(protein, None)
        self._changes += 1
        self.runsChanged.emit(protein)

    # -- preparations being reviewed ----------------------------------------------------------
    def review(self, protein: str) -> Review | None:
        """The review of *protein*'s preparation still open, if there is one."""
        return self.reviews.get(protein)

    def set_review(self, review: Review) -> None:
        """Keep what has been decided so far (it is saved with the document)."""
        if self.reviews.get(review.protein) == review:
            return
        self.reviews[review.protein] = review
        self._changes += 1

    def drop_review(self, protein: str) -> bool:
        """Forget *protein*'s review (applied, or abandoned)."""
        if self.reviews.pop(protein, None) is None:
            return False
        self._changes += 1
        return True

    def set_view(self, view: Mapping) -> None:
        """The viewer's view settings now (when it closes)."""
        new = {k: view[k] for k in VIEW_KEYS if k in view}
        if any(new.get(k) != self.view.get(k) for k in SAVED_VIEW_KEYS):
            self._changes += 1
        self.view = new

    # -- a session file, or an empty workspace -----------------------------------------------
    def take(self, saved: Any, *, replace: bool) -> None:
        """A session file's saved state, its structures added already under ids free here:
        with *replace* it stands in for the session's (focus and view included); otherwise
        it is added beside what is here. Reports, poses, reviews, records, alignments,
        pharmacophores, MD runs, restraints, measures, family regions and pockets come with
        it."""
        incoming = MacromoleculeWorkspace(self.store, saved)
        state = incoming._pending
        if replace:  # what the structures had before is not the session's
            self._newer = incoming._newer
            self.layout = incoming.layout
            for kept in (self.reports, self.poses, self.reviews, self.records):
                kept.clear()
            self.alignments.clear()
            self.pharmacophores.clear()
            self.md_runs.clear()
            self.md_systems.clear()
            self.md_restraints.clear()
            self.md_measures.clear()
            self.family_regions.clear()
            self.pockets.clear()
            self.maps.clear()
            self.session().set_state(state)
            if incoming.view:
                self.view = dict(incoming.view)
        else:
            self.session().merge_state(state)
        self.reports.update(incoming.reports)
        self.poses.update(incoming.poses)
        self.reviews.update(incoming.reviews)
        self.records.update(incoming.records)
        for alignment in incoming.alignments:
            self.alignments.add(alignment)
        for kept in incoming.pharmacophores:  # under ids free here (replace is a parameter)
            self.pharmacophores.put(Kept("", kept.protein, kept.hypothesis, kept.visible,
                                         kept.hidden))  # fmt: skip
        for run in incoming.md_runs:
            if self.md_runs.get(run.key) is None:
                self.md_runs.add(run)
        for system in incoming.md_systems:
            if self.md_systems.get(system.key) is None:
                self.md_systems.add(system)
        for kept in incoming.md_restraints:  # a key taken here gets a new one
            self.md_restraints.add(Restraint("", kept.protein, kept.kind, kept.uids, kept.k,
                                             kept.target, kept.tolerance))  # fmt: skip
        for m in incoming.md_measures:  # a key taken here gets a new one (replace is a parameter)
            self.md_measures.add(Measure("", m.protein, m.kind, m.name, m.atoms, m.params))
        for protein in {r.protein for r in incoming.family_regions}:
            self.family_regions.put(protein, incoming.family_regions.of(protein))
        for record in incoming.pockets:
            self.pockets.put(record)
        for record in incoming.maps:  # under keys free here
            self.maps.add(record.keyed(self.maps.free_key()))
        self._changes += 1

    def clear(self) -> None:
        """Forget the focus, named selections, labels and measurements (Clear Session, its
        structures removed in one step). Reports and records are kept by structure id, so an
        undo brings them back with their structures."""
        self.session().clear_all()
        self._changes += 1

    # -- saving -------------------------------------------------------------------------------
    @property
    def revision(self) -> int:
        """Changes since the document opened that are worth saving."""
        live = self.live_view()
        moved = any(live.get(k) != self.view.get(k) for k in SAVED_VIEW_KEYS)
        return self.changes + (1 if moved else 0)

    @property
    def changes(self) -> int:
        """:attr:`revision` without what the open viewer's view differs by from :attr:`view`."""
        return self._changes + (self._session.revision if self._session is not None else 0)

    def live_view(self) -> dict:
        """The open viewer's view settings now, else the last ones known."""
        if self.view_source is None:
            return self.view
        return {k: v for k, v in self.view_source().items() if k in VIEW_KEYS}

    def capture(self) -> Any:
        """What the document saves (None: nothing worth saving)."""
        if self._newer is not None:
            return self._newer
        session = self._session.state() if self._session is not None else self._pending
        view = self.live_view()
        here = self.store.assets
        kept = {id: report for id, report in self.reports.items() if id in here}
        docked = {id: run for id, run in self.poses.items() if id in here}
        pending = {id: review for id, review in self.reviews.items() if id in here}
        records = {id: record for id, record in self.records.items() if id in here}
        aligned = self.alignments.to_json(here)
        pharmacophores = self.pharmacophores.to_json(here)
        simulated = self.md_runs.to_json(here)
        systems = self.md_systems.to_json(here)
        restrained = self.md_restraints.to_json(here)
        measured = self.md_measures.to_json(here)
        regions = self.family_regions.to_json(here)
        found_pockets = self.pockets.to_json(here)
        shown_maps = self.maps.to_json(here)
        if not (session or view or kept or docked or pending or records or aligned
                or pharmacophores or simulated or systems or restrained
                or measured or regions or found_pockets or shown_maps):  # fmt: skip
            return None
        saved = {"version": VERSION, "session": session, "view": view}
        if kept:
            saved["reports"] = {id: report.to_json() for id, report in kept.items()}
        if docked:
            saved["poses"] = {id: [run.to_json() for run in runs] for id, runs in docked.items()}
        if pending:
            saved["reviews"] = {id: review.to_json() for id, review in pending.items()}
        if records:
            saved["prepared"] = {id: record.to_json() for id, record in records.items()}
        if aligned:
            saved["alignments"] = aligned
        rest = {
            "window": self.layout_source() if self.layout_source is not None else self.layout,
            "pharmacophores": pharmacophores,
            "md_runs": simulated,
            "md_systems": systems,
            "md_restraints": restrained,
            "md_measures": measured,
            "family_regions": regions,
            "pockets": found_pockets,
            "maps": shown_maps,
        }
        saved.update({key: value for key, value in rest.items() if value})
        return saved

    def close(self) -> None:
        """The document is closing."""
        self.view_source = None
        self.layout_source = None
        if self._session is not None:
            self._session.close()
