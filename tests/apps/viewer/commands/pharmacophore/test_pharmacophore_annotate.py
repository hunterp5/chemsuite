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
"""Placing features by hand on the annotation points of every visible ligand."""

from __future__ import annotations

from pathlib import Path

import pytest
from PySide6.QtCore import QPoint

from chemsuite.apps.viewer.commands import open_panes, structures
from chemsuite.apps.viewer.commands.pharmacophore import annotations, pharmacophore
from chemsuite.apps.viewer.commands.window import macromolecule_workspace
from chemsuite.apps.viewer.ui.pharmacophores import PharmacophorePanel
from chemsuite.chem.pharmacophore.model import ACCEPTOR, DONOR, FROM_MANUAL, Hypothesis
from tests.both_apps import viewer_context
from tests.gui import gui

pytestmark = gui
DATA = Path(__file__).resolve().parents[4] / "data" / "protein"


@pytest.fixture
def two(window, qtbot, monkeypatch):
    """Two complexes in the document, each with its ligand drawn: 80U in EGFR and JZ4 in T4
    lysozyme."""
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    ctx = viewer_context(window)
    for name in ("5gnk_pocket.cif.gz", "3htb.cif.gz"):
        job = structures.open_protein(ctx, [str(DATA / name)])
        qtbot.waitUntil(lambda job=job: not job.running, timeout=30_000)
    return window


def _opened(window):
    ctx = viewer_context(window)
    panel = pharmacophore.open_pharmacophores(ctx)
    assert isinstance(panel, PharmacophorePanel)
    viewer = pharmacophore.viewer_panel(ctx)
    annotator = annotations.of(panel)
    assert viewer is not None and annotator is not None
    return ctx, panel, viewer, annotator


def _store(ctx):
    return macromolecule_workspace(ctx).pharmacophores


def _point(annotator, kinds, projected=False) -> int:
    for k, placed in enumerate(annotator.points):
        if placed.point.kinds == tuple(kinds) and placed.point.projected == projected:
            return k
    raise AssertionError(f"no point that is {kinds}")


def _click(viewer, index: int) -> None:
    """A left click on point *index*, as the viewer relays it from its 3D view (which the
    tests' platform cannot draw, so it relays nothing itself)."""
    viewer.annotationClicked.emit(index, QPoint(10, 10))


def test_opening_the_tool_shows_the_panel_and_every_visible_ligands_points(two) -> None:
    ctx, panel, viewer, annotator = _opened(two)
    shown = viewer.annotations()
    assert shown and len(shown) == len(annotator.points)
    assert len({p.protein for p in annotator.points}) == 2  # both ligands at once
    assert len({p.ligand for p in annotator.points}) == 2
    assert any(p.projected for p in shown)
    # the menu's one entry opens the panel, not the build dialog
    assert open_panes.show_pharmacophores(ctx) is panel


def test_a_click_starts_a_pharmacophore_on_the_ligands_protein(two) -> None:
    ctx, panel, viewer, annotator = _opened(two)
    store = _store(ctx)
    assert not len(store)
    k = _point(annotator, (DONOR,), projected=True)
    placed = annotator.points[k]
    _click(viewer, k)
    (kept,) = tuple(store)
    assert kept.protein == placed.protein
    assert kept.hypothesis.made == FROM_MANUAL and kept.name == "Pharmacophore 1"
    (feature,) = kept.hypothesis.features
    assert feature.kind == DONOR and feature.projected
    assert feature.origin.startswith(placed.ligand)
    assert panel.ids() == [kept.id]  # chosen, so the next click goes to it
    assert k in viewer.lit_annotations()  # the point it came from is lit
    top = panel.rows.topLevelItem(0)
    assert top.child(0).text(1) == "Don2"
    # clicking the same point again does not stack a second copy
    _click(viewer, k)
    assert len(store.get(kept.id).hypothesis.features) == 1
    # a second point of the same ligand goes to the chosen one
    other = next(
        j
        for j, p in enumerate(annotator.points)
        if j != k and p.protein == placed.protein and len(p.point.kinds) == 1
    )
    _click(viewer, other)
    assert len(tuple(store)) == 1
    assert len(store.get(kept.id).hypothesis.features) == 2


def test_a_click_on_another_proteins_ligand_starts_another(two) -> None:
    """A pharmacophore lives in its protein's frame and moves with it."""
    ctx, panel, viewer, annotator = _opened(two)
    store = _store(ctx)
    proteins = sorted({p.protein for p in annotator.points})
    store.add(proteins[0], Hypothesis(name="mine"))
    panel.choose(next(iter(store)).id)
    k = next(j for j, p in enumerate(annotator.points) if p.protein == proteins[1])
    _click(viewer, k)
    assert len(tuple(store)) == 2
    assert {one.protein for one in store} == set(proteins)
    assert not next(iter(store)).hypothesis.features


def test_a_point_of_several_types_asks_which(two, monkeypatch) -> None:
    asked = []

    def answer(placed, where):
        asked.append(placed.point.kinds)
        return ACCEPTOR

    monkeypatch.setattr(annotations, "_ask", answer)
    ctx, panel, viewer, annotator = _opened(two)
    k = next(j for j, p in enumerate(annotator.points) if len(p.point.kinds) > 1
             and ACCEPTOR in p.point.kinds)  # fmt: skip
    _click(viewer, k)
    assert asked and ACCEPTOR in asked[0]
    (kept,) = tuple(_store(ctx))
    assert [f.kind for f in kept.hypothesis.features] == [ACCEPTOR]


def test_a_menu_dismissed_places_nothing(two, monkeypatch) -> None:
    monkeypatch.setattr(annotations, "_ask", lambda placed, where: None)
    ctx, panel, viewer, annotator = _opened(two)
    k = next(j for j, p in enumerate(annotator.points) if len(p.point.kinds) > 1)
    _click(viewer, k)
    assert not len(_store(ctx))


def test_annotate_off_clears_the_points_and_is_kept_with_the_panel(two) -> None:
    ctx, panel, viewer, annotator = _opened(two)
    assert viewer.annotations()
    panel.annotating.setChecked(False)
    assert not viewer.annotations()
    assert panel.state() == {"annotate": False}
    panel.annotating.setChecked(True)
    assert viewer.annotations()


def test_closing_the_panel_takes_the_points_away(two, qtbot) -> None:
    ctx, panel, viewer, annotator = _opened(two)
    assert viewer.annotations()
    annotator.stop()
    assert not viewer.annotations()
    assert not annotator.points  # and what is drawn agrees with what is held


def test_a_projected_type_moves_the_feature_out_and_back(two) -> None:
    """Choosing Don2 for a directed donor puts it where the partner sits; choosing Don again
    puts it back on its atom, the direction kept throughout."""
    ctx, panel, viewer, annotator = _opened(two)
    k = _point(annotator, (DONOR,))
    _click(viewer, k)
    (kept,) = tuple(_store(ctx))
    donor = kept.hypothesis.features[0]
    assert donor.direction is not None
    index = panel.rows.indexFromItem(panel.rows.topLevelItem(0).child(0), 1)
    panel.set_kind(index, DONOR, True)
    out = _store(ctx).get(kept.id).hypothesis.features[0]
    assert out.projected and out.direction == donor.direction
    panel.set_kind(index, DONOR, False)
    back = _store(ctx).get(kept.id).hypothesis.features[0]
    assert not back.projected
    assert back.center == pytest.approx(donor.center)
    assert back.tolerance == pytest.approx(donor.tolerance)
