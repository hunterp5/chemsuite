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

"""The pharmacophore a screened row was fitted to, drawn beside its pose (H11).

Qt-free: the marks are geometry, so they are checked as geometry.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.apps.table.browser import pharmacophore as marks
from chemsuite.apps.table.browser.scene3d import Look, pharmacophore_part, scene_parts
from chemsuite.chem.molview.geometry import BALL_AND_STICK, NO_H, combine
from chemsuite.chem.pharmacophore import model as m
from tests.apps.table.browser.test_structure_viewer import _current
from tests.gui import gui

COLORS = m.COLORS
ROOT = Path(__file__).parents[4]


@pytest.fixture
def drawing_works(monkeypatch):
    """The offscreen platform has no GPU drawing, so the panel would report it and fall back to
    2D, leaving the renderer's scene behind. The 3D scene is still built, so the test acts as if
    drawing works, as the other Browser tests do."""
    from chemsuite.apps.table.browser.panel import StructureViewer

    monkeypatch.setattr(StructureViewer, "_failed", lambda self, *_: None)


def hypothesis() -> m.Hypothesis:
    return m.Hypothesis(
        name="Pocket",
        features=(
            m.Feature.make(m.DONOR, (0.0, 0.0, 0.0), (1.0, 0.0, 0.0)),
            m.Feature.make(m.ACCEPTOR, (4.0, 0.0, 0.0)),
            m.Feature.make(m.RING, (0.0, 4.0, 0.0), (0.0, 0.0, 1.0)),
        ),
        exclusions=(m.Exclusion.make((8.0, 8.0, 8.0)), m.Exclusion.make((9.0, 8.0, 8.0))),
    )


def test_a_feature_is_a_see_through_sphere_as_wide_as_its_tolerance() -> None:
    part = marks.drawn(hypothesis())
    spheres = part.spheres
    assert len(spheres) == 5  # three features and two exclusion spheres
    features = spheres[:3]
    assert features[:, 3] == pytest.approx(
        [max(f.tolerance, marks.MIN_RADIUS) for f in hypothesis().enabled]
    )
    assert (features[:, 7] == marks.FEATURE_ALPHA).all(), "see-through, so a pose reads through"
    assert (spheres[3:, 7] == marks.EXCLUSION_ALPHA).all()


def test_each_feature_keeps_the_color_the_viewer_draws_it_in() -> None:
    """What makes the two applications read as the same pharmacophore."""
    part = marks.drawn(hypothesis(), exclusions=False)
    for feature, rgb in zip(hypothesis().enabled, part.spheres[:, 4:7], strict=True):
        assert tuple(rgb) == pytest.approx(COLORS[feature.kind])


def test_a_directed_feature_has_a_stick_along_its_direction() -> None:
    part = marks.drawn(hypothesis(), exclusions=False)
    assert len(part.cylinders) == 2, "the donor and the ring are directed; the acceptor is not"
    starts = part.cylinders[:, :3]
    assert starts[0] == pytest.approx((0.0, 0.0, 0.0))
    assert starts[1] == pytest.approx((0.0, 4.0, 0.0))


def test_the_marks_own_no_atom() -> None:
    """Picking, labels and the captions must still see only the molecule."""
    part = marks.drawn(hypothesis())
    assert len(part.atom_index) == 0
    assert len(part.atom_number) == 0


def test_the_exclusion_spheres_can_be_left_out() -> None:
    assert len(marks.drawn(hypothesis(), exclusions=False).spheres) == 3
    assert len(marks.drawn(hypothesis(), exclusions=True).spheres) == 5


def test_nothing_to_draw_draws_nothing() -> None:
    assert marks.drawn(m.Hypothesis()) is None
    assert pharmacophore_part(None) is None


def test_the_see_through_spheres_come_last_in_the_scene() -> None:
    """A view draws them after the solid ones, in one blended pass, so they must be the trailing
    run of the scene's spheres."""
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(mol, randomSeed=0xF00D)
    look = Look(
        style=BALL_AND_STICK,
        hydrogens=NO_H,
        by_color=False,
        align=False,
        overlay=False,
        rows=False,
        conformer=0,
        reference=False,
        limit=10,
    )
    parts, rows = scene_parts(
        [(1, mol)], look, lambda _m: None, pharmacophore_of=lambda _m: hypothesis()
    )
    assert rows[-1] == -1, "the pharmacophore is not a row"
    scene = combine(parts)
    assert scene.translucent == 5
    assert scene.solid == len(scene.spheres) - 5
    assert (scene.spheres[scene.solid :, 7] < 1.0).all()
    assert (scene.spheres[: scene.solid, 7] == 1.0).all()


def test_it_is_not_drawn_when_the_look_says_not_to() -> None:
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(mol, randomSeed=0xF00D)
    look = Look(
        style=BALL_AND_STICK,
        hydrogens=NO_H,
        by_color=False,
        align=False,
        overlay=False,
        rows=False,
        conformer=0,
        reference=False,
        limit=10,
        pharmacophore=False,
    )
    parts, rows = scene_parts(
        [(1, mol)], look, lambda _m: None, pharmacophore_of=lambda _m: hypothesis()
    )
    assert combine(parts).translucent == 0
    assert -1 not in rows


def test_the_finder_reads_the_pharmacophore_a_pose_names(tmp_path) -> None:
    """The pose names its asset as a superposed row names its reference; which finder answers is
    decided by the asset's kind."""
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.table.similarity.pharm3d import PHARMACOPHORE_KIND
    from chemsuite.apps.table.superpose.model import REFERENCE_KIND, blob_with_reference
    from chemsuite.apps.table.tools.browser.tool import pharmacophore_finder
    from chemsuite.core.assets import Asset
    from chemsuite.core.mols import mol_from_blob

    class _Ctx:
        def __init__(self, table) -> None:
            self.table = table

    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(mol, randomSeed=0xF00D)
    payload = json.dumps(hypothesis().to_json()).encode("utf-8")

    table = Table()
    table.set_assets([Asset("pharm-1", PHARMACOPHORE_KIND, "Pocket", payload, {})])
    find = pharmacophore_finder(_Ctx(table))

    named = mol_from_blob(blob_with_reference(mol, "pharm-1"))
    found = find(named)
    assert found is not None
    assert [f.kind for f in found.enabled] == [f.kind for f in hypothesis().enabled]

    assert find(mol) is None, "a molecule naming nothing has no pharmacophore"
    assert find(mol_from_blob(blob_with_reference(mol, "nope"))) is None

    table.set_assets(
        [
            Asset("pharm-1", PHARMACOPHORE_KIND, "Pocket", payload, {}),
            Asset("other", REFERENCE_KIND, "A reference", b"", {}),
        ]
    )
    assert find(mol_from_blob(blob_with_reference(mol, "other"))) is None


def test_an_asset_that_cannot_be_read_draws_nothing() -> None:
    """The document outlives the build that wrote it; a pharmacophore it cannot read is no
    reason to fail to draw the pose."""
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.table.similarity.pharm3d import PHARMACOPHORE_KIND
    from chemsuite.apps.table.superpose.model import blob_with_reference
    from chemsuite.apps.table.tools.browser.tool import pharmacophore_finder
    from chemsuite.core.assets import Asset
    from chemsuite.core.mols import mol_from_blob

    class _Ctx:
        def __init__(self, table) -> None:
            self.table = table

    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(mol, randomSeed=0xF00D)
    table = Table()
    table.set_assets([Asset("pharm-1", PHARMACOPHORE_KIND, "Broken", b"not json", {})])
    find = pharmacophore_finder(_Ctx(table))
    assert find(mol_from_blob(blob_with_reference(mol, "pharm-1"))) is None


# -- that the GPU really blends them -------------------------------------------------------------

BLEND = """
import sys
import numpy as np
from PySide6.QtWidgets import QApplication, QHBoxLayout, QWidget
from rdkit import Chem
from rdkit.Chem import AllChem
app = QApplication([])
from chemsuite.apps.table.browser import pharmacophore as marks
from chemsuite.apps.table.browser.renderer import MolRenderer
from chemsuite.chem.molview.geometry import SPACEFILL, combine, molecule_part
from chemsuite.chem.pharmacophore import model as m

mol = Chem.AddHs(Chem.MolFromSmiles("O=C=O"))
AllChem.EmbedMolecule(mol, randomSeed=1)
xyz = mol.GetConformer().GetPositions()
# a donor sphere in front of the carbon: in front so the depth test lets it draw at all, and
# blue so that a blend with the gray carbon behind it cannot be mistaken for either colour
centre = xyz[1].copy()
centre[2] += 3.0
pharmacophore = m.Hypothesis(features=(m.Feature.make(m.DONOR, tuple(centre), tolerance=2.2),))

window = QWidget()
layout = QHBoxLayout(window)
view = MolRenderer()
failed = []
view.failed.connect(lambda: failed.append(1))
layout.addWidget(view)
window.resize(400, 400)
molecule = molecule_part(mol, style=SPACEFILL, hydrogens="all")


def pixel_over_the_carbon(parts):
    view.set_scene(combine(parts), fit=True)
    try:
        window.show()
        for _ in range(20):
            app.processEvents()
    except Exception as error:
        print("NO-RHI", type(error).__name__)
        sys.exit(0)
    image = view.grabFramebuffer()
    if image.isNull():
        print("NO-RHI")
        sys.exit(0)
    at, _ = view.camera.project(np.array([xyz[1]]), image.width(), image.height())
    colour = image.pixelColor(int(at[0][0]), int(at[0][1]))
    return (colour.red(), colour.green(), colour.blue())


bare = pixel_over_the_carbon([molecule])
covered = pixel_over_the_carbon([molecule, marks.drawn(pharmacophore)])
print("FAILED" if failed else "OK", view.rhi().backendName())
print("BARE", *bare)
print("COVERED", *covered)
print("FEATURE", *[round(v * 255) for v in m.COLORS[m.DONOR]])
print("ALPHA", marks.FEATURE_ALPHA)
"""


@pytest.mark.skipif(
    sys.platform.startswith("linux") and not os.environ.get("DISPLAY"),
    reason="needs a display for the GPU",
)
def test_a_feature_sphere_is_blended_over_what_is_behind_it() -> None:
    """The marks are see-through only if the GPU blends them: without the blended pass they are
    drawn solid and hide the pose they are meant to explain. Drawn in a subprocess, as the other
    GPU test is, because the offscreen platform the rest of the suite uses does not draw.
    """
    env = {k: v for k, v in os.environ.items() if k != "QT_QPA_PLATFORM"}
    out = subprocess.run(
        [sys.executable, "-c", BLEND], capture_output=True, text=True, env=env, cwd=ROOT,
        timeout=120,
    )  # fmt: skip
    assert out.returncode == 0, out.stderr
    if "NO-RHI" in out.stdout:
        if os.environ.get("CHEMSUITE_REQUIRE_GPU"):  # CI's Linux 3D step: must draw
            pytest.fail("no GPU drawing: " + out.stderr)
        pytest.skip("no GPU drawing on this machine")
    assert "OK" in out.stdout.split(), out.stdout + out.stderr
    said = {
        words[0]: [float(v) for v in words[1:]]
        for words in (line.split() for line in out.stdout.splitlines())
        if words[:1] and words[0] in ("BARE", "COVERED", "FEATURE", "ALPHA")
    }
    bare, covered, feature = said["BARE"], said["COVERED"], said["FEATURE"]
    alpha = said["ALPHA"][0]
    assert covered != bare, "nothing was drawn over the molecule"
    assert covered != feature, "the feature was drawn solid: the blended pass did not run"
    wanted = [f * alpha + b * (1 - alpha) for f, b in zip(feature, bare, strict=True)]
    # the shader's lighting and fog move it a little either way; the mix is what is checked
    assert all(abs(c - w) <= 30 for c, w in zip(covered, wanted, strict=True)), (covered, wanted)
    assert covered[2] > bare[2] + 20, "the blue of the donor shows through"


# -- through the panel ---------------------------------------------------------------------------


def _conformers(smiles: str, how_many: int) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMultipleConfs(mol, numConfs=how_many, randomSeed=0xF00D)
    return mol


@gui
def test_a_screened_row_shows_the_pharmacophore_it_was_fitted_to(
    window, qtbot, drawing_works
) -> None:
    """A row the 3D Pharmacophore Screen wrote names its hypothesis; 3D draws it too, under the
    same Show Reference switch, since both are what the row was fitted to."""
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.document.tools import ToolContext
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.table.model.table.columns import StructureColumn
    from chemsuite.apps.table.similarity.pharm3d import PHARMACOPHORE_KIND
    from chemsuite.apps.table.superpose.model import blob_with_reference
    from chemsuite.apps.table.tools.browser.tool import open_viewer
    from chemsuite.core.assets import Asset, PutAsset

    table = Table()
    blob = blob_with_reference(_conformers("c1ccccc1", 1), "pharm-1")
    table.add_rows({"ID": ["A"]}, undoable=False)
    table.add_column("Pose", StructureColumn.from_parsed([blob], ["c1ccccc1"]))
    payload = json.dumps(hypothesis().to_json()).encode("utf-8")
    kept = Asset("pharm-1", PHARMACOPHORE_KIND, "Pocket", payload, {})
    table.edit("3D Pharmacophore Screen", [PutAsset("pharm-1", None, kept)])
    window._install(Workspace(table))
    window.show()
    _current(window, int(table.oids[0]))
    panel = open_viewer(ToolContext(window), "3d")

    # benzene's 12 atoms, then three feature spheres and two exclusion spheres
    qtbot.waitUntil(lambda: len(panel.renderer.scene) == 12 + 5, timeout=30_000)
    scene = panel.renderer.scene
    assert scene.translucent == 5, "the marks are see-through and come last"
    assert scene.solid == 12

    panel.show_reference.setChecked(False)
    qtbot.waitUntil(lambda: len(panel.renderer.scene) == 12, timeout=5_000)
    assert panel.renderer.scene.translucent == 0
    assert panel.state()["reference"] is False

    table.undo()  # the pharmacophore asset goes: nothing to draw even switched back on
    panel.show_reference.setChecked(True)
    qtbot.waitUntil(lambda: len(panel.renderer.scene) == 12, timeout=5_000)
    assert panel.renderer.scene.translucent == 0
