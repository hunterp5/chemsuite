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
"""Saving a plot at a chosen size and format, and copying it."""

from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path

import pytest
from PySide6.QtGui import QGuiApplication, QImage
from PySide6.QtWidgets import QFileDialog

from tests.gui import gui

pytestmark = gui


@pytest.fixture
def panel(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {
            "Group": ["g", "h", "g", "h", "g", "h"],
            "X": ["1", "1", "2", "2", "4", "4"],
            "P": ["5", "6", "6", "7", "8", "9"],
            "Sol": ["10", "20", "100", "200", "1000", "1010"],
        },
        undoable=False,
    )
    window._install(Workspace(table))
    window.resize(1200, 800)
    window.show()
    panel = window.open_tool("scatter")
    panel.set_spec(x="X", y="P")
    return panel


def opened(panel):
    from chemsuite.apps.table.plots.export_dialog import PlotExportDialog

    panel.export_dialog()
    return panel.window().findChildren(PlotExportDialog)[-1]


def output(width: int, height: int, **more):
    from chemsuite.apps.table.plots.export import Output

    return Output(width, height, **more)


def thickest(image: QImage, wanted) -> int:
    """The longest run down any column of pixels that are *wanted*."""
    longest = 0
    for x in range(image.width() // 2, image.width() // 2 + 40):
        run = 0
        for y in range(image.height()):
            run = run + 1 if wanted(image.pixelColor(x, y)) else 0
            longest = max(longest, run)
    return longest


@pytest.mark.parametrize("kind", ["png", "tif"])
def test_a_picture_has_the_pixels_and_resolution_asked_for(panel, tmp_path, kind) -> None:
    dialog = opened(panel)
    dialog.formats.set_value(kind)
    dialog.units.set_value("cm")
    dialog.width.setValue(8)
    dialog.dpi.setValue(600)
    dialog.path = str(tmp_path / f"plot.{kind}")
    dialog.accept()
    image = QImage(dialog.path)
    wide, high = panel._drawn_size()
    assert image.width() == round(8 / 2.54 * 600)
    assert image.height() == pytest.approx(image.width() * high / wide, abs=1)
    assert image.dotsPerMeterX() == pytest.approx(600 / 0.0254, abs=1)


def test_lines_and_axes_are_as_wide_in_proportion(panel, tmp_path) -> None:
    line = {"axis": "y", "low": 6.7, "high": None, "note": "", "color": "red"}
    panel.set_spec(references=[line], background=[255, 255, 255])
    panel.references.items[0].setPen("#ff0000", width=3)
    wide, high = panel._drawn_size()
    for scale in (2, 6):
        path = tmp_path / f"{scale}.png"
        assert panel.export(path, output(wide * scale, high * scale))
        image = QImage(str(path))
        red = thickest(image, lambda c: c.red() > 200 and c.green() < 128)
        assert red == pytest.approx(3 * scale, abs=1)
        # the bottom axis's own line is the only thing this dark across the whole width
        axis = thickest(image, lambda c: c.lightness() < 100 and c.red() < 128)
        assert axis >= scale
    assert panel.references.items[0].pen.widthF() == 3  # as before


@pytest.mark.parametrize("split", [None, "Group"])
def test_a_pdf_is_a_drawing_on_a_page_of_its_size(panel, tmp_path, split) -> None:
    panel.set_spec(split=split, label_column="Group", fit=True, fit_band=True)
    dialog = opened(panel)
    dialog.formats.set_value("pdf")
    assert dialog.units.value() == "cm" and not dialog.units.buttons["px"].isEnabled()
    assert not dialog.size_section.is_row_visible(dialog.dpi)
    dialog.width.setValue(8.5)
    assert "8.5 ×" in dialog.verb() and dialog.verb().endswith("cm")
    dialog.path = str(tmp_path / "plot.pdf")
    dialog.accept()
    data = (tmp_path / "plot.pdf").read_bytes()
    box = re.search(rb"/MediaBox \[([^\]]+)\]", data)[1].split()
    wide, high = panel._drawn_size()
    assert float(box[2]) == pytest.approx(8.5 / 2.54 * 72, abs=0.6)
    assert float(box[3]) == pytest.approx(8.5 / 2.54 * 72 * high / wide, abs=0.6)
    assert b"/Subtype /Image" not in data and b"/Font" in data


def test_an_svg_has_its_size_in_print(panel, tmp_path) -> None:
    wide, high = panel._drawn_size()
    assert panel.export(tmp_path / "a.svg", output(wide * 3, high * 3, dpi=300))
    head = (tmp_path / "a.svg").read_text()[:600]
    found = float(re.search(r'width="([\d.]+)cm"', head)[1])
    assert found == pytest.approx(wide * 3 / 300 * 2.54, abs=0.01)
    assert "viewBox" in head


@pytest.mark.parametrize("kind", ["png", "svg", "pdf"])
def test_a_see_through_background(panel, tmp_path, kind) -> None:
    wide, high = panel._drawn_size()
    path = tmp_path / f"a.{kind}"
    assert panel.export(path, output(wide, high, transparent=True))
    if kind == "png":
        assert QImage(str(path)).pixelColor(1, 1).alpha() == 0
    if kind == "svg":
        assert 'fill-opacity="0.0"' in path.read_text()[:1500]


def test_the_file_name(panel, tmp_path, monkeypatch) -> None:
    asked = []

    def choose(_parent, _title, name, kinds):
        asked.append((name, kinds))
        return str(tmp_path / "Assay 1.2"), ""

    monkeypatch.setattr(QFileDialog, "getSaveFileName", choose)
    dialog = opened(panel)
    dialog.formats.set_value("svg")
    dialog.accept()
    assert asked == [("P vs X.svg", "SVG (*.svg)")]
    assert (tmp_path / "Assay 1.2.svg").exists()


def test_limits_and_failures_are_said(panel, tmp_path) -> None:
    dialog = opened(panel)
    dialog.width.setValue(20_000)
    assert "pixels a side" in dialog.status.text() and not dialog.primary.isEnabled()
    dialog.width.setValue(400)
    dialog.path = str(tmp_path / "nowhere" / "plot.png")
    dialog.accept()
    assert "Could not export plot.png" in dialog.status.text() and dialog.isVisible()
    dialog.formats.set_value("pdf")
    dialog.path = str(tmp_path / "nowhere" / "plot.pdf")
    dialog.accept()
    assert "Could not export plot.pdf" in dialog.status.text()
    dialog.path = str(tmp_path / "nowhere" / "plot.svg")
    dialog.formats.set_value("svg")
    dialog.accept()
    assert "Could not export plot.svg" in dialog.status.text()


def test_copy(panel) -> None:
    panel.copy()
    image = QGuiApplication.clipboard().image()
    wide, high = panel._drawn_size()
    assert (image.width(), image.height()) == (2 * wide, 2 * high)


RENDER = """
import sys
import numpy as np
from PySide6.QtWidgets import QApplication
app = QApplication([])
from chemsuite.apps.table.plots.view3d import View3D
plot = View3D()
spots = np.array([[0.0, 0.0, 0.0], [0.6, -0.6, 0.0]])
plot.set_points(spots, np.array([[0.9, 0.1, 0.1, 1.0], [0.1, 0.2, 0.9, 1.0]]), 24.0)
plot.resize(300, 200)
try:
    plot.show()
    for _ in range(20):
        app.processEvents()
except Exception as error:
    print("NO-RHI", type(error).__name__)
    sys.exit(0)
if plot.grabFramebuffer().isNull():
    print("NO-RHI")
    sys.exit(0)
for scale, clear in ((1, False), (4, False), (4, True)):
    image = plot.picture(300 * scale, 200 * scale, clear)
    xy, _ = plot.camera.project(spots, image.width(), image.height())
    x, y = (int(v) for v in xy[0])
    red = [image.pixelColor(i, y).red() - image.pixelColor(i, y).green() > 90
           for i in range(image.width())]
    print("PICTURE", image.width(), image.height(), sum(red), image.pixelColor(1, 1).alpha())
print("AFTER", plot.grabFramebuffer().width() / plot.devicePixelRatioF())
"""


@pytest.mark.skipif(
    sys.platform.startswith("linux") and not os.environ.get("DISPLAY"),
    reason="needs a display for the GPU",
)
def test_a_3d_picture_at_any_size() -> None:
    """On the GPU, which the other tests' offscreen platform does not have."""
    env = {k: v for k, v in os.environ.items() if k != "QT_QPA_PLATFORM"}
    out = subprocess.run(
        [sys.executable, "-c", RENDER], capture_output=True, text=True, env=env, timeout=120,
        cwd=Path(__file__).resolve().parents[4],
    )  # fmt: skip
    assert out.returncode == 0, out.stderr
    if "NO-RHI" in out.stdout:
        pytest.skip("no GPU drawing on this machine")
    lines = [line.split()[1:] for line in out.stdout.splitlines() if line.startswith("PICTURE")]
    small, large, clear = ([int(v) for v in line] for line in lines)
    assert small[:2] == [300, 200] and large[:2] == clear[:2] == [1200, 800]
    assert large[2] == pytest.approx(4 * small[2], rel=0.15)  # a point grows with the picture
    assert small[3] == large[3] == 255 and clear[3] == 0
    assert "AFTER 300.0" in out.stdout
