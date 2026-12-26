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

"""Pictures at their printed size: every length here is read back out of the file written."""

from __future__ import annotations

import json
import math
import re
import zlib
from dataclasses import replace
from xml.etree import ElementTree as ET

import pytest
from PySide6.QtGui import QColor, QGuiApplication, QImage

from chemsuite.chem.sketch import edits, reaction, style
from chemsuite.chem.sketch.convert import from_text, to_smiles
from chemsuite.chem.sketch.model import ArrowKind, Look, Order, Sketch, Stereo
from chemsuite.chem.sketch.style import ACS, STYLES, Style
from chemsuite.ui.sketcher import SketcherDialog, clipboard, export, image_dialog, menus

WIDE = Style(bond=20, line=1.1, bold=3, margin=1, hash=3, spacing=15, label=8)
RED = style.COLORS["Red"]


@pytest.fixture
def dialog(qapp):
    window = SketcherDialog("")
    yield window
    window.close()


def options(sizes: Style = ACS, **more) -> export.Options:
    return export.Options(style=export.CUSTOM, custom=sizes, **more)


def picture(dialog, smiles_or_sketch, sizes: Style = ACS, **more) -> export.Picture:
    sketch = from_text(smiles_or_sketch) if isinstance(smiles_or_sketch, str) else smiles_or_sketch
    return export.lay_out(dialog.canvas, sketch, options(sizes, **more))


Stroke = tuple[float, list[tuple[float, float]]]  # width and points, in points of the page


def svg_strokes(data: bytes) -> tuple[list[Stroke], list[list[tuple[float, float]]], float]:
    """(lines, filled polygons, page width) of an SVG, by its stated size in millimeters."""
    root = ET.fromstring(data)
    wide = float(root.get("width").removesuffix("mm")) * 72 / 25.4
    unit = wide / float(root.get("viewBox").split()[2])
    lines, shapes = [], []
    space = "{http://www.w3.org/2000/svg}"
    for group in root.iter(f"{space}g"):
        matrix = re.match(r"matrix\((.*)\)", group.get("transform", ""))
        if matrix is None:
            continue
        a, _b, _c, _d, e, f = map(float, matrix.group(1).split(","))

        def points(text, a=a, e=e, f=f):
            pairs = (pair.split(",") for pair in text.split())
            return [((float(x) * a + e) * unit, (float(y) * a + f) * unit) for x, y in pairs]

        for line in group.findall(f"{space}polyline"):
            lines.append((float(group.get("stroke-width")) * a * unit, points(line.get("points"))))
        for shape in group.findall(f"{space}polygon"):
            shapes.append(points(shape.get("points")))
    return lines, shapes, wide


def pdf_strokes(data: bytes) -> tuple[list[Stroke], tuple[float, float]]:
    """(lines, page size) of a PDF: its matrices and path operators, followed."""
    box = re.search(rb"MediaBox \[0 0 ([\d.]+) ([\d.]+)\]", data)
    for found in re.finditer(rb"stream\r?\n(.*?)endstream", data, re.S):
        try:
            body = zlib.decompress(found.group(1)).decode("latin-1")
        except zlib.error:
            continue
        if " cm" in body:
            break
    scale, x0, y0, sign, width, kept, numbers, path, lines = 1.0, 0.0, 0.0, 1.0, 0.0, [], [], [], []
    for word in body.split():
        if re.fullmatch(r"[-+.\d]+", word):
            numbers.append(float(word))
            continue
        if word == "q":
            kept.append((scale, x0, y0, sign, width))
        elif word == "Q":
            scale, x0, y0, sign, width = kept.pop()
        elif word == "cm":
            a, _b, _c, d, e, f = numbers[-6:]
            x0, y0 = x0 + e * scale, y0 + f * scale * sign
            sign = sign if d > 0 else -sign
            scale *= a
        elif word == "w":
            width = numbers[-1] * scale
        elif word in ("m", "l"):
            path = [] if word == "m" else path
            path.append((x0 + numbers[-2] * scale, y0 + numbers[-1] * scale * sign))
        elif word == "S":
            lines.append((width, path))
        numbers = []
    return lines, (float(box.group(1)), float(box.group(2)))


def length(line: Stroke) -> float:
    return math.dist(line[1][0], line[1][-1])


@pytest.mark.parametrize("sizes", [ACS, STYLES["RSC"], WIDE], ids=["acs", "rsc", "custom"])
def test_bonds_are_as_long_and_as_thick_as_the_style_says(dialog, sizes):
    shown = picture(dialog, "CCCC", sizes)
    svg, _shapes, _wide = svg_strokes(export.file_bytes(shown, "svg"))
    pdf, _page = pdf_strokes(export.file_bytes(shown, "pdf"))
    for lines in (svg, pdf):
        assert len(lines) == 3
        for line in lines:
            assert length(line) == pytest.approx(sizes.bond, rel=2e-3)
            assert line[0] == pytest.approx(sizes.line, rel=2e-3)


@pytest.mark.parametrize("sizes", [ACS, WIDE], ids=["acs", "custom"])
def test_bold_bonds_wedges_and_double_bonds_measure_right(dialog, sizes):
    sketch = from_text("CC")
    bid = min(sketch.bonds)
    change = edits.Change(sketch, "x")

    def written():
        return svg_strokes(export.file_bytes(picture(dialog, sketch, sizes), "svg"))

    style.set_look(change, [bid], Look.BOLD)
    ((width, _points),), _, _ = written()
    assert width == pytest.approx(sizes.bold, rel=2e-3)
    edits.click_bond(change, bid, Order.SINGLE, Stereo.WEDGE)
    _, ((_tip, one, other),), _ = written()
    assert math.dist(one, other) == pytest.approx(1.5 * sizes.bold, rel=2e-3)
    edits.set_bond_order(change, bid, Order.DOUBLE)
    (first, second), _, _ = written()
    apart = math.dist(first[1][0], second[1][0])
    assert apart == pytest.approx(sizes.bond * sizes.spacing / 100, rel=2e-3)


@pytest.mark.parametrize("sizes", [ACS, STYLES["RSC"], WIDE], ids=["acs", "rsc", "custom"])
@pytest.mark.parametrize("wedge", [True, False], ids=["wedge", "even"])
def test_hashes_are_as_far_apart_as_the_style_says_with_square_ends(dialog, sizes, wedge):
    sketch = from_text("CC")
    bid = min(sketch.bonds)
    change = edits.Change(sketch, "x")
    if wedge:
        edits.click_bond(change, bid, Order.SINGLE, Stereo.HASH)
    else:
        style.set_look(change, [bid], Look.HASHED)
    data = export.file_bytes(picture(dialog, sketch, sizes), "svg")
    lines, _, _ = svg_strokes(data)
    middles = [((a[0] + b[0]) / 2, (a[1] + b[1]) / 2) for _width, (a, b) in lines]
    gaps = [math.dist(p, q) for p, q in zip(middles, middles[1:], strict=False)]
    assert len(gaps) >= 3 and gaps == pytest.approx([sizes.hash] * len(gaps), rel=5e-3)
    widest = 1.5 * sizes.bold if wedge else sizes.bold
    assert max(map(length, lines)) == pytest.approx(widest, rel=5e-3)
    drawn = [g for g in ET.fromstring(data).iter("{http://www.w3.org/2000/svg}g")
             if g.find("{http://www.w3.org/2000/svg}polyline") is not None]  # fmt: skip
    assert {g.get("stroke-linecap") for g in drawn} == {"butt"}


def test_a_png_prints_at_its_size(dialog, tmp_path):
    shown = picture(dialog, "CCCC")
    path = tmp_path / "a.png"
    path.write_bytes(export.file_bytes(shown, "png", 600))
    image = QImage(str(path))
    assert image.dotsPerMeterX() == pytest.approx(600 / 0.0254, abs=1)
    printed = image.width() / image.dotsPerMeterX() / 0.0254 * 72
    assert printed == pytest.approx(shown.width, abs=72 / 600 + 1e-3)
    assert image.pixelColor(0, 0) == QColor("white")


def test_a_transparent_png_has_no_paper(dialog):
    image = QImage.fromData(export.file_bytes(picture(dialog, "CCO"), "png", 300, True), "PNG")
    assert image.pixelColor(0, 0).alpha() == 0
    assert any(image.pixelColor(x, y).alpha() for x in range(image.width())
               for y in range(image.height()))  # fmt: skip


def test_everything_is_on_the_page(dialog):
    shown = picture(dialog, "OCC(=O)Nc1ccc(S(N)(=O)=O)cc1")
    lines, (wide, high) = pdf_strokes(export.file_bytes(shown, "pdf"))
    assert wide >= shown.width and high >= shown.height
    for width, points in lines:
        for x, y in points:
            assert width / 2 <= x <= wide - width / 2 and width / 2 <= y <= high - width / 2


def test_letters_are_outlines_and_nothing_is_painted_behind_them(dialog):
    data = export.file_bytes(picture(dialog, "CCO"), "svg").decode()
    assert "<text" not in data and "#ffffff" not in data and "<rect" not in data


def test_colors_given_by_the_user_win_and_the_rest_is_black_or_by_element(dialog):
    sketch = from_text("CCO")
    plain = export.file_bytes(picture(dialog, sketch), "svg").decode()
    assert set(re.findall(r"#[0-9a-f]{6}", plain)) == {"#000000"}
    colored = export.file_bytes(picture(dialog, sketch, by_element=True), "svg").decode()
    assert "#ff0000" in colored
    style.set_color(edits.Change(sketch, "x"), sketch.atoms, sketch.bonds, RED)
    given = export.file_bytes(picture(dialog, sketch, by_element=True), "svg").decode()
    assert RED in given and "#ff0000" not in given


def test_too_large_an_image_is_refused(dialog):
    with pytest.raises(ValueError, match="too large"):
        export.image(picture(dialog, "C" * 150, STYLES["Slide"]), 20000)


# -- options ---------------------------------------------------------------------------------------


def test_options_are_remembered_and_damaged_ones_are_not_used(dialog):
    from chemsuite.ui.shell.settings_hub import settings_hub

    mine = options(WIDE, by_element=True, format="pdf", dpi=1200, transparent=True)
    mine.save()
    assert export.Options.load() == mine
    for bad in ({"style": "Nature"}, {"style": "Custom", "bond": 0}, {"dpi": "many", "format": 3}):
        settings_hub().user.tool_options["sketcher-image"] = bad
        assert export.Options.load() == export.Options()


def test_custom_sizes_outlive_an_export_in_a_journals_style(dialog, tmp_path):
    dialog.canvas.set_sketch(from_text("CC"))
    options(WIDE).save()
    window = image_dialog.ImageDialog(dialog, dialog.canvas)
    window.fields["bold"].setValue(0.5)  # thinner than the line: not worth remembering
    window.style_box.setCurrentText("RSC")
    window.path = str(tmp_path / "a.svg")
    window.accept()
    kept = export.Options.load()
    assert (kept.style, kept.sizes, kept.custom) == ("RSC", STYLES["RSC"], WIDE)
    again = image_dialog.ImageDialog(dialog, dialog.canvas)
    again.style_box.setCurrentText(export.CUSTOM)
    assert again.options().sizes == WIDE


def test_the_dialog_exports_the_selection_in_the_chosen_style(dialog, tmp_path):
    dialog.canvas.set_sketch(from_text("CCCC.O"))
    dialog.canvas.select_atoms(
        [a for a, v in dialog.canvas.sketch.atoms.items() if v.symbol == "C"]
    )
    window = image_dialog.ImageDialog(dialog, dialog.canvas)
    window.style_box.setCurrentText("RSC")
    window.path = str(tmp_path / "out.svg")
    window.accept()
    lines, _, _ = svg_strokes((tmp_path / "out.svg").read_bytes())
    assert [round(length(line), 1) for line in lines] == [12.2] * 3
    assert export.Options.load().style == "RSC"


def test_typing_a_size_makes_the_style_custom_and_a_bad_one_stops_the_export(dialog):
    dialog.canvas.set_sketch(from_text("CC"))
    window = image_dialog.ImageDialog(dialog, dialog.canvas)
    window.fields["line"].setValue(1.0)
    assert window.style_box.currentText() == export.CUSTOM and window.primary.isEnabled()
    window.fields["bold"].setValue(0.5)
    assert not window.primary.isEnabled() and "bold width" in window.status.text()
    window.style_box.setCurrentText("ACS 1996")
    assert window.primary.isEnabled() and window.fields["bold"].value() == 2


def test_a_file_that_cannot_be_written_is_said_and_the_dialog_stays(dialog, tmp_path, monkeypatch):
    told = []
    monkeypatch.setattr(image_dialog.ask, "tell", lambda *a, **k: told.append(a[2]))
    dialog.canvas.set_sketch(from_text("CC"))
    window = image_dialog.ImageDialog(dialog, dialog.canvas)
    window.path = str(tmp_path / "no such folder" / "a.svg")
    window.accept()
    assert told == ["The image was not saved."] and not window.result()


# -- the sketcher ----------------------------------------------------------------------------------


def _menu(dialog, *titles):
    menu = next(a for a in dialog.menu_bar.actions() if a.text() == "&Object").menu()
    menu.aboutToShow.emit()
    for title in titles[:-1]:
        menu = next(a for a in menu.actions() if a.text() == title).menu()
    return next(a for a in menu.actions() if a.text() == titles[-1])


def test_the_object_menu_styles_and_colors_the_selection(dialog):
    canvas = dialog.canvas
    canvas.set_sketch(from_text("CCO"))
    assert not _menu(dialog, "&Bond Style").isEnabled()
    first, second, _oxygen = sorted(canvas.sketch.atoms)
    canvas.select_atoms([first, second])
    _menu(dialog, "&Bond Style", "Bold").trigger()
    _menu(dialog, "&Color", "Red").trigger()
    assert [b.look for _, b in sorted(canvas.sketch.bonds.items())] == [Look.BOLD, Look.PLAIN]
    assert [a.color for _, a in sorted(canvas.sketch.atoms.items())] == [RED, RED, ""]
    assert _menu(dialog, "&Color", "Red").isChecked()
    assert "A structure does not keep colors or bold" in dialog.info.text()
    canvas.undo()
    canvas.undo()
    assert not style.lost(canvas.sketch) and not dialog.info.text()


def test_copy_and_paste_in_the_sketcher_keeps_colors_and_styles(dialog):
    canvas = dialog.canvas
    canvas.set_sketch(from_text("CCO"))
    canvas.edit("x", lambda ch: style.set_color(ch, ch.sketch.atoms, [], RED))
    canvas.edit("x", lambda ch: style.set_look(ch, ch.sketch.bonds, Look.DASHED))
    assert canvas.copy()
    canvas.set_sketch(from_text("N"))
    assert canvas.paste()
    new = [a for a in canvas.sketch.atoms.values() if a.symbol != "N"]
    assert [a.color for a in new] == [RED] * 3
    assert {b.look for b in canvas.sketch.bonds.values()} == {Look.DASHED}
    note = QGuiApplication.clipboard().mimeData().data(clipboard.OWN_FORMAT).data()
    assert len(json.loads(note)["atoms"]) == 3


def test_copy_and_paste_in_the_sketcher_keeps_a_reaction_as_drawn(dialog):
    canvas = dialog.canvas
    canvas.set_sketch(reaction.from_text("CCO>>CC=O"))
    ((rid, arrow),) = canvas.sketch.arrows.items()
    failed = replace(arrow, kind=ArrowKind.FAILED)
    canvas.edit("x", lambda ch: ch.set_arrow(rid, failed))
    canvas.edit("x", lambda ch: ch.add_arrow(arrow.moved(0, -3)))  # not one reaction any more
    canvas.edit("x", lambda ch: style.set_color(ch, ch.sketch.atoms, [], RED))
    assert canvas.copy()
    canvas.set_sketch(Sketch())
    assert canvas.paste()
    assert {a.color for a in canvas.sketch.atoms.values()} == {RED}
    kinds = [a.kind for a in canvas.sketch.arrows.values()]
    assert kinds == [ArrowKind.FAILED, ArrowKind.PLAIN]


def test_align_is_offered_for_two_molecules_and_distribute_for_three(dialog):
    canvas = dialog.canvas
    canvas.set_sketch(from_text("CC.CCC.CCCC"))
    canvas.select_atoms(list(canvas.sketch.fragment(min(canvas.sketch.atoms))))
    assert not _menu(dialog, "&Align").isEnabled()
    canvas.select_atoms(canvas.sketch.atoms)
    assert _menu(dialog, "&Distribute").isEnabled()
    _menu(dialog, "&Align", "Left Edges").trigger()
    lefts = [box[0] for *_, box in edits.pieces(canvas.sketch, canvas.sketch.atoms)]
    assert lefts == pytest.approx([lefts[0]] * 3)
    assert canvas.history.undo_name == "Align"
    assert to_smiles(canvas.sketch) == "CC.CCC.CCCC"


def test_file_has_export_image_and_it_opens(dialog):
    assert menus.export_image(dialog, dialog.canvas) is None
    dialog.canvas.set_sketch(from_text("CCO"))
    window = menus.export_image(dialog, dialog.canvas)
    assert window.isVisible() and window.preview.picture is not None
    window.reject()


def test_stereo_labels_do_not_lie_on_each_other(dialog):
    morphine = "CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5"
    page = picture(dialog, morphine).page
    spots = [at for _text, at in page.stereo]
    assert len(spots) == 5
    assert min(math.dist(p, q) for i, p in enumerate(spots) for q in spots[:i]) > 0.5
