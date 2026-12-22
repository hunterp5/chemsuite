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

from __future__ import annotations

from rdkit import Chem

from chemsuite.apps.table.grid import structure_preview
from tests.gui import gui

pytestmark = gui


def test_the_hover_preview_labels_stereo(qapp, monkeypatch) -> None:
    asked: list[bool] = []
    real = structure_preview.render_png

    def spy(*args, **kwargs) -> bytes:
        asked.append(kwargs.get("stereo_labels", False))
        return real(*args, **kwargs)

    monkeypatch.setattr(structure_preview, "render_png", spy)
    html = structure_preview.preview_html(Chem.MolFromSmiles("C/C=C/C"), "stereo-preview-test")
    assert "data:image/png;base64," in html and asked == [True]
