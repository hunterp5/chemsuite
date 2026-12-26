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

"""The Qt test setup (:mod:`tests.gui`) for the GUI tests in this folder. Prepare and Inspect
run without a ligand pKa model here (ligands as drawn), so the protein tests stay quick;
:mod:`tests.apps.viewer.prepare.test_ligand_pka` covers the model."""

import pytest

from tests.gui import (  # noqa: F401 (fixtures pytest finds here)
    clear_clipboard,
    collect_on_the_gui_thread,
    delete_leftover_windows,
    graphics_state,
    no_held_modifiers,
    no_modal_dialogs,
    no_programs,
    private_settings,
    qapp_cls,
)
from tests.table_window import window  # noqa: F401


@pytest.fixture(autouse=True)
def no_ligand_pka(monkeypatch):
    from chemsuite.apps.viewer.commands.prepare import ligand_pka as pka_model

    monkeypatch.setattr(pka_model, "ligand_pka", lambda _options: None)
