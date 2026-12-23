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

from chemsuite.chem.conformers import conforge, defaults


def test_defaults_are_the_benchmark_settings(monkeypatch) -> None:
    """Fifty conformers, no energy window, CONFORGE where cdpkit is installed."""
    monkeypatch.setattr(conforge, "available", lambda: True)
    settings = defaults.default_settings()
    assert settings.count == 50 and settings.energy_window is None
    assert settings.method == "conforge"
    monkeypatch.setattr(conforge, "available", lambda: False)
    settings = defaults.default_settings()
    assert settings.count == 50 and settings.energy_window is None
    assert settings.method == "etkdg"
    # ETKDG keeps its clean-up: the energies feed the ΔE and population columns
    assert settings.optimize == "mmff" and settings.prune_rms == 0.5


def test_a_count_can_be_asked_for() -> None:
    assert defaults.default_settings(3).count == 3
    assert defaults.default_settings(3).energy_window is None


def test_shape_alignment_starts_from_the_shared_defaults(monkeypatch) -> None:
    """Shape alignment reads its settings from here, so it cannot drift apart from Generate
    Conformers again (docs/HISTORY.md §7.0b, closed 2026-12-01). The dialog's end is checked in
    tests/apps/table/tools/conformers/test_conformers_ui.py."""
    from chemsuite.apps.table.superpose.run import conformer_settings

    monkeypatch.setattr(conforge, "available", lambda: True)
    assert conformer_settings(12) == defaults.default_settings(12)
    monkeypatch.setattr(conforge, "available", lambda: False)
    assert conformer_settings(12) == defaults.default_settings(12)
