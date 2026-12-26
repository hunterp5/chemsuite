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
"""Chemistry ▸ 3D ▸ Rank Conformers (GFN2): the dialog, the ranked column and Global Strain.

The ranking itself is the engine's (``tests/chem/qm/test_ensemble.py``); these are the bridge —
that the cost is stated before anything starts, that Global Strain is offered only when there is
something to measure, and that the ranked conformers land in the column with GFN2's label on them.
"""

from __future__ import annotations

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.chem.conformers import energies
from tests.chem.qm.conftest import BANNER, fake_xtb
from tests.gui import gui

pytestmark = gui


def _ensemble(smiles: str, count: int, deltas) -> bytes:
    from chemsuite.core.mols import mol_to_blob

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert len(AllChem.EmbedMultipleConfs(mol, numConfs=count, randomSeed=11)) == count
    energies.annotate(mol, [-10.0 + delta for delta in deltas], "MMFF94")
    return mol_to_blob(mol)


def _pose(smiles: str) -> bytes:
    from chemsuite.core.mols import mol_to_blob

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=9) == 0
    return mol_to_blob(mol)


@pytest.fixture
def chem(window):
    """Two rows with ensembles (3 and 2 conformers), a pose column beside them, and a third row
    with no 3D."""
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.table.model.table.columns import StructureColumn

    smiles = ["CCCCO", "CCCO", "CCO"]
    table = Table()
    table.add_rows({"ID": ["one", "two", "flat"], "SMILES": smiles}, undoable=False)
    table.convert_column("SMILES", "structure")
    conformers = [
        _ensemble("CCCCO", 3, [0.0, 1.0, 50.0]),
        _ensemble("CCCO", 2, [0.0, 2.0]),
        b"",
    ]
    table.add_column("Conformers", StructureColumn.from_parsed(conformers, smiles))
    poses = [_pose("CCCCO"), _pose("CCCO"), b""]
    table.add_column("Poses", StructureColumn.from_parsed(poses, smiles))
    table.history.mark_clean()
    window._install(Workspace(table))
    return window


@pytest.fixture
def xtb(tmp_path, monkeypatch):
    """A stand-in xtb, installed as the one both strain dialogs run."""
    from chemsuite.apps.table.tools.strain import dialog as tool

    program = fake_xtb(
        tmp_path,
        f"""
        held = "--input" in sys.argv
        if "--opt" in sys.argv:
            Path("xtbopt.xyz").write_text(Path("input.xyz").read_text())
            print({BANNER!r}.format(energy=-42.0 if held else -42.1))
        else:
            print({BANNER!r}.format(energy=-42.0))
        """,
    )
    monkeypatch.setattr(tool, "program", lambda _ctx, threads=1: program)
    return program


def test_the_dialog_opens_on_the_conformer_column_and_states_the_cost(chem, xtb) -> None:
    """How many the window keeps is known only once a force field has relaxed them, so the button
    states the most the run can cost."""
    dialog = chem.open_tool("rank_conformers")
    assert dialog.structure.currentText() == "Conformers"
    assert dialog.measure.currentData() == ""  # None: rank only
    assert dialog.primary.text() == "Rank Up to 5 Conformers"


def test_global_strain_is_offered_only_with_something_to_measure(chem, xtb) -> None:
    dialog = chem.open_tool("rank_conformers")
    assert not dialog.global_strain.isEnabled()
    dialog.measure.setCurrentText("Poses")
    assert dialog.global_strain.isEnabled()
    dialog.global_strain.setChecked(True)
    dialog.measure.setCurrentIndex(0)  # back to None
    assert not dialog.global_strain.isChecked(), "it cannot stay on with nothing to measure"


def test_it_says_where_xtb_is_set_up_rather_than_starting_a_job(chem, monkeypatch) -> None:
    from chemsuite.apps.table.tools.strain import dialog as tool
    from chemsuite.chem.qm.errors import NotInstalled

    def absent(_ctx, threads=1):
        raise NotInstalled("xtb was not found.")

    monkeypatch.setattr(tool, "program", absent)
    dialog = chem.open_tool("rank_conformers")
    assert "Settings ▸ External" in dialog.status.text()
    assert not dialog.primary.isEnabled()
    assert dialog.run() is None


def test_it_writes_the_ranked_column_with_gfn2s_label(chem, xtb, qtbot, monkeypatch) -> None:
    from chemsuite.chem.qm import ensemble

    given = [0.0, 1.0, 50.0]  # the first row's third conformer is outside the window
    monkeypatch.setattr(ensemble, "relaxed_energies", lambda mol: given[: mol.GetNumConformers()])
    table = chem.workspace.table
    dialog = chem.open_tool("rank_conformers")
    dialog.run()
    qtbot.waitUntil(lambda: "Conformers (GFN2)" in table.column_names, timeout=60_000)
    one = int(table.oids[0])
    mol = table.column("Conformers (GFN2)").mol(int(table.slots_of([one])[0]))
    assert mol is not None
    assert mol.GetNumConformers() == 2, "the conformer outside the window is left out"
    assert energies.force_field(mol) == "GFN2-xTB"
    assert len(energies.rows(mol)) == 2
    assert table.cell("Conformers (GFN2)", int(table.oids[2])) == ""  # no 3D


def test_the_original_column_is_left_alone_by_default(chem, xtb, qtbot) -> None:
    table = chem.workspace.table
    one = int(table.oids[0])
    before = table.column("Conformers").mol(int(table.slots_of([one])[0]))
    assert before.GetNumConformers() == 3
    chem.open_tool("rank_conformers").run()
    qtbot.waitUntil(lambda: "Conformers (GFN2)" in table.column_names, timeout=60_000)
    after = table.column("Conformers").mol(int(table.slots_of([one])[0]))
    assert after.GetNumConformers() == 3
    assert energies.force_field(after) == "MMFF94", "the generator's own ensemble is untouched"


def test_it_writes_global_strain_for_the_measured_column(chem, xtb, qtbot) -> None:
    table = chem.workspace.table
    dialog = chem.open_tool("rank_conformers")
    dialog.measure.setCurrentText("Poses")
    dialog.global_strain.setChecked(True)
    dialog.run()
    qtbot.waitUntil(lambda: "Global Strain" in table.column_names, timeout=60_000)
    one = int(table.oids[0])
    # the stand-in answers one energy, so every minimum is the same and global == local
    assert table.cell("Global Strain", one) == "62.8"
    assert table.cell("Global Strain", int(table.oids[2])) == ""  # no 3D either side


def test_the_message_leads_with_what_the_tool_exists_to_find_out(chem, xtb) -> None:
    from chemsuite.apps.table.tools.strain.rank_dialog import summary
    from chemsuite.chem.qm.ensemble import RankResults

    ranked = RankResults(blobs=[b"x", b"y"], displays=["", ""], minima=[-42.0, -42.0])
    ranked.relaxed, ranked.outside, ranked.reordered = 7, 3, 2
    ranked.not_3d, ranked.windowless = 1, 1
    ranked.refused.append((4, "it has 1 unpaired electron"))
    said = summary(ranked, None, "Conformers (GFN2)")
    assert "Ranked 7 conformers in 2 rows" in said
    assert "GFN2 put a different conformer first in 2 rows" in said
    assert "3 conformers outside the window" in said
    assert "1 row had no energies to window on" in said
    assert "1 row had no 3D structure" in said
    assert "1 row xtb could not fully do" in said


@pytest.mark.parametrize("during", ["ranking", "strains"])
def test_a_cancel_partway_still_writes_what_was_finished(
    chem, xtb, qtbot, monkeypatch, during: str
) -> None:
    """Either half of the work can be canceled, and ``ctx.run`` hands ``done`` whatever Canceled
    carries — so each partial has to arrive in the shape a finished result has, or the ensembles
    already ranked are thrown away."""
    from chemsuite.chem.qm import ensemble
    from chemsuite.core.jobs import Canceled

    table = chem.workspace.table
    real_rank = ensemble.rank_cells

    if during == "ranking":

        def stop_ranking(cells, *args, **kwargs):
            found = real_rank(cells[:1], *args, **kwargs)  # the first row finished, then a cancel
            raise Canceled(found)

        monkeypatch.setattr(ensemble, "rank_cells", stop_ranking)
    else:

        def stop_strains(*args, **kwargs):
            raise Canceled(None)  # not one pose measured before the cancel landed

        monkeypatch.setattr(
            "chemsuite.apps.table.tools.strain.rank_dialog.strain_cells", stop_strains
        )

    dialog = chem.open_tool("rank_conformers")
    dialog.measure.setCurrentText("Poses")
    dialog.global_strain.setChecked(True)
    dialog.run()
    qtbot.waitUntil(lambda: "Conformers (GFN2)" in table.column_names, timeout=60_000)
    one = int(table.oids[0])
    assert table.cell("Conformers (GFN2)", one) != "", "the ranked row survived the cancel"
    if during == "ranking":
        assert table.cell("Conformers (GFN2)", int(table.oids[1])) == "", "the row never reached"
    else:
        # the ranking is kept, and a Global Strain column of nothing but blanks is not written
        assert "Global Strain" not in table.column_names


def test_nothing_rankable_writes_nothing(chem, xtb) -> None:
    from chemsuite.apps.table.tools.strain.rank_dialog import finish
    from chemsuite.chem.qm.ensemble import RankResults

    table = chem.workspace.table
    dialog = chem.open_tool("rank_conformers")
    oids = table.oids.copy()
    empty = RankResults(blobs=[b""] * len(oids), displays=[""] * len(oids),
                        minima=[float("nan")] * len(oids), not_3d=len(oids))  # fmt: skip
    said: list[str] = []
    dialog.ctx.show_message = said.append
    before = list(table.column_names)
    assert finish(dialog.ctx, oids, empty, None, "Conformers (GFN2)", False, False) == {}
    assert table.column_names == before
    assert "No row's conformers could be ranked" in said[0]
