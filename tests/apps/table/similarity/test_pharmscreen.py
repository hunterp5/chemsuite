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

"""Screening a library file against a 3D pharmacophore (H10)."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.apps.table.similarity import pharm3d, pharmscreen
from chemsuite.apps.table.superpose.model import reference_id_of
from chemsuite.chem.pharmacophore import match as matching
from chemsuite.chem.pharmacophore import perceive
from chemsuite.core.jobs import CancelToken
from chemsuite.core.mols import mol_from_blob

#: the compound the hypothesis is made of, then others that cannot meet it and one that might
WANTED = "CC(=O)Nc1ccc(O)cc1"
LIBRARY = [
    ("paracetamol", WANTED),
    ("ethanol", "CCO"),
    ("benzene", "c1ccccc1"),
    ("hexane", "CCCCCC"),
    ("phenol", "Oc1ccccc1"),
    ("acetanilide", "CC(=O)Nc1ccccc1"),
    ("water", "O"),
    ("toluene", "Cc1ccccc1"),
]


def embedded(smiles: str, conformers: int = 1) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert len(AllChem.EmbedMultipleConfs(mol, numConfs=conformers, randomSeed=0xF00D))
    return mol


@pytest.fixture(scope="module")
def hypothesis():
    """Everything paracetamol can do, asking for four of it, so another conformer can qualify."""
    return replace(perceive.hypothesis(embedded(WANTED), name="Test"), required=4)


@pytest.fixture(scope="module")
def library(tmp_path_factory) -> Path:
    """The library as an SDF with 3D coordinates and a name column, as a vendor file comes."""
    path = tmp_path_factory.mktemp("library") / "library.sdf"
    writer = Chem.SDWriter(str(path))
    for name, smiles in LIBRARY:
        mol = embedded(smiles)
        mol.SetProp("_Name", name)
        mol.SetProp("Catalog ID", name.upper()[:4])
        writer.write(mol)
    writer.close()
    return path


#: what an SDF's ``_Name`` is read into
TITLE = "Title"


def names(hits) -> list[str]:
    return [hits.table.cell(TITLE, int(oid)) for oid in hits.table.oids]


def test_a_library_is_screened_and_the_hits_come_back_best_first(library, hypothesis) -> None:
    hits = pharmscreen.screen_file(library, hypothesis, pharm3d.Settings(conformers=5))
    assert hits.scanned == len(LIBRARY)
    assert hits.readable == len(LIBRARY)
    assert len(hits) >= 1
    fits = [float(hits.table.cell(pharm3d.SCORE_COLUMN, int(oid))) for oid in hits.table.oids]
    assert fits == sorted(fits, reverse=True), "the hits come back best fit first"
    assert all(f > 0.0 for f in fits)
    assert pharm3d.MATCHED_COLUMN in hits.table.column_names
    assert pharm3d.RMSD_COLUMN in hits.table.column_names


def test_the_file_s_own_columns_come_with_the_hits(library, hypothesis) -> None:
    hits = pharmscreen.screen_file(library, hypothesis, pharm3d.Settings(conformers=5))
    assert "Catalog ID" in hits.table.column_names
    assert any(hits.table.cell("Catalog ID", int(oid)) for oid in hits.table.oids)


def test_the_prefilter_rules_compounds_out_before_any_conformer(library, hypothesis) -> None:
    """Gate 6, on a file: water and hexane cannot carry the hypothesis's features, so they never
    reach the matcher."""
    hits = pharmscreen.screen_file(library, hypothesis, pharm3d.Settings(conformers=5))
    assert hits.considered < hits.readable, "the counts ruled something out"
    assert hits.dropped == hits.readable - hits.considered
    assert hits.matched >= len(hits)


def test_the_prefilter_drops_nothing_the_matcher_would_hit(library, hypothesis) -> None:
    """The gate itself: every compound the full matcher hits must survive the counts."""
    with_filter = set(names(pharmscreen.screen_file(library, hypothesis,
                                                    pharm3d.Settings(conformers=5))))  # fmt: skip
    without = set()
    for name, smiles in LIBRARY:
        mol = embedded(smiles, conformers=5)
        if matching.best_conformer(hypothesis, mol, matching.GUESSES) is not None:
            without.add(name)
    assert without <= with_filter, f"the prefilter dropped {without - with_filter}"


def test_keep_the_best_few_only(library, hypothesis) -> None:
    every = pharmscreen.screen_file(library, hypothesis, pharm3d.Settings(conformers=5), top_k=0)
    best = pharmscreen.screen_file(library, hypothesis, pharm3d.Settings(conformers=5), top_k=1)
    assert len(best) == 1
    assert len(every) >= len(best)
    assert names(best)[0] == names(every)[0], "the one kept is the best of them"


def test_a_threshold_keeps_only_what_reaches_it(library, hypothesis) -> None:
    hits = pharmscreen.screen_file(
        library, hypothesis, pharm3d.Settings(conformers=5), threshold=0.99
    )
    for oid in hits.table.oids:
        assert float(hits.table.cell(pharm3d.SCORE_COLUMN, int(oid))) >= 0.99


def test_the_poses_can_be_kept_and_name_their_asset(library, hypothesis) -> None:
    hits = pharmscreen.screen_file(
        library,
        hypothesis,
        pharm3d.Settings(conformers=5),
        asset_id="pharm-7",
        pose_column="Pose",
    )
    assert "Pose" in hits.table.column_names
    blobs = hits.table.column("Pose").worker_inputs(np.arange(len(hits.table)))
    kept = [mol_from_blob(b) for b in blobs if b]
    assert kept, "a hit kept its aligned pose"
    assert all(reference_id_of(mol) == "pharm-7" for mol in kept)
    assert all(mol.GetNumConformers() == 1 for mol in kept)


def test_a_cancelled_scan_says_so_and_keeps_what_it_had(library, hypothesis) -> None:
    """The file is never read twice: a stopped scan returns what it has rather than nothing."""
    token = CancelToken()
    token.cancel()
    hits = pharmscreen.screen_file(
        library, hypothesis, pharm3d.Settings(conformers=5), cancel=token
    )
    assert hits.cancelled
    assert not len(hits)  # it was stopped before reading anything


def test_the_scan_reports_its_way_through_the_file(library, hypothesis) -> None:
    """Progress is through the file, not a count of molecules: a catalog's length is not known
    until it has been read."""
    seen: list[tuple[int, int]] = []
    hits = pharmscreen.screen_file(
        library,
        hypothesis,
        pharm3d.Settings(conformers=5),
        progress=lambda done, total: seen.append((done, total)),
    )
    assert seen, "the reader reported its way through"
    assert not hits.cancelled
    assert len(hits) >= 1


def test_a_file_with_no_structures_says_so(tmp_path, hypothesis) -> None:
    path = tmp_path / "numbers.csv"
    path.write_text("ID,Value\nA,1\nB,2\n")
    with pytest.raises(ValueError, match="no structure column"):
        pharmscreen.screen_file(path, hypothesis)


def test_a_hypothesis_that_cannot_place_a_molecule_is_refused(library, hypothesis) -> None:
    from chemsuite.chem.pharmacophore import model as m

    with pytest.raises(ValueError, match="three features"):
        pharmscreen.screen_file(library, m.Hypothesis(features=hypothesis.features[:2]))
