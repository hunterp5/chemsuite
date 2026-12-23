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

"""Screening throughput, the table screen's gate 5 (``pytest -m bench -s``).

The gates themselves are measured on DUD-E by ``scripts/review/pharm_bench.py screen``, whose
data is never committed (``docs/pharmacophore/h7-review.md``). This stands in for it in the suite:
a small library, screened the way the table screens one — the cheap count filter first, then the
conformers of what it keeps — so a change that makes matching much slower is caught here rather
than on a chemist's 10,000-row table.
"""

from __future__ import annotations

import time

import pytest
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

from chemsuite.chem.pharmacophore import match as mt
from chemsuite.chem.pharmacophore import model as m
from chemsuite.chem.pharmacophore import perceive

pytestmark = pytest.mark.bench

#: a library the size a test can afford, built by varying a few drug-like scaffolds
LIBRARY = [
    "CC(=O)Oc1ccccc1C(=O)O",
    "Cn1c(=O)c2c(ncn2C)n(C)c1=O",
    "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
    "CC(=O)Nc1ccc(O)cc1",
    "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
    "NS(=O)(=O)c1ccc(Nc2nccc(-c3cnc4ccccn34)n2)cc1",
    "COc1ccc2nc(S(=O)Cc3ncc(C)c(OC)c3C)[nH]c2c1",
    "CC(C)(C)NCC(O)c1ccc(O)c(CO)c1",
    "CN1CCC[C@H]1c1cccnc1",
    "OC(=O)c1ccccc1Oc1ccccc1Cl",
]
CONFORMERS = 10


def _embedded(smiles: str) -> Chem.Mol | None:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    mol = Chem.AddHs(mol)
    if not len(AllChem.EmbedMultipleConfs(mol, numConfs=CONFORMERS, randomSeed=0xF00D)):
        return None
    return mol


@pytest.fixture(scope="module")
def library() -> list[Chem.Mol]:
    with rdBase.BlockLogs():
        return [mol for smiles in LIBRARY if (mol := _embedded(smiles)) is not None]


@pytest.fixture(scope="module")
def hypothesis(library: list[Chem.Mol]) -> m.Hypothesis:
    """Imatinib's own features, four of them asked for: a query a few of the others can meet."""
    whole = perceive.hypothesis(library[4], 0)
    kept = tuple(f for f in whole.features if f.kind in (m.DONOR, m.ACCEPTOR, m.RING))[:6]
    return m.Hypothesis(features=kept, required=4)


def test_screening_a_library_keeps_up(library: list[Chem.Mol], hypothesis: m.Hypothesis) -> None:
    """How many compounds a second one core screens, counting both halves of the work."""
    assert len(library) >= 8
    start = time.perf_counter()
    counting = 0.0
    kept, hits = 0, 0
    for mol in library:
        mark = time.perf_counter()
        allowed = mt.possible(hypothesis, perceive.counts(mol))
        counting += time.perf_counter() - mark
        if not allowed:
            continue
        kept += 1
        hits += mt.best_conformer(hypothesis, mol) is not None
    whole = time.perf_counter() - start
    a_second = len(library) / whole
    print(
        f"\n{len(library)} compounds of {CONFORMERS} conformers in {whole:.2f} s: "
        f"{a_second:.1f} a second on one core; the count filter took {counting * 1000:.1f} ms "
        f"in all and kept {kept}, of which {hits} matched"
    )
    assert hits, "nothing matched: the library and the hypothesis no longer suit each other"
    assert a_second > 1.0, f"screening fell to {a_second:.2f} compounds a second"


def test_the_count_filter_is_far_cheaper_than_matching(
    library: list[Chem.Mol], hypothesis: m.Hypothesis
) -> None:
    """What makes a library screen possible at all: deciding a compound cannot match must cost
    a fraction of trying, or there is no point filtering first."""
    start = time.perf_counter()
    for mol in library:
        perceive.counts(mol)
    counting = time.perf_counter() - start
    start = time.perf_counter()
    for mol in library:
        mt.best_conformer(hypothesis, mol)
    matching = time.perf_counter() - start
    print(
        f"\ncounting {counting / len(library) * 1000:.2f} ms a compound against "
        f"matching {matching / len(library) * 1000:.2f} ms: {matching / counting:.0f}× dearer"
    )
    assert matching > 5 * counting
