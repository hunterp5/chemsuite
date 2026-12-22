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
import pytest

from chemsuite.apps.table.analysis.scaffold_clusters import find_scaffolds, scaffold_clusters
from chemsuite.core.jobs import Cancelled, CancelToken

CELLS = [
    "Cc1ccccc1",  # 0 benzene
    "c1ccccc1",  # 1 benzene, the bare scaffold: the center
    "CCc1ccccc1O",  # 2 benzene
    "Cc1ccncc1",  # 3 pyridine: generic merges it with benzene
    "CCO",  # 4 acyclic
    "CCCCN",  # 5 acyclic
    None,  # 6 blank
    "not a smiles",  # 7 unreadable
    "O=C1CCCCN1",  # 8 piperidinone: strict drops the C=O
    "C1CCNCC1",  # 9 piperidine
]


def _labels(kind):
    return scaffold_clusters(find_scaffolds(CELLS, kind))


def test_murcko_groups_by_scaffold() -> None:
    found = find_scaffolds(CELLS, "murcko")
    assert found.smiles[0] == found.smiles[2] == "c1ccccc1"
    assert found.smiles[4] == found.smiles[5] == "" and found.smiles[6] is None
    clusters = scaffold_clusters(found)
    labels = clusters.labels
    assert labels[0] == labels[1] == labels[2] != labels[3]
    assert labels[4] == labels[5] >= 0  # acyclics: one shared cluster
    assert labels[6] == labels[7] == -1
    assert labels[8] != labels[9]  # the C=O is part of the Murcko scaffold
    assert clusters.centres[1] and not clusters.centres[0]  # fewest heavy atoms
    assert clusters.centres.sum() == clusters.count
    assert labels[0] == 0  # the largest cluster is numbered first


def test_generic_and_strict_merge() -> None:
    generic = _labels("generic").labels
    assert generic[0] == generic[3]  # pyridine and benzene: one cyclic skeleton
    strict = _labels("strict").labels
    assert strict[8] == strict[9] and strict[0] != strict[3]
    both = _labels("strict_generic").labels
    assert both[0] == both[3] == both[8] == both[9]


def test_unknown_kind_and_cancel() -> None:
    with pytest.raises(ValueError, match="unknown scaffold kind"):
        find_scaffolds(CELLS, "bogus")
    token = CancelToken()
    token.cancel()
    with pytest.raises(Cancelled):
        find_scaffolds(CELLS, cancel=token)
