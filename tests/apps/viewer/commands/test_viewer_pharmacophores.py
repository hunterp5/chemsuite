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

"""What a table may read of the viewer's pharmacophores, over the bridge (H9)."""

from __future__ import annotations

import json

from chemsuite.apps.viewer.commands.viewer_pharmacophores import json_in, refs_in, summary_of
from chemsuite.apps.viewer.workspace.pharmacophores import Pharmacophores
from chemsuite.chem.pharmacophore import model as m
from chemsuite.core.assets import Asset


def hypothesis(name: str = "Pocket") -> m.Hypothesis:
    return m.Hypothesis(
        name=name,
        features=(
            m.Feature.make(m.DONOR, (0.0, 0.0, 0.0)),
            m.Feature.make(m.ACCEPTOR, (4.0, 0.0, 0.0)),
            m.Feature.make(m.HYDROPHOBE, (0.0, 4.0, 0.0)),
            m.Feature.make(m.HYDROPHOBE, (0.0, 0.0, 4.0)),
        ),
        exclusions=(m.Exclusion.make((8.0, 8.0, 8.0)),),
    )


def protein(asset_id: str, name: str) -> Asset:
    """A protein asset of the kind the store keeps: only its id, kind and name are read here."""
    from chemsuite.apps.viewer.commands.structures import KIND

    return Asset(asset_id, KIND, name, b"", {})


def test_what_the_table_is_offered() -> None:
    store = Pharmacophores()
    kept = store.add("p1", hypothesis())
    assets = {"p1": protein("p1", "Kinase")}
    (ref,) = refs_in(store, assets)
    assert ref.protein == "p1"
    assert ref.id == kept.id
    assert ref.features == 4
    assert ref.title == "Kinase ▸ " + kept.name
    assert "2 hydrophobe" in ref.summary and "1 exclusion sphere" in ref.summary


def test_a_pharmacophore_whose_protein_is_gone_is_not_offered() -> None:
    """It is kept so that undoing the protein's removal brings it back, but nothing can be
    screened in a frame that is not there."""
    store = Pharmacophores()
    store.add("p1", hypothesis())
    assert refs_in(store, {}) == []


def test_the_hypothesis_crosses_as_its_own_json() -> None:
    store = Pharmacophores()
    kept = store.add("p1", hypothesis())
    text = json_in(store, "p1", kept.id)
    assert text is not None
    back = m.Hypothesis.from_json(json.loads(text))
    assert [f.kind for f in back.features] == [f.kind for f in kept.hypothesis.features]
    assert len(back.exclusions) == 1


def test_nothing_crosses_for_a_pharmacophore_that_is_not_that_protein_s() -> None:
    store = Pharmacophores()
    kept = store.add("p1", hypothesis())
    assert json_in(store, "p2", kept.id) is None
    assert json_in(store, "p1", "no-such-id") is None


def test_the_summary_names_the_commonest_type_first() -> None:
    assert summary_of(hypothesis()).startswith("4 features (2 hydrophobe,")
    assert summary_of(m.Hypothesis()) == "0 features"
