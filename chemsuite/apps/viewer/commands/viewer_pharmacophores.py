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

"""The pharmacophores the viewer's document keeps, for a table that screens its rows by one.

The table never sees a :class:`~chemsuite.apps.viewer.workspace.pharmacophores.Kept` — what it is
shown or hidden with belongs to the viewer. It gets a
:class:`~chemsuite.bridge.protocols.PharmRef` to choose from and, for the one chosen, the
hypothesis as the shared engine's own JSON, which the table reads back with that same engine
(:mod:`chemsuite.chem.pharmacophore`). Plain values alone cross, as every bridge message does.
"""

from __future__ import annotations

import json
from collections.abc import Mapping

from chemsuite.apps.viewer.workspace.pharmacophores import Pharmacophores
from chemsuite.bridge.protocols import PharmRef
from chemsuite.chem.pharmacophore.model import NAMES, Hypothesis
from chemsuite.core.assets import Asset
from chemsuite.core.wording import plural

from .structures import KIND


def refs_in(store: Pharmacophores, assets: Mapping[str, Asset]) -> list[PharmRef]:
    """Every pharmacophore *store* keeps, in the order they were made, named by their protein.

    One whose protein is gone is left out: it is kept so that undoing the protein's removal brings
    it back, but there is nothing to screen in its frame meanwhile.
    """
    found = []
    for kept in store:
        asset = assets.get(kept.protein)
        if asset is None or asset.kind != KIND:
            continue
        found.append(
            PharmRef(
                protein=kept.protein,
                protein_name=asset.name,
                id=kept.id,
                name=kept.name,
                features=len(kept.hypothesis.enabled),
                summary=summary_of(kept.hypothesis),
            )
        )
    return found


def summary_of(hypothesis: Hypothesis) -> str:
    """What a hypothesis holds, in a line a chemist can pick by: ``9 features (5 hydrophobe,
    2 donor, 1 acceptor, 1 aromatic ring), 20 exclusion spheres``, commonest type first."""
    counts: dict[str, int] = {}
    for feature in hypothesis.enabled:
        counts[feature.kind] = counts.get(feature.kind, 0) + 1
    by_type = ", ".join(
        f"{count} {NAMES[kind].lower()}"
        for kind, count in sorted(counts.items(), key=lambda item: (-item[1], item[0]))
    )
    text = plural(len(hypothesis.enabled), "feature")
    if by_type:
        text += f" ({by_type})"
    if hypothesis.exclusions:
        text += f", {plural(len(hypothesis.exclusions), 'exclusion sphere')}"
    return text


def json_in(store: Pharmacophores, protein: str, id: str) -> str | None:
    """The hypothesis *id* as JSON, if it is *protein*'s; None when either has gone."""
    kept = store.get(id)
    if kept is None or kept.protein != protein:
        return None
    return json.dumps(kept.hypothesis.to_json())
