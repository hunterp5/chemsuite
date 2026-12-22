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
"""Showing an annotated region's color on a protein, and taking it away again.

A region colors the ribbon only (``Display.ribbon``): its atoms keep their own colors, so the
side chains in a pocket stay readable. Nothing has to be remembered to take it away: the ribbon
follows its atoms again, or takes the color of the region around it (the αC Glu in the αC
helix). Whether a region shows is read from the ribbon itself (:func:`showing`), never stored,
so coloring its atoms by a scheme or by hand simply turns it off.

Documents saved before 2026-12-21 have the color on the region's carbons, with what each carbon
wore before (``FamilyRegions.painted``). :func:`lift` moves such a color to the ribbon.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from ..look.display import Display
from .regions import FamilyRegions, KeptRegion, ident, residues_of
from .session import WorkbenchSession

RGB = tuple[int, int, int]


@dataclass(frozen=True, eq=False)
class Layer:
    """One region of a domain as the ribbon has it now."""

    region: KeptRegion
    residues: np.ndarray  # those still in the structure
    clear: np.ndarray  # those no shown region above it covers
    on: bool  # whether its color shows


def region_atoms(shown: Display, residues: np.ndarray) -> np.ndarray:
    """The atoms of *residues* that are drawn (the alternate locations chosen)."""
    return np.flatnonzero(np.isin(shown.structure.residue_of, residues) & shown.active)


def _packed(rgb: RGB) -> int:
    return rgb[0] << 16 | rgb[1] << 8 | rgb[2]


def showing(shown: Display, residues: np.ndarray, rgb: RGB) -> bool:
    """Whether the ribbon of every one of *residues* wears *rgb* (False for no residues)."""
    return bool(len(residues)) and bool((shown.ribbon[residues] == _packed(rgb)).all())


def show(session: WorkbenchSession, protein: str, residues: np.ndarray, rgb: RGB) -> None:
    """Color the ribbon of *residues* of *protein* in *rgb*."""
    if session.display(protein) is not None and len(residues):
        session.paint_ribbon(protein, residues, _packed(rgb))


def hide(
    session: WorkbenchSession,
    protein: str,
    residues: np.ndarray,
    rgb: RGB,
    under: RGB | np.ndarray | None = None,
) -> None:
    """Take *rgb* off the ribbon of *residues* where it still shows, leaving the color of the
    region *under* it (0xRRGGBB for each of *residues*, -1 for none, where they differ), or
    else the atoms' own."""
    shown = session.display(protein)
    if shown is None:
        return
    on = shown.ribbon[residues] == _packed(rgb)
    if on.any():
        if isinstance(under, np.ndarray):
            left: int | np.ndarray = under[on]
        else:
            left = -1 if under is None else _packed(under)
        session.paint_ribbon(protein, residues[on], left)


def layers(regions: Sequence[KeptRegion]) -> list[int]:
    """The indices of *regions* from the top one down: where two share residues, the smaller
    one's color shows (the later one's, when they are as large)."""
    return sorted(range(len(regions)), key=lambda k: (len(regions[k].uids), -k))


def read(shown: Display, regions: Sequence[KeptRegion]) -> list[Layer]:
    """What of each of *regions* (one domain's) is to be seen, read from *shown*'s ribbon,
    from the top one down. A region shows when every residue of it that no shown region above
    it covers wears its color; one covered whole counts as shown."""
    covered = np.zeros(shown.structure.n_residues, bool)
    out = []
    for k in layers(regions):
        region = regions[k]
        residues = residues_of(shown.structure, region)
        clear = residues[~covered[residues]]
        on = bool(len(residues)) and (not len(clear) or showing(shown, clear, region.rgb))
        out.append(Layer(region, residues, clear, on))
        if on:
            covered[residues] = True
    return out


def under(shown: Display, read_layers: Sequence[Layer], key: str) -> np.ndarray:
    """What each residue of region *key* wears once its color is off: the color of the next
    shown region under it there, -1 where there is none."""
    ribbon = np.full(shown.structure.n_residues, -1, np.int64)
    at = next(k for k, layer in enumerate(read_layers) if layer.region.key == key)
    for layer in reversed(read_layers[at + 1 :]):  # the bottom one first
        if layer.on:
            ribbon[layer.residues] = _packed(layer.region.rgb)
    return ribbon[read_layers[at].residues]


def lift(session: WorkbenchSession, kept: FamilyRegions) -> None:
    """Move the regions' colors an older document has on its carbons to the ribbon: the
    carbons get back what they wore, except where they were colored since."""
    for shown in session.displays:
        old: list[tuple[KeptRegion, dict[int, int]]] = []
        for record in kept.of(shown.id):
            for number, domain in enumerate(record.domains):
                for region in domain.regions:
                    name = ident(record.protein, record.chain, number, region.key)
                    covered = kept.painted.pop(name, None)
                    if covered:
                        old.append((region, dict(covered)))
        if old:
            _lift(session, shown, old)


def _lift(
    session: WorkbenchSession, shown: Display, old: list[tuple[KeptRegion, dict[int, int]]]
) -> None:
    s = shown.structure
    rgb = np.clip(np.round(shown.colours[:, :3] * 255), 0, 255).astype(np.int64)
    worn = rgb[:, 0] << 16 | rgb[:, 1] << 8 | rgb[:, 2]
    ribbon = np.full(s.n_residues, -1, np.int64)
    for region, _ in old:
        anchors = s.indices(np.array(region.uids, np.int64))
        anchors = anchors[anchors >= 0]
        on = anchors[worn[anchors] == _packed(region.rgb)]
        ribbon[s.residue_of[on]] = _packed(region.rgb)
    # an atom under two regions goes back one region at a time, whichever was painted last
    changed = np.zeros(s.n_atoms, bool)
    for _ in old:
        for region, covered in old:
            uids = np.array(list(covered), np.int64)
            index = s.indices(uids)
            for uid, i in zip(uids.tolist(), index.tolist(), strict=True):
                if i >= 0 and worn[i] == _packed(region.rgb):
                    worn[i] = covered.pop(uid)
                    changed[i] = True
    atoms = np.flatnonzero(changed)
    if len(atoms):
        rows = np.stack([worn[atoms] >> 16, worn[atoms] >> 8 & 255, worn[atoms] & 255], 1) / 255
        session.paint(shown.id, atoms, rows)
    residues = np.flatnonzero(ribbon >= 0)
    if len(residues):
        session.paint_ribbon(shown.id, residues, ribbon[residues])
