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

"""How a window's panes are arranged, as a tree that is saved as plain JSON.

A window has a central widget (the table, the 3D view) with up to four areas around it
(``left``, ``right``, ``bottom``, ``top``). Each area holds one tree:

* :class:`Tabs`, a leaf: one or more panes sharing a space as tabs (one pane is a leaf with
  one tab), and which of them is in front;
* :class:`Split`, panes side by side (``horizontal``) or stacked, each child's share given
  by ``sizes``. Sizes are weights: a window of another size shares its space the same way.

Panes are named by a stable uid, never by their position, so a layout still applies when a
pane is missing (:func:`prune`). :func:`infer` reads a tree back from where the panes are
drawn (a dock layout is always made of straight cuts), so no toolkit state is saved.

Nothing here imports Qt: the app's dock host applies a tree to a window and captures one.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

VERSION = 2
AREAS = ("left", "right", "bottom", "top")
#: the Layout menu's arrangements
TABS, SIDE, STACKED, GRID = "tabs", "side", "stacked", "grid"
#: two panes overlapping by no more than this (pixels) are beside each other, not in line
TOLERANCE = 2


@dataclass(frozen=True)
class Tabs:
    """Panes sharing one space as tabs; ``current`` is the one in front."""

    panes: tuple[str, ...]
    current: str

    def uids(self) -> list[str]:
        return list(self.panes)


@dataclass(frozen=True)
class Split:
    """Children side by side (``horizontal``) or stacked, sharing the space by ``sizes``."""

    horizontal: bool
    children: tuple[Node, ...]
    sizes: tuple[float, ...]

    def uids(self) -> list[str]:
        return [uid for child in self.children for uid in child.uids()]


Node = Tabs | Split


def leaf(*uids: str) -> Tabs:
    """A leaf of *uids* as tabs, the first in front."""
    return Tabs(tuple(uids), uids[0])


@dataclass(frozen=True)
class Floating:
    """A pane in a window of its own; ``geometry`` is the toolkit's own (opaque) record."""

    uid: str
    geometry: str = ""


@dataclass(frozen=True)
class WindowLayout:
    """A window's arrangement: a tree per area, each area's size in pixels (width for left
    and right, height for bottom and top), and the panes floating in windows of their own."""

    areas: Mapping[str, Node] = field(default_factory=dict)
    area_sizes: Mapping[str, int] = field(default_factory=dict)
    floating: tuple[Floating, ...] = ()

    def uids(self) -> list[str]:
        docked = [uid for area in AREAS if area in self.areas for uid in self.areas[area].uids()]
        return docked + [f.uid for f in self.floating]


# -- tidying -----------------------------------------------------------------------------------
def normalize(node: Node | None) -> Node | None:
    """The same arrangement in its simplest form: no empty leaves or splits, no split of one
    child, and no split directly inside a split of the same direction (its children join the
    outer one, their weights scaled to the share the inner split had)."""
    if node is None:
        return None
    if isinstance(node, Tabs):
        panes = tuple(dict.fromkeys(node.panes))  # each pane once
        if not panes:
            return None
        return Tabs(panes, node.current if node.current in panes else panes[0])
    children: list[Node] = []
    sizes: list[float] = []
    for child, size in zip(node.children, _weights(node.sizes, len(node.children)), strict=True):
        tidy = normalize(child)
        if tidy is None:
            continue
        if isinstance(tidy, Split) and tidy.horizontal == node.horizontal:
            inner = _weights(tidy.sizes, len(tidy.children))
            total = sum(inner)
            children += tidy.children
            sizes += [size * w / total for w in inner]
        else:
            children.append(tidy)
            sizes.append(size)
    if not children:
        return None
    if len(children) == 1:
        return children[0]
    return Split(node.horizontal, tuple(children), tuple(sizes))


def _weights(sizes: Sequence[float], count: int) -> list[float]:
    """*sizes* as positive weights, one per child (even shares when they do not fit)."""
    if len(sizes) != count or any(s <= 0 for s in sizes):
        return [1.0] * count
    return [float(s) for s in sizes]


def prune(layout: WindowLayout, present: Iterable[str]) -> WindowLayout:
    """*layout* with only the panes in *present*: a missing pane's place goes to its
    neighbors and the rest keeps its arrangement."""
    keep = set(present)
    areas = {}
    for area, node in layout.areas.items():
        tidy = normalize(_keep(node, keep))
        if tidy is not None:
            areas[area] = tidy
    sizes = {area: size for area, size in layout.area_sizes.items() if area in areas}
    floating = tuple(f for f in layout.floating if f.uid in keep)
    return WindowLayout(areas, sizes, floating)


def _keep(node: Node, keep: set[str]) -> Node:
    if isinstance(node, Tabs):
        return Tabs(tuple(p for p in node.panes if p in keep), node.current)
    children = tuple(_keep(child, keep) for child in node.children)
    return Split(node.horizontal, children, node.sizes)


# -- presets -----------------------------------------------------------------------------------
def preset(how: str, uids: Sequence[str]) -> Node | None:
    """The Layout menu's arrangements of *uids*: as tabs, side by side, stacked, or in a
    grid (columns first, as square as the count allows), sharing the space evenly."""
    if not uids:
        return None
    if how == TABS:
        return leaf(*uids)
    if how in (SIDE, STACKED):
        return normalize(Split(how == SIDE, tuple(leaf(u) for u in uids), (1,) * len(uids)))
    if how == GRID:
        columns = math.ceil(math.sqrt(len(uids)))
        stacks = tuple(
            Split(False, tuple(leaf(u) for u in uids[j::columns]), ())
            for j in range(min(columns, len(uids)))
        )
        return normalize(Split(True, stacks, ()))
    raise ValueError(f"unknown arrangement {how!r}")


# -- reading a tree back from where the panes are drawn ----------------------------------------
@dataclass(frozen=True)
class Placed:
    """A leaf and the rectangle it is drawn in (x, y, width, height)."""

    tabs: Tabs
    rect: tuple[float, float, float, float]


def infer(placed: Sequence[Placed], tolerance: float = TOLERANCE) -> Node | None:
    """The tree that draws the leaves where *placed* says. Dock layouts are made of straight
    cuts, so there is always one; should the rectangles not allow it, the panes are
    returned as tabs of one leaf rather than lost."""
    if not placed:
        return None
    return normalize(_cut(list(placed), tolerance))


def _cut(placed: list[Placed], tolerance: float) -> Node:
    if len(placed) == 1:
        return placed[0].tabs
    for horizontal in (True, False):
        runs = _runs(placed, horizontal, tolerance)
        if len(runs) > 1:
            axis = 0 if horizontal else 1
            sizes = []
            for run in runs:
                start = min(p.rect[axis] for p in run)
                end = max(p.rect[axis] + p.rect[axis + 2] for p in run)
                sizes.append(max(1, round(end - start)))  # whole pixels
            children = tuple(_cut(run, tolerance) for run in runs)
            return Split(horizontal, children, tuple(sizes))
    panes = [uid for p in placed for uid in p.tabs.panes]
    return Tabs(tuple(panes), placed[0].tabs.current)


def _runs(placed: list[Placed], horizontal: bool, tolerance: float) -> list[list[Placed]]:
    """*placed* in runs along x (*horizontal*) or y that no straight line crosses."""
    axis = 0 if horizontal else 1
    ordered = sorted(placed, key=lambda p: p.rect[axis])
    runs: list[list[Placed]] = []
    end = -math.inf
    for p in ordered:
        start = p.rect[axis]
        if not runs or start > end - tolerance:
            runs.append([])
            end = start
        runs[-1].append(p)
        end = max(end, start + p.rect[axis + 2])
    return runs


# -- saving ------------------------------------------------------------------------------------
def to_json(layout: WindowLayout) -> dict[str, Any]:
    out: dict[str, Any] = {"version": VERSION}
    areas = {area: _node_json(layout.areas[area]) for area in AREAS if area in layout.areas}
    if areas:
        out["areas"] = areas
    sizes = {area: int(size) for area, size in layout.area_sizes.items() if area in areas}
    if sizes:
        out["sizes"] = sizes
    if layout.floating:
        out["floating"] = [{"pane": f.uid, "geometry": f.geometry} for f in layout.floating]
    return out


def _node_json(node: Node) -> dict[str, Any]:
    if isinstance(node, Tabs):
        return {"panes": list(node.panes), "current": node.current}
    return {
        "split": "h" if node.horizontal else "v",
        "children": [_node_json(child) for child in node.children],
        "sizes": list(node.sizes),
    }


def from_json(saved: object) -> WindowLayout | None:
    """A layout from what :func:`to_json` wrote; None when it is damaged or from a newer
    version. Never raises."""
    if not isinstance(saved, dict) or saved.get("version") != VERSION:
        return None
    areas_in = saved.get("areas", {})
    sizes_in = saved.get("sizes", {})
    floating_in = saved.get("floating", [])
    if not (
        isinstance(areas_in, dict) and isinstance(sizes_in, dict) and isinstance(floating_in, list)
    ):
        return None
    areas = {}
    for area, data in areas_in.items():
        node = normalize(_node_from(data, depth=0)) if area in AREAS else None
        if node is None:
            return None
        areas[area] = node
    sizes = {
        area: int(size)
        for area, size in sizes_in.items()
        if area in areas and _is_number(size) and size > 0
    }
    floating = []
    for item in floating_in:
        if not isinstance(item, dict) or not _is_uid(item.get("pane")):
            return None
        geometry = item.get("geometry", "")
        floating.append(Floating(item["pane"], geometry if isinstance(geometry, str) else ""))
    return WindowLayout(areas, sizes, tuple(floating))


#: deeper than any real layout: a damaged or hostile file is refused, not recursed into
MAX_DEPTH = 32


def _node_from(data: object, depth: int) -> Node | None:
    if not isinstance(data, dict) or depth > MAX_DEPTH:
        return None
    if "panes" in data:
        panes, current = data.get("panes"), data.get("current")
        if not isinstance(panes, list) or not panes or not all(_is_uid(p) for p in panes):
            return None
        return Tabs(tuple(panes), current if _is_uid(current) else panes[0])
    split, children, sizes = data.get("split"), data.get("children"), data.get("sizes", [])
    if split not in ("h", "v") or not isinstance(children, list) or not children:
        return None
    if not isinstance(sizes, list) or not all(_is_number(s) for s in sizes):
        return None
    nodes = [_node_from(child, depth + 1) for child in children]
    if any(n is None for n in nodes):
        return None
    return Split(
        split == "h",
        tuple(n for n in nodes if n is not None),
        tuple(sizes),
    )


def _is_uid(value: object) -> bool:
    return isinstance(value, str) and bool(value)


def _is_number(value: object) -> bool:
    return isinstance(value, int | float) and not isinstance(value, bool) and math.isfinite(value)
