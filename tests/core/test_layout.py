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

import itertools
import json

from hypothesis import given
from hypothesis import strategies as st

from chemsuite.core import layout
from chemsuite.core.layout import Floating, Placed, Split, Tabs, WindowLayout, leaf

GAP = 4  # the separator between panes


def draw(node, rect=(0.0, 0.0, 1600.0, 1000.0)) -> dict[tuple[str, ...], tuple]:
    """Where each leaf of *node* is drawn in *rect*, as a dock layout would."""
    if isinstance(node, Tabs):
        return {node.panes: rect}
    x, y, w, h = rect
    axis = 0 if node.horizontal else 1
    room = (w if node.horizontal else h) - GAP * (len(node.children) - 1)
    total = sum(node.sizes)
    out, at = {}, (x, y)[axis]
    for child, size in zip(node.children, node.sizes, strict=True):
        extent = room * size / total
        sub = (at, y, extent, h) if node.horizontal else (x, at, w, extent)
        out.update(draw(child, sub))
        at += extent + GAP
    return out


def placed(node) -> list[Placed]:
    leaves = {p: n for n in _leaves(node) for p in [n.panes]}
    return [Placed(leaves[panes], rect) for panes, rect in draw(node).items()]


def _leaves(node):
    if isinstance(node, Tabs):
        return [node]
    return [x for child in node.children for x in _leaves(child)]


_names = (f"p{i}" for i in itertools.count())


@st.composite
def trees(draw_, depth=0, horizontal=None):
    """Normalized trees: splits alternate direction and have two or more children."""
    if depth >= 3 or draw_(st.booleans()) and depth > 0:
        count = draw_(st.integers(1, 3))
        uids = tuple(next(_names) for _ in range(count))
        return Tabs(uids, uids[draw_(st.integers(0, count - 1))])
    if horizontal is None:
        horizontal = draw_(st.booleans())
    n = draw_(st.integers(2, 4))
    children = tuple(draw_(trees(depth + 1, not horizontal)) for _ in range(n))
    sizes = tuple(draw_(st.integers(2, 9)) * 37 for _ in range(n))
    return layout.normalize(Split(horizontal, children, sizes))


@given(trees())
def test_infer_reads_back_where_the_panes_are_drawn(tree) -> None:
    # Edges that almost line up (within a separator) can be read as one cut, which moves a
    # pane by up to a separator's width per level of nesting, never more.
    found = layout.infer(placed(tree))
    assert sorted(found.uids()) == sorted(tree.uids())
    before, after = draw(tree), draw(found)
    assert before.keys() == after.keys()
    for panes, rect in before.items():
        assert all(abs(a - b) <= 3 * GAP for a, b in zip(rect, after[panes], strict=True)), panes


def test_infer_keeps_the_front_tab_and_finds_nested_splits() -> None:
    tabs = Tabs(("b", "c"), "c")
    tree = Split(True, (leaf("a"), Split(False, (tabs, leaf("d")), (3, 1))), (1, 2))
    found = Split(True, (leaf("a"), Split(False, (tabs, leaf("d")), (747, 249))), (532, 1064))
    assert layout.infer(placed(tree)) == found


def test_rectangles_that_allow_no_straight_cut_become_tabs() -> None:
    # a pinwheel: four panes around a hole, no line crosses without cutting one
    pinwheel = [
        Placed(leaf("a"), (0, 0, 60, 40)),
        Placed(leaf("b"), (64, 0, 36, 60)),
        Placed(leaf("c"), (40, 64, 60, 36)),
        Placed(leaf("d"), (0, 44, 36, 56)),
    ]
    assert layout.infer(pinwheel) == Tabs(("a", "b", "c", "d"), "a")
    assert layout.infer([]) is None


def test_normalize_flattens_and_drops_empties() -> None:
    inner = Split(True, (leaf("b"), leaf("c")), (1, 3))
    tree = Split(True, (leaf("a"), inner, Tabs((), "")), (2, 2, 5))
    flat = Split(True, (leaf("a"), leaf("b"), leaf("c")), (2, 0.5, 1.5))
    assert layout.normalize(tree) == flat
    assert layout.normalize(Split(False, (leaf("a"),), (1,))) == leaf("a")
    assert layout.normalize(Tabs(("a", "a", "b"), "z")) == Tabs(("a", "b"), "a")


def test_prune_gives_a_missing_panes_place_to_its_neighbors() -> None:
    saved = WindowLayout(
        {
            "right": Split(False, (Tabs(("a", "b"), "b"), leaf("c")), (2, 1)),
            "left": leaf("gone"),
        },
        {"right": 500, "left": 300},
        (Floating("f", "xyz"), Floating("lost")),
    )
    pruned = layout.prune(saved, {"a", "c", "f"})
    assert pruned.areas == {"right": Split(False, (leaf("a"), leaf("c")), (2, 1))}
    assert pruned.area_sizes == {"right": 500}
    assert pruned.floating == (Floating("f", "xyz"),)
    assert layout.prune(saved, {"c"}).areas == {"right": leaf("c")}


def test_presets() -> None:
    uids = ["a", "b", "c", "d", "e"]
    assert layout.preset(layout.TABS, uids) == Tabs(tuple(uids), "a")
    assert layout.preset(layout.SIDE, ["a", "b"]) == Split(True, (leaf("a"), leaf("b")), (1, 1))
    assert layout.preset(layout.STACKED, ["a"]) == leaf("a")
    grid = layout.preset(layout.GRID, uids)  # three columns: a d | b e | c
    assert grid == Split(
        True,
        (
            Split(False, (leaf("a"), leaf("d")), (1, 1)),
            Split(False, (leaf("b"), leaf("e")), (1, 1)),
            leaf("c"),
        ),
        (1, 1, 1),
    )
    assert layout.preset(layout.GRID, []) is None


@given(trees(), trees())
def test_json_round_trip(right, bottom) -> None:
    saved = WindowLayout(
        {"right": right, "bottom": bottom}, {"right": 420, "bottom": 200}, (Floating("x", "g"),)
    )
    text = json.dumps(layout.to_json(saved))
    assert layout.from_json(json.loads(text)) == saved


def test_damaged_or_newer_layouts_are_refused() -> None:
    good = layout.to_json(WindowLayout({"right": leaf("a")}, {"right": 300}))
    assert layout.from_json(good) is not None
    for bad in (
        None,
        [],
        {**good, "version": 99},
        {**good, "areas": {"right": {"panes": []}}},
        {**good, "areas": {"right": {"split": "x", "children": [{"panes": ["a"]}]}}},
        {**good, "areas": {"right": {"split": "h", "children": [{"panes": [3]}]}}},
        {**good, "areas": {"right": {"split": "h", "children": [], "sizes": []}}},
        {**good, "areas": {"middle": {"panes": ["a"]}}},
        {**good, "floating": [{"geometry": "x"}]},
        {**good, "areas": "right"},
    ):
        assert layout.from_json(bad) is None, bad
    deep: dict = {"panes": ["a"]}
    for _ in range(layout.MAX_DEPTH + 2):
        deep = {"split": "h", "children": [deep, {"panes": ["b"]}]}
    assert layout.from_json({**good, "areas": {"right": deep}}) is None
    # a damaged size is dropped, not the layout
    sized = layout.from_json({**good, "sizes": {"right": "wide"}})
    assert sized is not None and sized.area_sizes == {}
