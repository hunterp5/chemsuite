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
"""The colors of a plot's paper and ink: dark on white, or light on the theme's dark ground.

Each plot calls :func:`follow` with its theme's ground, or :func:`draw_on` with a ground of its
own, before it draws, and what draws asks :func:`ink`. A figure that follows the theme is saved
inside :func:`paper`, white whatever the theme; one with its own ground is saved on that.
"""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, replace

import numpy as np

RGB = tuple[int, int, int]
RGBA = tuple[int, int, int, int]


@dataclass(frozen=True)
class Ink:
    dark: bool
    ground: RGB  # behind everything
    text: RGB  # axes, titles, legends
    strong: RGB  # lines and outlines drawn over the data
    faint: RGB  # secondary text, ticks and trees
    label: RGB  # text and the cube in 3D
    card: RGBA  # the legend's fill
    frame: RGB  # the legend's edge
    blank: RGB  # a heat map's cell without a value
    black: RGB  # the category drawn black on paper
    outline: RGBA | None  # round each point, so a color map's dark end shows


PAPER = Ink(
    dark=False,
    ground=(255, 255, 255),
    text=(40, 40, 40),
    strong=(60, 60, 60),
    faint=(100, 100, 100),
    label=(70, 70, 70),
    card=(255, 255, 255, 225),
    frame=(200, 200, 200),
    blank=(225, 225, 225),
    black=(0, 0, 0),
    outline=None,
)
SLATE = Ink(
    dark=True,
    ground=(32, 33, 35),
    text=(214, 217, 221),
    strong=(200, 200, 200),
    faint=(160, 160, 160),
    label=(190, 190, 190),
    card=(44, 46, 49, 225),
    frame=(85, 88, 92),
    blank=(70, 70, 70),
    black=(235, 235, 235),
    outline=(255, 255, 255, 90),
)

#: the grounds a plot's settings offer by name, besides the theme's
GROUNDS: dict[str, RGB] = {
    "White": (255, 255, 255),
    "Light Gray": (240, 240, 240),
    "Dark Gray": (50, 50, 50),
    "Black": (0, 0, 0),
}
#: the least contrast with a chosen ground (WCAG's for large text and graphics)
SEEN = 3.0

_now = PAPER
_saving = False


def ink() -> Ink:
    """The colors to draw with now."""
    return _now


def readable(rgb: np.ndarray) -> np.ndarray:
    """*rgb* (n × 3, 0–255) with its darkest colors lightened on a dark ground, for points that
    have no outline."""
    if not _now.dark:
        return rgb
    light = rgb @ np.array([0.2126, 0.7152, 0.0722])
    lift = 0.25 * np.clip(1.0 - light / 70.0, 0.0, 1.0)[:, None]
    return rgb + (255.0 - rgb) * lift


def follow(ground: RGB) -> Ink:
    """Draw for a theme whose fields are *ground*: a dark one is the plot's ground too, a light
    one is drawn on white. Changes nothing while a figure is being saved."""
    global _now
    if not _saving:
        dark = (max(ground) + min(ground)) / 2 < 128
        _now = replace(SLATE, ground=ground) if dark else PAPER
    return _now


def draw_on(ground: RGB) -> Ink:
    """Draw on *ground*, a color chosen for the plot, in the ink that reads better on it."""
    global _now
    base = max((PAPER, SLATE), key=lambda one: _contrast(one.text, ground))

    def seen(rgb: RGB) -> RGB:
        return rgb if _contrast(rgb, ground) >= SEEN else base.text

    _now = replace(
        base,
        ground=ground,
        strong=seen(base.strong),
        faint=seen(base.faint),
        label=seen(base.label),
        card=(*ground, base.card[3]),
    )
    return _now


def _contrast(a: RGB, b: RGB) -> float:
    """The WCAG contrast ratio of two colors: 1 (the same) to 21 (black on white)."""
    low, high = sorted((_luminance(a), _luminance(b)))
    return (high + 0.05) / (low + 0.05)


def _luminance(rgb: RGB) -> float:
    parts = [c / 255 for c in rgb]
    r, g, b = (c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4 for c in parts)
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


@contextmanager
def paper() -> Iterator[None]:
    """Draw on white, for a figure that is saved."""
    global _now, _saving
    before = _now, _saving
    _now, _saving = PAPER, True
    try:
        yield
    finally:
        _now, _saving = before
