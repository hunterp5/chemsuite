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
"""Application themes: Automatic (Light or Dark, as the OS is), Light, Dark, System, Groovy (a
random palette) and named custom themes.

System keeps the platform's own controls and follows the OS light/dark switch. The others use
chemsuite's own look (:mod:`.look`) with an explicit palette, so they are the same on every OS.
Widgets that draw their own colours read them from the palette, and repaint on
``ApplicationPaletteChange``.
"""

from __future__ import annotations

import colorsys
import random

from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QFont, QPalette
from PySide6.QtWidgets import QApplication

from chemsuite.core.settings import (
    AUTO,
    DARK,
    GROOVY,
    LIGHT,
    SYSTEM,
    Appearance,
    custom_theme_name,
)

from .look import LookStyle, PolishStyle, blend, is_dark

Role = QPalette.ColorRole

# Colours a custom theme can set (key, label, role).
CUSTOM_ROLES: tuple[tuple[str, str, QPalette.ColorRole], ...] = (
    ("window", "Window", Role.Window),
    ("window_text", "Window text", Role.WindowText),
    ("base", "Base (tables, fields)", Role.Base),
    ("alternate_base", "Alternate rows", Role.AlternateBase),
    ("text", "Text", Role.Text),
    ("button", "Button", Role.Button),
    ("button_text", "Button text", Role.ButtonText),
    ("highlight", "Selection", Role.Highlight),
    ("highlighted_text", "Selected text", Role.HighlightedText),
    ("mid", "Borders", Role.Mid),
    ("light", "Light", Role.Light),
    ("dark", "Dark", Role.Dark),
    ("link", "Link", Role.Link),
    ("tooltip_base", "Tooltip background", Role.ToolTipBase),
    ("tooltip_text", "Tooltip text", Role.ToolTipText),
)

_original: dict[str, object] = {}  # the platform's style, palette and font, saved on first use


def _remember(app: QApplication) -> None:
    if not _original:
        _original["style"] = app.style().name()
        _original["palette"] = QPalette(app.palette())
        _original["font"] = QFont(app.font())


def _palette(colours: dict[QPalette.ColorRole, str], disabled: str, field: str) -> QPalette:
    """*colours* by role, with the greyed-out text and the fill of a field that is off."""
    p = QPalette()
    for role, colour in colours.items():
        p.setColor(role, QColor(colour))
    for role in (Role.Text, Role.ButtonText, Role.WindowText):
        p.setColor(QPalette.ColorGroup.Disabled, role, QColor(disabled))
    p.setColor(QPalette.ColorGroup.Disabled, Role.Base, QColor(field))
    return p


def light_palette() -> QPalette:
    """chemsuite's light theme: cool grey chrome, white tables, one steel-blue accent.

    Fixed colours, not Fusion's ``standardPalette()``: since Qt 6.5 that follows the OS colour
    scheme, so with macOS or Windows in dark mode "Light" came out as a grey dark theme.
    """
    return _palette(
        {
            Role.Window: "#eceef0",
            Role.WindowText: "#1c2024",
            Role.Base: "#ffffff",
            Role.AlternateBase: "#f6f7f8",
            Role.ToolTipBase: "#ffffff",
            Role.ToolTipText: "#1c2024",
            Role.PlaceholderText: "#5c646c",
            Role.Text: "#1c2024",
            Role.Button: "#f8f9fa",
            Role.ButtonText: "#1c2024",
            Role.BrightText: "#dc1e1e",
            Role.Link: "#1f6596",
            Role.Highlight: "#2a6893",
            Role.HighlightedText: "#ffffff",
            Role.Mid: "#cfd3d7",
            Role.Midlight: "#dfe2e5",
            Role.Dark: "#aeb4ba",
            Role.Light: "#ffffff",
            Role.Shadow: "#6e7378",
        },
        disabled="#8f969c",
        field="#eceef0",
    )


def dark_palette() -> QPalette:
    """The dark theme: graphite surfaces, the same accent as in light mode."""
    return _palette(
        {
            Role.Window: "#2a2d30",
            Role.WindowText: "#e4e7ea",
            Role.Base: "#1f2123",
            Role.AlternateBase: "#242629",
            Role.ToolTipBase: "#33373b",
            Role.ToolTipText: "#e4e7ea",
            Role.PlaceholderText: "#a0a7ae",
            Role.Text: "#e4e7ea",
            Role.Button: "#383c40",
            Role.ButtonText: "#e4e7ea",
            Role.BrightText: "#ff6b6b",
            Role.Link: "#6eaaff",
            Role.Highlight: "#34729f",
            Role.HighlightedText: "#ffffff",
            Role.Mid: "#43484d",
            Role.Midlight: "#3a3e42",
            Role.Dark: "#5a6066",
            Role.Light: "#4b5055",
            Role.Shadow: "#0f1011",
        },
        disabled="#7d848a",
        field="#2a2d30",
    )


def _hsv(h: float, s: float, v: float) -> QColor:
    r, g, b = colorsys.hsv_to_rgb(h % 1.0, min(1.0, max(0.0, s)), min(1.0, max(0.0, v)))
    return QColor(int(r * 255), int(g * 255), int(b * 255))


def contrasting_text(background: QColor) -> QColor:
    luminance = (
        0.2126 * background.red() + 0.7152 * background.green() + 0.0722 * background.blue()
    ) / 255.0
    return QColor(18, 18, 22) if luminance > 0.55 else QColor(250, 248, 255)


def _set_disabled(palette: QPalette) -> None:
    """Disabled text halfway to what is behind it: plainly off, but still readable."""
    for role, ground in (
        (Role.Text, Role.Base),
        (Role.ButtonText, Role.Button),
        (Role.WindowText, Role.Window),
    ):
        color = blend(palette.color(role), palette.color(ground), 0.5)
        palette.setColor(QPalette.ColorGroup.Disabled, role, color)


def groovy_palette(rng: random.Random | None = None) -> QPalette:
    """A random, saturated palette around one hue, with readable text on every surface."""
    rng = rng or random.Random()
    hue = rng.random()

    def shift(delta: float, s: tuple[float, float], v: tuple[float, float]) -> QColor:
        return _hsv(hue + delta, rng.uniform(*s), rng.uniform(*v))

    window = shift(0.00, (0.55, 0.95), (0.35, 0.75))
    base = shift(0.12, (0.45, 0.90), (0.22, 0.55))
    alternate = shift(0.22, (0.50, 0.95), (0.30, 0.65))
    button = shift(0.35, (0.60, 1.00), (0.40, 0.85))
    highlight = shift(0.55, (0.75, 1.00), (0.55, 0.95))
    link = shift(0.70, (0.70, 1.00), (0.55, 0.95))
    mid = shift(0.08, (0.25, 0.55), (0.35, 0.60))
    light = shift(0.05, (0.35, 0.70), (0.70, 0.95))
    dark = shift(0.02, (0.40, 0.80), (0.12, 0.30))
    tip = shift(0.40, (0.50, 0.90), (0.35, 0.70))
    p = QPalette()
    for role, colour in (
        (Role.Window, window),
        (Role.WindowText, contrasting_text(window)),
        (Role.Base, base),
        (Role.AlternateBase, alternate),
        (Role.ToolTipBase, tip),
        (Role.ToolTipText, contrasting_text(tip)),
        (Role.Text, contrasting_text(base)),
        (Role.Button, button),
        (Role.ButtonText, contrasting_text(button)),
        (Role.BrightText, QColor(255, 255, 80)),
        (Role.Link, link),
        (Role.Highlight, highlight),
        (Role.HighlightedText, contrasting_text(highlight)),
        (Role.Mid, mid),
        (Role.Dark, dark),
        (Role.Light, light),
        (Role.Shadow, QColor(10, 5, 20)),
    ):
        p.setColor(role, colour)
    _set_disabled(p)
    return p


def palette_colours(palette: QPalette) -> dict[str, str]:
    """The custom-theme colours of *palette* (to start a custom theme from it)."""
    return {key: palette.color(role).name() for key, _label, role in CUSTOM_ROLES}


def default_custom_colours() -> dict[str, str]:
    return palette_colours(light_palette())


def custom_palette(colours: dict[str, str]) -> QPalette:
    merged = default_custom_colours()
    merged.update({k: v for k, v in colours.items() if k in merged and QColor(v).isValid()})
    p = QPalette()
    for key, _label, role in CUSTOM_ROLES:
        p.setColor(role, QColor(merged[key]))
    p.setColor(Role.BrightText, QColor(255, 255, 80))
    p.setColor(Role.Shadow, QColor(20, 20, 20))
    _set_disabled(p)
    return p


def palette_for(appearance: Appearance, rng: random.Random | None = None) -> QPalette | None:
    """The palette for the chosen theme (None: the platform's own)."""
    theme = appearance.theme
    if theme == AUTO:
        return dark_palette() if _os_is_dark() else light_palette()
    if theme == LIGHT:
        return light_palette()
    if theme == DARK:
        return dark_palette()
    if theme == GROOVY:
        return groovy_palette(rng)
    name = custom_theme_name(theme)
    if name is not None:
        colours = appearance.custom_themes.get(name)
        return custom_palette(colours) if colours is not None else None
    return None


_applied: tuple | None = None  # what is on screen now, so unchanged settings do nothing


def _set_style(app: QApplication, native: str | None) -> None:
    """Use chemsuite's own look, or (*native*) the platform style of that name with the app's
    polish, unless it is already in use: Qt deletes the style it replaces, and a widget still
    holding the old one (one being torn down, say) would crash."""
    current = app.style()
    if native is None:
        if not isinstance(current, LookStyle):
            app.setStyle(LookStyle())
        return
    if (
        isinstance(current, PolishStyle)
        and not isinstance(current, LookStyle)
        and current.baseStyle().name().lower() == native.lower()
    ):
        return
    app.setStyle(PolishStyle(native))


def _os_is_dark() -> bool:
    """Whether the OS is in dark mode (asked with no scheme of our own set: see
    :func:`_follow_os`)."""
    return QApplication.styleHints().colorScheme() == Qt.ColorScheme.Dark


#: the settings on screen while the theme is Automatic, to apply again when the OS switches
_automatic: Appearance | None = None
_following = False


def _follow_os(app: QApplication, appearance: Appearance) -> None:
    """Under Automatic, take the OS's scheme now and whenever it changes."""
    global _automatic, _following
    _automatic = appearance if appearance.theme == AUTO else None
    if _automatic is None:
        return
    app.styleHints().unsetColorScheme()  # else Qt reports the last theme's, not the OS's
    if not _following:
        app.styleHints().colorSchemeChanged.connect(_os_switched)
        _following = True


def _os_switched(_scheme: Qt.ColorScheme) -> None:
    app = QApplication.instance()
    if _automatic is not None and app is not None:
        apply_appearance(app, _automatic)


def apply_appearance(app: QApplication, appearance: Appearance, *, reroll: bool = False) -> None:
    """Style, palette and font for the whole application.

    Groovy draws a new palette only when first chosen or when *reroll* is set, so changing an
    unrelated setting does not repaint everything in new colours.
    """
    global _applied
    _remember(app)
    _follow_os(app, appearance)
    colours = appearance.custom_themes.get(custom_theme_name(appearance.theme) or "")
    key = (
        appearance.theme,
        repr(sorted(colours.items())) if colours else None,
        appearance.theme == AUTO and _os_is_dark(),
    )
    if reroll or _applied is None or _applied[0] != key:
        palette = palette_for(appearance)
        if palette is None or appearance.theme == SYSTEM:
            _set_style(app, str(_original["style"]))
            app.setPalette(QPalette(_original["palette"]))
        else:
            _set_style(app, None)
            app.setPalette(palette)
        # Automatic leaves the scheme to the OS, which it follows
        _set_colour_scheme(app, None if appearance.theme == AUTO else palette)
        if _applied is not None:
            _repolish(app)
    font = QFont(_original["font"])
    if appearance.app_font_pt:
        font.setPointSize(appearance.app_font_pt)
    if app.font() != font:
        app.setFont(font)
    _applied = (key,)


def _repolish(app: QApplication) -> None:
    """Make every widget styled by a style sheet take the new palette.

    A widget under a style sheet (the main window has one, so nearly every widget does) keeps
    the palette it was polished with: Qt repolishes it on a new style but not on a new palette,
    and every theme but System shares one. Setting a sheet again repolishes
    the widget and its children."""
    for widget in app.allWidgets():
        sheet = widget.styleSheet()
        if sheet:
            widget.setStyleSheet(sheet)


def _set_colour_scheme(app: QApplication, palette: QPalette | None) -> None:
    """Tell the platform whether the theme is light or dark, so what Qt does not paint itself
    (macOS menus and title bars, native dialogs) matches. None: follow the OS again."""
    hints = app.styleHints()
    if not hasattr(hints, "setColorScheme"):  # Qt before 6.8
        return
    if palette is None:
        hints.unsetColorScheme()
    else:
        hints.setColorScheme(Qt.ColorScheme.Dark if is_dark(palette) else Qt.ColorScheme.Light)


def reset() -> None:
    """Back to the platform's look (tests)."""
    global _applied, _automatic
    _automatic = None
    app = QApplication.instance()
    if _original and app is not None:
        _set_style(app, str(_original["style"]))
        app.setPalette(QPalette(_original["palette"]))
        app.setFont(QFont(_original["font"]))
        _set_colour_scheme(app, None)
    _applied = None
