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

"""User settings and the machine policy that IT can use to override them.

Settings are one JSON file in the user's config folder, written atomically. Loading never
fails: unknown keys are ignored, a bad value falls back to its default (and is logged), and an
unreadable file is set aside as ``settings.json.bad`` so the user starts from defaults.

The **policy file** is JSON that IT places on the machine (or points ``CHEMSUITE_POLICY`` at)::

    {"settings": {"appearance.theme": "light", "tool_paths.wsl": "C:/Tools/wsl.exe"},
     "network_allowed": false}

Every key under ``settings`` replaces the user's value and is *locked* (shown grayed with a
padlock in the Settings window). A key naming a whole group (``"tool_paths"``) locks the group.
"""

from __future__ import annotations

import contextlib
import copy
import json
import logging
import os
import sys
import tempfile
import time
from collections.abc import Callable
from dataclasses import asdict, dataclass, field, fields, is_dataclass
from pathlib import Path
from typing import Any, TypeVar

from .locks import only_writer

log = logging.getLogger(__name__)

T = TypeVar("T")

SCHEMA_VERSION = 2
SETTINGS_FILE = "settings.json"
POLICY_ENV = "CHEMSUITE_POLICY"

#: AUTO is chemsuite's own look, light or dark as the OS is; SYSTEM the platform's own controls
AUTO, SYSTEM, LIGHT, DARK, GROOVY = "auto", "system", "light", "dark", "groovy"
BUILTIN_THEMES = (AUTO, LIGHT, DARK, SYSTEM, GROOVY)
CUSTOM_PREFIX = "custom:"
ALIGN_H = ("left", "center", "right")
ALIGN_V = ("top", "center", "bottom")
MIN_FONT_PT, MAX_FONT_PT = 6, 32
MIN_ROW_HEIGHT, MAX_ROW_HEIGHT = 40, 800
DEFAULT_ROW_HEIGHT = 110
RECENT_LIMIT = 10
#: each program's list of recent files
TABLE_RECENT, VIEWER_RECENT = "files.recent", "files.viewer_recent"
EXTRACTOR_RECENT = "files.extractor_recent"
RECENTS = (TABLE_RECENT, VIEWER_RECENT, EXTRACTOR_RECENT)
GRAPHICS_AUTO, GRAPHICS_SOFTWARE, GRAPHICS_OFF = "auto", "software", "off"
GRAPHICS_MODES = (GRAPHICS_AUTO, GRAPHICS_SOFTWARE, GRAPHICS_OFF)


def custom_theme_id(name: str) -> str:
    return CUSTOM_PREFIX + name


def custom_theme_name(theme: str) -> str | None:
    return theme[len(CUSTOM_PREFIX) :] if theme.startswith(CUSTOM_PREFIX) else None


@dataclass
class Appearance:
    theme: str = AUTO
    custom_themes: dict[str, dict[str, str]] = field(default_factory=dict)  # name → role → #hex
    app_font_pt: int = 0  # 0: the system's size
    table_font_pt: int = 0  # 0: same as the application
    table_align_h: str = "left"  # text cells (numbers stay right-aligned)
    table_align_v: str = "center"
    structure_row_height: int = DEFAULT_ROW_HEIGHT
    status_bar: bool = True


@dataclass
class Files:
    recent: list[str] = field(default_factory=list)  # the table's
    viewer_recent: list[str] = field(default_factory=list)
    extractor_recent: list[str] = field(default_factory=list)
    recent_limit: int = RECENT_LIMIT
    last_directory: str = ""


@dataclass
class Performance:
    max_workers: int = 0  # 0: all cores but one
    graphics: str = GRAPHICS_AUTO  # 3D drawing: auto, software or off


@dataclass
class Jobs:
    notify: bool = True  # a desktop notification when a long background job ends unseen


@dataclass
class Settings:
    version: int = SCHEMA_VERSION
    appearance: Appearance = field(default_factory=Appearance)
    shortcuts: dict[str, list[str]] = field(default_factory=dict)  # command id → key sequences
    tool_paths: dict[str, str] = field(default_factory=dict)  # external tool id → path
    files: Files = field(default_factory=Files)
    performance: Performance = field(default_factory=Performance)
    jobs: Jobs = field(default_factory=Jobs)
    #: tool dialog -> setting -> the value last run with (see ``_tool_options``)
    tool_options: dict[str, dict[str, Any]] = field(default_factory=dict)

    def copy(self) -> Settings:
        return copy.deepcopy(self)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    # -- dotted access (policy keys, the Settings window) --------------------------------------
    def get(self, key: str) -> Any:
        target: Any = self
        for part in key.split("."):
            target = target[part] if isinstance(target, dict) else getattr(target, part)
        return target

    def set(self, key: str, value: Any) -> None:
        *parents, last = key.split(".")
        target: Any = self
        for part in parents:
            target = target[part] if isinstance(target, dict) else getattr(target, part)
        if isinstance(target, dict):
            target[last] = value
        else:
            setattr(target, last, value)


# -- validation ---------------------------------------------------------------------------------
def _font(v: Any) -> bool:
    return (
        isinstance(v, int)
        and not isinstance(v, bool)
        and (v == 0 or MIN_FONT_PT <= v <= MAX_FONT_PT)
    )


def _theme(v: Any) -> bool:
    return isinstance(v, str) and (
        v in BUILTIN_THEMES or (v.startswith(CUSTOM_PREFIX) and len(v) > 7)
    )


def _color(v: Any) -> bool:
    return (
        isinstance(v, str)
        and len(v) == 7
        and v[0] == "#"
        and all(c in "0123456789abcdefABCDEF" for c in v[1:])
    )


def _str_list(v: Any) -> bool:
    return isinstance(v, list) and all(isinstance(s, str) for s in v)


def _option(v: Any) -> bool:
    """A remembered dialog value: a number, text, bool, None, or a list of those."""
    scalar = (str, int, float, bool, type(None))
    return isinstance(v, scalar) or (isinstance(v, list) and all(isinstance(x, scalar) for x in v))


def _tool_options(v: Any) -> bool:
    return isinstance(v, dict) and all(
        isinstance(k, str)
        and isinstance(o, dict)
        and all(isinstance(n, str) and _option(x) for n, x in o.items())
        for k, o in v.items()
    )


def _int_between(lo: int, hi: int):
    return lambda v: isinstance(v, int) and not isinstance(v, bool) and lo <= v <= hi


CHECKS = {
    "appearance.theme": _theme,
    "appearance.custom_themes": lambda v: (
        isinstance(v, dict)
        and all(
            isinstance(k, str)
            and k
            and isinstance(c, dict)
            and all(isinstance(r, str) and _color(x) for r, x in c.items())
            for k, c in v.items()
        )
    ),
    "appearance.app_font_pt": _font,
    "appearance.table_font_pt": _font,
    "appearance.table_align_h": lambda v: v in ALIGN_H,
    "appearance.table_align_v": lambda v: v in ALIGN_V,
    "appearance.structure_row_height": _int_between(MIN_ROW_HEIGHT, MAX_ROW_HEIGHT),
    "appearance.status_bar": lambda v: isinstance(v, bool),
    "shortcuts": lambda v: (
        isinstance(v, dict) and all(isinstance(k, str) and _str_list(s) for k, s in v.items())
    ),
    "tool_paths": lambda v: (
        isinstance(v, dict) and all(isinstance(k, str) and isinstance(p, str) for k, p in v.items())
    ),
    **dict.fromkeys(RECENTS, _str_list),
    "files.recent_limit": _int_between(0, 50),
    "files.last_directory": lambda v: isinstance(v, str),
    "performance.max_workers": _int_between(0, 1024),
    "performance.graphics": lambda v: v in GRAPHICS_MODES,
    "jobs.notify": lambda v: isinstance(v, bool),
    "tool_options": _tool_options,
}


def valid(key: str, value: Any) -> bool:
    """Whether *value* is acceptable for *key* (a dotted name, or an entry of a dict group)."""
    check = CHECKS.get(key)
    if check is not None:
        return bool(check(value))
    group, _, _entry = key.partition(".")
    if group == "tool_paths":
        return isinstance(value, str)
    if group == "shortcuts":
        return _str_list(value)
    if group == "tool_options":
        return _tool_options({"_": value})
    return False


def _fill(target: Any, raw: dict, prefix: str, problems: list[str]) -> None:
    for f in fields(target):
        if f.name not in raw:
            continue
        key = f"{prefix}{f.name}"
        value = raw[f.name]
        current = getattr(target, f.name)
        if is_dataclass(current):
            if isinstance(value, dict):
                _fill(current, value, key + ".", problems)
            else:
                problems.append(key)
        elif key == "version":
            continue
        elif valid(key, value):
            setattr(target, f.name, copy.deepcopy(value))
        else:
            problems.append(key)


def from_dict(raw: Any) -> tuple[Settings, list[str]]:
    """Settings from parsed JSON, and the keys whose values were refused."""
    settings = Settings()
    problems: list[str] = []
    if not isinstance(raw, dict):
        return settings, ["(the file is not a JSON object)"]
    _fill(settings, raw, "", problems)
    if raw.get("version") == 1 and settings.appearance.theme == SYSTEM:
        settings.appearance.theme = AUTO  # version 1's default, written whether or not chosen
    trim_recent(settings)
    return settings, problems


# -- the machine policy -------------------------------------------------------------------------
def machine_policy_path() -> Path:
    override = os.environ.get(POLICY_ENV, "").strip()
    if override:
        return Path(override)
    if sys.platform == "win32":
        return Path(os.environ.get("PROGRAMDATA", r"C:\ProgramData")) / "chemsuite" / "policy.json"
    if sys.platform == "darwin":
        return Path("/Library/Application Support/chemsuite/policy.json")
    return Path("/etc/chemsuite/policy.json")


@dataclass
class Policy:
    settings: dict[str, Any] = field(default_factory=dict)  # dotted key → forced value
    values: dict[str, Any] = field(default_factory=dict)  # everything else in the file
    path: Path | None = None
    problems: list[str] = field(default_factory=list)

    @classmethod
    def load(cls, path: Path | None = None) -> Policy:
        path = path or machine_policy_path()
        if not path.is_file():
            return cls(path=path)
        try:
            raw = json.loads(path.read_text(encoding="utf-8-sig"))
        except (OSError, ValueError) as err:
            log.error("ignoring unreadable policy file %s: %s", path, err)
            return cls(path=path, problems=[f"unreadable: {err}"])
        if not isinstance(raw, dict):
            return cls(path=path, problems=["not a JSON object"])
        forced = raw.get("settings") or {}
        policy = cls(path=path, values={k: v for k, v in raw.items() if k != "settings"})
        if not isinstance(forced, dict):
            policy.problems.append("settings: not an object")
            return policy
        for key, value in forced.items():
            if key in ("tool_paths", "shortcuts") and isinstance(value, dict):
                for entry, v in value.items():  # a whole group: every entry, and lock it all
                    if valid(f"{key}.{entry}", v):
                        policy.settings[f"{key}.{entry}"] = v
                policy.settings[key] = None
            elif valid(key, value):
                policy.settings[key] = value
            else:
                policy.problems.append(key)
                log.error("policy file %s: refusing %s = %r", path, key, value)
        return policy

    def locked(self, key: str) -> bool:
        if key in self.settings:
            return True
        group = key.partition(".")[0]
        return group in self.settings and self.settings[group] is None

    def apply(self, settings: Settings) -> Settings:
        """A copy of *settings* with the policy's values in place."""
        out = settings.copy()
        for key, value in self.settings.items():
            if value is not None:
                out.set(key, copy.deepcopy(value))
        return out

    def get(self, name: str, default: Any = None) -> Any:
        return self.values.get(name, default)


# -- storage ------------------------------------------------------------------------------------
def merged(base: Any, mine: Any, theirs: Any) -> Any:
    """*theirs* with what *mine* changed since *base*: settings as plain dicts, key by key."""
    if not (isinstance(base, dict) and isinstance(mine, dict) and isinstance(theirs, dict)):
        return theirs if mine == base else mine
    out = {}
    for key in {**theirs, **mine}:
        if key not in mine:
            if key not in base:
                out[key] = theirs[key]  # new there (else: taken away here)
        elif key not in theirs:
            if key not in base or mine[key] != base[key]:
                out[key] = mine[key]  # new or changed here (else: taken away there)
        else:
            out[key] = merged(base.get(key), mine[key], theirs[key])
    return out


def _patiently(act: Callable[[], T]) -> T:
    """*act*, tried again for a moment while Windows refuses it: another program has the file."""
    for _ in range(20):
        try:
            return act()
        except PermissionError:
            time.sleep(0.02)
    return act()


class SettingsStore:
    """Reads and writes the user's settings file; :meth:`effective` adds the policy.

    The suite's programs share the file, so a save writes only what this one changed, over what
    is there now."""

    def __init__(self, folder: Path, policy: Policy | None = None) -> None:
        self.path = Path(folder) / SETTINGS_FILE
        self.policy = policy if policy is not None else Policy.load()
        #: the file could not be read, so what it holds is not known
        self._unread = False
        self.user = self.load()
        self._read = self.user.copy()  # what the file held when last read or written

    def load(self) -> Settings:
        try:
            there = self._there()
        except OSError as err:
            log.error("settings file %s cannot be read (%s); starting from defaults",
                      self.path, err)  # fmt: skip
            self._unread = True
            return Settings()
        return there if there is not None else Settings()

    def _there(self) -> Settings | None:
        """What the file holds; None when there is none, or a damaged one (now set aside).
        Raises OSError: another program may be putting a new file there at this moment, which is
        no reason to think the file bad."""
        try:
            data = _patiently(self.path.read_bytes)
        except FileNotFoundError:
            return None
        try:
            raw = json.loads(data.decode("utf-8"))
        except ValueError as err:
            log.error("settings file %s is damaged (%s); set aside", self.path, err)
            with contextlib.suppress(OSError):
                os.replace(self.path, self.path.with_name(SETTINGS_FILE + ".bad"))
            return None
        settings, problems = from_dict(raw)
        for key in problems:
            log.warning("settings file %s: ignoring a bad value for %s", self.path, key)
        return settings

    def save(self, settings: Settings, *, since: Settings | None = None) -> None:
        """Write what *settings* changes, atomically: a crash mid-write leaves the previous
        file intact. The changes are those made *since* a copy taken earlier, else since the
        file was last read. Raises OSError."""
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with only_writer(self.path):
            self._save(settings, since or self._read)

    def _save(self, settings: Settings, base: Settings) -> None:
        try:
            there = self._there()
        except OSError:
            if self._unread:
                raise  # never seen: writing would lose whatever it holds
            there = None
        if there is not None:
            both = merged(base.to_dict(), settings.to_dict(), there.to_dict())
            settings = from_dict(both)[0]
        text = json.dumps(settings.to_dict(), indent=2, sort_keys=True)
        handle, temp = tempfile.mkstemp(prefix=".settings-", dir=self.path.parent)
        try:
            with os.fdopen(handle, "w", encoding="utf-8") as out:
                out.write(text)
            _patiently(lambda: os.replace(temp, self.path))
        except OSError:
            Path(temp).unlink(missing_ok=True)
            raise
        self._read = settings.copy()
        self.user = settings.copy()
        self._unread = False

    def refresh(self) -> bool:
        """Take what another program saved; whether that changed anything."""
        if not self.path.is_file():
            return False
        try:
            with only_writer(self.path):
                there = self._there()
        except OSError as err:
            log.warning("settings file %s cannot be read: %s", self.path, err)
            return False
        self._unread = False
        if there is None or there.to_dict() == self._read.to_dict():
            return False
        self._read = there.copy()
        self.user = there
        return True

    def effective(self) -> Settings:
        return self.policy.apply(self.user)

    def locked(self, key: str) -> bool:
        return self.policy.locked(key)


def add_recent(settings: Settings, path: str, key: str = TABLE_RECENT) -> None:
    """Put *path* first in a program's recent-files list (once), trimmed to the limit."""
    recent = [p for p in settings.get(key) if os.path.normcase(p) != os.path.normcase(path)]
    settings.set(key, [path, *recent][: settings.files.recent_limit])


def trim_recent(settings: Settings) -> None:
    """Keep each program's recent files to the limit."""
    for key in RECENTS:
        settings.set(key, settings.get(key)[: max(settings.files.recent_limit, 0)])
