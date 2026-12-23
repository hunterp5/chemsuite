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
"""Groups of structures in the proteins list: each has a name and holds structures in order,
and a structure is in one group at most.

A group keeps the id of a structure that was deleted, so an undo brings it back into its group;
the list shows only the groups that hold a structure that is here. Groups are not part of the
document's undo (as showing and hiding are not), but they are saved with the session.

:class:`Groups` is the plain record; the functions below change a session's groups and tell its
listeners.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .session import WorkbenchSession


class Groups:
    def __init__(self, saved: object = None) -> None:
        self._groups: dict[str, list[str]] = {}
        self.merge(saved)

    def names(self) -> list[str]:
        return list(self._groups)

    def members(self, name: str) -> list[str]:
        return list(self._groups.get(name, []))

    def group_of(self, protein: str) -> str | None:
        return next((name for name, ids in self._groups.items() if protein in ids), None)

    def free_name(self, name: str) -> str:
        """*name*, or *name*_2, _3… when it is taken."""
        new, n = name, 2
        while new in self._groups:
            new, n = f"{name}_{n}", n + 1
        return new

    def make(self, name: str, proteins: Iterable[str]) -> str:
        """A new group of *proteins* (out of any group they were in); its name, made free."""
        name = self.free_name(name.strip() or "Group")
        self._groups[name] = []
        self.add(name, proteins)
        return name

    def add(self, name: str, proteins: Iterable[str]) -> None:
        """Move *proteins* into the group *name* (made when there is none), at its end."""
        proteins = list(dict.fromkeys(proteins))
        self.remove(p for p in proteins if self.group_of(p) != name)
        members = self._groups.setdefault(name, [])
        members.extend(p for p in proteins if p not in members)

    def remove(self, proteins: Iterable[str]) -> None:
        """Take *proteins* out of their groups; a group left empty goes."""
        gone = set(proteins)
        for name in list(self._groups):
            self._groups[name] = [p for p in self._groups[name] if p not in gone]
            if not self._groups[name]:
                del self._groups[name]

    def ungroup(self, name: str) -> None:
        self._groups.pop(name, None)

    def rename(self, old: str, new: str) -> bool:
        """False when there is no group *old*, or *new* is empty or another group's."""
        new = new.strip()
        if old not in self._groups or not new or (new != old and new in self._groups):
            return False
        self._groups = {new if name == old else name: ids for name, ids in self._groups.items()}
        return True

    def follow(self, source: str, copy: str) -> None:
        """*copy* (a duplicate, a prepared or minimized copy) joins *source*'s group."""
        name = self.group_of(source)
        if name is not None and self.group_of(copy) is None:
            self._groups[name].insert(self._groups[name].index(source) + 1, copy)

    def state(self) -> list[list]:
        return [[name, list(ids)] for name, ids in self._groups.items()]

    def merge(self, saved: object) -> None:
        """Add saved groups ([name, [structure id, …]], …); a name taken gets _2, _3…, and a
        structure already in a group stays where it is. Bad entries are dropped."""
        for item in saved if isinstance(saved, list) else []:
            if not (isinstance(item, list) and len(item) == 2 and isinstance(item[0], str)
                    and isinstance(item[1], list)):  # fmt: skip
                continue
            ids = [p for p in item[1] if isinstance(p, str) and self.group_of(p) is None]
            if ids:
                self._groups[self.free_name(item[0])] = list(dict.fromkeys(ids))


# -- a session's groups, changed and told ---------------------------------------------------------
def _changed(session: WorkbenchSession) -> None:
    session.touched()
    session.proteinsChanged.emit()


def make(session: WorkbenchSession, name: str, proteins: Sequence[str]) -> str:
    """Group *proteins* under *name* (made free); the name given."""
    made = session.groups.make(name, proteins)
    _changed(session)
    return made


def add(session: WorkbenchSession, name: str, proteins: Sequence[str]) -> None:
    session.groups.add(name, proteins)
    _changed(session)


def remove(session: WorkbenchSession, proteins: Sequence[str]) -> None:
    session.groups.remove(proteins)
    _changed(session)


def ungroup(session: WorkbenchSession, name: str) -> None:
    session.groups.ungroup(name)
    _changed(session)


def rename(session: WorkbenchSession, old: str, new: str) -> bool:
    if not session.groups.rename(old, new):
        return False
    _changed(session)
    return True


def present(session: WorkbenchSession, name: str) -> list[str]:
    """The members of *name* that are here, in the list's order."""
    members = set(session.groups.members(name))
    return [d.id for d in session.displays if d.id in members]


def set_visible(session: WorkbenchSession, name: str, visible: bool) -> None:
    """Show or hide every structure of the group *name*."""
    from . import visibility

    visibility.set_structures_shown(session, present(session, name), visible)


def included_state(session: WorkbenchSession, name: str) -> int:
    """Whether every structure of the group *name* is included in calculations, some are, or
    none (:data:`~.parts.ALL`, :data:`~.parts.SOME`, :data:`~.parts.NONE`)."""
    from . import parts

    states = {parts.included_state(session, p, parts.whole(session, p))
              for p in present(session, name)}  # fmt: skip
    if len(states) == 1:
        return states.pop()
    return parts.SOME if states else parts.ALL


def set_included(session: WorkbenchSession, name: str, on: bool) -> bool:
    """Include every structure of the group *name* in calculations, or leave them all out, in
    one undoable step."""
    from . import parts

    members = present(session, name)
    changes = {p: parts.whole(session, p) for p in members}
    return parts.set_included_many(session, changes, on, f"group {name}")
