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

"""One connection between the viewer and the table, as either end holds it.

Either end may ask the other something and waits for the answer (:meth:`Link.call`), or tell it
that something changed (:meth:`Link.tell`). Both can be waiting at once: an end that waits still
answers what only reads, and keeps changes and news until the command that waited is over, so
neither end blocks the other and nothing is changed in the middle of a command.

What carries the bytes is a :class:`Carrier`: :func:`loopback` within one program,
:mod:`.local_socket` between two.
"""

from __future__ import annotations

import hmac
import inspect
import logging
import threading
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from functools import cache
from typing import Any, Protocol, get_type_hints

from .messages import MAX_BYTES, Frames, MessageError, check, pack

log = logging.getLogger(__name__)

#: how long the other end may be silent while an answer is awaited (s)
PATIENCE = 60.0
#: the most a stranger may send before saying the password
_HELLO_BYTES = 4096


class BridgeError(RuntimeError):
    """The other end could not do what was asked."""


class BridgeClosed(BridgeError):
    """There is no other end any more. A change asked for as it went may have been made."""


class Carrier(Protocol):
    """What takes a link's bytes to the other end; it hands what arrives to :meth:`Link.feed`."""

    def send(self, data: bytes) -> None: ...

    def wait(self, seconds: float) -> bool:
        """Block until something arrived (and was fed), at most *seconds*: whether it did."""
        ...

    def later(self, run: Callable[[], None]) -> None:
        """Call *run* once the command that is waiting now is over."""
        ...

    def close(self) -> None: ...


@cache
def signature(function: Callable[..., Any]) -> tuple[tuple[Any, ...], Any]:
    """The types of a protocol method's arguments, and of what it returns."""
    hints = get_type_hints(function, include_extras=True)
    names = [name for name in inspect.signature(function).parameters if name != "self"]
    return tuple(hints[name] for name in names), hints["return"]


@dataclass(frozen=True)
class Call:
    """Something the other end may ask for: the protocol's method, and what does it here."""

    method: Callable[..., Any]
    run: Callable[..., Any]
    #: it changes nothing, so it is answered even while this end waits for an answer itself
    reads: bool = False


class Link:
    """One end. *calls* are what the other end may ask of this one: nothing else is reachable."""

    def __init__(self, calls: Mapping[str, Call], *, password: str | None = None) -> None:
        self._calls = dict(calls)
        self._carrier: Carrier | None = None
        self._password = password  # the other end must say it first (None: it is known)
        self._frames = Frames(MAX_BYTES if password is None else _HELLO_BYTES)
        self._thread = threading.get_ident()
        self._number = 0
        self._awaited: set[int] = set()
        self._answers: dict[int, tuple[bool, Any]] = {}
        self._held: list[list[Any]] = []  # arrived while waiting, for afterwards
        self.closed = False
        #: called with a topic and its values when the other end tells of a change
        self.heard: Callable[[str, list[Any]], None] = lambda _topic, _values: None
        #: called once, when the other end has said the password
        self.greeted: Callable[[], None] = lambda: None
        #: called once each, when the link closes, whichever end closed it
        self.on_close: list[Callable[[], None]] = []

    def carry(self, carrier: Carrier) -> None:
        self._carrier = carrier

    # -- asking -------------------------------------------------------------------------------
    def call(self, method: Callable[..., Any], *args: Any) -> Any:
        """What the other end's *method* returns for *args*. Raises BridgeError."""
        name = method.__name__
        self._usable()
        self._number += 1
        number = self._number
        data = pack(["call", number, name, list(args)])
        self._awaited.add(number)
        try:
            self._send(data)
            self._wait_for(number, name)
            done, result = self._answers.pop(number)
        finally:
            self._awaited.discard(number)
            if self._held and not self._awaited and self._carrier is not None:
                self._carrier.later(self._take_held)
        if not done:
            raise BridgeError(str(result))
        check(result, signature(method)[1], name)
        return result

    def _wait_for(self, number: int, name: str) -> None:
        while number not in self._answers:
            arrived = self._carrier is not None and self._carrier.wait(PATIENCE)
            if number in self._answers:
                return
            if self.closed or not arrived:
                # what was asked may be done or not: the ends can no longer agree on it
                log.error("no answer to %s: the link is closed", name)
                self.close()
                raise BridgeClosed("The other chemsuite window does not answer")

    def tell(self, topic: str, *values: Any) -> None:
        """Say that *topic* changed; nothing is waited for."""
        if not self.closed:
            self._send(pack(["news", topic, list(values)]))

    def greet(self, password: str) -> None:
        self._send(pack(["hello", password]))

    def _usable(self) -> None:
        if threading.get_ident() != self._thread:
            raise RuntimeError("the bridge is used on the window's thread only")
        if self.closed or self._carrier is None:
            raise BridgeClosed("The other chemsuite window is closed")

    def _send(self, data: bytes) -> None:
        if self._carrier is not None and not self.closed:
            self._carrier.send(data)

    # -- hearing ------------------------------------------------------------------------------
    def feed(self, data: bytes) -> None:
        """Take *data* as it arrives, and do what each whole message in it says."""
        if self.closed:
            return
        self._frames.feed(data)
        while not self.closed:
            try:
                message = self._frames.next()
                if message is None:
                    return
                self._check_shape(message)
            except MessageError as error:
                log.error("the link is closed: %s", error)
                self.close()
                return
            self._hear(message)

    def _check_shape(self, message: list[Any]) -> None:
        shapes: dict[str, tuple[type, ...]] = {
            "hello": (str, str),
            "call": (str, int, str, list),
            "news": (str, str, list),
            "done": (str, int, object),
            "failed": (str, int, str),
        }
        kind = message[0] if message and isinstance(message[0], str) else ""
        wanted = shapes.get(kind)
        if wanted is None or len(message) != len(wanted):
            raise MessageError("an unknown message")
        for item, hint in zip(message, wanted, strict=True):
            check(item, hint, kind)
        if (kind == "hello") != (self._password is not None):
            raise MessageError("the other end did not introduce itself")

    def _hear(self, message: list[Any]) -> None:
        kind = message[0]
        if kind == "hello":
            self._meet(message[1])
        elif kind in ("done", "failed"):
            if message[1] in self._awaited:
                self._answers[message[1]] = (kind == "done", message[2])
        elif (self._awaited or self._held) and not self._only_reads(message):  # in order
            self._held.append(message)
        else:
            self._act(message)

    def _meet(self, password: str) -> None:
        if not hmac.compare_digest(password.encode(), (self._password or "").encode()):
            log.error("the link is closed: a wrong password")
            self.close()
            return
        self._password = None
        self._frames.limit = MAX_BYTES
        self.greeted()

    def _only_reads(self, message: list[Any]) -> bool:
        call = self._calls.get(message[2]) if message[0] == "call" else None
        return call is not None and call.reads

    def _take_held(self) -> None:
        while self._held and not self._awaited and not self.closed:
            self._act(self._held.pop(0))

    def _act(self, message: list[Any]) -> None:
        if message[0] == "news":
            try:
                self.heard(message[1], message[2])
            except MessageError as error:
                log.error("the link is closed: %s", error)
                self.close()
        else:
            self._answer(message[1], message[2], message[3])

    def _answer(self, number: int, name: str, args: list[Any]) -> None:
        answered = False
        try:
            result = self._run(name, args)
            self._send(pack(["done", number, result]))
            answered = True
        except (BridgeError, MessageError) as error:
            self._send(pack(["failed", number, str(error)]))
            answered = True
        finally:  # a fault of this end's: reported here, and the other end is not left waiting
            if not answered and not self.closed:
                self._send(pack(["failed", number, f"{name} failed; the Log there says why"]))

    def _run(self, name: str, args: list[Any]) -> Any:
        call = self._calls.get(name)
        if call is None:
            raise MessageError(f"nothing here answers to {name}")
        wanted = signature(call.method)[0]
        if len(args) != len(wanted):
            raise MessageError(f"{name} takes {len(wanted)} values")
        for k, (item, hint) in enumerate(zip(args, wanted, strict=True)):
            check(item, hint, f"{name}'s value {k + 1}")
        return call.run(*args)

    # -- closing ------------------------------------------------------------------------------
    def close(self) -> None:
        if self.closed:
            return
        self.closed = True
        self._held.clear()
        while self.on_close:
            self.on_close.pop()()
        if self._carrier is not None:
            self._carrier.close()


# -- within one program --------------------------------------------------------------------------
class _Near(Carrier):
    """Hands the bytes straight to the other end, which has answered when :meth:`send` returns."""

    def __init__(self, other: Link) -> None:
        self._other = other

    def send(self, data: bytes) -> None:
        self._other.feed(data)

    def wait(self, seconds: float) -> bool:
        return False  # nothing more is coming

    def later(self, run: Callable[[], None]) -> None:
        run()  # what it tells of, this very command did

    def close(self) -> None:
        self._other.close()


def loopback(served: Link, calls: Mapping[str, Call] | None = None) -> Link:
    """The other end of *served*, in this program: every message is written and read as between
    two, on the one thread both share (which could not wait on a socket for itself)."""
    end = Link(calls or {})
    end.carry(_Near(served))
    served.carry(_Near(end))
    return end


def protocol_calls(*calls: tuple[Callable[..., Any], Callable[..., Any]], reads: bool) -> dict:
    """:class:`Call` of each (protocol method, what does it), by name."""
    return {method.__name__: Call(method, run, reads) for method, run in calls}


def checked(values: Sequence[Any], hints: Sequence[Any], what: str) -> None:
    """Raise MessageError unless *values* are what *hints* say, one each."""
    if len(values) != len(hints):
        raise MessageError(f"{what} carries {len(hints)} values")
    for item, hint in zip(values, hints, strict=True):
        check(item, hint, what)
