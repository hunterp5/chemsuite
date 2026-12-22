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

"""Messages between the viewer and the table: what crosses, and what is refused."""

import json
import struct
from typing import Any

import numpy as np
import pytest

from chemsuite.apps.table.model.table import Table
from chemsuite.bridge import messages, remote
from chemsuite.bridge import protocols as bridge
from chemsuite.bridge.link import BridgeClosed, BridgeError, Link, loopback
from chemsuite.bridge.messages import Frames, MessageError, check, pack
from chemsuite.bridge.protocols import Bridge, LinkedLigand, MoveLinked, Plot


def crossed(value: Any) -> Any:
    frames = Frames()
    frames.feed(pack([value]))
    message = frames.next()
    assert message is not None and frames.next() is None
    return message[0]


def test_plain_values_come_out_as_they_went_in() -> None:
    for value in (None, True, 3, -(2**40), 1.5, "Å ▸ é", b"\x00\xff", "", b"", [], (), {}, set(),
                  [1, "a", None, 2.5], ("a", ("b", 1)), {"x": [1], "a": {"b": b"c"}}, {"p", "q"},
                  [0.5] * 20, ["C", None, b"blob"]):  # fmt: skip
        back = crossed(value)
        assert back == value and type(back) is type(value)
    assert np.isnan(crossed([1.0] * 9 + [float("nan")])[-1])
    assert crossed(np.float64(2.5)) == 2.5 and type(crossed(np.int64(4))) is int


def test_arrays_keep_their_kind_and_shape_and_can_be_written() -> None:
    for array in (np.arange(5), np.eye(4), np.zeros((0, 3), np.float32), np.array([True, False])):
        back = crossed(array)
        assert back.dtype == array.dtype and np.array_equal(back, array)
        back[...] = 0
    assert crossed(np.array(["a", None], object)) == ["a", None]


def test_the_bridges_own_classes_cross() -> None:
    row = LinkedLigand(7, "1ATP", "E/ATP 355", b"mol", "CCO", "run", 3)
    assert crossed(row) == row
    plot = Plot("heatmap", {"columns": ("a", "b"), "color_range": (-1.0, 1.0), "n": None})
    assert crossed(plot) == plot
    moved = crossed(MoveLinked((("1ATP", np.eye(4)),)))
    assert moved.moved[0][0] == "1ATP" and np.array_equal(moved.moved[0][1], np.eye(4))


def test_a_table_opened_from_a_message_is_the_same_table() -> None:
    columns: dict[str, Any] = {
        "Frame": list(range(12)), "RMSD (Å)": [0.1 * k for k in range(12)],
        "Mixed": [1.5, None, "", *[2.0] * 9], "Pair": [f"A:{k}" for k in range(12)],
        "Held": np.array([1.0, np.nan] * 6), "Count": np.arange(12), "Held?": [0, 1] * 6,
        "Scalars": [np.float64(k) / 3 for k in range(12)],
    }  # fmt: skip
    straight, sent = Table.from_values(columns), Table.from_values(crossed(columns))
    assert sent.column_names == straight.column_names
    for name in columns:
        assert sent.kind(name) == straight.kind(name), name
        assert [sent.cell(name, i) for i in sent.oids] == [
            straight.cell(name, i) for i in straight.oids
        ], name


def test_live_objects_are_refused_where_they_are_sent() -> None:
    for value in (object(), Table(), lambda: None, {1: "a"}, np.array([1 + 2j])):
        with pytest.raises(MessageError):
            pack([value])


def _frame(text: bytes, rest: bytes = b"", *, magic=b"CSBR", version=messages.VERSION) -> bytes:
    return struct.pack(">4sHIQ", magic, version, len(text), len(rest)) + text + rest


@pytest.mark.parametrize(
    "data",
    [
        b"GET / HTTP/1.1\r\nHost: x\r\n\r\n",
        _frame(b"[[],[]]", version=messages.VERSION + 1),
        struct.pack(">4sHIQ", b"CSBR", messages.VERSION, 10, 2**60),  # a huge size, declared
        _frame(b"not json"),
        _frame(b"{}"),
        _frame(b"[" * 100_000),
        _frame(json.dumps([[{"b": 3}], []]).encode()),
        _frame(json.dumps([[{"b": -1}], [1]]).encode(), b"x"),
        _frame(json.dumps([[], [-5, 5]]).encode()),
        _frame(json.dumps([[], [5]]).encode(), b"abc"),
        _frame(json.dumps([[{"a": [0, "|O8", [1]]}], [8]]).encode(), b"\0" * 8),
        _frame(json.dumps([[{"a": [0, "<f8", [1000]]}], [8]]).encode(), b"\0" * 8),
        _frame(json.dumps([[{"a": [0, "<f8", [-1, -1]]}], [8]]).encode(), b"\0" * 8),
        _frame(json.dumps([[{"v": "Popen", "f": {}}], []]).encode()),
        _frame(json.dumps([[{"v": "RowCounts", "f": {"all": 1}}], []]).encode()),
        _frame(json.dumps([[{"v": "RowCounts", "f": {"all": "1", "shown": 1, "selected": 1}}],
                           []]).encode()),
        _frame(json.dumps([[{"x": 1}], []]).encode()),
        _frame(json.dumps([[{"d": [1]}], []]).encode()),
        _frame(json.dumps([[{"v": "RowCounts", "f": ["all", "shown", "selected"]}], []]).encode()),
        _frame(json.dumps([[{"a": [0, "<f8", [0, 10**30]]}], [0]]).encode()),
    ],
)  # fmt: skip
def test_what_is_not_a_message_is_refused(data) -> None:
    frames = Frames()
    frames.feed(data)
    with pytest.raises(MessageError):
        frames.next()


def test_a_message_arrives_whole_however_it_is_cut() -> None:
    data = pack(["one", b"x" * 100]) + pack(["two"])
    frames, found = Frames(), []
    for k in range(0, len(data), 7):
        frames.feed(data[k : k + 7])
        while (message := frames.next()) is not None:
            found.append(message[0])
    assert found == ["one", "two"]


def test_values_are_held_to_the_bridges_types() -> None:
    check(np.arange(3), bridge.Ids, "ids")
    check([("a", None), ("b", b"x")], list[tuple[str, bridge.Cell]], "ligands")
    for value, hint in ((np.eye(2), bridge.Ids), (np.zeros(3), bridge.Ids), (True, int), ("1", int),
                        (np.eye(3), bridge.Transform), ("abc", list[str]), ([1], set[str]),
                        ([("a", 3)], list[tuple[str, bridge.Cell]])):  # fmt: skip
        with pytest.raises(MessageError):
            check(value, hint, "it")


# -- a link --------------------------------------------------------------------------------------
class FakeTable:
    """Answers what a test needs of a table; what it does not define cannot be served."""

    def __init__(self) -> None:
        self.rows: list[Any] = []
        self.watching: dict[str, Any] = {}

    def _watch(self, topic, callback):
        self.watching[topic] = callback
        return lambda: self.watching.pop(topic)

    def __getattr__(self, name):  # every other method of the bridge: it says it was called
        if name not in vars(Bridge):
            raise AttributeError(name)
        if name.startswith("watch_"):
            return lambda callback: self._watch(name, callback)
        return lambda *args, **kwargs: self.rows.append((name, args))


def test_everything_the_bridge_has_can_be_asked_for() -> None:
    link = remote.serve_table(FakeTable())
    asked = {name for name in vars(Bridge) if not name.startswith("_")}
    watched = {name for name in asked if name.startswith("watch_")}
    assert set(link._calls) == asked - watched | {"_watch", "_unwatch"}
    changes = {name for name, call in link._calls.items() if not call.reads}
    assert changes == {"relabel", "change", "add_rows", "write_columns", "open_table", "show",
                       "tell"}  # fmt: skip


def test_only_what_is_listed_can_be_reached_with_the_right_values() -> None:
    table = FakeTable()
    served = remote.serve_table(table)
    near = loopback(served)

    def tell(text: str, more: str) -> None: ...
    def __init__() -> None: ...

    with pytest.raises(BridgeError, match="nothing here answers"):
        near.call(__init__)
    with pytest.raises(BridgeError, match="takes 1 values"):
        near.call(tell, "a", "b")
    with pytest.raises(BridgeError, match="not what the bridge takes"):
        near.call(Bridge.tell, 5)
    assert not table.rows and not near.closed
    remote.RemoteTable(near).tell("hello")
    assert table.rows == [("tell", ("hello",))]


def test_an_answer_of_the_wrong_type_is_refused() -> None:
    table = remote.RemoteTable(loopback(remote.serve_table(FakeTable())))
    with pytest.raises(MessageError, match="has_links"):
        table.has_links()  # the fake answers None


def test_the_table_is_followed_once_and_let_go() -> None:
    fake = FakeTable()
    table = remote.near_table(fake)
    heard: list[Any] = []
    first = table.watch_current(lambda id: heard.append(("a", id)))
    second = table.watch_current(lambda id: heard.append(("b", id)))
    fake.watching["watch_current"](4)
    first()
    fake.watching["watch_current"](None)
    assert heard == [("a", 4), ("b", 4), ("b", None)]
    second()
    second()  # again: nothing
    assert not fake.watching
    table.watch_counts(lambda: None)
    table.link.close()
    assert not fake.watching  # a link that closes follows nothing
    with pytest.raises(BridgeClosed):
        table.counts()


def test_news_of_the_wrong_kind_closes_the_link() -> None:
    fake = FakeTable()
    table = remote.near_table(fake)
    table.watch_current(lambda id: None)
    fake.watching["watch_current"]("not an id")
    assert table.link.closed and not fake.watching


class Wire:
    """A carrier the test delivers by hand."""

    def __init__(self) -> None:
        self.sent: list[bytes] = []
        self.next: list[Any] = []

    def send(self, data: bytes) -> None:
        self.sent.append(data)

    def wait(self, seconds: float) -> bool:
        if not self.next:
            return False
        self.next.pop(0)()
        return True

    def later(self, run: Any) -> None:
        self.after = run

    def close(self) -> None: ...


def test_while_waiting_reads_are_answered_and_changes_kept_for_later() -> None:
    fake = FakeTable()
    fake.current = lambda: 3  # type: ignore[method-assign]
    link, wire = remote.serve_table(fake), Wire()
    link.carry(wire)
    done_first: list[int] = []

    def meanwhile() -> None:
        link.feed(pack(["call", 1, "tell", ["held"]]))
        link.feed(pack(["call", 2, "current", []]))
        done_first.append(len(fake.rows))
        link.feed(pack(["done", 1, []]))

    wire.next.append(meanwhile)
    assert link.call(bridge.ViewerBridge.ligand_refs) == []
    assert not fake.rows  # not before the command that asked is over
    link.feed(pack(["call", 3, "tell", ["after it"]]))
    assert not fake.rows  # nor out of its turn
    wire.after()
    kinds = [read_one(data)[:2] for data in wire.sent]
    assert kinds == [
        ["call", 1],
        ["done", 2],
        ["done", 1],
        ["done", 3],
    ]
    assert done_first == [0] and fake.rows == [("tell", ("held",)), ("tell", ("after it",))]


def read_one(data: bytes) -> list[Any]:
    frames = Frames()
    frames.feed(data)
    message = frames.next()
    assert message is not None
    return message


def test_no_answer_closes_the_link() -> None:
    link = Link({})
    link.carry(Wire())
    with pytest.raises(BridgeClosed):
        link.call(Bridge.counts)
    assert link.closed


def test_a_fault_at_the_far_end_is_answered_and_not_hidden() -> None:
    fake = FakeTable()

    def broken() -> None:
        raise ZeroDivisionError

    fake.current = broken  # type: ignore[method-assign]
    link, wire = remote.serve_table(fake), Wire()
    link.carry(wire)
    with pytest.raises(ZeroDivisionError):  # reported in the program it is a fault of
        link.feed(pack(["call", 9, "current", []]))
    assert read_one(wire.sent[0])[:2] == ["failed", 9]


def test_a_stranger_is_turned_away() -> None:
    for first in (["hello", "wrong"], ["call", 1, "current", []], ["hello", "x" * 10_000]):
        fake = FakeTable()
        link = remote.serve_table(fake, password="right")
        link.carry(Wire())
        link.feed(pack(first))
        assert link.closed and not fake.rows
