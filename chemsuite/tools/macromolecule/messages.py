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

"""Messages as bytes: what crosses between the viewer and the table (:mod:`.bridge`).

A message is a list of plain values: None, bools, numbers, text, bytes, lists, tuples, sets,
dicts with text keys, numeric arrays, and the frozen classes marked :func:`value`. Its frame is a
fixed head (magic, protocol version, two sizes), a JSON text, then the bytes and arrays the text
points at. Nothing is ever unpickled, and nothing a peer sends is trusted: sizes are checked before
anything is kept, and :func:`check` holds each value to the type the bridge declares for it.
"""

from __future__ import annotations

import json
import math
import struct
import types
from collections.abc import Collection, Mapping, Sequence
from collections.abc import Set as AbstractSet
from dataclasses import dataclass, fields
from functools import cache
from typing import Annotated, Any, TypeVar, Union, get_args, get_origin, get_type_hints

import numpy as np

#: raised by one with every change to what a message means
VERSION = 1
MAGIC = b"CSBR"
_HEAD = struct.Struct(">4sHIQ")  # magic, version, the text's size, the size of what follows it
#: the largest message sent or taken
MAX_BYTES = 1024**3
#: the arrays that may cross: plain numbers, little-endian
DTYPES = ("|b1", "|i1", "|u1", "<i2", "<u2", "<i4", "<u4", "<i8", "<u8", "<f4", "<f8")

T = TypeVar("T")
_VALUES: dict[str, type] = {}


class MessageError(ValueError):
    """A message that cannot be sent, or that is not one."""


@dataclass(frozen=True)
class Array:
    """What an array must be, in ``Annotated[np.ndarray, Array(...)]``: its dtype's kinds, and
    its shape (None: any size)."""

    kinds: str
    shape: tuple[int | None, ...]


def value(cls: type[T]) -> type[T]:
    """Let the frozen dataclass *cls* cross as itself."""
    _VALUES[cls.__name__] = cls
    return cls


# -- writing -------------------------------------------------------------------------------------
def pack(message: Sequence[Any]) -> bytes:
    """*message* as one frame."""
    parts: list[bytes] = []
    encoded = _encode(list(message), parts)
    text = json.dumps([encoded, [len(p) for p in parts]], separators=(",", ":")).encode()
    size = sum(len(p) for p in parts)
    if len(text) + size > MAX_BYTES:
        raise MessageError(f"too much to pass on at once ({(len(text) + size) / 1e9:.1f} GB)")
    return b"".join([_HEAD.pack(MAGIC, VERSION, len(text), size), text, *parts])


def _encode(item: Any, parts: list[bytes]) -> Any:
    if isinstance(item, np.generic):
        item = item.item()
    if item is None or isinstance(item, bool | int | float | str):
        return item
    if isinstance(item, bytes):
        parts.append(item)
        return {"b": len(parts) - 1}
    if isinstance(item, np.ndarray):
        return _encode_array(item, parts)
    if type(item).__name__ in _VALUES and type(item) is _VALUES[type(item).__name__]:
        held = vars(item)
        return {"v": type(item).__name__,
                "f": {f.name: _encode(held[f.name], parts) for f in fields(item)}}  # fmt: skip
    if isinstance(item, Mapping):
        if not all(isinstance(key, str) for key in item):
            raise MessageError("only names can be a message's keys")
        return {"d": {key: _encode(held, parts) for key, held in item.items()}}
    if isinstance(item, tuple):
        return {"t": [_encode(held, parts) for held in item]}
    if isinstance(item, AbstractSet):
        return {"s": [_encode(held, parts) for held in item]}
    if isinstance(item, Collection):
        held = list(item)
        if len(held) > 8 and all(type(v) is float for v in held):  # columns of numbers: packed
            return {"n": _encode_array(np.array(held, np.float64), parts)["a"]}
        return [_encode(v, parts) for v in held]
    raise MessageError(f"a {type(item).__name__} cannot be passed on")


def _encode_array(array: np.ndarray, parts: list[bytes]) -> Any:
    if array.dtype.kind in "OUS":
        return [_encode(v, parts) for v in array.tolist()]
    dtype = array.dtype.newbyteorder("<").str
    if dtype not in DTYPES:
        raise MessageError(f"an array of {array.dtype} cannot be passed on")
    parts.append(np.ascontiguousarray(array).astype(dtype, copy=False).tobytes())
    return {"a": [len(parts) - 1, dtype, list(array.shape)]}


# -- reading -------------------------------------------------------------------------------------
class Frames:
    """The messages in what has arrived so far."""

    def __init__(self, limit: int = MAX_BYTES) -> None:
        self.limit = limit
        self._data = bytearray()

    def feed(self, data: bytes) -> None:
        self._data += data

    def next(self) -> list[Any] | None:
        """The next whole message, or None until more arrives. Raises MessageError."""
        if len(self._data) < _HEAD.size:
            return None
        magic, version, text, size = _HEAD.unpack_from(self._data)
        if magic != MAGIC:
            raise MessageError("not a chemsuite message")
        if version != VERSION:
            raise MessageError(f"the other window speaks version {version} of the messages, "
                               f"this one {VERSION}: update chemsuite")  # fmt: skip
        if text + size > self.limit:
            raise MessageError("a message is too large")
        end = _HEAD.size + text + size
        if len(self._data) < end:
            return None
        with memoryview(self._data) as view:
            frame = bytes(view[_HEAD.size : end])
        del self._data[:end]
        return _unpack(frame, text)


def _unpack(frame: bytes, text: int) -> list[Any]:
    try:
        encoded, sizes = json.loads(frame[:text])
        parts: list[bytes] = []
        at = text
        for size in sizes:
            if type(size) is not int or size < 0:
                raise MessageError("a message's sizes are wrong")
            parts.append(frame[at : at + size])
            at += size
        if at != len(frame):
            raise MessageError("a message's sizes are wrong")
        message = _decode(encoded, parts)
    except MessageError:
        raise
    except (ValueError, TypeError, KeyError, IndexError, AttributeError, OverflowError,
            RecursionError) as error:  # fmt: skip
        raise MessageError(f"a damaged message ({type(error).__name__})") from error
    if not isinstance(message, list):
        raise MessageError("a message is a list")
    return message


def _decode(item: Any, parts: list[bytes]) -> Any:
    if isinstance(item, list):
        return [_decode(held, parts) for held in item]
    if not isinstance(item, dict):
        return item
    if set(item) == {"v", "f"}:
        cls = _VALUES[item["v"]]
        hints = _hints(cls)
        if set(item["f"]) != set(hints):
            raise MessageError(f"{item['v']} has other fields")
        given = {name: _decode(held, parts) for name, held in item["f"].items()}
        for name, held in given.items():
            check(held, hints[name], f"{item['v']}.{name}")
        return cls(**given)
    ((kind, held),) = item.items()
    if kind == "b":
        return parts[_index(held, parts)]
    if kind == "a":
        return _decode_array(held, parts)
    if kind == "n":
        return _decode_array(held, parts).tolist()
    if kind == "d":
        return {key: _decode(v, parts) for key, v in held.items()}
    if kind == "t":
        return tuple(_decode(v, parts) for v in held)
    if kind == "s":
        return {_decode(v, parts) for v in held}
    raise MessageError(f"nothing is written as {kind!r}")


def _index(held: Any, parts: list[bytes]) -> int:
    if type(held) is not int or not 0 <= held < len(parts):
        raise MessageError("a message points past its end")
    return held


def _decode_array(held: Any, parts: list[bytes]) -> np.ndarray:
    index, dtype, shape = held
    if dtype not in DTYPES or not all(type(n) is int and n >= 0 for n in shape):
        raise MessageError("a message's array is of no kind that may cross")
    data = parts[_index(index, parts)]
    if math.prod(shape) * np.dtype(dtype).itemsize != len(data):
        raise MessageError("a message's array has the wrong size")
    return np.frombuffer(data, dtype).reshape(shape).copy()


# -- checking ------------------------------------------------------------------------------------
@cache
def _hints(cls: type) -> dict[str, Any]:
    return get_type_hints(cls, include_extras=True)


def check(item: Any, hint: Any, what: str) -> None:
    """Raise MessageError unless *item* (named *what*) is what the type *hint* says."""
    if not _fits(item, hint):
        raise MessageError(f"{what} is not what the bridge takes ({type(item).__name__})")


def _fits(item: Any, hint: Any) -> bool:
    if hint is Any or hint is object:
        return True
    if hint is None or hint is types.NoneType:
        return item is None
    if hint is float:
        return type(item) in (float, int)
    if isinstance(hint, type) and get_origin(hint) is None:
        return type(item) is hint
    origin, args = get_origin(hint), get_args(hint)
    if origin in (Union, types.UnionType):
        return any(_fits(item, one) for one in args)
    if origin is Annotated:
        return _fits(item, args[0]) and all(_shaped(item, a) for a in args[1:])
    if origin is tuple:
        if type(item) is not tuple:
            return False
        if len(args) == 2 and args[1] is Ellipsis:
            return all(_fits(v, args[0]) for v in item)
        return len(item) == len(args) and all(map(_fits, item, args))
    if origin is Mapping:
        return type(item) is dict and all(_fits(v, args[1]) for v in item.values())
    if origin in (list, set):
        return type(item) is origin and all(_fits(v, args[0]) for v in item)
    if origin in (Sequence, Collection):
        if isinstance(item, np.ndarray):
            return args[0] is object and item.ndim == 1
        many = (list, tuple) if origin is Sequence else (list, tuple, set)
        return type(item) in many and all(_fits(v, args[0]) for v in item)
    raise MessageError(f"the bridge has no check for {hint}")


def _shaped(array: np.ndarray, wanted: Array) -> bool:
    return (array.dtype.kind in wanted.kinds and array.ndim == len(wanted.shape)
            and all(w is None or n == w
                    for n, w in zip(array.shape, wanted.shape, strict=True)))  # fmt: skip
