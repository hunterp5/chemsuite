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

"""The ADMET models chemsuite ships, in ``data/``, pinned by size and SHA-256.

Each file is a ``.csqm`` archive written by ``scripts/admet/train.py``: a plain ``.npz`` read
with ``allow_pickle=False``, so **opening one never runs code**. The pins below are what
``--ship`` printed when the model was built, and ``tests/admet/test_models.py`` checks the
shipped copies against them — the arrangement :mod:`chemsuite.permeability.models` and
:mod:`chemsuite.ionisation.unipka.weights` both use.

The models are GPL-3.0-or-later, as chemsuite is. What they were fitted on is public data whose
terms are recorded in ``data/NOTICE-chemsuite-admet.txt`` beside the MIT license of Biogen's
set; a ``.csqm`` carries its own training keys and values, so that NOTICE travels inside the
model as well as beside it.
"""

from __future__ import annotations

from pathlib import Path

from chemsuite.qsar.model import Model
from chemsuite.qsar.shipped import Pin, digest, model_once
from chemsuite.qsar.shipped import mismatch as pin_mismatch

from . import Endpoint, by_id

DATA = Path(__file__).parent / "data"

#: The training script to rerun when a pin is missing, named in the message.
SCRIPT = "scripts/admet/train.py"

#: endpoint id -> the pin for its archive. Filled by ``train.py --ship``, which prints these
#: lines; a model refitted without updating them fails the test rather than shipping silently.
PINS: dict[str, Pin] = {
    "herg": Pin(20058603, "1fb9c35c76eb7584c415341abf83371fd9ff10f1ba0e85849dc738ba581bd43a"),
    "hlm_clint": Pin(3800339, "f8cdfa21bd9b5e098741235457204216d9e1dee4ced704f32e52b472743bb3b2"),
}


def _found(endpoint: Endpoint | str) -> Endpoint:
    return by_id(endpoint) if isinstance(endpoint, str) else endpoint


def path_for(endpoint: Endpoint | str) -> Path:
    """Where the archive for *endpoint* is shipped."""
    return DATA / _found(endpoint).file


def mismatch(endpoint: Endpoint | str) -> str:
    """Why the shipped archive is not the pinned one, or "" when it is."""
    found = _found(endpoint)
    return pin_mismatch(found, path_for(found), PINS.get(found.id), SCRIPT)


def model(endpoint: Endpoint | str) -> Model:
    """The shipped model for *endpoint*, read once per process."""
    return model_once(path_for(endpoint), "ADMET")


def installed(endpoint: Endpoint | str) -> bool:
    """Whether the archive for *endpoint* is there to be loaded."""
    return path_for(endpoint).is_file()


__all__ = [
    "DATA",
    "PINS",
    "Pin",
    "digest",
    "installed",
    "mismatch",
    "model",
    "path_for",
]
