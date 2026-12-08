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

"""The permeability models chemsuite ships, in ``data/``, pinned by size and SHA-256.

Each file is a ``.csqm`` archive written by ``scripts/permeability/train.py``: a plain ``.npz``
read with ``allow_pickle=False``, so **opening one never runs code**. The pins below are what
``--ship`` printed when the model was built, and ``tests/permeability/test_models.py`` checks
the shipped copies against them — the arrangement
:mod:`chemsuite.ionisation.unipka.weights` uses for the pKa weights.

The models are GPL-3.0-or-later, as chemsuite is. What they were fitted on is public data whose
terms are recorded in ``data/NOTICE-chemsuite-permeability.txt`` beside the licence of
Biogen's MIT-licensed set; a ``.csqm`` carries its own training keys and values, so that NOTICE
travels inside the model as well as beside it.

One :class:`~chemsuite.qsar.model.Model` is kept per file per process: the archives are a few
megabytes and a run over a table would otherwise read one per chunk.
"""

from __future__ import annotations

from pathlib import Path

from chemsuite.qsar.model import Model
from chemsuite.qsar.shipped import Pin, digest, model_once
from chemsuite.qsar.shipped import mismatch as pin_mismatch

from . import Endpoint, by_id

DATA = Path(__file__).parent / "data"

#: The training script to rerun when a pin is missing, named in the message.
SCRIPT = "scripts/permeability/train.py"

#: endpoint id -> the pin for its archive. Filled by ``train.py --ship``, which prints these
#: lines; a model refitted without updating them fails the test rather than shipping silently.
PINS: dict[str, Pin] = {
    "mdck_er": Pin(1800941, "77c353a41d36482e13a063aa7763e084f1f2c771bcb8dc1d8107ca23ff69dbd0"),
    "caco2": Pin(3164625, "08b3d1921a67b7a191c9af496907882cde6c75f7bf699d003ce1417c5f245329"),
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
    return model_once(path_for(endpoint), "permeability")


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
