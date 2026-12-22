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
"""The scorer REINVENT runs: SMILES on stdin, chemsuite's desirabilities on stdout.

``python -I -m chemsuite.apps.table.generate.score <objective.json>``, which is what
:func:`chemsuite.apps.table.generate.stage.scorer_command` writes into REINVENT's config. It runs in
**chemsuite's own interpreter**, so the app's models and descriptors score a run without torch or
REINVENT ever entering this environment, and without this environment entering theirs.

Four rules come from reading ``comp_external_process.py`` and from measuring it
(``docs/generate/phase0.md`` §6, ``phase2.md``). Each one is a way a campaign of hours dies:

1. **This program never exits non-zero, and never changes the payload's keys.** REINVENT runs it
   with ``check=True``, so a failure here aborts the whole run with a ``ValueError`` from deep
   inside the component; and ``RLCSVReporter.submit`` raises ``RuntimeError: CSV header changed
   between steps`` if one batch's metadata keys differ from the last's. So a failure *while
   scoring* still prints every key the objective names, with zeros — the campaign survives a bad
   batch and the reason goes to stderr, which lands in the run's log. A failure *before* any
   molecule is scored (an unreadable objective, or one whose endpoints are refused) prints an
   empty payload instead, which stops the run at its first step with REINVENT's own clear error
   rather than optimizing nothing for hours.
2. **Every payload value is a list as long as the batch.** REINVENT zips the metadata, so a
   scalar — a count, a timing — kills the run several frames deep with ``TypeError: 'int' object
   is not iterable``, naming nothing. Diagnostics go to stderr, never into the payload.
3. **No score is ever NaN.** A missing value is desirability 0.0: a molecule nothing can be
   computed for is worth nothing, and a NaN would make REINVENT drop the component for that
   molecule instead.
4. **stdout carries the payload and nothing else.** fd 1 is duplicated for the reply and then
   pointed at stderr, so an RDKit warning or a stray ``print`` cannot corrupt the JSON. This is
   the same discipline :mod:`chemsuite.apps.table.generate.worker` uses on the other side of the
   run.

The raw value behind each desirability is sent as metadata, which REINVENT keeps as a column of
the summary CSV — so a campaign records what every molecule's properties actually were, not only
how desirable they were.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from collections.abc import Sequence
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:  # every import is paid once a step, so the objective is only a name here
    from chemsuite.apps.table.generate.objective import Objective

#: what the metadata column holding an endpoint's untransformed value is called. Not "(raw)":
#: REINVENT writes its own ``<name> (raw)`` column for every component, and two columns of one
#: name in the summary CSV would be ambiguous.
VALUE_SUFFIX = " value"


def _reply_stream():
    """fd 1, duplicated, with fd 1 itself sent to stderr (see rule 4)."""
    stream = os.fdopen(os.dup(1), "w", encoding="utf-8", newline="\n")
    os.dup2(2, 1)
    sys.stdout = sys.stderr
    return stream


def read_smiles(text: str) -> list[str]:
    """The batch REINVENT sent, which is exactly ``"\\n".join(smiles)``.

    Length is what matters, because REINVENT matches our scores against its own batch and a run
    ends on a mismatch. There is no trailing newline in what it sends, so **every** newline
    separates two molecules and a trailing one means the last molecule is the empty string — a
    generator does emit those. Only wholly empty input is an empty batch.
    """
    return text.split("\n") if text else []


def objective_at(spec: str) -> Objective:
    """The objective saved at *spec*, refused as a whole if anything in it cannot be scored."""
    from chemsuite.apps.table.generate.objective import Objective

    objective = Objective.from_json(Path(spec).read_text(encoding="utf-8"))
    refused = objective.problem()
    if refused:
        raise ValueError(refused)
    return objective


def payload_for(objective: Objective, smiles: Sequence[str]) -> dict[str, list]:
    """Every endpoint's desirability, and its raw value beside it."""
    from chemsuite.apps.table.generate.objective import scored

    result = scored(objective, [text.strip() for text in smiles])
    out: dict[str, list] = {}
    for name in objective.local_names:
        out[name] = _scores(result.desirability[name], len(smiles))
        out[name + VALUE_SUFFIX] = _optional(result.raw[name], len(smiles))
    return out


def blank_payload(names: Sequence[str], rows: int) -> dict[str, list]:
    """The same keys :func:`payload_for` would give, with nothing scored.

    This is what a batch that could not be computed sends, so the summary CSV's header is the
    same at every step of the run.
    """
    out: dict[str, list] = {}
    for name in names:
        out[name] = [0.0] * rows
        out[name + VALUE_SUFFIX] = [None] * rows
    return out


def _scores(values: Sequence[float], rows: int) -> list[float]:
    """Desirabilities as plain floats, a missing one as 0.0 (rule 3)."""
    out = [value if math.isfinite(value := float(number)) else 0.0 for number in values]
    return _sized(out, rows, 0.0)


def _optional(values: Sequence[float], rows: int) -> list[float | None]:
    """Raw values as plain floats, a missing one as null: it is read, not optimized."""
    out = [value if math.isfinite(value := float(number)) else None for number in values]
    return _sized(out, rows, None)


def _sized(values: list, rows: int, filler) -> list:
    """*values*, forced to the batch's length (rule 2)."""
    if len(values) == rows:
        return values
    return (values + [filler] * rows)[:rows]


def main(argv: Sequence[str]) -> int:
    replies = _reply_stream()
    started = time.monotonic()
    smiles = read_smiles(sys.stdin.read())
    payload: dict[str, list] = {}
    names: tuple[str, ...] = ()
    try:
        if len(argv) != 1:
            raise ValueError(
                "usage: python -m chemsuite.apps.table.generate.score <objective.json>"
            )
        # The names are learned before anything is scored, so a batch that fails can still
        # answer with the keys the run's CSV header already has (rule 1).
        objective = objective_at(argv[0])
        # Only chemsuite's own endpoints: REINVENT computes its components' in its own
        # interpreter, and a key it did not ask this program for would change the CSV header.
        names = objective.local_names
        payload = payload_for(objective, smiles)
    except Exception as err:  # noqa: BLE001 - rule 1: a raise here would end the campaign
        # The run's log is the only place this can be read, and a campaign is long: say what
        # went wrong, and how many molecules went unscored.
        print(f"chemsuite score: {type(err).__name__}: {err}", file=sys.stderr)
        payload = blank_payload(names, len(smiles))
    replies.write(json.dumps({"version": 1, "payload": payload}) + "\n")
    replies.flush()
    print(
        f"chemsuite score: {len(smiles)} molecules, {len(payload)} values, "
        f"{time.monotonic() - started:.2f} s",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
