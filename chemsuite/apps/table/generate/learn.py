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
"""Following a campaign while it runs, and reading back what it learned.

Two things a reinforcement-learning run has that a sampling run does not: it says something every
step, and its molecules are worth keeping even when it is stopped half way.

- **The curve comes from the run's own log, not from the CSV.** REINVENT logs one line a step —
  ``Score: 0.59 Agent NLL: 36.17 Valid:  98% Step: 1`` — and the worker already forwards it,
  because :func:`chemsuite.apps.table.generate.worker` treats ``Step:`` as notable. So the panel's
  curve is read from a line that has already arrived rather than by polling a file that is being
  written from another process, and a step's number is REINVENT's own count, not ours.
- **The summary CSV holds every molecule sampled**, one row per molecule per step, duplicates
  included (``docs/generate/phase0.md`` §4b). A 500-step campaign of 64 is 32,000 rows, most of
  them near-copies of each other, so :func:`read_learned` collapses a molecule to its best-scoring
  appearance and keeps the best *limit* of what is left. The run's folder still has the whole CSV.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from pathlib import Path

from chemsuite.core.wording import plural

from .result import STRUCTURE_COLUMNS, TITLES, VALIDITY, is_valid, rows_of

#: REINVENT's per-step line. The numbers are its own rounding: two decimals of score is plenty
#: for a curve, and nothing here is used as a result — the CSV is.
STEP_LINE = re.compile(
    r"Score:\s*(?P<score>[-+0-9.eE]+)"
    r"(?:\s+Agent NLL:\s*(?P<nll>[-+0-9.eE]+))?"
    r"(?:\s+Valid:\s*(?P<valid>[0-9.]+)\s*%)?"
    r"\s+Step:\s*(?P<step>\d+)"
)
#: the column a campaign's molecules are ranked by
SCORE = "Score"


@dataclass(frozen=True)
class StepLine:
    """One step of a campaign, as its log line reported it."""

    step: int
    score: float
    #: the agent's negative log likelihood, or NaN when the line did not carry one
    nll: float = math.nan
    #: the fraction of the batch RDKit could read, or NaN
    valid: float = math.nan

    def to_json(self) -> list[float]:
        """Compactly, for the document: a curve of 500 steps is 500 of these."""
        return [self.step, self.score, self.nll, self.valid]

    @classmethod
    def from_json(cls, raw: object) -> StepLine | None:
        """One point back from the document, or None for anything that is not one."""
        if not isinstance(raw, (list, tuple)) or len(raw) < 2:
            return None
        numbers = [_number(value) for value in raw[:4]]
        step = numbers[0]
        if not math.isfinite(step) or step < 0:
            return None
        while len(numbers) < 4:
            numbers.append(math.nan)
        return cls(int(step), numbers[1], numbers[2], numbers[3])


def step_of(text: str) -> StepLine | None:
    """The step *text* reports, or None when the line is not a step report.

    A sampling run logs ``Step:`` lines of its own with no score in them, and so does a stalled
    campaign, so a line only counts when it carries both a step and a score.
    """
    found = STEP_LINE.search(text)
    if found is None:
        return None
    step = int(found.group("step"))
    valid = found.group("valid")
    return StepLine(
        step=step,
        score=_number(found.group("score")),
        nll=_number(found.group("nll")),
        valid=math.nan if valid is None else _number(valid) / 100.0,
    )


@dataclass(frozen=True)
class LearnResult:
    """What a campaign produced: the molecules worth keeping, and how it went."""

    columns: dict[str, list[str]] = field(default_factory=dict)
    #: molecules REINVENT sampled in all, counting duplicates and the rows that did not parse
    sampled: int = 0
    #: rows whose ``SMILES_state`` was not 1
    invalid: int = 0
    #: molecules sampled more than once, counted once each time after the first
    duplicates: int = 0
    #: the last step the CSV holds, which is how far the run got
    steps: int = 0
    #: the best single molecule's score, or NaN when nothing scored
    best: float = math.nan

    @property
    def count(self) -> int:
        first = next(iter(self.columns.values()), [])
        return len(first)

    @property
    def structures(self) -> tuple[str, ...]:
        """The columns the table should parse as structures."""
        return tuple(name for name in STRUCTURE_COLUMNS if name in self.columns)


def read_learned(path: Path, *, limit: int = 0) -> LearnResult:
    """The campaign's molecules in *path*, best first, at most *limit* of them (0: all).

    A missing file, an empty one or one with only a header gives an empty result rather than an
    error: a campaign stopped before its first step finished wrote no rows, and that is a normal
    outcome.
    """
    rows, header = rows_of(path)
    if not header:
        return LearnResult()

    keep = [name for name in header if name != VALIDITY]
    invalid = 0
    steps = 0
    best: list[dict[str, str]] = []
    where: dict[str, int] = {}
    duplicates = 0
    for row in rows:
        steps = max(steps, _step_number(row))
        if not is_valid(row, header):
            invalid += 1
            continue
        smiles = (row.get("SMILES") or "").strip()
        seen = where.get(smiles)
        if seen is None:
            where[smiles] = len(best)
            best.append(row)
            continue
        duplicates += 1
        if _score(row) > _score(best[seen]):
            best[seen] = row

    best.sort(key=_rank)
    top = best if limit <= 0 else best[:limit]
    columns: dict[str, list[str]] = {TITLES.get(name, name): [] for name in keep}
    for row in top:
        for name in keep:
            columns[TITLES.get(name, name)].append(row.get(name, "") or "")
    return LearnResult(
        columns=columns,
        sampled=len(rows),
        invalid=invalid,
        duplicates=duplicates,
        steps=steps,
        best=_score(best[0]) if best else math.nan,
    )


def _rank(row: dict[str, str]) -> tuple[float, int]:
    """Best score first, and the earliest step first among equal scores.

    A molecule with no score at all sorts last: ``-nan`` is not an order, so it is spelled out.
    """
    score = _score(row)
    return (math.inf if math.isnan(score) else -score, _step_number(row))


def _score(row: dict[str, str]) -> float:
    return _number(row.get(SCORE))


def _step_number(row: dict[str, str]) -> int:
    value = _number(row.get("step"))
    return int(value) if math.isfinite(value) else 0


def _number(value: object) -> float:
    """*value* as a float, or NaN: a CSV cell, a JSON value or a regex group."""
    if isinstance(value, bool) or value is None:
        return math.nan
    if isinstance(value, (int, float)):
        return float(value)
    text = str(value).strip()
    if not text:
        return math.nan
    try:
        return float(text)
    except ValueError:
        return math.nan


def summary(result: LearnResult, steps: int) -> str:
    """One line about a finished campaign, for the status bar and the pane."""
    text = f"{result.steps:,} of {steps:,} steps" if result.steps < steps else f"{steps:,} steps"
    text += f", {plural(result.count, 'molecule')} kept of {result.sampled:,} sampled"
    if math.isfinite(result.best):
        # "best molecule", not "best score": the pane shows this line beside the best step mean,
        # which is also a score, and two different numbers called "best" read as a contradiction.
        text += f", best molecule {result.best:.3f}"
    return text
