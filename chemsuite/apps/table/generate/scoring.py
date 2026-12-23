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
"""The ``[stage.scoring]`` block: chemsuite's endpoints, REINVENT's, and the two constraints.

chemsuite's own endpoints go in as **one ``ExternalProcess`` component**, one endpoint per
property, exactly as phase 2 ran them. Each of REINVENT's own components goes in as a block of
its own beside it, and the penalty and the filter after them.

**Where the desirability is computed differs, and the curve does not.** chemsuite's endpoints
arrive already transformed, because its scorer applies
:class:`chemsuite.apps.table.column_math.mpo.Desirability` itself; REINVENT's components answer with
a raw number that REINVENT transforms, so the same curve has to be written into the config. Its
registry has no linear ramp, so not every shape survives the journey — but the ones that do are
not approximations, they are the same function:

======================  =========================================================================
chemsuite's shape       what REINVENT is told, and how close it is
======================  =========================================================================
``sigmoid``             ``sigmoid`` with ``k = K_FACTOR * steepness``. REINVENT's ``k`` is scaled
                        by ``10 / (high - low)`` and its logistic runs in base 10, chemsuite's by
                        ``ln(99) / half``; equating the two gives ``2 ln(99) / (10 ln 10)``.
                        Measured against the 4.9.34 install: **2.6e-8**.
``reversesigmoid``      ``reverse_sigmoid``, the same constant — upstream's own comment is that
                        the two differ by a sign.
``doublesigmoid``       ``double_sigmoid`` with ``coef_div = 100`` and
                        ``coef_si = coef_se = 100 * 2 ln(99) * steepness / (half * ln 10)``.
                        REINVENT's is two half-curves meeting at the center and chemsuite's is a
                        product of two logistics, so this one is close rather than equal:
                        **1e-4** over every band measured.
``maximize`` + Step     ``right_step`` at *high*: both are 1 at or above it.
``minimize`` + Step     ``left_step`` at *low*: both are 1 at or below it.
``target`` + Step       ``step``: both are 1 within [*low*, *high*].
======================  =========================================================================

The soft ramps (``maximize``, ``minimize`` and ``target`` without Step) and ``gaussian`` have no
counterpart at all — ``symmetric_exponential_decay`` is ``exp(-k|x - t|)``, a cusp and not a bell
— so :func:`transform_problem` refuses them rather than quietly scoring something else, and the
objective grid does not offer them on a REINVENT row.

``scripts/review/generate_check.py --transforms`` re-measures every row of that table against the
install itself; the numbers above are what it printed.
"""

from __future__ import annotations

import math
from dataclasses import replace

from chemsuite.apps.table.column_math.mpo import Desirability

from .components import NO_PARAM, STEP_ONLY, Component, by_key, param_value
from .config import toml_bool, toml_string
from .constraints import Constraints
from .objective import Objective

#: ``2 ln(99) / (10 ln 10)``: chemsuite's steepness as REINVENT's sigmoid ``k`` (see the table)
K_FACTOR = 2.0 * math.log(99.0) / (10.0 * math.log(10.0))
#: the scale ``coef_si`` and ``coef_se`` are written against, REINVENT's own default
COEF_DIV = 100.0
#: how :data:`chemsuite.apps.table.column_math.mpo.COMBINE` is spelled in REINVENT's scoring block
AGGREGATORS = {"geometric": "geometric_mean", "arithmetic": "arithmetic_mean"}


def toml_value(value: object) -> str:
    """A fixed parameter as TOML: a string, a bool, a number, or a list of strings."""
    if isinstance(value, bool):
        return toml_bool(value)
    if isinstance(value, (int, float)):
        return repr(value)
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(toml_string(str(item)) for item in value) + "]"
    return toml_string(str(value))


def transform_problem(curve: Desirability) -> str:
    """Why REINVENT cannot draw this curve, or ``""``."""
    if curve.shape in ("sigmoid", "reversesigmoid", "doublesigmoid"):
        return ""
    if curve.shape in STEP_ONLY:
        if curve.hard:
            return ""
        return (
            f"REINVENT has no straight ramp, so “{curve.column}” needs Step checked or an "
            "S-curve shape."
        )
    return (
        f"REINVENT cannot draw a bell curve, so “{curve.column}” cannot be scored by one of its "
        "own components."
    )


def transform_lines(curve: Desirability) -> list[str]:
    """*curve* as REINVENT's own transform; raises :class:`ValueError` for one it cannot draw."""
    refused = transform_problem(curve)
    if refused:
        raise ValueError(refused)
    low, high = sorted((curve.low, curve.high))
    if high <= low and curve.shape in ("sigmoid", "reversesigmoid"):
        # No band to spread a slope over. chemsuite's own curve is a step at the one value there,
        # and REINVENT's zero-width sigmoid is a step one side of it — but at the value itself
        # the two disagree, so the step transform is written instead, which does not.
        curve = replace(curve, shape="maximize" if curve.shape == "sigmoid" else "minimize")
    if curve.shape in ("sigmoid", "reversesigmoid"):
        kind = "sigmoid" if curve.shape == "sigmoid" else "reverse_sigmoid"
        return [
            f'transform.type = "{kind}"',
            f"transform.low = {float(low)}",
            f"transform.high = {float(high)}",
            f"transform.k = {K_FACTOR * float(curve.steepness)}",
        ]
    if curve.shape == "doublesigmoid":
        half = 0.5 * (high - low)
        # The slope that puts chemsuite's own edges through the same two points. A band of no
        # width has no slope to match: ``coef_div = 0`` makes REINVENT's own curve a spike at
        # that value, which is what chemsuite's draws there too.
        div = COEF_DIV if half > 0 else 0.0
        coef = (
            COEF_DIV * 2.0 * math.log(99.0) * float(curve.steepness) / (half * math.log(10.0))
            if half > 0
            else 1.0
        )
        return [
            'transform.type = "double_sigmoid"',
            f"transform.low = {float(low)}",
            f"transform.high = {float(high)}",
            f"transform.coef_div = {div}",
            f"transform.coef_si = {coef}",
            f"transform.coef_se = {coef}",
        ]
    if curve.shape == "maximize":
        return ['transform.type = "right_step"', f"transform.high = {float(high)}"]
    if curve.shape == "minimize":
        return ['transform.type = "left_step"', f"transform.low = {float(low)}"]
    return [
        'transform.type = "step"',
        f"transform.low = {float(low)}",
        f"transform.high = {float(high)}",
    ]


def _external_block(objective: Objective, executable: str, args: str) -> list[str]:
    """chemsuite's own endpoints: one component, one endpoint per property.

    Every endpoint repeats the same executable and arguments, which the component requires — it
    raises if two endpoints disagree on them.
    """
    local = objective.local
    if not local:
        return []
    lines = ["", "[[stage.scoring.component]]", "[stage.scoring.component.ExternalProcess]"]
    for item in local:
        lines.extend(
            [
                "[[stage.scoring.component.ExternalProcess.endpoint]]",
                f"name = {toml_string(item.name)}",
                f"weight = {float(item.desirability.weight)}",
                f"params.executable = {toml_string(executable)}",
                f"params.args = {toml_string(args)}",
                f"params.property = {toml_string(item.name)}",
            ]
        )
    return lines


def _component_blocks(objective: Objective) -> list[str]:
    """One block per REINVENT component, with every endpoint that names it.

    Two endpoints of one component share a block, which is how REINVENT reads its parameters:
    it collects them into a list per key, one entry per endpoint.
    """
    lines: list[str] = []
    for name, items in objective.by_component().items():
        head = f"stage.scoring.component.{name}"
        lines.extend(["", "[[stage.scoring.component]]", f"[{head}]"])
        for item in items:
            found = by_key(item.key)
            if found is None:  # refused long before this by Objective.problem
                raise ValueError(f"There is no REINVENT component called {item.key!r}.")
            lines.append(f"[[{head}.endpoint]]")
            lines.append(f"name = {toml_string(item.name)}")
            lines.append(f"weight = {float(item.desirability.weight)}")
            lines.extend(_params(found, item.param))
            lines.extend(transform_lines(item.desirability))
    return lines


def _params(found: Component, param: str) -> list[str]:
    lines = [f"params.{key} = {toml_value(value)}" for key, value in found.fixed]
    if found.param != NO_PARAM:
        lines.append(f"params.{found.param_name} = {toml_value(param_value(found, param))}")
    return lines


def _constraint_blocks(constraints: Constraints) -> list[str]:
    """The penalty and the filter, neither of which carries a transform or a weight."""
    lines: list[str] = []
    pattern = constraints.must_contain.strip()
    if pattern:
        head = "stage.scoring.component.MatchingSubstructure"
        lines.extend(
            [
                "",
                "[[stage.scoring.component]]",
                f"[{head}]",
                f"[[{head}.endpoint]]",
                'name = "Must contain"',
                f"params.smarts = {toml_string(pattern)}",
                f"params.use_chirality = {toml_bool(constraints.use_chirality)}",
            ]
        )
    if constraints.filters:
        head = "stage.scoring.component.ReactionFilter"
        reactions = ", ".join(toml_string(text) for text in constraints.reactions)
        lines.extend(
            [
                "",
                "[[stage.scoring.component]]",
                f"[{head}]",
                f"[[{head}.endpoint]]",
                'name = "Reaction filter"',
                f'params.type = "{constraints.reaction_filter}"',
                f"params.reaction_smarts = [{reactions}]",
            ]
        )
    return lines


def render_scoring(
    objective: Objective,
    executable: str,
    args: str,
    constraints: Constraints | None = None,
) -> list[str]:
    """The whole ``[stage.scoring]`` block.

    *executable* and *args* are what REINVENT runs chemsuite's scorer with, already translated
    for the side of the WSL boundary that resolves each (``stage.py``'s own docstring).
    """
    lines = ["", "[stage.scoring]", f'type = "{AGGREGATORS[objective.method]}"']
    lines.extend(_external_block(objective, executable, args))
    lines.extend(_component_blocks(objective))
    lines.extend(_constraint_blocks(constraints or Constraints()))
    return lines
