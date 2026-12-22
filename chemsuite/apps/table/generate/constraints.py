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
"""The two things a campaign asks of every molecule that are not endpoints.

REINVENT's scoring block holds three kinds of component, and only one of them is an endpoint
(``reinvent/scoring/config.py``):

- a **scorer** answers with a number, which a transform turns into a desirability and a weight
  folds into the mean — that is what :mod:`chemsuite.apps.table.generate.components` offers;
- a **penalty** multiplies the whole score afterwards. ``MatchingSubstructure`` is one: it is
  **1.0 when the SMARTS matches and 0.5 when it does not**, so "must contain" is really "halve
  the score without it". The user guide says so in those words;
- a **filter** is applied before everything else and zeroes what it rejects. ``ReactionFilter``
  is one, for R-groups and Linker only, because it needs the attachment-point labels those two
  generators write.

Neither takes a transform or a weight, so neither is a row in the objective grid; both are
fields of the Optimize dialog, and both live here so the config that renders them stays Qt-free.

**The reaction filter's SMARTS run backwards.** REINVENT's filters decompose the molecule at the
bond the generator made and ask whether a listed reaction could have formed it, so each pattern
is a *retro* reaction — the product on the left and the fragments on the right
(``reinvent/chemistry/library_design/reaction_definitions/data/reaction_definitions.csv``).
chemsuite's own :mod:`chemsuite.apps.table.analysis.reaction_templates` are forward Hartenfeller
reactions and are **not** interchangeable with them, which is why nothing here converts between the
two.
"""

from __future__ import annotations

from dataclasses import dataclass, replace

#: how REINVENT spells the filter's three modes, and what each is called in the dialog
REACTION_FILTERS = {
    "": "None",
    "selective": "Selective",
    "nonselective": "Non-selective",
    "definedselective": "Defined selective",
}


@dataclass(frozen=True)
class Constraints:
    """The penalty and the filter a campaign runs with; every field empty is none of them."""

    #: a SMARTS every molecule should contain; without it the molecule's score is halved
    must_contain: str = ""
    #: whether that match respects chirality
    use_chirality: bool = False
    #: one of :data:`REACTION_FILTERS`, or ``""`` for no filter
    reaction_filter: str = ""
    #: the retro reaction SMARTS the filter allows, one per entry
    reactions: tuple[str, ...] = ()

    @property
    def any(self) -> bool:
        return bool(self.must_contain.strip()) or self.filters

    @property
    def filters(self) -> bool:
        """Whether the reaction filter is on and has something to allow."""
        return bool(self.reaction_filter) and bool(self.reactions)

    def to_json(self) -> dict:
        return {
            "must_contain": self.must_contain,
            "use_chirality": bool(self.use_chirality),
            "reaction_filter": self.reaction_filter,
            "reactions": list(self.reactions),
        }

    @classmethod
    def from_json(cls, raw: object) -> Constraints:
        """*raw* as constraints, falling back to none of them field by field."""
        blank = cls()
        if not isinstance(raw, dict):
            return blank
        kind = raw.get("reaction_filter")
        said = raw.get("reactions")
        reactions = tuple(str(text) for text in said) if isinstance(said, list) else ()
        return replace(
            blank,
            must_contain=str(raw.get("must_contain") or ""),
            use_chirality=bool(raw.get("use_chirality")),
            reaction_filter=kind if kind in REACTION_FILTERS else blank.reaction_filter,
            reactions=reactions,
        )

    def problem(self, generator: str = "") -> str:
        """Why these cannot be run, or ``""``.

        Checked before the run, as everything else is: REINVENT validates its config after the
        run has started, so a bad SMARTS reads as a crash rather than a mistake (phase 0 §3a).
        """
        from rdkit import Chem, rdBase

        from chemsuite.apps.table.analysis.reactions import TemplateError, parse_template

        pattern = self.must_contain.strip()
        with rdBase.BlockLogs():
            if pattern and Chem.MolFromSmarts(pattern) is None:
                return f"{pattern!r} is not a SMARTS pattern, so nothing can be required of it."
        if not self.reaction_filter:
            return ""
        if generator and generator not in ("rgroups", "linker"):
            return "The reaction filter only applies to R-groups and Linker."
        if not self.reactions:
            return "The reaction filter needs at least one reaction."
        for text in self.reactions:
            try:
                parse_template(text)
            except TemplateError as err:
                return f"The reaction {text!r} cannot be used: {err}"
        return ""
