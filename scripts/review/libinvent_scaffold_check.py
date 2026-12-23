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
"""What scaffolds LibInvent actually accepts: how the points are marked, and how many.

Two things the R-groups generator rests on are unmeasured. ``docs/generate/phase0.md`` §4 records
"LibInvent, 2 scaffolds, 100 each, giving 192" but not what those scaffolds looked like, and
:func:`chemsuite.apps.table.generate.config.seed_problem` refuses a scaffold carrying fewer than two
``*`` characters. Neither the notation nor the two-point floor was measured against the model. This
script measures both, because phase 0 §3's rule is that REINVENT's behavior is measured rather
than reasoned about::

    CHEMSUITE_REINVENT_PYTHON=/home/me/miniconda3/envs/reinvent4/bin/python \\
    CHEMSUITE_REINVENT_PRIORS=//wsl.localhost/Ubuntu/home/me/reinvent/priors \\
    python scripts/review/libinvent_scaffold_check.py [folder] [--wsl] [--per-input 20]

**Notation.** The seed file is written verbatim
(:func:`chemsuite.apps.table.generate.config.render_seeds`), so whatever a chemist types reaches the
model unchanged. Four spellings of one two-point scaffold are sampled: phase 0's zero-based maps,
the one-based maps the sketcher writes
(:func:`chemsuite.apps.table.reactions.rgroup_library.core_from_drawing` turns a drawn R1 into
``[*:1]``), bracketed bare dummies, and bare ``*``. If the one-based spelling fails, a
single-structure input that opens the sketcher has to renumber before it writes the seed.

**Count.** The same core with one, two and three attachment points, in both numbering styles. One
point — grow a single substituent off a fixed core — is an ordinary LibInvent job, and if the model
does it, the two-point floor is ours rather than REINVENT's.

Nothing here passes or fails on a chemist's judgment of the molecules: what is being measured is
whether the model accepts the seed and fits a group to every marked position. The ``R-groups``
column is printed for each case so the second half can be read off, and every run folder is left
in place with its TOML, log and CSV.

The exit code is 1 only when the control case — phase 0's own notation, which is known to work —
generates nothing, since that means the install or this script is broken rather than that
something was learned. Every other outcome is a measurement, and goes in phase0.md.
"""

from __future__ import annotations

import argparse
import os
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

from rdkit import Chem, rdBase

from chemsuite.apps.table.generate import Interpreter, SampleOptions, missing, seed_problem
from chemsuite.apps.table.generate.config import ATTACHMENT, generator_for, render_seeds
from chemsuite.apps.table.generate.runner import GenerateError, close_workers, probe, sample

#: molecules shown per case, so the output stays readable
SHOWN = 3


@dataclass(frozen=True)
class Case:
    """One scaffold to sample from, and why it is being tried."""

    key: str  # the run folder's name
    scaffold: str  # written to seeds.smi exactly as it is
    note: str  # what this case is testing

    @property
    def dummies(self) -> int:
        """Attachment points as RDKit counts them: dummy atoms, however they are spelled."""
        mol = parsed(self.scaffold)
        return 0 if mol is None else sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 0)

    @property
    def stars(self) -> int:
        """Attachment points as ``seed_problem`` counts them: ``*`` characters in the text.

        Printed beside :attr:`dummies` because the two can disagree — the check is textual, so
        anything else that puts a ``*`` in a SMILES would be counted as a position.
        """
        return self.scaffold.count(ATTACHMENT)


#: One scaffold, four spellings. Phase 0's is the control: it is the markup
#: ``scripts/review/generate_check.py`` samples with, so it is known to work.
NOTATION: tuple[Case, ...] = (
    Case(
        "maps-zero-based",
        "[*:0]Cc2ccc1cncc(C[*:1])c1c2",
        "phase 0's own markup (the control)",
    ),
    Case(
        "maps-one-based",
        "[*:1]Cc2ccc1cncc(C[*:2])c1c2",
        "what the sketcher writes, via core_from_drawing",
    ),
    Case(
        "bare-bracketed",
        "[*]Cc2ccc1cncc(C[*])c1c2",
        "unnumbered dummies, as the dialog's help text asks for",
    ),
    Case(
        "bare-star",
        "*Cc2ccc1cncc(C*)c1c2",
        "unnumbered and unbracketed",
    ),
)

#: The same core with one, two and three positions. A plain benzamide core rather than phase 0's,
#: so that adding and removing a position leaves obviously valid SMILES.
COUNT: tuple[Case, ...] = (
    Case("one-point-zero-based", "[*:0]c1ccc(C(=O)N)cc1", "one position, zero-based"),
    Case("one-point-one-based", "[*:1]c1ccc(C(=O)N)cc1", "one position, as the sketcher writes it"),
    Case("two-point-zero-based", "[*:0]c1ccc(C(=O)N[*:1])cc1", "two positions, zero-based"),
    Case("two-point-one-based", "[*:1]c1ccc(C(=O)N[*:2])cc1", "two positions, one-based"),
    Case(
        "three-point-zero-based",
        "[*:0]c1ccc(C(=O)N[*:1])c([*:2])c1",
        "three positions, zero-based",
    ),
    Case(
        "three-point-one-based",
        "[*:1]c1ccc(C(=O)N[*:2])c([*:3])c1",
        "three positions, one-based",
    ),
)


def say(text: str) -> None:
    print(text, flush=True)


def parsed(smiles: str) -> Chem.Mol | None:
    """*smiles* as a molecule, or None. Dummy atoms are kept, so a scaffold survives."""
    with rdBase.BlockLogs():
        return Chem.MolFromSmiles(smiles, sanitize=True)


def readable(cases: tuple[Case, ...]) -> int:
    """Refuse to start if a case's SMILES does not parse: that is a typo here, not a finding."""
    bad = [case for case in cases if parsed(case.scaffold) is None]
    for case in bad:
        say(f"{case.key}: FAILED — {case.scaffold!r} is not valid SMILES; fix this script")
    return len(bad)


def one_case(
    found: Interpreter, priors: Path, folder: Path, case: Case, per_input: int
) -> tuple[bool, str]:
    """Sample *case* and report it. Returns whether anything was generated, and a one-line verdict.

    ``seed_problem`` is deliberately not consulted before the run: the cases that matter most are
    the ones it currently refuses, and what is being measured is the model's answer, not ours.
    """
    refused = seed_problem(generator_for("rgroups"), [case.scaffold])
    verdict = "refused by chemsuite" if refused else "accepted by chemsuite"
    say(f"{case.key}: {case.scaffold}")
    say(f"    {case.note}; {case.dummies} dummy atoms, {case.stars} '*' in the text; {verdict}")

    options = SampleOptions(generator="rgroups", per_input=per_input)
    lines: list[str] = []
    start = time.monotonic()
    try:
        made = sample(found, folder, options, [case.scaffold], priors, messages=lines.append)
    except GenerateError as err:
        say(f"    REINVENT refused it: {err}")
        return False, f"{case.key}: REINVENT refused the seed"
    taken = time.monotonic() - start

    say(
        f"    {made.count} of {per_input} molecules in {taken:.1f} s "
        f"(invalid {made.invalid}, same as input {made.same_as_input})"
    )
    if not made.count:
        say(f"    nothing generated. The log ended: {lines[-5:]}")
        return False, f"{case.key}: accepted the seed but generated nothing"

    groups = list(made.columns.get("R-groups", []))
    structures = list(made.columns.get("Structure", []))
    scaffolds = list(made.columns.get("Scaffold", []))
    for i in range(min(SHOWN, len(structures))):
        fitted = groups[i] if i < len(groups) else ""
        say(f"        {structures[i]}    R-groups: {fitted!r}")
    if scaffolds:
        # LibInvent echoes the scaffold it worked from, which is how a silently rewritten or
        # truncated seed shows up — a one-point seed read as something else would differ here.
        say(f"        scaffold as REINVENT read it: {scaffolds[0]!r}")
    fitted = sorted({len(_groups(text)) for text in groups[:SHOWN]})
    say(f"        groups per molecule: {fitted} (positions asked for: {case.dummies})")
    return True, f"{case.key}: {made.count} molecules, {fitted} group(s) per molecule"


def _groups(text: str) -> list[str]:
    """The substituents in one ``R-groups`` cell, on the assumption REINVENT separates them
    with a pipe as it does LinkInvent's warheads.

    The separator is not recorded anywhere in phase 0, so the raw cells are printed above as
    well: if the counts come out as 1 everywhere, read them and fix this.
    """
    return [part for part in text.split("|") if part.strip()]


def check(found: Interpreter, priors: Path, root: Path, args: argparse.Namespace) -> int:
    absent = [item.name for item in missing(priors)]
    say(f"priors in {priors}: {'missing ' + ', '.join(absent) if absent else 'all present'}")
    if absent:
        return 1

    cases = NOTATION + COUNT
    if readable(cases):
        return 1
    say(f"seeds are written verbatim: {render_seeds([cases[0].scaffold])!r}\n")

    start = time.monotonic()
    ok, version = probe(found)
    say(f"probe: ok={ok} {version!r} ({time.monotonic() - start:.1f} s)\n")
    if not ok:
        return 1

    say("== notation: one scaffold, four spellings ==")
    verdicts: list[str] = []
    control_made = False
    for case in NOTATION:
        made, verdict = one_case(found, priors, root / case.key, case, args.per_input)
        verdicts.append(verdict)
        if case is NOTATION[0]:
            control_made = made
        say("")

    say("== count: one, two and three positions ==")
    for case in COUNT:
        _made, verdict = one_case(found, priors, root / case.key, case, args.per_input)
        verdicts.append(verdict)
        say("")

    close_workers()
    say("== what was measured ==")
    for verdict in verdicts:
        say(f"  {verdict}")
    say(f"\nruns left in {root}")
    if not control_made:
        say(
            "\nFAILED: the control case generated nothing, so nothing here can be read as a "
            "finding about LibInvent. Check the install with scripts/review/generate_check.py."
        )
        return 1
    say("\nRecord these in docs/generate/phase0.md before changing seed_problem.")
    return 0


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", nargs="?", default="", help="where the runs go")
    parser.add_argument(
        "--wsl", action="store_true", help="the interpreter is a Linux path inside WSL"
    )
    parser.add_argument("--per-input", type=int, default=20, help="molecules asked of each seed")
    args = parser.parse_args(argv)

    python = os.environ.get("CHEMSUITE_REINVENT_PYTHON", "")
    priors = os.environ.get("CHEMSUITE_REINVENT_PRIORS", "")
    if not python or not priors:
        sys.exit(
            "Set CHEMSUITE_REINVENT_PYTHON to REINVENT's python and "
            "CHEMSUITE_REINVENT_PRIORS to the priors folder"
        )

    found = Interpreter(python, wsl=args.wsl)
    if args.folder:
        root = Path(args.folder)
        root.mkdir(parents=True, exist_ok=True)
        return check(found, Path(priors), root, args)
    with tempfile.TemporaryDirectory(prefix="libinvent-scaffold-") as temporary:
        return check(found, Path(priors), Path(temporary), args)


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
