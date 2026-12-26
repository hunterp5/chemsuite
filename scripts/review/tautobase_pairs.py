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

"""The pairs file ``qm_bench.py tautomer`` reads, filtered out of Tautobase.

    python scripts/review/tautobase_pairs.py samples/qm/tautobase/Tautobase_SMIRKS.txt \
        samples/qm/tautobase/pairs.csv

Tautobase (Wahl & Sander, *JCIM* 2020, doi:10.1021/acs.jcim.0c00035) is CC BY-NC 4.0, so it is
evaluation-only: fetched by hand from ``WahlOya/Tautobase`` on GitHub into git-ignored
``samples/``, never committed or shipped (``docs/DECISIONS.md``). The filter is a script and not a
description because it chooses the difficulty of the benchmark: both machines must measure the
same pairs.

**log K is Tautomer 2 over Tautomer 1**, which the file does not say. It was read off pairs whose
answer is not in doubt: 2-hydroxypyridine to 2-pyridone is +3.5, acetone to its enol -8.63.
"""

from __future__ import annotations

import csv
import math
import re
import sys
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger

#: what the provenance column holds for a value its authors calculated or estimated. A blank cell
#: is most of the table and is kept, as is "M".
NOT_MEASURED = {"C", "E", "C/E"}
#: notes that contradict the row's own columns: a calculated value, or water that is not water
CONTRADICTED = re.compile(r"Calc\. method|In \d+% Ethanol", re.IGNORECASE)


def plain(smiles: str, stereo: bool = True) -> str:
    """Canonical SMILES without the atom maps, and without stereo when it is only a key."""
    mol = Chem.MolFromSmiles(smiles)
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    if not stereo:
        Chem.RemoveStereochemistry(mol)
    return Chem.CanonSmiles(Chem.MolToSmiles(mol))


def pairs(source: Path) -> tuple[list[dict[str, str]], Counter]:
    """The pairs kept, and how many rows each step of the filter dropped."""
    with open(source, encoding="utf-8", errors="replace", newline="") as held:
        rows = list(csv.DictReader(held, delimiter="\t", quoting=csv.QUOTE_NONE))
    kept, dropped, seen = [], Counter(), set()
    for row in rows:
        if row["State/Solvent"].strip() != "Water":
            dropped["not in water"] += 1
            continue
        try:
            logk = float(row["log K"])
        except ValueError:
            logk = math.nan
        if not math.isfinite(logk):
            dropped["no numeric log K"] += 1
            continue
        if row["Meas/Calc/Est"].strip() in NOT_MEASURED:
            dropped["marked calculated or estimated"] += 1
            continue
        if CONTRADICTED.search(row["Add. Info"]):
            dropped["its own note says calculated, or mixed with ethanol"] += 1
            continue
        if not logk:
            dropped["log K of zero, so neither is preferred"] += 1
            continue
        one, two = row["Smirks"].split(">>")
        key = frozenset((plain(one, stereo=False), plain(two, stereo=False)))
        if len(key) < 2 or key in seen:
            dropped["the same pair again"] += 1
            continue
        seen.add(key)
        kept.append(
            {
                "id": row["Row Nr"],
                "smiles_a": plain(one),
                "smiles_b": plain(two),
                "prefers": "b" if logk > 0 else "a",
                "logk": f"{logk:g}",
            }
        )
    return kept, dropped


def main(source: str, out: str) -> None:
    RDLogger.DisableLog("rdApp.*")
    kept, dropped = pairs(Path(source))
    with open(out, "w", newline="", encoding="utf-8") as held:
        writer = csv.DictWriter(held, fieldnames=list(kept[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(kept)
    for why, count in dropped.items():
        print(f"{count:>5} dropped: {why}")
    print(f"{len(kept):>5} pairs kept, {sum(row['prefers'] == 'a' for row in kept)} preferring "
          f"Tautomer 1")  # fmt: skip


if __name__ == "__main__":
    main(*sys.argv[1:])
