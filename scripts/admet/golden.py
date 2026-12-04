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

"""Write ``tests/admet/admet_golden.json``: the shipped models' numbers, pinned.

Run after ``train.py --ship`` replaces an archive, and read the diff: a change in the
descriptor catalog, the feature order or the prepare step shows up here as changed numbers,
and a change in a model shows up as all of that endpoint's numbers changing.

    .venv/Scripts/python.exe scripts/admet/golden.py

The molecules are drugs whose hERG and metabolic behavior is textbook — the withdrawn hERG
blockers, and a couple of compounds nobody would expect to touch the channel — plus a few small
cases that exercise charges, halogens and rings. Only endpoints that are built are written, so
this can be run after shipping one of the two.
"""

from __future__ import annotations

import json
from pathlib import Path

from chemsuite.admet import ENDPOINTS
from chemsuite.admet import models as shipped
from chemsuite.admet.predict import predict_admet

GOLDEN = Path(__file__).resolve().parents[2] / "tests" / "admet" / "admet_golden.json"

MOLECULES = {
    # the textbook hERG blockers: terfenadine and astemizole were withdrawn over this channel,
    # cisapride too, and dofetilide is a deliberate class III antiarrhythmic
    "terfenadine": "CC(C)(C)c1ccc(cc1)C(O)CCCN1CCC(CC1)C(O)(c1ccccc1)c1ccccc1",
    "astemizole": "COc1ccc(CCN2CCC(Nc3nc4ccccc4n3Cc3ccc(F)cc3)CC2)cc1",
    "cisapride": "COc1cc(C(=O)NC2CCN(CCCOc3ccc(F)cc3)CC2OC)c(N)cc1Cl",
    "dofetilide": "CN(CCOc1ccc(NS(C)(=O)=O)cc1)CCc1ccc(NS(C)(=O)=O)cc1",
    # a blocker that is also rapidly cleared
    "verapamil": "COc1ccc(CCN(C)CCCC(C#N)(C(C)C)c2ccc(OC)c(OC)c2)cc1OC",
    # everyday small drugs that do not block it
    "metformin": "CN(C)C(=N)N=C(N)N",
    "paracetamol": "CC(=O)Nc1ccc(O)cc1",
    "caffeine": "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "ibuprofen": "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
    "atenolol": "CC(C)NCC(O)COc1ccc(CC(N)=O)cc1",
    # a lipophilic base, the shape hERG likes, and a fast-cleared one
    "propranolol": "CC(C)NCC(O)COc1cccc2ccccc12",
    "midazolam": "Cc1ncc2n1-c1ccc(Cl)cc1C(c1ccccc1F)=NC2",
    # small cases that are not drugs at all
    "ethanol": "CCO",
    "benzene": "c1ccccc1",
    "glycine": "NCC(=O)O",
    "benzamidine": "NC(=N)c1ccccc1",
}

#: decimals kept, which is far tighter than the assay and the point: this pins the arithmetic
PLACES = 7


def main() -> None:
    built = [e for e in ENDPOINTS if shipped.installed(e)]
    if not built:
        raise SystemExit("no model is built. Run scripts/admet/train.py --ship <arm> first.")

    smiles = list(MOLECULES.values())
    results = predict_admet(smiles, built)
    endpoints: dict[str, dict] = {}
    for endpoint in built:
        said = results.per_endpoint[endpoint.id].as_prediction()
        entry: dict[str, object] = {
            "task": endpoint.task,
            "predicted": [round(float(value), PLACES) for value in said.predicted],
            "distance": [round(float(value), PLACES) for value in said.distance],
            "inside": [bool(flag) for flag in said.inside],
        }
        if endpoint.task == "regression":
            entry["low"] = [round(float(value), PLACES) for value in said.low]
            entry["high"] = [round(float(value), PLACES) for value in said.high]
        else:
            entry["scores"] = [
                [round(float(value), PLACES) for value in row] for row in said.scores
            ]
        endpoints[endpoint.id] = entry

    GOLDEN.parent.mkdir(parents=True, exist_ok=True)
    GOLDEN.write_text(
        json.dumps({"names": MOLECULES, "endpoints": endpoints}, indent=1) + "\n",
        encoding="utf-8",
    )
    skipped = [e.id for e in ENDPOINTS if e not in built]
    print(
        f"wrote {GOLDEN}: {len(MOLECULES)} molecules x {len(built)} endpoints, "
        f"{GOLDEN.stat().st_size / 1024:.0f} KB"
    )
    if skipped:
        print(f"  not built, so not pinned: {', '.join(skipped)}")


if __name__ == "__main__":
    main()
