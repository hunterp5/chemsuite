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

"""Gate 11 of MD_ANALYSIS_PLAN (T4c): selections read on every frame, against MDTraj.

A cached whole-box run is read as Analyze reads it (``played.reader(..., solvent=True)``: each
water at its image nearest the complex, then fitted), onto the run's complex written out by
``md_analysis_bench.py`` (``top.pdb`` in *out*, given the run's atom uids), and measured by the
engine:

* the waters whose oxygen is within 3.5 Å of the ligand, frame by frame;
* the protein residues with an atom within 4 Å of it;
* the distance between the ligand's nearest atom and the nearest atom of the residue closest to
  it in the first frame.

MDTraj (``cs-md-bench`` in WSL) measures the same on the raw whole-box frames with
``compute_neighbors`` and ``compute_distances``, periodic (the minimum image). The speed clause
is the water count's seconds per 1,000 frames.

    python scripts/review/md_dynamic_bench.py <run folder> <out folder>
"""

from __future__ import annotations

import argparse
import json
import time
from dataclasses import replace
from pathlib import Path

import numpy as np
from md_analysis_bench import BENCH_ENV, in_wsl, load, wsl_path

from chemsuite.macromolecule.simulate.analysis import engine
from chemsuite.macromolecule.structure.model import AMINO, WATER
from chemsuite.macromolecule.workspace.md_measures import (
    COUNT,
    DISTANCE,
    NEAREST,
    RESIDUES,
    WATERS,
    AtomSet,
    Measure,
)
from chemsuite.macromolecule.workspace.md_runs import DONE, MdRunRecord
from chemsuite.tools.macromolecule.md import played

LIGAND = "NVX"
SCRIPT = r"""
import json, sys
import numpy as np
import mdtraj as md
system, dcd, out = sys.argv[1:4]
spec = json.load(open(system))
asked = json.load(open(out + "/dynamic_asked.json"))
atoms, res = spec["atoms"], spec["residues"]
top = md.Topology()
chain = top.add_chain()
for r in range(len(res["name"])):
    residue = top.add_residue(res["name"][r][-3:], chain, resSeq=res["seq"][r])
    for a in range(res["first"][r], res["first"][r] + res["count"][r]):
        number = atoms["element"][a]
        element = (md.element.Element.getByAtomicNumber(number) if number > 0
                   else md.element.virtual_site)
        top.add_atom(atoms["name"][a], element, residue)
traj = md.load_dcd(dcd, top=top)
ligand = np.array(asked["ligand"])
waters = md.compute_neighbors(traj, 0.35, ligand, haystack_indices=np.array(asked["oxygens"]))
near = md.compute_neighbors(traj, 0.4, ligand, haystack_indices=np.array(asked["protein"]))
residue_of = np.array(asked["residue_of"])
pairs = np.array([(i, j) for i in asked["ligand"] for j in asked["closest"]])
distances = md.compute_distances(traj, pairs).min(axis=1) * 10.0
json.dump({"waters": [len(w) for w in waters],
           "residues": [len(np.unique(residue_of[n])) for n in near],
           "nearest": distances.tolist(),
           "has_box": traj.unitcell_vectors is not None}, open(out + "/dynamic_mdtraj.json", "w"))
"""


def system_indices(spec: dict) -> dict:
    """The run's ligand, water oxygens and protein atoms as indices of its whole system."""
    atoms, res = spec["atoms"], spec["residues"]
    residue_of = np.zeros(len(atoms["uid"]), np.int64)
    ligand, oxygens, protein = [], [], []
    for r in range(len(res["name"])):
        span = range(res["first"][r], res["first"][r] + res["count"][r])
        residue_of[list(span)] = r
        if res["name"][r][-3:] == LIGAND:
            ligand.extend(span)
        elif res["kind"][r] == "water":
            oxygens.extend(a for a in span if atoms["element"][a] == 8)
        elif res["kind"][r] in ("protein", "cap"):
            protein.extend(span)
    return {"ligand": ligand, "oxygens": oxygens, "protein": protein,
            "residue_of": residue_of.tolist()}  # fmt: skip


def ours(run: Path, out: Path, spec: dict):
    """The run read as Analyze reads it, onto the complex given the run's uids."""
    s, _frames, order = load(out)
    s = replace(s, uid=np.asarray(spec["atoms"]["uid"], np.int64)[order])
    record = MdRunRecord("bench", "4UJ1", str(run), DONE)
    made = played.reader(record, s, solvent=True)
    chunk = made.more_chunk()
    solvent = made.solvent.structure
    oxygens = np.flatnonzero((solvent.res_kind[solvent.residue_of] == WATER)
                             & (solvent.element == 8))  # fmt: skip
    ran = np.zeros(s.n_atoms, bool)
    ran[made.into] = True
    return s, chunk.positions, chunk.water[:, oxygens], ran, made.stride, order


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("run", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    spec = json.loads((args.run / "system.json").read_text(encoding="utf-8"))
    asked = system_indices(spec)
    s, frames, water, ran, stride, order = ours(args.run, args.out, spec)
    # the residue nearest the ligand in the first frame, by our structure's numbering
    lig = np.flatnonzero(s.res_name[s.residue_of] == LIGAND)
    assert len(lig), "the run's complex has no " + LIGAND
    protein = np.flatnonzero(np.isin(s.residue_of, np.flatnonzero(s.res_kind == AMINO)))
    gaps = np.linalg.norm(frames[0][protein][:, None] - frames[0][lig][None], axis=2).min(axis=1)
    closest = int(s.residue_of[protein[np.argmin(gaps)]])
    seq = int(s.res_seq[closest])
    asked["closest"] = [int(order[i]) for i in np.flatnonzero(s.residue_of == closest)]
    (args.out / "dynamic_asked.json").write_text(json.dumps(asked), encoding="utf-8")

    def measure(kind, texts, params, dynamic=True):
        sets = tuple(AtomSet(t, dynamic=dynamic and k == len(texts) - 1)
                     for k, t in enumerate(texts))  # fmt: skip
        return engine.resolve(s, Measure("", "4UJ1", kind, kind, sets, params), ran)

    near_water = measure(COUNT, (f"water and name O and within 3.5 of resn {LIGAND}",),
                         {"count": WATERS})  # fmt: skip
    near_protein = measure(COUNT, (f"polymer and within 4 of resn {LIGAND}",),
                           {"count": RESIDUES})  # fmt: skip
    nearest = measure(DISTANCE, (f"resn {LIGAND}", f"resi {seq} and polymer"),
                      {"between": NEAREST}, dynamic=False)  # fmt: skip
    start = time.perf_counter()
    counted = engine.analyse(s, frames, 10.0, [near_water], active=ran, water=water)
    seconds = time.perf_counter() - start
    got = engine.analyse(s, frames, 10.0, [near_protein, nearest], active=ran, water=water)
    w = wsl_path(args.out)
    (args.out / "dynamic.py").write_text(SCRIPT, encoding="utf-8")
    run_w = wsl_path(args.run)
    in_wsl(BENCH_ENV, f"python {w}/dynamic.py {run_w}/system.json {run_w}/trajectory.dcd {w}")
    theirs = json.loads((args.out / "dynamic_mdtraj.json").read_text(encoding="utf-8"))
    mine_w = counted.series[0].values
    mine_r, mine_d = got.series[0].values, got.series[1].values
    their_w = np.array(theirs["waters"])[::stride]
    their_r = np.array(theirs["residues"])[::stride]
    their_d = np.array(theirs["nearest"])[::stride]
    report = {
        "frames": len(frames),
        "stride": stride,
        "waters_frames_equal": int((mine_w == their_w).sum()),
        "waters_differing_frames": np.flatnonzero(mine_w != their_w)[:20].tolist(),
        "waters_mean_ours_mdtraj": [float(mine_w.mean()), float(their_w.mean())],
        "residues_frames_equal": int((mine_r == their_r).sum()),
        "residues_differing_frames": np.flatnonzero(mine_r != their_r)[:20].tolist(),
        "residues_mean_ours_mdtraj": [float(mine_r.mean()), float(their_r.mean())],
        "nearest_residue": s.residue_label(closest),
        "nearest_max_difference": float(np.abs(mine_d - their_d).max()),
        "seconds_water_count_per_1000_frames": round(seconds * 1000 / len(frames), 2),
    }
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()
