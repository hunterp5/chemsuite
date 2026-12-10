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

"""Trajectory Analysis's gates against cpptraj (``docs/MD_ANALYSIS_PLAN.md``, gates 1-3 and 8).

    python scripts/review/md_analysis_bench.py RUN_FOLDER OUT_FOLDER [--frames N]

*RUN_FOLDER* is a run in chemsuite's cache (``system.json``, ``run.json``,
``trajectory.dcd``). Its complex is stripped from the box into ``top.pdb`` and ``traj.dcd`` in
*OUT_FOLDER* (local, never committed); our engine and cpptraj (the WSL conda env
``AmberTools26``) then measure those same frames on the same atoms, and the largest difference
of each measure over all frames is printed as JSON, with the engine's timings.

Two things the harness has to undo: :func:`chemsuite.macromolecule.structure.io.read` orders
atoms its own way, so the frames (in the PDB's order) are put in the structure's order and the
cpptraj masks are written in the PDB's; and Amber's four-letter terminal residue names
(``CPHE``) are cut to three letters so the PDB's columns hold. No comparator output is
committed: the gates are measured locally with this script.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import time
from pathlib import Path

import numpy as np

from chemsuite.macromolecule.simulate import trajectory
from chemsuite.macromolecule.simulate.analysis import engine
from chemsuite.macromolecule.structure import io
from chemsuite.macromolecule.structure.model import LIGAND
from chemsuite.macromolecule.workspace.md_measures import AtomSet, Measure

SYMBOLS = {1: "H", 6: "C", 7: "N", 8: "O", 9: "F", 11: "Na", 12: "Mg", 15: "P", 16: "S",
           17: "Cl", 30: "Zn", 35: "Br"}  # fmt: skip
ENV = "AmberTools26"


def strip(run: Path, out: Path, last: int | None) -> None:
    """The run's complex as ``top.pdb`` (its first frame) and ``traj.dcd``."""
    system = json.loads((run / "system.json").read_text(encoding="utf-8"))
    n = json.loads((run / "run.json").read_text(encoding="utf-8"))["complex_atoms"]
    atoms, res = system["atoms"], system["residues"]
    got = trajectory.frames(run / "trajectory.dcd", atoms=np.arange(n), last=last)
    xyz = got.xyz.astype(np.float32)
    lines, serial = [], 0
    for r in range(len(res["name"])):
        if res["first"][r] >= n:
            break
        record = "ATOM  " if res["kind"][r] in ("protein", "cap") else "HETATM"
        chain = res["chain"][r][:1] or "A"
        for a in range(res["first"][r], res["first"][r] + res["count"][r]):
            p = xyz[0, serial]
            serial += 1
            name = atoms["name"][a]
            name = f" {name:<3}" if len(name) < 4 else name[:4]
            element = SYMBOLS.get(atoms["element"][a], "X")
            lines.append(
                f"{record}{serial:5d} {name} {res['name'][r][-3:]:>3} {chain}{res['seq'][r]:4d}"
                f"{res['icode'][r][:1] or ' '}   {p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}  1.00  0.00"
                f"          {element:>2}"
            )
    assert serial == n, (serial, n)
    out.mkdir(parents=True, exist_ok=True)
    (out / "top.pdb").write_text("\n".join(lines) + "\nEND\n", encoding="utf-8")
    trajectory.write_dcd(out / "traj.dcd", xyz, interval=1, timestep_ps=1.0)


def compare(out: Path) -> dict:
    s = io.read(out / "top.pdb")
    raw = trajectory.frames(out / "traj.dcd").xyz.astype(np.float32)
    pdb = [line for line in (out / "top.pdb").read_text(encoding="utf-8").splitlines()
           if line[:6] in ("ATOM  ", "HETATM")]  # fmt: skip
    keys = {(line[21], int(line[22:26]), line[12:16].strip()): k for k, line in enumerate(pdb)}
    order = []
    for i in range(s.n_atoms):
        residue = int(s.residue_of[i])
        chain = s.chain_label(int(s.chain_of[residue]))[-1:]
        order.append(keys[(chain, int(s.res_seq[residue]), s.name[i])])
    frames = raw[:, order]
    assert np.abs(frames[0] - s.xyz(0)).max() < 1e-2
    active = np.ones(s.n_atoms, bool)

    def idx(text):
        return engine.atoms_of(s, AtomSet(text), active)

    def mask(ix):
        return "@" + ",".join(str(order[i] + 1) for i in sorted(ix))

    ca = "polymer and name CA"
    ligand = next(r for r in range(s.n_residues) if s.res_kind[r] == LIGAND)
    lig = f"resn {s.res_name[ligand]} and not hydrogen"
    pocket = f"byres (polymer within 5 of ({lig})) and not hydrogen"
    loop = "resi 50-60 and name N+CA+C+O"
    residues = sorted(set(s.residue_of[idx(ca)]))
    pair = f"resi {s.res_seq[residues[5]]}+{s.res_seq[residues[6]]}"
    three = [f"resi {s.res_seq[r]} and name CA" for r in residues[10:40:10]]
    r = residues[30]
    phi = [f"resi {s.res_seq[r - 1]} and name C"] + [
        f"resi {s.res_seq[r]} and name {n}" for n in ("N", "CA", "C")
    ]

    def measure(kind, *texts, **params):
        return Measure("", "x", kind, kind, tuple(AtomSet(t) for t in texts), params)

    measures = [measure("rmsd", ca, ca), measure("rmsd", loop, ca),
                measure("rmsd", lig, pocket, reference="structure"),
                measure("rmsd", ca, ca, reference="average"), measure("distance", pair, lig),
                measure("angle", *three), measure("dihedral", *phi),
                measure("rmsf", ca, ca, per="atom")]  # fmt: skip
    resolved = [engine.resolve(s, m, active) for m in measures]
    start = time.perf_counter()
    got = engine.analyse(s, frames, 10.0, resolved)
    every = time.perf_counter() - start
    start = time.perf_counter()
    engine.analyse(s, frames, 10.0, [resolved[4]] * 10)
    distances = time.perf_counter() - start

    where = out.resolve().as_posix()
    w = f"/mnt/{where[0].lower()}{where[2:]}"  # C:/x -> /mnt/c/x, as WSL sees it
    head = f"parm {w}/top.pdb\ntrajin {w}/traj.dcd\n"
    scripts = {
        "gate.in": head
        + f"""reference {w}/top.pdb [xtal]
rms R1 first {mask(idx(ca))} out {w}/r1.dat
rms R2 first {mask(idx(loop))} nofit out {w}/r2.dat
rms R3 ref [xtal] {mask(idx(pocket))}
rms R3b ref [xtal] {mask(idx(lig))} nofit out {w}/r3.dat
distance D1 {mask(idx(pair))} {mask(idx(lig))} geom noimage out {w}/d1.dat
angle A1 {" ".join(mask(idx(t)) for t in three)} out {w}/a1.dat
dihedral H1 {" ".join(mask(idx(t)) for t in phi)} out {w}/h1.dat
run
""",
        "avg1.in": head + f"rms first {mask(idx(ca))}\naverage {w}/avg.pdb pdb\nrun\n",
        "avg2.in": head
        + f"""reference {w}/avg.pdb [avg]
rms R4 ref [avg] {mask(idx(ca))} out {w}/r4.dat
atomicfluct F1 {mask(idx(ca))} out {w}/f1.dat
run
""",
    }
    for name, text in scripts.items():
        (out / name).write_text(text, encoding="utf-8")
        shell = (f"source ~/miniconda3/etc/profile.d/conda.sh && conda activate {ENV} && "
                 f"cpptraj -i {w}/{name}")  # fmt: skip
        done = subprocess.run(["wsl", "-e", "bash", "-lc", shell], capture_output=True, text=True)
        if done.returncode:
            raise SystemExit(done.stdout[-2000:] + done.stderr[-2000:])

    def column(name):
        return np.loadtxt(out / name, comments=("#", "@"))[:, 1]

    ours = dict(zip(["r1", "r2", "r3", "r4", "d1", "a1", "h1"], (x.values for x in got.series),
                    strict=True))  # fmt: skip
    report = {k: float(np.abs(ours[k] - column(f"{k}.dat")).max())
              for k in ("r1", "r2", "r3", "r4", "d1", "a1")}  # fmt: skip
    report["h1"] = float(np.abs((ours["h1"] - column("h1.dat") + 180) % 360 - 180).max())
    report["rmsf"] = float(np.abs(got.profiles[0].values - column("f1.dat")).max())
    report.update(seconds_all=round(every, 2), seconds_10_distances=round(distances, 3),
                  frames=len(frames), atoms=s.n_atoms)  # fmt: skip
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("run", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--frames", type=int, default=None)
    args = parser.parse_args()
    strip(args.run, args.out, args.frames)
    print(json.dumps(compare(args.out), indent=1))


if __name__ == "__main__":
    main()
