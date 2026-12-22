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

"""Trajectory Analysis's gates against cpptraj, MDTraj and pymbar (``docs/MD_ANALYSIS_PLAN.md``,
gates 1-12).

    python scripts/review/md_analysis_bench.py RUN_FOLDER OUT_FOLDER [--frames N] [--t3 | --t4]

With ``--t4``, T4a's gates are measured: PCA (gate 9) against cpptraj's ``matrix covar``,
``diagmatrix`` and ``projection``, the cross-correlation (gate 10) against ``matrix correl``,
and their speed (gate 12) on 10,000 frames of the run's α-carbons. cpptraj fits every frame to
the first, averages once and fits to that average; ours iterates the average until it settles,
so the two covariances differ by that much.

With ``--t3``, T3's gates (4-7) are measured instead of T1's: the radius of gyration and the
secondary structure against cpptraj, SASA against MDTraj's ``shrake_rupley`` and the
equilibration start against pymbar's ``detect_equilibration``, both in the WSL conda env
``cs-md-bench`` (``conda create -n cs-md-bench -c conda-forge python=3.12 mdtraj pymbar``).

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
BENCH_ENV = "cs-md-bench"
#: MDTraj's side of gates 5 and 7, run in ``cs-md-bench``: SASA per atom of the complex
#: without its water, with our radii, and pymbar's equilibration start of each series given
WSL_SCRIPT = """
import json, sys
import numpy as np
import mdtraj
from pymbar import timeseries
out = sys.argv[1]
radii = json.load(open(out + "/radii.json"))
traj = mdtraj.load(out + "/traj.dcd", top=out + "/top.pdb")
dry = traj.topology.select("not water")
traj = traj.atom_slice(dry)
areas = mdtraj.shrake_rupley(traj, probe_radius=0.14, n_sphere_points=960, mode="atom",
                             change_radii=radii)
np.save(out + "/mdtraj_sasa.npy", areas * 100.0)  # nm2 -> A2
np.save(out + "/mdtraj_dry.npy", dry)
series = np.load(out + "/series.npy")
starts = [int(timeseries.detect_equilibration(x, fast=False, nskip=1)[0]) for x in series]
json.dump(starts, open(out + "/pymbar.json", "w"))
"""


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


def load(out: Path):
    """The stripped complex as our structure, its frames in the structure's order, and the
    PDB order of the structure's atoms."""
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
    return s, frames, order


def wsl_path(out: Path) -> str:
    where = out.resolve().as_posix()
    return f"/mnt/{where[0].lower()}{where[2:]}"  # C:/x -> /mnt/c/x, as WSL sees it


def in_wsl(env: str, command: str) -> None:
    shell = f"source ~/miniconda3/etc/profile.d/conda.sh && conda activate {env} && {command}"
    done = subprocess.run(["wsl", "-e", "bash", "-lc", shell], capture_output=True, text=True)
    if done.returncode:
        raise SystemExit(done.stdout[-2000:] + done.stderr[-2000:])


def compare(out: Path) -> dict:
    s, frames, order = load(out)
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


def structure_gates(out: Path) -> dict:
    """Gates 4-7 and T3's speed."""
    from chemsuite.macromolecule.simulate.analysis import sasa, stability
    from chemsuite.macromolecule.simulate.analysis import structure_time as over_time
    from chemsuite.macromolecule.structure.model import AMINO, COIL, HELIX, STRAND, WATER

    s, frames, order = load(out)
    active = np.ones(s.n_atoms, bool)
    w = wsl_path(out)
    heavy = engine.atoms_of(s, AtomSet("polymer and not hydrogen"), active)
    masks = "@" + ",".join(str(order[i] + 1) for i in sorted(heavy))
    report: dict = {"frames": len(frames), "atoms": s.n_atoms}

    # gate 4: radius of gyration, mass-weighted and not
    mass = stability.radius_of_gyration(frames[:, heavy], stability.masses(s.element[heavy]))
    plain = stability.radius_of_gyration(frames[:, heavy])
    # gate 6: secondary structure, every residue and frame
    start = time.perf_counter()
    residues = np.flatnonzero(s.res_kind == AMINO)
    ours_ss = over_time.secondary_frames(s, frames, residues)
    report["ms_per_frame_secondary"] = round(1000 * (time.perf_counter() - start) / len(frames), 2)
    (out / "t3.in").write_text(
        f"""parm {w}/top.pdb
trajin {w}/traj.dcd
radgyr G1 {masks} mass out {w}/rg_mass.dat
radgyr G2 {masks} out {w}/rg_plain.dat
secstruct SS out {w}/ss.dat
run
""", encoding="utf-8")  # fmt: skip
    in_wsl(ENV, f"cpptraj -i {w}/t3.in")
    for key, ours, name in (("rg_mass", mass, "rg_mass.dat"), ("rg_plain", plain, "rg_plain.dat")):
        theirs = np.loadtxt(out / name, comments=("#", "@"))[:, 1]
        report[key] = float(np.abs(ours - theirs).max())
    codes = np.loadtxt(out / "ss.dat", comments=("#", "@"))[:, 1:].astype(int)  # (k, residues)
    pdb_residues: list[tuple] = []
    for line in (out / "top.pdb").read_text(encoding="utf-8").splitlines():
        if line[:6] in ("ATOM  ", "HETATM"):
            key = (line[21], int(line[22:26]), line[26])
            if not pdb_residues or pdb_residues[-1] != key:
                pdb_residues.append(key)
    column = {key: k for k, key in enumerate(pdb_residues)}
    picked = [column[(s.chain_label(int(s.chain_of[r]))[-1:], int(s.res_seq[r]),
                      str(s.icode[r]) or " ")] for r in residues]  # fmt: skip
    theirs_codes = codes[:, picked]
    theirs_ss = np.where(theirs_codes == 4, HELIX, np.where(theirs_codes == 1, STRAND, COIL))
    report["ss_agreement"] = round(float((theirs_ss == ours_ss).mean()), 4)
    crosstab = {}
    for o in (COIL, HELIX, STRAND):
        for c in range(8):
            n = int(((ours_ss == o) & (theirs_codes == c)).sum())
            if n:
                crosstab[f"ours {o} / cpptraj {c}"] = n
    report["ss_crosstab"] = crosstab

    # gate 5: SASA of the complex without its water, per residue, against MDTraj
    dry = np.flatnonzero(s.res_kind[s.residue_of] != WATER)
    symbols = {SYMBOLS[z]: sasa.BONDI.get(z, sasa.OTHER) / 10.0
               for z in set(s.element[dry].tolist()) if z in SYMBOLS}  # fmt: skip
    (out / "radii.json").write_text(json.dumps(symbols), encoding="utf-8")
    start = time.perf_counter()
    ours_sasa = sasa.areas_over(frames, s.element, dry, dry)  # (k, atoms) in our order
    report["ms_per_frame_sasa"] = round(1000 * (time.perf_counter() - start) / len(frames), 1)

    # gate 7: equilibration of four series
    ca = engine.atoms_of(s, AtomSet("polymer and name CA"), active)
    ligand = next(r for r in range(s.n_residues) if s.res_kind[r] == LIGAND)
    lig = engine.atoms_of(s, AtomSet(f"resn {s.res_name[ligand]} and not hydrogen"), active)
    pocket = engine.atoms_of(s, AtomSet(f"byres (polymer within 5 of (resn {s.res_name[ligand]}))"
                                        " and not hydrogen"), active)  # fmt: skip
    from chemsuite.macromolecule.simulate.analysis import rmsd as fits

    series = np.stack([fits.rmsd(frames, np.asarray(frames[0], np.float64), ca, ca),
                       fits.rmsd(frames, s.xyz(0).astype(np.float64), lig, pocket),
                       mass, ours_sasa.sum(axis=1)])  # fmt: skip
    np.save(out / "series.npy", series)
    (out / "bench_t3.py").write_text(WSL_SCRIPT, encoding="utf-8")
    in_wsl(BENCH_ENV, f"python {w}/bench_t3.py {w}")

    theirs = np.load(out / "mdtraj_sasa.npy")  # (k, dry atoms) in the PDB's order
    pdb_dry = np.load(out / "mdtraj_dry.npy")
    at = {int(a): k for k, a in enumerate(pdb_dry)}
    theirs = theirs[:, [at[order[i]] for i in dry]]  # into our order
    total_ours, total_theirs = ours_sasa.sum(axis=1), theirs.sum(axis=1)
    report["sasa_total_worst_rel"] = float(np.abs(total_ours / total_theirs - 1).max())
    keys = s.residue_of[dry]
    per = np.unique(keys)
    ours_res = np.stack([np.bincount(np.searchsorted(per, keys), f, len(per)) for f in ours_sasa])
    theirs_res = np.stack([np.bincount(np.searchsorted(per, keys), f, len(per)) for f in theirs])
    report["sasa_residues_within_5"] = round(float((np.abs(ours_res - theirs_res) <= 5).mean()), 4)
    report["sasa_residue_worst"] = float(np.abs(ours_res - theirs_res).max())

    starts = json.loads((out / "pymbar.json").read_text(encoding="utf-8"))
    block = max(1, len(frames) // 100)
    mine = [stability.equilibration(x).start for x in series]
    report["equilibration"] = {name: {"ours": a, "pymbar": b, "within_block": abs(a - b) <= block}
                               for name, a, b in zip(("rmsd_ca", "rmsd_ligand", "rg", "sasa"),
                                                     mine, starts, strict=True)}  # fmt: skip
    return report


def _modes_file(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """cpptraj's eigenvector file: the eigenvalues and the vectors (one per row)."""
    blocks = path.read_text(encoding="utf-8").split("****")
    values, vectors = [], []
    for block in blocks[1:]:
        lines = block.strip().splitlines()
        if not lines:
            continue
        values.append(float(lines[0].split()[1]))
        vectors.append([float(v) for line in lines[1:] for v in line.split()])
    return np.array(values), np.array(vectors)


def ensemble_gates(out: Path) -> dict:
    """T4a's gates 9, 10 and 12: PCA and the cross-correlation of the α-carbons."""
    from chemsuite.macromolecule.simulate.analysis import pca

    s, frames, order = load(out)
    active = np.ones(s.n_atoms, bool)
    ca = engine.atoms_of(s, AtomSet("polymer and name CA"), active)
    mask = "@" + ",".join(str(order[i] + 1) for i in sorted(ca))
    # cpptraj lists atoms in the PDB's order; ours are the structure's
    cpptraj_order = np.argsort([order[i] for i in ca])
    w = wsl_path(out)
    head = f"parm {w}/top.pdb\ntrajin {w}/traj.dcd\n"
    scripts = {
        "t4avg.in": head + f"rms first {mask}\naverage {w}/t4avg.pdb pdb\nrun\n",
        "t4.in": head
        + f"""reference {w}/t4avg.pdb [avg]
rms ref [avg] {mask}
matrix covar name cv {mask}
matrix correl name cr {mask} out {w}/t4cr.dat
precision {w}/t4cr.dat 12 6
run
diagmatrix cv vecs 10 out {w}/t4evecs.dat name E
run
""",
        "t4proj.in": head
        + f"""reference {w}/t4avg.pdb [avg]
readdata {w}/t4evecs.dat name E
rms ref [avg] {mask}
projection P modes E beg 1 end 3 {mask} out {w}/t4proj.dat
precision {w}/t4proj.dat 14 6
run
""",
    }
    for name, text in scripts.items():
        (out / name).write_text(text, encoding="utf-8")
        in_wsl(ENV, f"cpptraj -i {w}/{name}")
    values, vectors = _modes_file(out / "t4evecs.dat")
    projected = np.loadtxt(out / "t4proj.dat", comments=("#", "@"))[:, 1:4]
    correl = np.loadtxt(out / "t4cr.dat", comments=("#", "@"))
    if correl.ndim == 2 and correl.shape[1] == 3 and len(ca) != 3:  # i j value
        square = np.zeros((len(ca), len(ca)))
        square[correl[:, 0].astype(int) - 1, correl[:, 1].astype(int) - 1] = correl[:, 2]
        correl = square

    found = pca.principal([frames], ca, ca, components=3)
    ours_vectors = found.vectors[:, cpptraj_order].reshape(3, -1)
    dots = [abs(float(ours_vectors[j] @ vectors[j])) / float(np.linalg.norm(vectors[j]))
            for j in range(3)]  # fmt: skip
    signs = np.sign([float(ours_vectors[j] @ vectors[j]) for j in range(3)])
    matrix = pca.correlation([frames], ca, ca)[np.ix_(cpptraj_order, cpptraj_order)]
    report = {
        "eigenvalue_relative_max": float(
            np.max(np.abs(found.eigenvalues[:10] - values[:10]) / values[:10])
        ),  # fmt: skip
        "eigenvalues_ours": [round(float(v), 4) for v in found.eigenvalues[:10]],
        "eigenvalues_cpptraj": [round(float(v), 4) for v in values[:10]],
        "eigenvector_dots": [round(d, 7) for d in dots],
        "projection_max": float(np.abs(found.projections[0] * signs - projected).max()),
        "correlation_max": float(np.abs(matrix - correl).max()),
        "frames": len(frames),
        "alpha_carbons": len(ca),
    }
    # gate 12: 10,000 frames of 300 α-carbons (the gate's size), fitted on them, and of all the
    # run's α-carbons; the median of three, since this machine's timings wander
    rng = np.random.default_rng(0)
    alone = frames[:, ca]
    tiled = np.concatenate([alone + rng.normal(scale=0.05, size=alone.shape).astype(np.float32)
                            for _ in range(10_000 // len(frames))])  # fmt: skip

    def median(work) -> float:
        times = []
        for _ in range(3):
            start = time.perf_counter()
            work()
            times.append(time.perf_counter() - start)
        return round(float(np.median(times)), 2)

    for label, n in (("300", 300), (str(len(ca)), len(ca))):
        atoms = np.arange(n)
        part = np.ascontiguousarray(tiled[:, :n])
        report[f"seconds_pca_10000_frames_{label}_ca"] = median(
            lambda part=part, atoms=atoms: pca.principal([part], atoms, atoms, components=3)
        )
        report[f"seconds_correlation_10000_frames_{label}_ca"] = median(
            lambda part=part, atoms=atoms: pca.correlation([part], atoms, atoms)
        )
    start = time.perf_counter()
    pca.principal([frames], ca, ca, components=3)
    report["seconds_pca_1000_frames_whole_complex_modes"] = round(time.perf_counter() - start, 2)
    report.update(several_runs(s, frames, active, median))
    return report


def several_runs(s, frames, active, median) -> dict:
    """T4b's clause of gate 12: the run's two halves measured together (each run's RMSD, one
    PCA and one cross-correlation over both) against each half measured alone."""
    from chemsuite.macromolecule.workspace.md_measures import DCCM, PCA, RMSD

    ca = ("polymer and name CA", "polymer and name CA")
    measures = [
        engine.resolve(
            s, Measure("", "x", kind, kind, tuple(AtomSet(t) for t in ca), params), active
        )  # fmt: skip
        for kind, params in ((RMSD, {}), (PCA, {"components": 3}), (DCCM, {}))
    ]
    half = len(frames) // 2
    runs = [frames[:half], frames[half:]]

    def alone() -> None:
        for part in runs:
            engine.analyse(s, part, 10.0, measures)

    def together() -> None:
        for part in runs:
            engine.analyse(s, part, 10.0, measures, joint=False)
        engine.ensemble(s, runs, measures)

    joint, _ = engine.ensemble(s, runs, measures)
    whole = engine.analyse(s, frames, 10.0, measures).components[0]
    return {
        "seconds_two_halves_alone": median(alone),
        "seconds_two_halves_together": median(together),
        # two halves of one run, joined, are that run: the same eigenvalues
        "two_halves_eigenvalue_relative_max": float(
            np.max(
                np.abs(joint[0].found.eigenvalues[:10] - whole.found.eigenvalues[:10])
                / whole.found.eigenvalues[:10]
            )
        ),  # fmt: skip
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("run", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--frames", type=int, default=None)
    parser.add_argument("--t3", action="store_true", help="T3's gates (4-7) instead of T1's")
    parser.add_argument("--t4", action="store_true", help="T4's gates (9, 10, 12)")
    args = parser.parse_args()
    if not (args.out / "traj.dcd").exists():
        strip(args.run, args.out, args.frames)
    if args.t4:
        report = ensemble_gates(args.out)
    else:
        report = structure_gates(args.out) if args.t3 else compare(args.out)
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()
