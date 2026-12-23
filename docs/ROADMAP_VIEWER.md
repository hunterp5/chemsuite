# The Protein Viewer: what is left to build

Open work only, rewritten against the code on 2026-12-23 when the one roadmap was split per
application. An item leaves this file when it ships; what was built is in
[HISTORY.md](HISTORY.md) (its appendix is the old roadmap, with the section numbers the plans
still cite — the viewer's phases were §7a). What is in flight right now, machine by machine, is in
`HANDOFF.md`.

The suite-wide work is in [ROADMAP.md](ROADMAP.md); the table's is in
[ROADMAP_TABLE.md](ROADMAP_TABLE.md).

**Standing rules for everything here:** results worked out in the viewer stay in the viewer, and
reach the table only through Copy to Table. OpenMM, gnina and openfe never share the app's
interpreter. Each phase is usable on its own, and a big one starts in plan mode.

## The order worth working in

1. **Docking's second half** — Gnina G2–G5, then pocket detection, receptor ensembles and PLIF
   across poses. Pocket detection is the step logically *before* docking and its absence means the
   user must already know where the site is.
2. **Pharmacophore accuracy** (H8's open gates), then H5 and H6.
3. **Surfaces phase 2**, which starts with a defect worth fixing on its own.
4. **MM/GBSA G3**, then the rest of MD's D6.
5. **Free energy**, the largest piece left in the project.

## Docking ([dock/g0-review.md](dock/g0-review.md))

Vina ships bundled and docks; gnina's gates are frozen and its Qt-free engine is written (G0 and G1,
2026-12-22). Gnina redocks 80U into 5GNK at **0.66 Å against Vina's 1.11 Å**.

- **G2**: two `external_tools.py` entries — the binary and its CUDA libraries folder. Gnina is never
  bundled (one Linux-only CUDA file of 1.9 GiB): WSL on Windows, native on Linux, not at all on
  macOS. **Check every flag taken from Vina against the real binary**: gnina has no
  `--energy_range`, and `Options.min_rmsd` replaces it.
- **G3**: one worker on the GPU. **G4**: the Engine row in the dialog and the CNN columns —
  gnina's network reorders poses by `CNNscore` rather than energy. **G5**: covalent docking, which
  Vina 1.2.x cannot do at all and gnina 1.3 can (`--covalent_*`).
- **Pocket detection and druggability**: nothing finds a pocket today, though 38 files mention one.
  With the pocket's surface drawn and colored by property, as MolManager's Pocket Surface did.
- **Receptor ensembles and consensus scoring**: ligand ensembles already dock (one conformer each by
  default, capped); several receptor conformations and a consensus across scoring functions are not
  built.
- **PLIF across poses**: per-structure interactions exist (`apps/viewer/ligands/interactions.py`) and
  Interactions to Table writes the column set; the comparison matrix across a docking run or a
  compound series does not.

## Pharmacophores ([PHARMACOPHORE_PLAN.md](PHARMACOPHORE_PLAN.md))

H0–H4 and the table screen (H7, H9–H11) are built; the engine is shared chemistry in
`chemsuite/chem/pharmacophore`, with what reads a `Structure` left in `apps/viewer/pharmacophore`.

- **H8's gates 2 and 3 are open with a measured gap**, and this is the next piece of engine work:
  ours agrees with CDPKit on 22–42% of its hits and enriches about half as hard.
  [pharmacophore/h7-review.md](pharmacophore/h7-review.md) names where to look first. CDPKit is the
  benchmark's comparator and never the engine.
- **H5**: matching in the pocket — scoring one ligand, a row's conformers or a docking run's poses
  inside the viewer. Not started.
- **H6**: ligand-based elucidation, gated. Not started.
- Later, not planned: Pharmit/Pharmer JSON as a third format.

## Surfaces ([SURFACE_DETAIL_PLAN.md](SURFACE_DETAIL_PLAN.md))

Phase 1 of 6 is done (the benchmark, 2026-12-22). Real pockets are rougher than the two-atom case:
RMS error 0.17–0.19 Å at Normal and still 0.05–0.06 Å at 0.15 Å.

- **Phase 2, the exact surface** (Quan & Stamm's method, our own code in numba), starts with a
  defect: `look/surface.py::_signed_distance` rounds centers to the grid, which makes false bubbles
  inside the protein (3QRI: 83 vertices more than 1 Å off at Fine). A throwaway version with that
  fixed cut the RMS error from 0.08–0.09 to 0.002–0.004 Å and made the normals exact.
- Then the finer grid built in blocks, hydrogens as an option, and canceling a build that has
  started. **Waiting on the user:** the proposed targets, and the go-ahead for phase 2.
- **Waiting on the user** as well: whether the hydrophobicity colors (purple to green) change for
  atoms and cartoons too, not only surfaces.

## Simulation

- **MD, D6: a bonded metal model** ([MD_PLAN.md](MD_PLAN.md)). Stage 1, the held sites, shipped
  2026-12-04; restraints are enough for a minimization but not for MD, because a bare nonbonded Zn²⁺
  pulls an anion and its neighbors in. Zinc joins the polarized set only once the user has seen the
  C0 tables. **Its own plan, later:** a bonded model for His₃ + water and ligand sites — Seminario
  (1996) in numpy on a Hessian, with RESP charges from pyscf in WSL; ZAFF and MCPB.py are
  measurement comparators at most. Later still: ligand-bound sites, Mn(III), Cu(I) and tyrosinate.
- **MM/GBSA** ([GBSA_PLAN.md](GBSA_PLAN.md)). G2 scores docked poses. Open: **G3**, the average over
  an MD run's frames; scoring a table column; and the pre-score minimization — `GbsaSpec.minimize`
  exists and does nothing, and G0 could not measure whether it helps the ranking, so whether to
  build it at all is open. The number is labeled ΔE, not ΔG: there is no entropy term.
- **Free energy, the alchemical half: nothing.** Relative binding free energy through openfe, with an
  atom mapper, network setup and convergence checks that refuse to report a number that has not
  converged. It gets its own plan. This is the largest single piece of distance to the commercial
  suites, and most of what a project team pays for.
- **Known equilibration failures**: 4N3M, 6NAF and 6FFT lose their ligand; 4N3M waits on the
  biological assembly ([prepare/holistic-review.md](prepare/holistic-review.md)).
- **Waiting on the user:** OpenMM 8.4.0 with the PC's present driver, or 8.6 with a newer one.
- **Optional add-ons, if the team asks:** local folding (Boltz or ESMFold: multi-GB weights and a
  GPU), ML charge models to avoid AmberTools' conda-only AM1-BCC, metadynamics.

## Preparation

- **Titration stays off by default.** Judged on states rather than pKa values, it still does not beat
  titration off (0.884 against 0.893 on the neutron test half). Three options are kept, each to be
  run through that benchmark as a benchmark-only tool before anything is built:
  Poisson–Boltzmann titration; an ML protein-pKa model; constant-pH MD for the sites marked ⚠.
- **The P2 mark fails**: `test_chemsuite_pka_values_match_propka` (`-m bench`) gives RMSE 1.48
  against PROPKA's 1.33. Refitting with `pkad_review.py fit` is the likely fix.
- **Length-1 gaps are not benchmarked**, and Minimize fails on 1I1J's partial N-terminal Met.
  L3 — the measured run before longer loops go on by default — is owed by hand in the app.
- **`apps/viewer/prepare/fixes.py` is imported by nothing in the app**: it is the engine of
  [INSPECT_PLAN.md](INSPECT_PLAN.md), to be finished or removed. **The user's call.**

## Editing

Elements, charges, the 26 functional groups and bond orders by collar are in the Editor pane
(2026-12-21). Still to do: waters beyond X Å; move and rotate a ligand; collapse alternate
locations; split and merge; protonation states and flips by hand; mutations from a rotamer library
(license checked) with the fewest clashes; Edit in Sketcher with an MCS-constrained re-embed back
into the pocket.

## Maps and annotation

- **Density, V4** ([DENSITY_PLAN.md](DENSITY_PLAN.md)): real-space correlation per ligand, as a
  column, against `gemmi.DensityCalculatorX`'s model map. The gate is provisional — within 0.05 of
  PDBe's validation report — and no ligand in the box, partial occupancy or too low a resolution
  each refuse rather than report a number. Later, if asked for: **V5a**, maps past the size cap
  behind the same `Map`; **V5b**, MTZ through `gemmi.Mtz` and the FFT.
- **Annotate** ([FAMILY_PLAN.md](FAMILY_PLAN.md)): F0–F10 are built — kinases with Modi & Dunbrack
  conformations, GPCR classes A, B1, B2, C and F, nuclear receptors, three protease folds and
  Ras-like GTPases. Nothing is open; new families are new work.
- **Torsions** ([TORSION_PLAN.md](TORSION_PLAN.md)): Q0–Q6 are built on both sides. Later, optional:
  PDB-bound ligand histograms as a second set of statistics.

## A question worth answering

**No QM or semi-empirical layer.** There is no single-point energy, no optimization, no xtb, nothing
a chemist can run on a ligand; the only quantum work decided anywhere is pyscf in WSL for D6's
force constants, which is a build-time script. Whether that is a gap or a scope decision is real: a
GFN2-xTB layer in its own interpreter would give torsion profiles, tautomer energies and strain for
little new code, while a full QM stack is somebody else's project.

## Deliberately out of scope

- **Water and hydration-site analysis.** WaterMap's territory: doing it credibly needs the MD stack
  plus grid-inhomogeneous solvation theory, and doing it badly is worse than not having it.
- **CDPKit's pharmacophores in the app** (`CDPL.Pharm`): it is the benchmark's comparator.
- **MSMS, NanoShaper and EDTSurf** in the app: MSMS bars redistribution, and the other two have
  unconfirmed licenses. Comparators for measuring at most.
</content>
