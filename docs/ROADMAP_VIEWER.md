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

1. **Docking's second half** — Gnina G5, then pocket detection, receptor ensembles and PLIF
   across poses. Pocket detection is the step logically *before* docking and its absence means the
   user must already know where the site is.
2. **Pharmacophore accuracy** (H8's open gates), then H5 and H6.
3. **Surfaces phase 2**, which starts with a defect worth fixing on its own.
4. **MM/GBSA G3**, then the rest of MD's D6.
5. **Free energy**, the largest piece left in the project.

## Docking ([dock/g0-review.md](dock/g0-review.md))

Vina ships bundled and docks; gnina's gates are frozen, its Qt-free engine is written, it is
configured in Settings ▸ External and **the chemist can choose it** (G0 and G1, 2026-12-22; G2 and
G3, 2026-12-23; G4, 2026-12-25). Gnina redocks 80U into 5GNK at **0.66 Å against Vina's 1.11 Å**,
and `dock/run.py` docks a whole run with either engine, gnina's ligands one at a time because they
share one GPU. **G4 (2026-12-25)**: Dock Ligands… has an **Engine** row with gnina's own settings
beside it (CNN scoring, pose order, min RMSD, GPU), Rescore Poses… scores with the network for
about 1.5 s a pose, and the two CNN numbers travel with every pose — the document, the Poses
panel's two columns, the clipboard and Copy to Table — hidden wherever no network scored the run.
Save Input Files… stays Vina's. **Open from G3:** gnina gets `--cpu=1`, which is
what gate 3's 70.2 s was measured at, and one ligand at a time leaves the rest of the machine idle;
whether that ligand's search should have more threads is unmeasured. Nothing of gnina has run from
the dialog against the real binary: that is owed on the PC, with G3's `--flex` and library runs.

- **G5a (2026-12-25)**: covalent docking in the engine — `gnina.Covalent` drives
  `--covalent_rec_atom`, `--covalent_lig_atom_pattern`, the bond order, the seeded or pinned
  bonding atom and the UFF relaxation, refusing by name what gnina refuses (flexible side
  chains) or passes over silently (a ligand with no warhead). `gnina_bench.py covalent` reads
  the bond out of the crystal and runs 80U both as deposited and as the adduct. **Its four
  gates are open and owed on the PC**, C1 above all: covalent flags make gnina read the
  receptor through OpenBabel, not its PDBQT path.
- **G5b**: the dialog — the receptor atom in a field holding the workbench's own label
  (`A/CYS 797/SG`), filled by a Selection button; the warhead as named patterns beside a typed
  one; and what C2 decides about the form a ligand must be supplied in. `dock_dialog.py` is at
  943 lines of a 1,000-line budget, so G5b splits it.
- **Pocket detection and druggability** ([POCKET_PLAN.md](POCKET_PLAN.md),
  [pockets/p0-review.md](pockets/p0-review.md)): the Qt-free engine is built and measured
  (P0, 2026-12-23, the second clustering pass 2026-12-24) and it is **in the app** since P1
  (2026-12-24): Structure ▸ Find Pockets… searches one protein, the Pockets pane lists what it
  found ranked under its protein, clicking one looks into it, and what is found is kept with the
  document and never searched again on opening. **P2 (2026-12-24)** draws a pocket's wall as a
  surface at Very Fine and docks into it, the search box around its alpha spheres
  (Dock Ligands… ▸ Around ▸ Pocket). On
  the 48 bound structures of the PocketPicker set it finds the ligand's own site somewhere in its
  list for 43 of them and ranks it first for 32 — level with or ahead of fpocket's clustering once
  both are ranked by the same rule, where one clustering pass was 10 points behind it.
  **P3 (2026-12-24)** scores each pocket for druggability (the **Drug** column, Schmidtke &
  Barril's published model, the two gaps the papers leave open settled against fpocket's own
  numbers over 739 pockets: [pockets/p3-review.md](pockets/p3-review.md)), without changing the
  ranking. **All four
  gates are met on the Mac**, P0-d is owed on the PC, and five open, shallow sites are missed for a
  reason measured at the ligand; pockets across a receptor ensemble are P4, and the score to the
  table as columns is not built.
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
  after the donor fix of 2026-12-23 ours agrees with CDPKit on 29% of its CDK2 hits and 44% of its
  THRB ones, against the 90% gate, and still enriches less hard (13–14% actives to CDPKit's 22%).
  [pharmacophore/h7-review.md](pharmacophore/h7-review.md) has what is ruled out, which now
  includes the alignment search — enumerating it whole rescues 2 of 102 misses, so **do not rewrite
  `match.py`'s seeding**, whatever older notes say. Rings are the largest group of rejections left
  and nothing is known about them. Two changes are measured, reverted and written up because CDK2
  and THRB answer them with opposite signs: letting a probe's own uncertainty widen the cone (a
  large THRB win, a clear CDK2 loss) and reading the cone from the `.pml`'s geometry. **The eight
  remaining DUD-E targets are what would settle them.** CDPKit is the benchmark's comparator and
  never the engine.
- **H5**: matching in the pocket — scoring one ligand, a row's conformers or a docking run's poses
  inside the viewer. Not started.
- **H6**: ligand-based elucidation, gated. Not started.
- Later, not planned: Pharmit/Pharmer JSON as a third format.

## Surfaces ([SURFACE_DETAIL_PLAN.md](SURFACE_DETAIL_PLAN.md))

Phases 1 and 2 of 6 are done (the benchmark 2026-12-22; the exact surface 2026-12-23, approved by
the user with the plan's targets). Every vertex of the SES, SAS and vdW kinds now sits on the true
surface with the true normal — RMS 0.004 Å and 0.0° on the 1ATP pocket at Very Fine, from 0.17 Å and
18° — and the false bubbles are gone. **The other four pockets' files are on the PC and the measured
run there is owed** (`HANDOFF.md`).

- **Phase 3 is done too (2026-12-23):** the grid is contoured a block at a time, so the spacing
  asked for is the one used — the cap that quietly coarsened Fine to 0.43 Å on a large protein is
  gone — **Very Fine** (0.25 Å) and **Ultra** (0.15 Å) are offered, a new pocket is made at Very
  Fine, and cancel takes effect between blocks. The 1ATP pocket takes 2.4 s at Very Fine and 11 s
  at Ultra, and the whole protein 3.4 s at Normal: every time target met. **Memory is what phase 3
  owes** — the peak looks too high, the macOS measure is not to be trusted, and the budget that
  sets it (`blocks.BLOCK_POINTS`) is one number waiting on the PC's figure.
- **Phase 4, hydrogens** as an option under More Options, is next; then crisp creases (phase 5: the
  few vertices that keep the mesh's normal rather than their own are the ones to split), and the
  docs (phase 6).
- **Waiting on the user:** whether the hydrophobicity colors (purple to green) change for atoms and
  cartoons too, not only surfaces.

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

## The semi-empirical layer ([QM_PLAN.md](QM_PLAN.md))

The question this page used to ask — whether no QM layer at all was a gap or a scope decision — was
answered on 2026-12-23: **GFN2-xTB through the `xtb` binary, ligand strain first**, a semi-empirical
layer and not a QM stack. X0's driver is written and measured ([qm/x0-review.md](qm/x0-review.md), six gates frozen) and
**X1 put it in the chemist's hands** ([qm/x1-review.md](qm/x1-review.md)). X2 gave the table a
column of its own and made the layer shared code, and X3 ranked an ensemble by GFN2 and gave
global strain. X4 gave both torsion panes a GFN2 profile beside MMFF94's; what is left of the
layer is X5 ([QM_PLAN.md](QM_PLAN.md)).

- **X0 is done: measured, and its six gates frozen on 2026-12-24.** On LigBoundConf 2.0 (Apache-2.0), chemsuite's GFN2
  minimum lands on the published one to 0.00 kcal/mol and 0.001 Å, a strain costs 1.6 s for a
  median ligand, the number repeats bit-identically, and every molecule xtb cannot do honestly is
  refused by name. Two things came out of running the real binary: a failure that was really a
  non-convergence used to report a Fortran backtrace, and **xtb 6.8.0's macOS build cannot optimize
  a drug-sized molecule at all** (6.7.1 does; the pin stays there). Owed by hand: the PC's half of
  gate 4, and the `qm-xtb-1` release.
- **X1 is done: Simulation ▸ Ligand Strain…, measured on 2026-12-24**
  ([qm/x1-review.md](qm/x1-review.md)). A Strain column per pose in the Poses pane, xtb's row in
  Settings ▸ External with Download… and a warning on the build the review found broken. Its one
  open decision was settled by measurement on real docked poses: the pose's hydrogens and bond
  lengths settle first with its **heavy atoms restrained at 0.1 Eh/Bohr²** — measured as it stands
  a docked pose reads 60 kcal/mol, which is a charge for the hydrogens meeko placed and not a
  strain, and fixing the heavy atoms outright makes xtb fail on two poses in five.
- **X2 is done: the table's own column** (Chemistry ▸ 3D ▸ Ligand Strain…), which is what made the
  package shared code — it moved to `chemsuite/chem/qm/`, and xtb's row on the External page with
  it, so one path and one download serve both applications.
- **X3 is done: GFN2 conformer re-ranking and global strain**, both in the table (Chemistry ▸ 3D
  ▸ Rank Conformers (GFN2)…). **The viewer gets no global strain**: a docked pose has no
  conformer ensemble here, and generating one is its own decision.
- **X4a is done: the GFN2 relaxed torsion scan itself** ([qm/x4-review.md](qm/x4-review.md)),
  Qt-free in `chem/torsions/gfn2.py` with **nothing a chemist can click yet** — the plan held that
  a scan needs a measured cost before it is offered, and it now has one. Two things it measured
  that outlive it: xtb's own `$scan` block **does nothing** on 6.7.1 and exits 0 saying so to
  nobody, and its dihedral constraint is a bias rather than a restraint, so every point of a scan
  is checked against the angle it was asked for.
- **X4b is done: the method choice in both torsion panes** (2026-12-25). **Scan with GFN2** on
  the ligand torsions pane's top line works the picked bond's profile out again with GFN2 and
  draws it solid over MMFF94's, which stays faint and dashed — the two disagree on about half
  the bonds, which is the reason to offer both. MMFF94 stays the default and stays automatic;
  GFN2 is asked for one bond at a time and runs as a queued, counted, cancellable job, since a
  bond is 24 s at the median and up to nearly four minutes. Its menu also offers the scan in
  implicit water (X4c, the same day), which is also when `run.optimize` learned to refuse a
  relaxation that changed the molecule's bonds — a gas-phase GFN2 relaxation reacts most
  zwitterions, and Ligand Strain and Rank Conformers were reporting the result.
- **X5a-0 is built, and nothing of it is clickable** (2026-12-25): `chem/qm/tautomers.py` ranks a
  molecule's tautomers — enumerated by the pKa model's own microstate templates and RDKit's
  transforms together, held to the input's net charge — by GFN2 in **ALPB water**, the one number
  in this layer not taken in the gas phase, since a tautomer equilibrium is where that same proton
  transfer fires. The number is **ΔE**, and two forms within 1.0 kcal/mol are reported as
  indistinguishable rather than ranked. **What is owed is the review** ([QM_PLAN.md](QM_PLAN.md)
  X5a, six gates against Tautobase's aqueous pairs): gates 1 and 6 decide whether the table gets a
  Tautomers (GFN2)… column at all, and **shipping nothing is a permitted outcome**. What is left of
  the layer after it: protomer energies into `chem/ionization` (X5b), which starts only if X5a's
  gates pass.
- Strain answers what nothing in the app answers today — whether a docked pose is physically
  reasonable or has been bent into the site — which is why it comes before the other two payoffs.

## Deliberately out of scope

- **Water and hydration-site analysis.** WaterMap's territory: doing it credibly needs the MD stack
  plus grid-inhomogeneous solvation theory, and doing it badly is worse than not having it.
- **CDPKit's pharmacophores in the app** (`CDPL.Pharm`): it is the benchmark's comparator.
- **MSMS, NanoShaper and EDTSurf** in the app: MSMS bars redistribution, and the other two have
  unconfirmed licenses. Comparators for measuring at most.
</content>
