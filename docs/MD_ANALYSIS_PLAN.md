# MD analysis: measures the chemist picks, over a run's frames

Plan approved 2026-12-10. ROADMAP §7a 5; it follows [MD_PLAN.md](MD_PLAN.md)'s D4 (Analyze…).
The phases are T0–T4 ("T" for trajectory), kept apart from MD's D, the System Builder's S,
Alignment's A, Pharmacophores' H, Prepare's P, Loops' L, Minimize's M, Families' F, Uni-pKa's U
and Density's V.

**Status (2026-12-10):** T0 (this plan, the definitions and the gates) is written. **T1 is
built (2026-12-10)** and meets gates 1–3 and 8 (results under T1 below). **T2 is built
(2026-12-10)** (under T2 below). **T3 is built (2026-12-10)** and meets gates 4–7 (under T3
below). **T4 was asked for on 2026-12-12** and is planned under T4 below; its gates 9–12 were
frozen by the user the same day.

## Context

D4's Analyze… runs one fixed analysis: a frames table (protein, pocket and ligand RMSD, the
cluster, the ligand's interactions as 0/1 columns), one line plot the user does not choose, RMSF
colors and the ligand's cluster rows. A medicinal chemist asks narrower questions:

- "How often do ASP 855 and LYS 745 interact?"
- "What is the backbone RMSD of residues 50–60 over time?"
- "How stable is this complex?"

Desmond's Simulation Interactions Diagram, cpptraj and MDAnalysis answer them by letting the
user define **measures** on any atoms. This plan brings that to chemsuite: a protein keeps a list
of measures with the document, each on atoms picked in the viewer or typed in the selection
language, and Analyze computes them all in one pass over a run's frames into tables, plots and
colors.

The user's calls (2026-12-10):
1. Atoms are chosen **both** ways: the viewer's selection (one click) or the PyMOL-like language
   (`structure/select.py`).
2. The UI is a **non-modal pane**. A protein's measures are saved with the document and can be run
   again on any of its runs.
3. All four groups are planned: custom RMSD/RMSF, geometry over time, interaction occupancy, and
   stability and structure.

## What is reused

- `structure/select.py`: the selection language, `$name` saved selections, `SelectionError`.
- `simulate/analyse.py`: `fitted` and `displacement`, which take separate fit and measured atoms.
- `simulate/frames_analysis.py`: `alpha_carbons`, `pocket_atoms`, `held_contacts`, `gromos`.
- `chem/interactions.py`: `find`, which covers every kind including water bridges.
- `structure/secondary.py`: `assign`, the cartoon's secondary structure, run per frame.
- `tools/macromolecule/md/played.py`: frames in the structure's atom order, fitted on Cα, and
  `whole_box`/`solvent=True` for runs that kept their solvent.
- `session.measurements`: the viewer's 2-, 3- and 4-atom picks, by uid.
- The Restraints trio as the pattern for a document part, a pane and a bridge
  (`workspace/md_restraints.py`, `ui/restraints.py`, `tools/macromolecule/md/restraints.py`).
- The plot tools (line, bar, histogram) through `window.open_tool(kind).set_spec(...)`.

## Design

### Measures (Qt-free): `workspace/md_measures.py`

- `AtomSet` is either `text` (a selection expression, resolved when the analysis runs) or `uids`
  (a snapshot of the viewer's selection or a measurement). Either survives edits and reopening.
  `within`/`around` are evaluated once, on the reference frame (dynamic selections are T4).
- `Measure(key, protein, kind, name, atoms, params)` with `to_json`/`from_json`. Bad input is a
  `ValueError` and is dropped with a log line on load, as restraints are.
- `MdMeasures` is saved under `md_measures` with a `changed` event. It applies to every run of its
  protein. A removed protein's measures are pruned only when the document is saved.

### Engine (Qt-free): `simulate/analysis/`

`engine.analyse(s, frames, frame_ps, measures, ...)` resolves each measure's atoms once, then
measures every frame in one pass, so the slow contact search runs once even when several measures
need it. It returns per-frame **series**, per-residue or per-pair **items**, a **summary** row per
measure and the clusters. `frames_analysis.analyse_frames` becomes the Standard preset run
through the engine, and its `RunAnalysis` output is kept.

### Pane (Qt): `ui/md_analysis.py`, "Trajectory Analysis"

- A Run combo box and a table of the protein's measures.
- Add ▾ opens a kit dialog per kind, with an atom field per set. The field takes text, or the
  viewer's selection through "Use Selection".
- From Measurements, and Presets ▾ (Standard, Stability, Ligand Interactions).
- Analyze, with Skip First and Stride, and Cluster Cutoff under More Options.
- The Simulations pane's Analyze… opens it. A protein with no measures starts with the Standard
  preset, so one click still gives D4's result.

### Outputs (bridge, `tools/macromolecule/md/analysis/`)

- **Frames table**: Frame, Time and a column per series, with a line plot per unit and a
  histogram for a measure with a cutoff.
- **Items table**: per residue or pair (RMSF, occupancy by kind, secondary-structure shares), with
  an occupancy bar plot.
- **Summary**: mean, SD, min, max, and in T3 the stability statistics.
- **Color by** a per-residue result in fixed grades, generalized from D4's RMSF colors.
- Cluster rows stay as they are.

## Definitions

Each measure follows the published or de facto definition. Where the tools differ, the choice is
written here. Units are Å, degrees, Å² and ns.

| Measure | Definition | Comparator |
|---|---|---|
| RMSD | Each frame Kabsch-fitted on the fit set, then the mass-unweighted RMSD of the measured set. The reference is the first frame analyzed, the structure shown, or the average structure. | cpptraj `rms` (`nomass`) |
| Average reference | Iterative: average the fitted frames, refit onto the average, until the average moves under 1e-4 Å (at most 10 rounds). | cpptraj `average` then `rms` |
| RMSF | Fluctuation about the mean position of the frames fitted on the fit set. Per atom, or per residue as the unweighted mean of the residue's measured atoms' fluctuations. | cpptraj `atomicfluct` per atom (the per-residue mean is taken the same way from its values) |
| Distance | Between two atoms, or between the centroids (geometric centers, unweighted) of two sets. Read in the structure's frame: the played frames are whole, unwrapped complexes, so no minimum image is taken. | cpptraj `distance` (`geom`, `noimage`) |
| Angle, dihedral | Between atoms or centroids. A dihedral lies in (−180°, 180°], with the IUPAC sign. | cpptraj `angle`, `dihedral` |
| Fraction under a cutoff | The share of frames where the value is ≤ the cutoff (or ≥ for "over"). | none: counted |
| Radius of gyration | Mass-weighted (T3), as cpptraj's default; unweighted on request. | cpptraj `radgyr` |
| Contacts | `chem.interactions.find` on set A, partners kept when in set B, keyed by kind and by residue pair (or atom pair). The occupancy is the share of frames holding. | PLIP's criteria, already validated for poses |
| Water bridges | As `find`, with the run's own waters only when the run kept its solvent (`whole_box`). Otherwise only the structure's crystal waters count, and the user guide says so. | none |
| SASA | Shrake–Rupley (1973), 960 points per atom, 1.4 Å probe, Bondi radii; our own numba kernel. | MDTraj `shrake_rupley` (T3, `cs-md-bench`) |
| Secondary structure | `structure.secondary.assign` per frame (the cartoon's DSSP-like assignment), counted as helix, strand or coil. | cpptraj `secstruct` (DSSP) |
| φ/ψ/χ1 | IUPAC backbone and side-chain dihedrals per residue. | cpptraj `multidihedral` |
| H-bond count | Hydrogen bonds per frame between two sets, as `find` judges them. | cpptraj `hbond` (counted on its own criteria; reported, not gated) |
| Equilibration | Chodera's automated detection (JCTC 2016, 12, 1799): the start that maximizes the effective number of uncorrelated samples, using the statistical inefficiency. Block averages give the standard error. | pymbar's `detect_equilibration` (`cs-md-bench`; the algorithm is implemented from the paper) |

## Comparators and licences

The comparators run outside the app, in WSL, only for measurement. None is a dependency.
- **cpptraj** (AmberTools, GPL-3.0) is already installed in the WSL env `AmberTools26`.
- **MDTraj** (LGPL-2.1+) and **pymbar** (MIT) are added to a WSL env `cs-md-bench` in T3, for
  SASA and equilibration.

No comparator code is copied: each measure is written from its paper or from the definitions
above. The gates are measured locally by `scripts/review/md_analysis_bench.py` against a run
in chemsuite's cache; no comparator output is committed, and the tests check known answers on
synthetic frames instead.

## Gates

Compared to cpptraj on the same frames with the same atoms, by
`scripts/review/md_analysis_bench.py RUN_FOLDER OUT_FOLDER`. The plan named the crambin and 1ATP
runs; T1 was measured on the cached 1,000-frame 4UJ1 run instead, the longest run on this machine
with a ligand.

1. **RMSD** (first-frame, structure and average references; Cα, backbone, a typed residue range,
   ligand fitted on the pocket): every frame within 1e-3 Å of cpptraj.
2. **RMSF** per atom and per residue: within 1e-3 Å.
3. **Distance, angle, dihedral** (atoms and centroids): within 1e-3 Å and 1e-2°.
4. **Radius of gyration**: within 1e-3 Å (T3).
5. **SASA** per residue: total within 2% of MDTraj's, and 90% of residues within 5 Å² (T3).
6. **Secondary structure**: helix, strand or coil agreeing with cpptraj's DSSP on ≥ 95% of
   residue-frames (T3).
7. **Equilibration start**: within one block of pymbar's (T3).
8. **Speed**: the Standard preset no slower than D4 (about 16 s per 1,000 frames of 1ATP). A
   geometry-only list of 10 measures under 2 s per 10,000 frames.

Gates 1–3 and 8 are measured in T1, the rest in their own phase. A gate missed is reported to the
user before anything changes.

## Phases

- **T0: this plan.** The definitions, the comparators and the gates.
- **T1: the core.**
  - The measure model and the `md_measures` part.
  - The engine, with RMSD/RMSF and geometry.
  - The pane, Use Selection and From Measurements.
  - The Standard preset, and the frames and items tables with plots.
  - D4's tests pass unchanged.

  **Built 2026-12-10.**
  - `workspace/md_measures.py` (the `md_measures` part), `simulate/analysis/` (`engine`,
    `rmsd` with batched Kabsch fits, `geometry`), `ui/md_analysis.py` (the pane), and the bridge
    `tools/macromolecule/md/analysis/` (`pane`, `measure_dialog`, `run`, `outputs`).
    `md_analysis.py` moved to `analysis/run.py`; `md_analysis_dialog.py` is gone, its settings
    now the Overview measure's.
  - One change from the plan as approved: the Overview is not re-expressed as engine measures.
    It is a measure kind of its own, run by `frames_analysis.analyse_frames` beside the
    engine on the same frames, so D4's output is unchanged (`RunAnalysis` only gained
    `stride`).
  - **Gates, measured 2026-12-10** on the cached 1,000-frame 4UJ1 run (5,605 complex atoms),
    stripped to a PDB and DCD that both our engine and cpptraj (`AmberTools26`) read, the same
    atoms on each side. Largest difference over all frames:

    | Measure | Largest difference | Gate |
    |---|---|---|
    | RMSD, Cα on Cα, first frame | 5.0e-5 Å | 1e-3 Å |
    | RMSD, residues 50–60 backbone on Cα | 5.0e-5 Å | 1e-3 Å |
    | RMSD, ligand heavy atoms on the pocket, against the structure | 5.0e-5 Å | 1e-3 Å |
    | RMSD, Cα against the average structure | 8.3e-5 Å | 1e-3 Å |
    | RMSF per Cα | 5.1e-5 Å | 1e-3 Å |
    | Distance between centroids (two residues, the ligand) | 5.0e-5 Å | 1e-3 Å |
    | Angle between three Cα | 5.0e-5° | 1e-2° |
    | Dihedral (a φ) | 5.0e-5° | 1e-2° |

    5e-5 is the rounding of cpptraj's four-decimal output. The average reference differs a
    little more because cpptraj averages once over frames fitted to the first, where ours
    iterates until it settles. Speed: ten distances take 2 ms per 1,000 frames (gate 8: under
    2 s per 10,000), and the eight measures above, the iterated average included, take 2.7 s.
    The Overview is D4's code unchanged, so its speed is D4's.
  - Checked by `tests/macromolecule/simulate/analysis/test_engine.py`,
    `tests/macromolecule/workspace/test_md_measures.py`, `tests/macromolecule/ui/
    test_md_analysis.py` and `tests/tools/macromolecule/md/analysis/test_run.py` (D4's
    assertions kept, plus measures of one's own, the presets, the viewer's measurements and the
    dialog). The gate is `scripts/review/md_analysis_bench.py`, run on a run in the local cache.
- **T2: interaction occupancy.**
  - Contacts between any two sets, by kind, with water bridges from whole-box runs.
  - Residue-pair and atom-pair occupancy, a timeline column per pair, and the bar plot.
  - Color by occupancy, and the Ligand Interactions preset.

  **Built 2026-12-10.**
  - `simulate/analysis/contacts.py`: `chem.interactions.find` on set A per frame, partners in
    set B kept, keyed by kind and residue (or atom) pair; a water bridge is keyed by its two
    ends, its water left out. A Contacts measure kind in `md_measures` (`kinds`, `per`, `color`).
    The engine gives a count series, a 0/1 frames column per contact held in ≥ 5% of frames (at
    most 40 per measure) and the contacts table; progress is reported frame by frame.
  - Water bridges from a whole-box run: the reader is asked for the solvent only when a Contacts
    measure counts water bridges (`run.wants_water`). Each frame's run waters within 3.6 Å of set
    A's heavy atoms go into a pool of water oxygens added once to the structure
    (`with_water_pool`), so `find` judges their legs from the partners' hydrogens and lone pairs,
    as for a crystal water. The run's water hydrogens are not used. The reader's 512 MB cap
    counts the solvent's atoms, so a run's water that would raise the stride is not read: the
    analysis reads the complex alone, every measure keeps the player's frames, and the status
    bar says water bridges went through the structure's own waters only.
  - One change from the plan as approved: the contact search does not run once for all
    measures. Each Contacts measure, and each Overview, runs `find` on every frame itself, so
    Ligand Interactions beside the Standard Overview costs both.
  - Bridge: the Contacts dialog (a checkbox per kind, Per, Color Protein), the Ligand
    Interactions preset (the first ligand against everything else, as the Overview counts its
    partners, every kind, colors), the contacts
    table with an occupancy bar plot, and colors in four occupancy grades (`OCCUPANCY_BOUNDS`).
  - No gate: the criteria are PLIP's, already validated for poses. Timing on the cached
    1,000-frame 4UJ1 run (5,605 complex atoms): one Contacts measure of the ligand against the
    protein, 21 s (D4's whole Overview is about 16 s). Its top contacts (hinge H-bond to GLU 170
    at 97%, the VAL 57 and LEU 173 hydrophobics, the LYS 72 cation–π) are the expected ones.
    The run's water was measured only as the search alone, on frames not imaged or fitted
    (27 s), so no water-bridge figure is recorded until the run is analyzed in the app.
  - Checked by `tests/macromolecule/simulate/analysis/test_contacts.py` (occupancy, kinds,
    by atom, the run's waters bridging as the structure's own do, the pool), and
    `test_md_measures.py`, `test_run.py` (the preset end to end with its table, plot and colors;
    the dialog's kinds; a whole-box run read with its waters).
- **T3: stability and structure.**
  - Radius of gyration, SASA, secondary structure over time, φ/ψ/χ1, ligand torsions and H-bond
    count.
  - The stability summary (block averages, drift, equilibration) and the Stability preset.

  **Built 2026-12-10.**
  - Five measure kinds: Radius of Gyration (`weight`), SASA (`context`, `per`, `color`),
    Secondary Structure (`color`), Backbone Torsions, and Ligand Torsions (`ligand`, as the
    Overview names it). New modules in `simulate/analysis/`:
    - `stability`: Rg; Chodera's equilibration, from the paper; SE; drift.
    - `sasa`: a numba Shrake–Rupley with Bondi's radii, typed from the paper.
    - `structure_time`: secondary structure per frame, and φ/ψ/χ1 with Lovell's χ1 wells.
    - `ligand_torsions`: RDKit's `RotatableBondSmarts`, less amides and symmetric ends.
    - `structure_measures`: each kind's series, tables and colors.
  - `structure/secondary.py` gained `assign_frames` and `backbone_atoms`. Its pair lookup is now
    vectorized (2–3× faster). The cartoon's output is unchanged on every protein fixture,
    checked against the old code.
  - Changes from the plan as approved:
    - **H-bond count** is a Contacts measure (hydrogen bonds per atom pair), not a kind of its
      own.
    - The secondary structure's per-residue shares get **no plot**, because the plot tool has
      no stacked bars. Their counts over time are plotted from the frames table instead.
    - **SASA "In the Complex" leaves water out** of the surroundings, because crystal water
      buries a ligand: ATP in 1ATP has 0.8 Å² with its waters and 4.7 Å² without.
    - The **SE** comes from the statistical inefficiency, not from block averages.
    - Effective samples are reported as (T − t0)/g. The start is still chosen with pymbar's
      (T − t0 + 1)/g.
    - A series longer than 1,000 frames tries every n-th start.
  - **Gates, measured 2026-12-10** on the cached 1,000-frame 4UJ1 run (5,605 atoms), by
    `md_analysis_bench.py --t3` (cpptraj in `AmberTools26`; MDTraj 1.11.2 and pymbar 4.2.0 in
    the new `cs-md-bench`):

    | Gate | Result | Required |
    |---|---|---|
    | 4. Rg, mass-weighted / unweighted | 5.8e-5 / 5.0e-5 Å | 1e-3 Å |
    | 5. SASA total, worst frame | 0.10% | 2% |
    | 5. SASA residues within 5 Å² | 100% (worst 0.45 Å²) | 90% |
    | 6. Secondary structure agreement | 97.9% | 95% |
    | 7. Equilibration start (Cα RMSD, ligand RMSD, Rg, SASA) | 285, 86, 958, 609: equal to pymbar's | within 10 frames |

    - **Gate 6:** of the residue-frames that disagree, most are cpptraj's 3-10 helices and turns
      called coil by design. The strand/E agreement is 43,559 of 47,850.
    - **Speed:** secondary structure takes 1.8 ms a frame (target 10). SASA of the whole
      complex takes **50.6 ms a frame, missing the 30 ms target**: 12 threads, the k-d tree
      neighbor search and the CSR build included.
  - Checked by `test_stability.py` (AR(1) inefficiency against its analytic value, a known
    transient, SE and drift), `test_sasa.py` (a lone sphere and an overlapping pair against
    their analytic areas, contexts, radii), `test_structure_time.py` (the cartoon's states per
    frame, helix φ/ψ, χ1 wells, ATP's rotatable bonds), `test_md_measures.py` and `test_run.py`
    (the Stability preset end to end, its tables, plots, summary columns and colors; every new
    dialog).
- **T4: PCA, DCCM, several runs and dynamic selections** (asked for 2026-12-12). The user's
  calls: a principal component is **played in the view**, not only tabled; runs are combined
  **for one protein only** (replicas and extensions, whose atoms correspond exactly). Three
  commits, T4a–T4c.
  - **T4a: PCA, DCCM and playing a mode.**
    - Two measure kinds, each with a measured set and a fit set: **PCA** (`components`, 3 by
      default and at most 10; `weight`, none or mass; `color`) and **DCCM**.
    - `simulate/analysis/pca.py` (numpy): frames fitted on the fit set to the iterated average
      (`rmsd.average`, `rmsd.fitted`), the measured atoms centered; covariance unweighted by
      default (cpptraj's `covar`), mass-weighted on request (`mwcovar`). An SVD of the
      centered k × 3n matrix when k < 3n, else `eigh` of the covariance. Each eigenvector's
      sign is fixed so its largest element is positive. Out: eigenvalues (Å²), variance and
      cumulative %, each frame's projection on the kept PCs (Å), and each residue's share of
      each mode (its atoms' squared loadings summed).
    - **The mode on the whole structure:** each atom's displacement along PC *j* is the
      least-squares regression of its fitted displacement on that PC's score,
      d_i = Σ_t s_t (x_it − x̄_i) / Σ_t s_t², so side chains and the ligand move with the
      backbone. The base is the frame nearest the average (the medoid), not the average, which
      blurs rotamers.
    - **DCCM** (Ichiye and Karplus, Proteins 1991, 11, 205): C_ij = ⟨Δr_i·Δr_j⟩ /
      √(⟨Δr_i²⟩⟨Δr_j²⟩) on the fitted measured atoms; refused above 1,000 atoms.
    - Outputs: PC columns in the frames table with a PC1–PC2 scatter colored by time and a
      density plot of the same; a PCA table (PC, eigenvalue, variance, cumulative) with a bar
      plot; a mode table (residue, each PC's share) that can color the protein; the DCCM as a
      residue × residue table opened as a heatmap on `coolwarm` from −1 to 1.
    - **Play Mode** in the pane (PC1…PCn of the last analysis): 40 frames of base + a·√λ·d,
      a = 2 sin 2πt, played over the protein in the models bar like a run, never with a run at
      once. Not saved.
    - Not planned: linear mutual information, dihedral PCA.

    **Built 2026-12-12.**
    - `simulate/analysis/pca.py` (`principal`, `correlation`, `residue_shares`), the PCA and
      DCCM kinds in `md_measures` and the engine (`Components`, `Correlation`; a PCA's scores
      are series with `plot=False`), `tools/.../analysis/outputs_ensemble.py` (frames plots,
      PCA, modes and cross-correlation tables, colors) and `modes.py` (Play Mode). A display
      plays frames unsaved (`Display.play(saved=False)`), and the models bar shows no time
      when there is none between frames.
    - Changes from the plan as approved:
      - The fits of the average's last round are the ones used (the average moved under
        `rmsd.SETTLED` from what they were fitted onto), rather than fitting every frame once
        more onto the settled average: one pass fewer.
      - Only the 20 largest eigenvalues are found (`scipy.linalg.eigh` by index); the trace
        comes from the covariance's diagonal.
      - `rmsd.transforms` and `rmsd.apply` use batched matrix products instead of `einsum`
        (2× faster, the same numbers to rounding), which speeds every RMSD and RMSF too.
    - **Gates, measured 2026-12-12** on the cached 1,000-frame 4UJ1 run (337 α-carbons) by
      `md_analysis_bench.py --t4`, against cpptraj in `AmberTools26` (which averages once
      after fitting to the first frame; ours iterates):

      | Gate | Result | Required |
      |---|---|---|
      | 9. Eigenvalues 1–10, relative | 1.0e-6 | 1e-3 |
      | 9. Eigenvectors 1–3, \|dot\| | 1.0000000 | ≥ 0.9999 |
      | 9. Projections on PC1–3 | 1.8e-4 Å | 1e-2 Å |
      | 10. Cross-correlation, every element | 1.3e-6 | 1e-3 |
      | 12. PCA, 300 Cα × 10,000 frames (median of 3) | 1.71 s | 2 s |
      | 12. Cross-correlation, 300 Cα × 10,000 frames | 1.00 s | 2 s |

      - At all 337 α-carbons of 4UJ1, a PCA of 10,000 frames took 2.25 s and a
        cross-correlation 0.97 s; this machine's timings wander by ±0.3 s between runs.
      - A PCA of the real 1,000 frames, with the mode carried to all 5,605 atoms, took 0.6 s.
      - First measured at 5.0 s and 8.1 s: a transposed view on the left of a matrix product
        was 5× slower than a copy, and `einsum` never reached BLAS.
    - Checked by `tests/macromolecule/simulate/analysis/test_pca.py` (planted modes and
      variances, signs, the mode on every atom, the medoid, joint runs, the SVD route, mass
      weights, scores found again when not kept, ±1 correlations, pooling about each run's
      mean), `test_md_measures.py` (the kinds; components 1–10) and `test_run.py` (tables,
      plots, colors and Play Mode end to end; the dialog and settings).

    **T4b built 2026-12-12** (several runs of one protein).
    - The pane's Run box became **Protein** and a ticked list of its **Runs**; its state saves
      `runs` and still writes `run` (the first), which older documents restore from.
    - `run.analyse_runs`: a reader per run with `played.MEMORY` split between them
      (`played.reader(memory=)`), `engine.analyse(joint=False)` per run, then
      `engine.ensemble` for every PCA and cross-correlation over all runs' frames;
      `engine.with_scores` puts each run's scores on the joint components into its own
      results. `outputs_runs.py` joins each table with a Run column first, draws a line per
      run, and colors by values averaged over the runs (secondary structure: the state most
      runs found).
    - Gate 12's clause, measured by `md_analysis_bench.py --t4` on the 4UJ1 run's two halves
      (500 frames each, measured as two runs; the second cached 4UJ1 run is not needed): RMSD,
      PCA and cross-correlation of the α-carbons took **0.65 s** together against **0.84 s**
      for the halves measured apart (median of 3), so no slower. Joined, the halves gave back
      the whole run's ten largest eigenvalues within 8e-16 relative.
    - Checked by `test_md_analysis.py` (ticking, restoring, another protein) and `test_run.py`
      (two runs end to end: Run columns, lines and scatter by run, one PCA whose two runs'
      identical first frames score the same; averaged colors; the memory split; two
      proteins refused).

    **T4c built 2026-12-12** (selections read on every frame).
    - `AtomSet.dynamic` (saved only when true); the **Count** kind (atoms, residues or waters;
      its set always dynamic); Distance's `between` (centroid or nearest atoms). A saved Count
      whose set is not dynamic, or a dynamic set on a kind outside `DYNAMIC_KINDS`, is refused
      on reading.
    - `simulate/analysis/dynamic.py`: `Frames` (the structure with the run's water oxygens
      after it, saved selections and the run's atoms padded to match), `count`, `between`,
      `nearest`, `radius_of_gyration`; masks made frame by frame and not kept.
      `structure.select.evaluate` runs a compiled selection on given coordinates.
      `engine.resolve` compiles a dynamic set and reads it once on the structure (a text that
      cannot be read is refused; an empty set is not); `Series` summaries skip NaN, and a
      series empty in more than 10% of frames gets no equilibration.
    - Changes from the plan as approved:
      - The run's waters are renumbered after the structure's highest residue number in the
        frames a dynamic set reads: `with_water_pool` numbers them from 1, so `resi 1` also
        held the first run water (found by `test_dynamic.py`).
      - A dynamic set reads the run's water even when that costs frames (T2's dry fallback
        would make a water count wrong, not just poorer), with a note.
      - `select._matches` keeps its last 32 results by column (used only for that very
        array) and `select.within` queries only atoms in the target's box grown by the
        radius: the water count went from 8.8 s to 0.73 s per 1,000 frames. Both serve the
        viewer's selections too.
    - **Gate 11, measured 2026-12-12** by `scripts/review/md_dynamic_bench.py` on the cached
      whole-box 4UJ1 run (1,000 frames, 9,846 waters, read by the app's reader) against
      MDTraj's `compute_neighbors` and `compute_distances` (periodic) in `cs-md-bench`:

      | Measure | Result | Required |
      |---|---|---|
      | Waters with O within 3.5 Å of NVX, per frame | 1,000 of 1,000 frames equal (mean 8.34) | every frame |
      | Protein residues within 4 Å of NVX, per frame | 1,000 of 1,000 frames equal (mean 23.26) | every frame |
      | Nearest atoms, NVX to THR 183 | 2.6e-6 Å | 1e-3 Å |
      | Water count, seconds per 1,000 frames | 0.73 s | 10 s |
    - Checked by `test_dynamic.py` (counts with run waters, residues as a residue moves away,
      centroids NaN when empty, nearest against every pair, Rg, saved selections and atoms not
      in the run, the run waters' numbering, refusals, NaN summaries), `test_md_measures.py`
      (saving and refusing) and `test_run.py` (a Count end to end on a whole-box run, water
      read at the cost of frames; the dialog's Each Frame, Count and Between; the pane's
      words).
  - **T4b: several runs of one protein.** The pane's Run box becomes a Protein box and a
    checkable list of its runs (an old pane state's `run` still restores). One reader per run,
    the 512 MB cap shared (each run's stride raised to fit, and the status says so). Per-frame
    and per-residue measures run per run; every table gains a Run column, line plots and the
    PC scatter are colored by Run, the summary has a row per series per run. An RMSD's first
    frame and average references are each run's own, the structure shared. **PCA is joint**
    (every run's frames fitted to one common average, so the runs share axes); **DCCM pools
    the runs' covariances**, each about its own run's mean. Colors use each per-residue value
    averaged over the runs, and the status says so. One run alone gives T1–T3's output
    unchanged.
  - **T4c: dynamic selections.** `AtomSet.dynamic` (text only; written only when true, so
    older documents read unchanged), an **Each Frame** box beside a text atom field.
    `simulate/analysis/dynamic.py` compiles the selection once and evaluates it on each frame;
    on a whole-box run it sees the run's water oxygens through T2's water pool, so
    `water within 3.5 of $ligand` counts the run's own waters (the run's water is read
    whenever a set is dynamic, with T2's memory fallback). Kinds that take it: **Count** (new:
    the atoms, residues or waters a selection holds each frame), Distance, Angle and Dihedral
    (centroids per frame), and Radius of Gyration. **Distance** also gains *between*: centroid
    or **nearest** (the closest pair of the two sets). RMSD, RMSF, PCA and DCCM refuse it;
    Contacts, SASA, Secondary Structure and the torsions keep fixed sets (later). A frame with
    an empty set is NaN, skipped by the summary; over 10% NaN reports no equilibration.
  - **Gates, frozen by the user 2026-12-12**, measured by
    `md_analysis_bench.py --t4` on the cached 4UJ1 run (and a second run of it for T4b),
    against cpptraj (`AmberTools26`) and MDTraj (`cs-md-bench`):

    9. **PCA** (Cα fitted on Cα to the average): the top 10 eigenvalues within 1e-3 relative
       of cpptraj's `matrix covar` with `diagmatrix`; the top 3 eigenvectors' |dot| ≥ 0.9999;
       every projection within 1e-2 Å of cpptraj's `projection`, signs matched.
    10. **DCCM**: every element within 1e-3 of cpptraj's `matrix correl` on the same frames.
    11. **Dynamic selections**: per-frame counts of waters within 3.5 Å of the ligand (a
        whole-box run) and of protein residues within 4 Å of it equal to MDTraj's
        `compute_neighbors` on every frame; the nearest distance within 1e-3 Å of MDTraj's.
    12. **Speed**: PCA and DCCM of 300 Cα × 10,000 frames under 2 s each, fitting included; a
        dynamic water count under 10 s per 1,000 frames of a whole-box run; several runs no
        slower than the sum of each alone.

Each phase is one commit, with its user guide section and an entry here.
