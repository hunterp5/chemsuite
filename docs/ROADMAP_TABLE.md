# The table: what is left to build

Open work only, rewritten against the code on 2026-12-23 when the one roadmap was split per
application. An item leaves this file when it ships; what was built is in
[HISTORY.md](HISTORY.md) (its appendix is the old roadmap, with the section numbers the plans
still cite). What is in flight right now, machine by machine, is in `HANDOFF.md`.

The suite-wide work — packaging above all — is in [ROADMAP.md](ROADMAP.md); the other
application's is in [ROADMAP_VIEWER.md](ROADMAP_VIEWER.md).

## The order worth working in

1. **CYP inhibition** (phase C below): a feature already half in the user's hands.
2. **Report export**: slides and PDF of compound cards. High visibility, no new science.
3. **Import from Database**, approved and unstarted, then ChEMBL and PubChem.
4. **The rest of the plots** (items 6–10 below), a phase at a time.
5. **The polish list**, as a run of small changes.

Packaging outranks all of them and is not this file's (see [ROADMAP.md](ROADMAP.md)).

## Fitted models

- **CYP inhibition** ([SOM_PLAN.md](SOM_PLAN.md) phase C). `scripts/cyp/{fetch,curate,benchmark}.py`
  are written, the data is pinned and curated and a baseline is measured; nothing is in
  `apps/table/metabolism/` or the app. Three things come first: **the OpenADMET source's license**,
  unsettled, and nothing fitted from it ships until it is answered; a held-out slice that is not
  the challenge test set; and the regression path through `apps/table/qsar/apply.py`, so phase C
  writes no third runtime beside pKa's and the sites-of-metabolism trees'. **Decided 2026-12-23:
  3A4 ships alone**, as the plan recommends.
- **Sites of metabolism in 3D**: the Browser shades nothing in its 3D view. Decide first whose atom
  numbering governs there.
- **The endpoints nobody has started**: plasma protein binding, blood-brain barrier, Ames. hERG,
  clearance and permeability were built in 2026-12 and dropped on 2026-12-21, so no fitted ADMET
  endpoint ships. None of them needs a new modelling package — curate a license-clean set, fit
  through `apps/table/qsar`, ship a `.csqm` applied in numpy — but the shipped-endpoint loader and
  the shared endpoint dialog went out with permeability and would come back from git history. The
  hard part of each is the data license and the applicability domain, never the fit. **Torch stays
  out of the app**: boosted trees over descriptors beat a D-MPNN at these set sizes.
- **CoMSIA**: not started, and cheaper than when it was first listed — Superpose gives the
  alignment and `apps/table/qsar` the fit. MolManager's `comsia.py` (780 lines) is 3D-QSAR fields on
  aligned conformers.
- **GTM, the rest**: projecting new compounds onto a saved map (format 2 must add the PCA mean and
  axes, the column scaling and the fingerprint weight), and the per-compound log-likelihood, which
  the engine computes, offered as Auto QSAR's applicability domain.

## The ends of the workflow

- **Report export: slides and PDF.** Export writes data files and single pictures; there is **no
  document export at all** — nothing puts structures and data on a page together. "Selected rows →
  a deck of compound cards" and "selected rows → PDF" would be used weekly and need nothing the app
  cannot already draw. StarDrop, Vortex and Spotfire all ship it. To settle first: `python-pptx` is
  MIT and would be a new dependency, while a `.pptx` is a zip of XML we could write ourselves; the
  same choice applies to PDF (reportlab is dual-licensed, and Qt already prints).
- **Import from Database** ([DATABASE_PLAN.md](DATABASE_PLAN.md)): File ▸ Import from Database,
  read-only DB-API 2.0, approved 2026-11-12, **no code yet**. It serves a team with its own
  corporate registry.
- **ChEMBL and PubChem lookup**, which is a different need and serves everyone else: every measured
  activity for a target, or close analogs of a hit, without leaving the app. Public REST APIs,
  CC-BY-SA and public-domain data, plain HTTPS through `core.download` under the network policy —
  no client libraries. Then the rest of external data: vendor catalogs, SureChEMBL patents, the Open
  Reaction Database.
- **Name to structure**: nothing converts a name to a structure, so pasting
  "4-(trifluoromethyl)benzoic acid" into a structure cell does not work. OPSIN is the good free
  option (MIT, but Java, so an external interpreter as AiZynthFinder has, or a port). Structure to
  name is declined, below.

## Plots ([HISTORY.md](HISTORY.md) §7.0j, items 1–5 done)

In this order; each big phase starts in plan mode.

6. **Error bars on Scatter and Line** (SD, SEM or 95% CI from replicates, or from a column);
   **several Y columns and a second Y axis** (`spec.y` is one column; only Radar takes a set);
   **marker shapes** by a column (one shape for every series today).
7. **The rest of the shared settings**: point labels from a column, placed without overlap;
   reference lines and bands with text notes, and a confidence band on fits; axis control (fixed
   range, reversed, number format); export to PDF with size and DPI, and copy to the clipboard;
   saved plot templates.
8. **The high-value kinds**: points over the Box Plot (violin, strip, swarm); the scatter matrix as
   a kind (`apps/table/plots/pair_scatter.py` exists and is not offered as one); parallel
   coordinates, brushed and selectable.
9. **The expected kinds**: waterfall; cumulative distribution and Q-Q; ROC, precision-recall and
   enrichment curves; residuals and Bland-Altman; contour and 2D density surfaces; pie or donut;
   stacked and grouped bars.
10. **The distinctive ones**: plate maps (96/384/1536) and assay QC charts (Z′ per plate,
    Levey-Jennings); UpSet plots; dendrograms from Cluster…'s hierarchical clustering; a 2D property
    plot shaded by the MPO desirability.

## Macros, past M5 ([MACRO_PLAN.md](MACRO_PLAN.md))

M0–M5 shipped on 2026-12-23. Left out deliberately, in the plan's own order: **Run on Files**; plot
and statistics panels as steps (their `state()` and `restore` already exist); the Protein Viewer;
and a command line, which needs each tool's work separated from its dialog — see automation in
[ROADMAP.md](ROADMAP.md).

## Chemistry and analysis

- **Bioisostere replacement**: nothing in the tree. MOE, Spark and BioSolveIT all offer "swap this
  group for something that keeps the shape and changes the properties". chemsuite has the pieces —
  MMP transforms, fragments, similarity — so a transform-driven version is reachable; Spark's
  database-driven version is not.
- **Confab conformers**: not started, no Open Babel code in the tree, and arguably superseded by
  CONFORGE, which is the default generator.
- **The semi-empirical layer's remaining columns** ([QM_PLAN.md](QM_PLAN.md)). Chemistry ▸ 3D ▸
  Ligand Strain… ships the local GFN2-xTB strain per row (X2, 2026-12-24). Still open here:
  **global strain** against the conformer ensemble and **GFN2 conformer re-ranking** (X3), which is
  a second, separately labeled column and never folded into the local one, and **GFN2 torsion
  profiles** beside MMFF94 in the Browser's torsion mode (X4), which needs a measured cost first —
  a relaxed scan is 36 constrained optimizations at about 1.6 s each.
- **PCoA (classical MDS) on Tanimoto distance**, low priority: a fourth method in Data ▸
  Dimensionality Reduction, not a tool of its own. Gower, *Biometrika* 1966. It needs the full n²
  distance matrix, so it is for a few thousand compounds at most.
- **Pharmacophore screening**: the table screens its rows and a library file (H7, H9–H11, all
  2026-12-23). What is open is engine accuracy, which is the viewer's half —
  [ROADMAP_VIEWER.md](ROADMAP_VIEWER.md).
- **TMAP at 250k**: the small separate trees sit in a thin strip beside the giant one (`pack`).

## Polish

- **Browser**: sort options, a size slider, and pinning compounds to compare side by side.
- **Clustering**: a cluster browser (a representative compound plus its members). Butina, k-means,
  hierarchical, sphere exclusion, Jarvis-Patrick, DBSCAN, HDBSCAN and scaffold clustering all ship.
- **Documents**: Duplicate Document. The row menu's Duplicate copies rows, not the document.
- **Sketcher** ([SKETCHER_PLAN.md](SKETCHER_PLAN.md) §9): **K5**, the chemist's aids — structure
  checker, formula and mass, periodic table, user templates, reaction clean-up. **K6** — text,
  conditions, curved arrows, brackets, shapes, multi-step schemes — waits on the user for where
  annotations are saved. **K2 is built and not signed off**: nothing chemsuite writes has been
  opened in a real ChemDraw yet (`samples/chemdraw-check`, on the PC). Two defects from K4: hashes
  in pictures are spaced by whole gaps and have round ends, and exporting in a journal's style
  forgets the Custom sizes. Later: HELM, R-group logic.
- **Found, not fixed** (the current list is in `HANDOFF.md`): Select All after a column header stays
  in column mode; `scripts/screenshot.py` calls `window.edit_current_structure()`, which no longer
  exists; scrolling with ~50,000 scattered rows selected takes ~110 ms a page.

## REINVENT4, what is still not exposed

Audited 2026-12-02 against the 4.9.34 install; phases 5 and 6 closed two of the four items.

1. **The reaction filter** has a data model and no UI: REINVENT's ReactionFilter wants *retro*
   reaction SMARTS (`product >> frag1.frag2`) while chemsuite's named Hartenfeller templates run
   forwards. **Waiting on the user:** a plain text box for retro SMARTS, a second template set
   written for the purpose, or leave it out. SynthSense/CAZP against the AiZynthFinder environment
   chemsuite already configures is open too.
2. **Several stages in a campaign** (curriculum learning): `[[stage]]` is a list upstream and
   chemsuite writes exactly one. The Campaign pane would have to draw the stage boundaries.
3. The three `*_reinforce` learning strategies and BitBirch's `recluster_*` settings. Neither is
   exposed, so neither can mislead a chemist.
4. **The two run types chemsuite drives not at all**: `scoring` (largely redundant — chemsuite
   scores a table better) and `enumeration` (Pepinvent peptide variants, a different workflow).
   Also unwritten: REINVENT's top-level `seed`, which would make a run reproducible, and
   LibInvent/LinkInvent fine-tuning, which upstream advises against.

Also open from the plan: **docking and route counts as endpoint kinds**, which cost seconds a
molecule and so need a budget rather than a place in the objective's list. The **five upstream
defects** phase 0 found are still worth reporting to MolecularAI.

## Waiting on the user

- REINVENT's reaction filter: a box for retro SMARTS, a second template set, or leave it out?
- Sketcher: where text and colors are saved (K6), and the ChemDraw hotkey list.
- 2D-only work on a 3D column: the two options in [conformers/scale.md](conformers/scale.md).
- Torsion profile: whether a ligand whose bond orders were guessed gets its curve, marked as
  guessed.

## Deliberately out of scope

Written down so they stop being re-litigated.

- **Compound registration and inventory.** It is a multi-user server product with audit trails and
  permissions, not a desktop app with a document model. chemsuite should import from a registry and
  never be one.
- **Structure to name.** ChemDraw and Marvin do it well and almost nobody else does; a nomenclature
  generator is a multi-month project, and `CLAUDE.md` already forbids MolManager's `iupac_*`
  modules. Name to structure is worth taking; this half is not.
- **Metabolite structure generation** (BioTransformer's job). Sites of metabolism scores atoms; it
  generates no structures.
- **An electronic lab notebook.** Notepad is a document part, and that is the right ceiling.
- **TriMap, PHATE, Isomap and LLE**: PaCMAP was designed from an analysis of TriMap and matches or
  beats it, and it is built; PHATE is for single-cell trajectories; Isomap and LLE are superseded.
</content>
