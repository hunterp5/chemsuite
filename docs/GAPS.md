# What chemsuite still lacks against the commercial suites

Surveyed 2026-12-02, every claim checked against the code on that date. This is a companion to
[ROADMAP.md](ROADMAP.md), not a replacement: the roadmap tracks work already decided on, while
this document asks the separate question of what a chemist moving from StarDrop, MOE,
Schrödinger, Dotmatics or Vortex would reach for and not find. Items the roadmap already
carries are named with their section rather than restated.

The short version: chemsuite is strong at **computing** chemistry and thin at the **ends of the
workflow** — raw assay data coming in, and a shareable artifact going out. That, and not the
science, is where the remaining distance to a commercial suite mostly sits.

**§6 was added 2026-12-09** and asks a harder version of the question: what would have to be
true for chemsuite to be the best such application, paid or free. Its answers are mostly not
features — distribution, published validation, automation — plus the two deep scientific gaps
(free energy and a QM layer) and electron density maps. §1–§4 were checked against the code on
2026-12-02 and §6 on 2026-12-09; nothing in §1–§4 was re-checked on the later date except the
lines §6 explicitly corrects.

---

## 1. The ends of the workflow

Nothing in this group needs new science, and it is where the gap is widest.

### Dose-response curve fitting — the largest real gap

`apps/table/analysis/statistics.py` fits linear, polynomial, logarithmic, power and exponential curves and
reports R² and RMSE, so **the curve-fitting machinery exists**. What is missing is the one model
medicinal chemists actually use: the **four-parameter logistic (Hill)** fit that turns raw
concentration-response readings into an IC50 or EC50 with a confidence interval, a Hill slope,
and a flag when the curve is incomplete or the top and bottom are unconstrained.

This matters more than its size suggests, because it is the step that *produces* the primary
data every other tool in the app consumes. Today chemsuite can standardize an IC50 someone else
fitted (Tools ▸ Standardize Values…) but cannot fit one. Dotmatics, CDD Vault, Genedata Screener
and Collaborative Drug Discovery all build their products around this.

Scope, as far as it is understood now: a 4PL/3PL arm in the existing curve fitter; input as
either paired concentration/response columns or a run of columns; per-row IC50, Hill slope,
interval and fit quality written back as columns; a curve thumbnail in the table; masking of
individual points; and a sensible refusal when the data cannot support a fit. The last of those
is the part worth most care — a cheerfully reported IC50 from three points on one side of the
curve is worse than no number.

### Reports: slides and PDF

Export writes data files (SDF, mol2, CSV/TSV, SMILES, Excel, Maestro) and single pictures
(plot PNG/SVG, viewer PNG). There is **no document export at all**: no `pptx`, no PDF report,
nothing that puts structures and data on a page together. Grep for `pptx` or `PowerPoint`
across `chemsuite/` returns nothing.

Chemists spend real hours assembling compound cards — structure, key numbers, a plot, a comment
— into slides for a project meeting. StarDrop, Vortex and Spotfire all ship this. A "selected
rows → deck of compound cards" and a "selected rows → PDF" export would be used weekly, and
neither requires anything the app cannot already draw.

Open question before this is planned: `python-pptx` is MIT and would be a new dependency; a
`.pptx` is a zip of XML and could be written directly. The same choice applies to PDF
(reportlab is a BSD/commercial dual licence; Qt can already print).

### External data: PubChem, ChEMBL, vendors, patents

**Not started**, and already on the roadmap (§6 Tier 2) with the SQL half planned and approved
in [DATABASE_PLAN.md](DATABASE_PLAN.md). Nothing in the tree talks to any chemical database.

Worth separating from the SQL work, because the two serve different needs. "Import from
Database" serves a team with its own corporate registry; **a ChEMBL or PubChem lookup serves
everyone else**, and is the thing a lone chemist or an academic actually wants: pull every
measured activity for a target, or find close analogs of a hit, without leaving the app. Both
have public REST APIs, CC-BY-SA (ChEMBL) and public-domain (PubChem) data, and need no client
library — plain HTTPS through `core.download`, under the same network policy as everything else.

### Names: no name-to-structure or structure-to-name

Nothing converts a chemical name to a structure or back; the only `iupac` mention in the tree is
a table of substituent names in `chem/sketch/abbrev.py`. Pasting "4-(trifluoromethyl)benzoic acid"
into a structure cell does not work.

The two halves are very different jobs. **Name to structure** has a good free option in OPSIN
(MIT, but Java — so an external interpreter like AiZynthFinder, or a port, or nothing).
**Structure to name** is a genuinely large project that ChemDraw and Marvin do well and almost
nobody else does; CLAUDE.md already forbids MolManager's `iupac_*` modules, and writing a
nomenclature generator is a multi-month project of its own. My recommendation is to take the
first half and explicitly decline the second.

### Macros

**Started 2026-12-23** ([MACRO_PLAN.md](MACRO_PLAN.md)): the Chemistry and Analyze tool
dialogs, column edits, sorting, filters and file steps record and replay (Data ▸ Macros), and a macro
can be edited (Manage Macros) and shared as a file.
Pipeline Pilot and KNIME
are built entirely around this, and it is what makes a tool usable by a team rather than by one
person who remembers the clicks.

---

## 2. ADMET coverage

What ships today: pKa (`ionisation/`, chemsuite's own Uni-pKa), sites of metabolism
(`metabolism/`), ESOL intrinsic solubility and SAscore as descriptors
(`apps/table/descriptors/medchem.py`), cLogD 7.4 from the pKa model, and eleven structural-alert catalogs
(`apps/table/descriptors/alerts.py`). **No fitted ADMET endpoint ships at all since 2026-12-21**, when
permeability (Caco-2, MDCK efflux) and the two ADMET classes (hERG, human microsomal clearance)
were dropped from the project at the user's decision; the models and their scripts are kept
locally in `samples/`, outside the repository.

So the property picture is better than it first looks — **logP, logD, solubility and synthetic
accessibility are all present** as descriptor columns. What is missing is the fitted-model
endpoints a safety or DMPK scientist asks about:

| Endpoint | Status | Why it matters |
|---|---|---|
| CYP inhibition | **Next on the roadmap** (§7.0f phase C). `scripts/cyp/{fetch,curate,benchmark}.py` exist; nothing in `chemsuite/` or the app yet. The OpenADMET source's licence is unsettled and must be answered before anything fitted from it ships. | Drug-drug interactions. |
| **hERG** | **Built 2026-12-03, dropped 2026-12-21.** Was `chemsuite/admet/`, a class split at 10 µM on 21,313 CC-BY-4.0 compounds (ROC-AUC 0.85 out of fold, and 0.86/0.81 on the two similarity-capped external sets). Out of the repository; the fitted model and its scripts are in `samples/admet/`. | The single safety endpoint chemists ask about most; cardiac liability kills programs late and expensively. |
| **Metabolic clearance** (microsomal, hepatocyte) | **Built 2026-12-03, dropped 2026-12-21** with hERG. Was human microsomal as a *classification*, because 31% of the public values sit on the assay's lower limit. Out of the repository; kept in `samples/admet/`. | Governs dose and half-life. |
| **Permeability** (Caco-2, MDCK efflux) | **Built 2026-11-25, dropped 2026-12-21.** Was `chemsuite/permeability/`, two regressions with conformal intervals (Caco-2 0.35 log MAE, R² 0.66; MDCK ER 0.36, 0.51). Out of the repository; kept in `samples/permeability/`. | Absorption, and the efflux question Caco-2 Papp alone cannot answer. |
| Plasma protein binding | Nothing. | Converts total to free concentration; needed to interpret everything else. |
| Blood-brain barrier | Nothing. | Only matters for CNS programs, but matters absolutely there. |
| Ames / mutagenicity | Alerts only, no model. | A regulatory gate. |

hERG, clearance and permeability were built first and have all been dropped, so the whole
column is open again: plasma protein binding, blood-brain barrier, Ames and CYP inhibition were
never started.

The important structural point: **none of these need a new modelling package.** Permeability
established the pattern — curate a licence-clean public set, fit through `chemsuite/apps/table/qsar`, ship
a `.csqm` archive applied in numpy, no torch, no pickle, nothing downloaded at run time — and
that pattern, including the shipped-endpoint loader and the shared endpoint dialog, is in git
history rather than in the tree. Each new endpoint is curated data plus a thin tool. The hard part of each is never the fit; it is
the data licence and the applicability domain.

---

## 3. Structure-based methods

The Protein Workbench has the viewer, editing, preparation, minimization, alignment and MSA,
docking's first pass, and pharmacophores H0–H3. Against Schrödinger, MOE and Flare:

- **Pocket detection and druggability** — on the roadmap (§7a), unbuilt. 38 files mention
  "pocket" but nothing *finds* one. This is the step logically *before* docking, and its absence
  means a user must already know where the site is.
- **PLIF across poses** — on the roadmap (§7a 2), unbuilt. Per-structure interactions exist
  (`apps/viewer/chem/interactions.py`); the comparison matrix across a docking run or a
  compound series does not.
- **Torsion strain on conformers** — only CONFORGE mentions strain. A strain filter (the CSD
  torsion library, or Guba et al. 2016) is a cheap, high-value screen that catches physically
  implausible docked poses, and it would improve docking output without touching the docking.
  **Planned** (2026-12-10, [TORSION_PLAN.md](TORSION_PLAN.md)): our own library mined from COD.
- **MD** — **built** (§7a 5, [MD_PLAN.md](MD_PLAN.md)): D0–D5 done, D6's zinc model in flight as
  of 2026-12-09. Ligand parameters are **not** a gap: `simulate/spec.py` uses OpenFF Sage 2.3.0
  through `openmmforcefields`, with NAGL AM1BCC charges, in OpenMM's own interpreter.
- **Binding free energy** — the **end-point half is planned** (§7a 6,
  [GBSA_PLAN.md](GBSA_PLAN.md), G0 done 2026-12-11, gates not yet approved): GBn2 in the app's
  own OpenMM worker, no entropy, poses first then trajectory frames. The **alchemical half is
  still nothing**. See §6 below: this is the largest single piece of distance left to the
  commercial suites.
- **Electron density and cryo-EM maps** — nothing; no CCP4, MRC or MTZ reader anywhere in the
  tree. See §6.
- **3D pharmacophore screening of the table** — the roadmap calls this "the next project" in
  [PHARMACOPHORE_PLAN.md](PHARMACOPHORE_PLAN.md).
- **Water / hydration-site analysis** — nothing, and my recommendation is to leave it out.
  This is WaterMap's territory; doing it credibly needs the MD stack plus a grid-inhomogeneous
  solvation theory implementation, and doing it badly is worse than not having it.
- **CoMSIA** — on the roadmap (§6 Tier 1), not started, and now much cheaper than when it was
  listed, since Superpose provides the alignment and `chemsuite/apps/table/qsar` provides the fit.

---

## 4. Polish and smaller gaps

Most of these the roadmap already lists in §5; they are collected here so the whole picture is
in one place.

- **Plots:** marker shapes (one shape for every series today), several Y columns on one plot
  (`spec.y` is a single column; only Radar takes a set), and saved named plot templates.
- **Browser:** sort options, a size slider, and pinning compounds side by side.
- **Clustering:** a cluster browser (representative plus members), Jarvis-Patrick, and sphere
  exclusion.
- **Documents:** Duplicate Document (the row menu's Duplicate copies rows, not the document).
- **Confab conformers** (§6 Tier 2) — not started, and arguably superseded by CONFORGE.
- **Bioisostere replacement** — nothing in the tree. MOE, Spark and BioSolveIT all offer "swap
  this group for something that keeps the shape and changes the properties". chemsuite has the
  pieces (MMP transforms, fragments, similarity), so a transform-driven version is reachable;
  Spark's database-driven version is not.

### Deliberately out of scope, in my view

Worth writing down so they stop being re-litigated:

- **Compound registration and inventory.** 10 files mention registration in passing; nothing
  does it. Dotmatics, CDD and Benchling build businesses on this, and it is fundamentally a
  multi-user server product with audit trails and permissions — not a desktop app with a
  document model. chemsuite should import from a registry (§6 Tier 2) and never be one.
- **Structure-to-name**, as above.
- **Water / hydration-site analysis**, as above.
- **An electronic lab notebook.** Notepad is a document part, and that is the right ceiling.

---

## 5. Suggested order

By value per week of work, and independent of the roadmap's own ordering (§7), which has prior
claims that this survey does not try to override:

1. **Dose-response fitting.** Nothing else in the app produces the primary data that everything
   downstream consumes, and the curve fitter is already there.
2. ~~**hERG, then clearance.**~~ Built 2026-12-03 and **dropped from the project 2026-12-21**,
   with permeability; no fitted ADMET endpoint ships now.
3. **Report export** (slides and PDF of compound cards). High visibility, no new science.
4. **ChEMBL and PubChem lookup**, after the approved database import.
5. **Pocket detection**, as the missing step before docking.
6. **Torsion strain**, as a cheap improvement to everything 3D.

One thing outranks all of them and is not a feature: **packaging and a pilot build** (phase 8
of [PLAN.md](PLAN.md), and §8's standing open question). Every item above is worth more once
somebody other than the author can install the app, and none of them reaches a user until then.

§6 below adds the gaps that are not features at all, and which §1–§4 do not capture.

---

## 6. What stands between chemsuite and the leading suites

Added 2026-12-09, after asking the harder question: not "which features are missing" but "what
would have to be true for chemsuite to be the best chemoinformatics and simulation application,
paid or free". §1–§4 are a feature list; the items here are structural, and three of them are
not features.

### Distribution — not a feature, and ahead of every feature

There is no build. No PyInstaller, Briefcase or Nuitka in the tree, and the only GitHub release
is `pka-weights-1`; there is no release of the application itself. A public GPL-3.0 repository
of ~149,000 lines and ~3,700 tests that only its author can run has no users, no bug reports
from anyone else, and no reputation. [PLAN.md](PLAN.md) phase 8 and §5 above both already say
this; it is repeated here because it outranks everything in this document and has been
outranked by features for a year.

### External validation

chemsuite's internal gates are real and are kept honestly: pKa against PROPKA on PKAD-R, the
MSA against MAFFT L-INS-i, the frozen F1 kinase gates, and hERG and clearance both deliberately
shipped as classifications because the public data could not support a rate. That discipline is
better than most free tools manage. But it lives in `docs/*-review.md` and in the test suite,
where nobody outside can cite it.

The commercial suites sell published, independently checkable accuracy — the FEP+ benchmark
papers, Glide's enrichment studies. Until chemsuite's numbers are published somewhere citable,
"as accurate as" cannot be claimed by us or checked by a user. What this needs is not new
science: it is the existing review documents turned into a methods write-up with the benchmark
sets named, the splits fixed, and the comparator versions pinned.

### Physics depth

The largest genuine scientific distance, and the one polish cannot close:

- **Alchemical free energy (FEP/TI)** — nothing. On the roadmap (§7a 6) and the largest piece
  left. (End-point MM/GBSA, which is cheaper and ranks rather than predicts, is a different
  thing and is planned in [GBSA_PLAN.md](GBSA_PLAN.md); it does not close this gap.)
  CLAUDE.md already decides the shape: openfe never shares the app's interpreter, so it
  follows OpenMM's out-of-process pattern. This single endpoint is most of what a project team
  pays Schrödinger for.
- **No QM or semi-empirical layer in the app.** The only quantum work decided anywhere is
  pyscf in WSL for the Seminario force constants of the later bonded zinc model
  ([MD_PLAN.md](MD_PLAN.md), D6), which is a build-time script, not a feature. There is no
  single-point energy, no optimization, no xtb, nothing a chemist can run on a ligand. Whether
  that is a gap or a scope decision is a real question: a GFN2-xTB layer in its own interpreter
  would give torsion profiles, tautomer energies and strain for little new code, while a full
  QM stack is somebody else's project.

### Automation: no headless path, no scripting, no plugins

Verified 2026-12-09: `pyproject.toml` declares only `[project.gui-scripts]`, there is no
`chemsuite/__main__.py`, and `argparse` appears nowhere in `chemsuite/`. The application can
only be driven by a person clicking in a window.

Three separate things sit behind that, in increasing cost:

1. **A headless entry point** — `python -m chemsuite` running a tool over a file without a
   window. Needed for a cluster, a nightly re-score, or anyone's CI. The architecture is
   already friendly to it: every package but `app` and `tools` is Qt-free, so the science is
   reachable without Qt today; what is missing is a command surface over it.
2. **Macros** (§1) — recording and replaying what was clicked. Already on the roadmap.
3. **A plugin API** — a third party adding a tool without forking. Nothing exists; the tool
   registry's `TOOL_MODULES` is a fixed list. This is what a community grows on, and it is the
   one item here with no partial answer in the tree.

This is also the axis on which the free incumbents beat chemsuite most clearly. KNIME's whole
advantage over any GUI application is a workflow somebody else can re-run.

### Electron density and cryo-EM maps

Nothing reads a map: no CCP4, MRC, DSN6 or MTZ reader anywhere. This is what keeps structural
biologists on Coot, PyMOL and ChimeraX, and it is the one item in this section that is cheap
relative to its value, because the pieces are already built — `look/surface.py` extracts an
isosurface from a scalar grid with surface nets, and `ui/view.py` already draws named mesh
layers in transparent and wire-frame modes, which is the classic density look.

**Planned 2026-12-09** in [DENSITY_PLAN.md](DENSITY_PLAN.md), and cheaper still than it looked:
`gemmi`, already a core dependency, reads every CCP4/MRC density mode correctly
([density/v0-review.md](density/v0-review.md)).

### What is already defensible

Worth writing down beside the gaps, because it is the position all of the above is in service
of: **no free tool combines a medicinal-chemistry data table and a protein workbench in one
installable GPL-3.0 desktop application with its own models applied in numpy.** The free tools
each hold a different part of that ground — a table and plots, or structures and rendering, or
workflows — and the vendors' free offerings come with license terms of their own. **Which tool
holds which part, and on what terms, is not written down here because it was not verified**
(see the note below); the claim worth defending is the combination, and it costs nothing to
defend — once it ships.

A comparison against the individual free applications was discussed on 2026-12-09 but is
deliberately **not** recorded here: the vendor license terms it turned on (what the free
academic Maestro includes, and who distributes Desmond under which terms) were not verified
against the vendors' own pages, and an unverified license claim in a durable document is worse
than none. Verify before writing it down.
