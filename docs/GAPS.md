# What chemsuite still lacks against the commercial suites

Surveyed 2026-12-02, every claim checked against the code on that date. This is a companion to
[ROADMAP.md](ROADMAP.md), not a replacement: the roadmap tracks work already decided on, while
this document asks the separate question of what a chemist moving from StarDrop, MOE,
Schrödinger, Dotmatics or Vortex would reach for and not find. Items the roadmap already
carries are named with their section rather than restated.

The short version: chemsuite is strong at **computing** chemistry and thin at the **ends of the
workflow** — raw assay data coming in, and a shareable artifact going out. That, and not the
science, is where the remaining distance to a commercial suite mostly sits.

---

## 1. The ends of the workflow

Nothing in this group needs new science, and it is where the gap is widest.

### Dose-response curve fitting — the largest real gap

`analysis/statistics.py` fits linear, polynomial, logarithmic, power and exponential curves and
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
a table of substituent names in `sketch/abbrev.py`. Pasting "4-(trifluoromethyl)benzoic acid"
into a structure cell does not work.

The two halves are very different jobs. **Name to structure** has a good free option in OPSIN
(MIT, but Java — so an external interpreter like AiZynthFinder, or a port, or nothing).
**Structure to name** is a genuinely large project that ChemDraw and Marvin do well and almost
nobody else does; CLAUDE.md already forbids MolManager's `iupac_*` modules, and writing a
nomenclature generator is a multi-month project of its own. My recommendation is to take the
first half and explicitly decline the second.

### Macros

On the roadmap (§6 Tier 1), **not started**: record and replay a sequence of commands with
their settings. `app/shell/commands.py` is the base; nothing records. Pipeline Pilot and KNIME
are built entirely around this, and it is what makes a tool usable by a team rather than by one
person who remembers the clicks.

---

## 2. ADMET coverage

What ships today: pKa (`ionisation/`, chemsuite's own Uni-pKa), sites of metabolism
(`metabolism/`), MDCK efflux and Caco-2 permeability (`permeability/`), ESOL intrinsic
solubility and SAscore as descriptors (`descriptors/medchem.py`), cLogD 7.4 from the pKa model,
and eleven structural-alert catalogs (`descriptors/alerts.py`).

So the property picture is better than it first looks — **logP, logD, solubility and synthetic
accessibility are all present** as descriptor columns. What is missing is the fitted-model
endpoints a safety or DMPK scientist asks about:

| Endpoint | Status | Why it matters |
|---|---|---|
| CYP inhibition | **Next on the roadmap** (§7.0f phase C). `scripts/cyp/{fetch,curate,benchmark}.py` exist; nothing in `chemsuite/` or the app yet. The OpenADMET source's licence is unsettled and must be answered before anything fitted from it ships. | Drug-drug interactions. |
| **hERG** | **Done 2026-12-03** ([ADMET_PLAN.md](ADMET_PLAN.md)): `chemsuite/admet/`, on 21,313 CC-BY-4.0 compounds. Shipped as a **class** split at 10 µM (2026-12-04): the pIC50 regression was fitted, held up off its training chemistry, and was still dropped because the data spans barely more than the assay's own reproducibility. | The single safety endpoint chemists ask about most; cardiac liability kills programs late and expensively. |
| **Metabolic clearance** (microsomal, hepatocyte) | **Done 2026-12-03**, human microsomal, as a *classification*: 31% of the public values sit on the assay's lower limit, so a rate could not be reported honestly. Rat clearance comes almost free from the same file. | Governs dose and half-life. The other half of the DMPK picture that permeability started. |
| Plasma protein binding | Nothing. | Converts total to free concentration; needed to interpret everything else. |
| Blood-brain barrier | Nothing. | Only matters for CNS programs, but matters absolutely there. |
| Ames / mutagenicity | Alerts only, no model. | A regulatory gate. |

hERG and clearance were the two worth doing first and are **done**
([ADMET_PLAN.md](ADMET_PLAN.md)); plasma protein binding, blood-brain barrier and Ames are what
is left, plus CYP inhibition, which the roadmap already had next.

The important structural point: **none of these need a new modelling package.** Permeability
established the pattern — curate a licence-clean public set, fit through `chemsuite/qsar`, ship
a `.csqm` archive applied in numpy, no torch, no pickle, nothing downloaded at run time. Each
new endpoint is curated data plus a thin tool. The hard part of each is never the fit; it is
the data licence and the applicability domain.

---

## 3. Structure-based methods

The Protein Workbench has the viewer, editing, preparation, minimization, alignment and MSA,
docking's first pass, and pharmacophores H0–H3. Against Schrödinger, MOE and Flare:

- **Pocket detection and druggability** — on the roadmap (§7a), unbuilt. 38 files mention
  "pocket" but nothing *finds* one. This is the step logically *before* docking, and its absence
  means a user must already know where the site is.
- **PLIF across poses** — on the roadmap (§7a 2), unbuilt. Per-structure interactions exist
  (`macromolecule/chem/interactions.py`); the comparison matrix across a docking run or a
  compound series does not.
- **Torsion strain on conformers** — only CONFORGE mentions strain. A strain filter (the CSD
  torsion library, or Guba et al. 2016) is a cheap, high-value screen that catches physically
  implausible docked poses, and it would improve docking output without touching the docking.
- **MD and binding free energy** — on the roadmap (§7a 5–6) and apparently in flight:
  `chemsuite/macromolecule/simulate/dynamics.py`, `solvate.py`, `trajectory.py` and `docs/MD_PLAN.md` are
  uncommitted in the working tree as of this survey.
- **3D pharmacophore screening of the table** — the roadmap calls this "the next project" in
  [PHARMACOPHORE_PLAN.md](PHARMACOPHORE_PLAN.md).
- **Water / hydration-site analysis** — nothing, and my recommendation is to leave it out.
  This is WaterMap's territory; doing it credibly needs the MD stack plus a grid-inhomogeneous
  solvation theory implementation, and doing it badly is worse than not having it.
- **CoMSIA** — on the roadmap (§6 Tier 1), not started, and now much cheaper than when it was
  listed, since Superpose provides the alignment and `chemsuite/qsar` provides the fit.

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
2. ~~**hERG, then clearance.**~~ **Done 2026-12-03** ([ADMET_PLAN.md](ADMET_PLAN.md)), and the
   pattern is now cheap to repeat: each further endpoint is curated data plus a row in a table.
3. **Report export** (slides and PDF of compound cards). High visibility, no new science.
4. **ChEMBL and PubChem lookup**, after the approved database import.
5. **Pocket detection**, as the missing step before docking.
6. **Torsion strain**, as a cheap improvement to everything 3D.

One thing outranks all of them and is not a feature: **packaging and a pilot build** (phase 8
of [PLAN.md](PLAN.md), and §8's standing open question). Every item above is worth more once
somebody other than the author can install the app, and none of them reaches a user until then.
