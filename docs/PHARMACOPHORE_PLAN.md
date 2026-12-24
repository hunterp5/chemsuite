# 3D pharmacophores: in the pocket, portable, and queryable

Plan approved 2026-12-01. ROADMAP §7a 2 ("protein pharmacophores") and §6 Tier 2 ("3D
pharmacophore screen"), which `docs/SIMILARITY_PLAN.md` deferred. Phases are named H0 to H6
(H for hypothesis), which keeps them apart from Prepare's P phases and Alignment's A phases.
**The table and library screen, left out of H0–H6 as "the next project", was planned on
2026-12-23 and continues the same lettering as H7 to H11** ("The screen: a pharmacophore applied
to a table" below).

**Status (2026-12-08):** H0, H1 ([pharmacophore/h1-review.md](pharmacophore/h1-review.md)),
H2, H3 and **H4 done**: the Qt-free engine is in with 52 tests, a pharmacophore is kept with the
document, drawn in the pocket and listed in **Tools ▸ Pharmacophores**, **Tools ▸
Pharmacophore…** builds one from the ligand in the pocket, every feature is edited in the
panel (31 tests for H2, 28 more for H3), and it **travels as MOE `.ph4` or LigandScout `.pml`**
through the viewer's File menu (34 engine tests and 6 more in the bridge, H4 below).
**Gate 1 (self-match) passes at RMSD 0.000 Å** on five sample complexes and nine test ones, and
gate 4's own half is measured (34–184 conformers a second on one core). **Gates 2 and 3 are
still open**: they need CDPKit's matcher fed our hypothesis, and the ten DUD-E targets, neither
of which is written or fetched. **H5 (matching in the pocket) is next.**

**H2 as built, against the plan above:**
- The store's event is the collection's own `changed` (as `Alignments` has), not a
  `pharmacophoresChanged` on the workspace: the workspace keeps a `Pharmacophores` and counts
  its changes, so `workspace/session.py` was not touched at all.
- Hiding is kept with the document, per hypothesis and per feature, and is **not**
  `Feature.disabled`: a hidden feature is still matched.
- `look/pharmacophore.py` takes a `Shown` (id, hypothesis, hidden) rather than the store's
  `Kept`, so `look` does not import `workspace` (the layering is structure → chem/look →
  workspace → ui).
- Every vertex of the layer owns no atom (`NO_OWNER = -1`), so the view's hover cannot light a
  feature by the number it happens to have; the panel's selection lights features through the
  look's `SELECTED` flag instead.
- **No branch in `ui/tree.py`**: its children are parts that select atoms and carry include
  boxes, and a pharmacophore is neither. **Tools ▸ Pharmacophores** opens the panel, and the
  panel reopens with the document.
- `ui/panel.py` grew by 35 lines rather than one: the store, the redraw on its event, the
  disconnect on close and `light_pharmacophores`.
- Superpose moves a protein's pharmacophores with it (`MoveHypotheses` beside `MoveRuns`), in
  the same undoable step.

## Context

Nothing 3D exists today. The only pharmacophore code in the app is the Gobbi **2D** fingerprint
(`apps/table/descriptors/fingerprints.py`, a Similarity Search method) and RDKit's unexposed "color" features
inside `apps/table/superpose/shape.py`. The chemist cannot write down what a pocket wants.

What this project gives them: work a pharmacophore out **in the pocket** — features from a bound
ligand's real interactions, receptor-side features and exclusion volumes from the pocket itself,
every one editable by hand — keep it with the document, match ligands and docked poses against
it, and take it to MOE or Schrödinger.

**Decided with the user (2026-12-01):**
- **Viewer first, screen next.** This project is generation, editing, portability and in-pocket
  matching. The table- and library-wide screen (§6 Tier 2, a `pharm3d` method in Similarity
  Search beside shape and field) is the next project and is not built here.
- **chemsuite's own engine, CDPKit as the bar.** A Qt-free `chemsuite/apps/viewer/pharmacophore/` on numpy,
  scipy and numba, reusing `apps/viewer/ligands/interactions.Features` and RDKit for perception
  only. CDPKit (LGPL-2.1) is already a per-platform dependency for CONFORGE, but it has **no
  wheel on Windows 3.11 or 3.13, macOS Intel, or Linux arm**, so it is a benchmark comparator,
  never the engine. This is how the MSA aligner, the pKa model and the QSAR engine were decided.
- **Exports: MOE `.ph4` and LigandScout `.pml`**, read and write. Native storage is a versioned
  JSON document part.
- **No vendor file to check against** (the user has no licensed MOE, Phase or LigandScout export
  to hand). The writers are clean-room, from the published parsers' behavior; the user guide says
  in plain words that round trips are **not verified with MOE, Phase or LigandScout**.

**Goal:** the user can
- build a pharmacophore from a bound ligand's interactions, from a ligand alone, or from what
  they have selected in the pocket, with exclusion volumes from the receptor;
- see it drawn in the pocket, and edit every feature's type, tolerance, direction and weight;
- keep it with the document, and have it reopen exactly as saved;
- export it as `.ph4` or `.pml` and read either back;
- score a ligand, the current row's conformers, or a docking run's poses against it.

## What research found (2026-12-01)

### Interchange formats

No vendor publishes a specification for any pharmacophore format. Everything below was read from
third-party parsers and from Schrödinger's own read-only MOE converter.

| Format | State | Verdict |
|---|---|---|
| **MOE `.ph4`** | ASCII, `#`-section markers: `#moe:ph4que`, a `#pharmacophore` line, a scheme line, a `#feature` block (a record count, then (name, type) column pairs: `tt`/`t` string, `r` float, `i` int, `ix` hex; columns include `expr`, `x`, `y`, `z`, `r`), optional `#constraint` lines, `#volumesphere` with a count and `x y z r` rows, `#endpharmacophore`. | **Write and read it.** The only route into both MOE and Phase. |
| **LigandScout `.pml`** | XML, no public spec. Root `pharmacophore`; features are `point`, `vector` or `plane` elements with `name` of HBA, HBD, H, PI, NI, AR; a `position` child with `x3`, `y3`, `z3`, `tolerance`; vectors carry `origin`/`target` and `pointsToLigand`; aromatic rings a `normal`; exclusions are `volume` elements; other attributes `optional`, `disabled`, `weight`, `featureId`, `id`. | **Write and read a subset.** |
| **Phase `.phypo`, `_phypo.maegz`** | A Maestro CT whose property schema Schrödinger does not document. | **Do not write.** Reached through `.ph4` instead. |
| Pharmit/Pharmer JSON | Flat JSON: `points` with `name`, `x`, `y`, `z`, `radius`, `hasvec`, `svector`, `enabled`, `minsize`/`maxsize`; names Aromatic, HydrogenDonor, HydrogenAcceptor, Hydrophobic, PositiveIon, NegativeIon. Exclusion keys unconfirmed. | Later, not in this plan. |
| Catalyst `.chm`, PharmaGist, dummy atoms in PDB/MOL2/SD | Undocumented, or no convention found. | Skip. |

**Phase reads `.ph4`** through `phase_convert_MOE` (read-only, no writer). Its mapping is
Don→D, Acc→A, Cat→P, Ani→N, Hyd/HydA/Any→H, Aro/PiR→R, Don2/Acc2→projected D/A, PiN→R normal,
ML/ML2→dropped. Expressions may be `|`-joined labels; Pharmit emits one point per type, and so
do we.

**Round trips that have evidence:** chemsuite → `.ph4` → Phase (Phase documents the converter);
`.ph4` → Pharmit; `.pml` → Pharmit; `.pml` ↔ pmapper. **No evidence found** for MOE reading
`.pml`, or for Phase → MOE. None of it was tested in the vendors' software, and the user guide
must say so.

**Licence care:** Schrödinger's converter source is All Rights Reserved — its *behavior* is read,
no code copied. Pharmit's own licence is unsettled (its README says BSD-3 or GPL-2, GitHub
reports Apache-2.0), so it is a design reference, and its example files are used as fixtures only
if that is settled first. pmapper is BSD-3. LigandScout's own licence bars reverse engineering of
*the software*; the file format as documented by third parties is another matter, and we write
clean-room from those facts.

### Feature scheme

**Phase's six types** — A (acceptor), D (donor), H (hydrophobe), N (negative), P (positive),
R (aromatic ring) — plus exclusion spheres, and an optional direction (a vector, or a projected
point) on A, D and R. They map one-to-one onto MOE's Acc/Don/Hyd/Ani/Cat/Aro and LigandScout's
HBA/HBD/H/NI/PI/AR, which is what makes the exports faithful. Metal coordination is kept as a
seventh type internally and written as MOE `ML` / LigandScout metal.

Perception uses SMARTS adapted from RDKit's `BaseFeatures.fdef` (Gobbi & Poppinger definitions;
the file carries no licence header, but the RDKit repository is BSD-3 — it ships as
`pharmacophore/data/features.json` with RDKit's notice beside it, as `amber_charges.json` does
with PDB2PQR's). Charged groups are decided with chemsuite's own ionisation and pKa code rather
than static SMARTS where that applies.

A **receptor-based** hypothesis needs no new perception: `apps/viewer/ligands/interactions.py`
already finds hydrogen bonds, salt bridges, π-stacking, cation–π, hydrophobic contacts, halogen
bonds, metal contacts and water bridges on PLIP's geometry, with ring normals and donor/acceptor
directions in hand. A hypothesis is a map from each interaction kind to a feature type, placed on
the ligand side, plus exclusion spheres from the pocket's heavy atoms.

Apo-pocket methods (hot spots, GRID- or FTMap-like probes, PharmacoNet) were not verified and are
a separate project.

### Algorithms

- **Matching: G3PS** (Permann, Seidel & Langer, *Molecules* 2021, 26(23):7201, CC BY 4.0).
  Features encoded by type and neighbor distances; three-pair seeds; Kabsch refinement; up to
  three small translations to clear exclusion-volume clashes; **direction vectors checked after
  alignment, not during it**. On ten DUD-E targets its "Fast" setting (20 guesses) was about
  2.3× quicker than LigandScout's rigid matching with all features required, and about 25.8×
  quicker with two features omitted. This is the published design we follow, and the source of
  the speed figures H0 measures against.
- **Pharmer** (Koes & Camacho, *JCIM* 2011): a KDB-tree with Bloom fingerprints and triplet
  matching. The tree is for database-scale search; unnecessary for conformers of a few rows,
  and relevant only to the later screen.
- **Phase** (Dixon et al., *JCAMD* 2006, 20:647): the engine's paper. Its survival-score weights
  could **not** be verified from the abstract alone, so none are copied: the fit score is ours
  and is documented where it is defined.
- **Elucidation: PharmaGist** (Schneidman-Duhovny et al., *NAR* 2008): multiple flexible
  alignment against a pivot ligand, which finds subset pharmacophores. The model for H6.
- **RDKit `Chem.Pharm3D`** matches features against a distance-bounds matrix and can embed
  conformers that satisfy a pharmacophore, but it has no rigid alignment and no pose scoring, and
  it is plain Python loops. RDKit is used for perception only.
- **Validation:** ROC-AUC, EF1% and BEDROC on DUD-E and LIT-PCBA.

### Engines and data, with licences

| Thing | Licence | Use |
|---|---|---|
| CDPKit 1.3.0 | LGPL-2.1 | Benchmark comparator, in the bench script only. Wheels: Windows 3.10/3.12/3.14, macOS 26+ arm64, Linux x86-64 — never the engine. |
| Pharmit / Pharmer | Unsettled (README BSD-3 or GPL-2; GitHub Apache-2.0) | Design reference; a comparator only if the licence is settled. |
| pmapper | BSD-3 | `.pml` reference and a possible test oracle. |
| Pharao, PyPharao | None / NOASSERTION | Never used; papers only. |
| OpenPharmacophore | MIT, unmaintained since 2023 | Skip. |
| align-it, Open3DALIGN, Ancphore | Unverified | Papers only. |
| DUD-E | "Free to use", cite Mysinger 2012; no licence text | Fetched into `samples/pharmacophore/`, never committed or shipped. |
| LIT-PCBA | No licence stated | Same. |
| DEKOIS 2.0 | Site unreachable (TLS error) | Unverified; not used. |

**Not verified, and marked as such wherever it matters:** anything inside MOE, Phase or
LigandScout; Phase's survival score and LigandScout's fit score; MOE's pharmacophore schemes
(Unified, PCH); CDPKit's pharmacophore API names (its docs URL 404s — read from the installed
package instead); DEKOIS licensing; open standards (CML, QSAR-ML, IUPAC) for 3D pharmacophores;
the speed of RDKit's Pharm3D; apo-pocket methods; Pharmit's exclusion-sphere JSON keys.

## What is reused

| Need | Reuse |
|---|---|
| Donor/acceptor/charge/aromatic/hydrophobe/halogen/metal perception, protein **and** ligand | `apps/viewer/ligands/interactions.py`: `Features`, `features()`, `_points_at` (the lone-pair/H direction a projected point needs), `_ring_geometry` (centre and normal), `_heavy_neighbours`, `_Hydrogens` |
| The interactions a receptor-based hypothesis is built from | `interactions.find()`, `ligand_query()`, `NAMES`, `COLOURS`, the PLIP cut-offs |
| A ligand as an RDKit molecule with bond orders and `uid` back-mapping | `chem/ligands.to_mol()` |
| Rigid fit and RMSD | `superpose/kabsch.py` (`fit`, `best_fit`, `rmsd`); the numba kernel style of `apps/viewer/align/kernels.py` |
| Conformers | `chem/conformers/defaults.default_settings()` — never invent settings |
| Charged state at a pH | `chemsuite/chem/ionization` |
| State kept with the document | `apps/viewer/workspace/poses.py` beside `workspace.py`'s optional `capture()` keys, and `workspace/file.py::remap` |
| Drawing | `ui/view.py::set_mesh(..., transparent=True)` (the `blend` pass exists; no new shader), `look/mesh.py` (`join`, `look`, `dashes`), `ui/overlay.py` with `chem/molview/camera.Camera.project` for labels |
| Panel, menu, dialog | `ui/poses.py` (`ToolPanel`), `ui/menubar.py` command keys, `apps/viewer/commands/dock/dock_dialog.py` on `ui/widgets/dialogs/kit.py` |
| Per-item cancel | `core/jobs` `Cancelled(partial)` with `ctx.run(..., keep_partial=True)` |

## Phases (each one a commit on `dev`, usable on its own)

### H0: the benchmark and the licences, first (as P0 was for Prepare)
- This file, with the research above.
- `scripts/review/pharm_bench.py` and a `-m bench` test. Data under `samples/pharmacophore/`,
  fetched by the script, **never committed or shipped**.
- Data: the ten DUD-E targets of the G3PS paper (ACES, CDK2, DRD3, EGFR, FA10, GCR, PDE5A, PGH1,
  THRB, VGFR2) for enrichment, and PDB complexes with bound ligands for the self-match check.
- Comparator: CDPKit, which the dev install already has wherever it ships a wheel (this PC is
  Windows on 3.12). `CDPL.Pharm` is imported by `scripts/review/pharm_bench.py` and nothing else:
  a test in `tests/test_architecture.py` holds that the app never imports it, which is what keeps
  it a comparator rather than the engine. No extra environment to build.
- **The gates, written down before H1 and reported with their numbers:**
  1. **self-match:** a native ligand's own conformer matches its own receptor-derived hypothesis,
     RMSD ≈ 0;
  2. **agreement:** the hit set on a small library matches CDPKit's, and any difference is
     reported, not hidden;
  3. **enrichment:** ROC-AUC and EF1% on the ten targets beat the shape-only baseline
     (`apps/table/superpose/shape.py`) and come within a stated margin of CDPKit;
  4. **speed:** conformers matched per second per core, against G3PS's published ratios.
- The licence decisions go in DECISIONS.md.

### H1: the Qt-free engine, `chemsuite/chem/pharmacophore/`
(`chemsuite/apps/viewer/pharmacophore/` when it was built; it became shared chemistry in H7,
2026-12-23, when the table came to screen by it, and `receptor.py` and `annotate.py` — the parts
that read a protein structure — stayed behind.)
- `model.py`: `Feature` (type, centre, tolerance, optional direction and angle, weight,
  optional, disabled, provenance), `Exclusion` (centre, radius), `Hypothesis` (name, features,
  exclusions, how it was made, what it came from), versioned `to_json`/`from_json`.
- `data/features.json` and `perceive.py`: SMARTS perception for a ligand or a conformer, with
  charged groups from `chemsuite/chem/ionization` where a pH decides them.
- `receptor.py`: a hypothesis from a complex. Each interaction `find()` reports becomes a feature
  on the **ligand** side — hydrogen bond → D or A with its direction, salt bridge → P or N,
  π-stacking and cation–π → R with the ring normal, hydrophobic contact → H, halogen bond → XB
  (its own type: agreed with the user 2026-12-01, an eighth type beside ML, since a halogen bond
  is directional and is not a hydrophobe), metal contact → ML — plus exclusion spheres from the
  pocket's heavy atoms clear of the ligand (4.0 Å, measured in h0-review.md). Water bridges are
  off by default and offered.
- `match.py`: G3PS's design — type-bucketed triplet seeds, Kabsch refinement (numba), the
  tolerance-sphere check, the exclusion clash check (`cKDTree`), direction angles checked after
  alignment, and partial matching (match *n* of *m*, features marked optional). Returns the
  transform, the feature pairing and the fit score.
- `score.py`: the fit score (ours, documented where defined) and the enrichment metrics.
- Tests mirror the code (`tests/chem/pharmacophore/` since H7); the package joins the Qt-free list in
  `tests/test_import_boundaries.py`.

### H2: kept with the document, listed and drawn
- `apps/viewer/workspace/pharmacophores.py`: the store, saved as JSON under a new optional
  `"pharmacophores"` key of `MacromoleculeWorkspace.capture()`, with a `pharmacophoresChanged`
  event, `_changes += 1` on every change, hypotheses whose protein has gone dropped on the way
  out, and an entry in `workspace/file.py::remap` so session files remap ids.
  **`workspace/session.py` is at 994 of its 1,000-line budget: nothing new goes in it.**
- `apps/viewer/look/pharmacophore.py`, with an icosphere and a cone added to `look/mesh.py`:
  feature spheres (translucent, colored by type), direction cones and exclusion spheres, as one
  mesh.
- `apps/viewer/ui/pharmacophores.py`: a `ToolPanel` listing hypotheses and their features
  (type, label, tolerance, optional, weight), shown or hidden per hypothesis and per feature;
  the selected row lights up in 3D. Type labels ride the existing `QPainter` overlay.
- One `PHARMACOPHORE` command key in `ui/menubar.py`'s `_tools()`, a branch in `ui/tree.py`, and
  one `view.set_mesh(PHARM, …, transparent=True)` line in `ui/panel.py::_redraw`.
- Features are picked in the panel, not dragged in 3D: the view's pick points map to atoms only.
  Clicking a feature in 3D is a later nicety and is not in this plan.

### H2 as built
See the status at the top of this file: the store, the drawing and the panel are in, with the
differences from the bullets above listed there.

### H3: building and editing it in the pocket
**Tools ▸ Pharmacophore…** (`apps/viewer/commands/pharmacophore/pharmacophore_dialog.py` on the dialog kit,
with the engine calls in `pharmacophore.py` beside it, opened from `tool.py`'s `commands`):
- **From**: the focused ligand's interactions (receptor-based), the current row's 3D ligand, or
  the selection in the viewer. **Exclusion volumes** from the pocket, with a radius.
- Everything editable afterwards in the panel: type, tolerance, direction on or off, optional,
  weight, delete, rename; a feature added from whatever is selected in the viewer.

### H3 as built
- **From** is **Pocket · Ligand · Selection** rather than three different ligands: all three
  read the one ligand the viewer has in hand — the focused one, or the pose of the table's
  current row, which `session.focused_ligand()` gives either way — and differ in what is made
  of it. The current row's 3D ligand is therefore the Ligand source while its pose is shown,
  which is also the only frame it can honestly be built in.
- A ligand is in hand when it is focused, when the current row's pose is shown, **or when its
  own atoms are picked** and nothing is focused; atoms picked across two ligands say "Select
  atoms of one ligand".
- The dialog **follows the session** (`focusChanged`, `selectionChanged`, `proteinsChanged` and
  `ctx.watch_current`), which no other viewer dialog does, because `show_dialog` is not modal.
  The hooks come off in `done()`, not on `destroyed`: the window keeps a closed dialog alive
  (`WA_DeleteOnClose, False`).
- Exclusion volumes take a **radius** and a **reach** (`exclusion_radius`, `exclusion_near` on
  `receptor.from_complex`); both were module constants. Below `EXCLUSION_CLEAR` + a little
  there are no walls at all, so the reach is clamped there and at `interactions.NEAR` (7 Å),
  past which no partner was looked for.
- A direction is **switched off, not dropped**: `ANY_DIRECTION = 180.0` is **added** to the
  angle, making a cone that holds every direction, so the matcher asks nothing of it and the
  view draws no cone, while the vector *and the cone it had* stay. Adding rather than setting
  matters: `perceive` gives a hydroxyl's hydrogen `WIDE_ANGLE` (90°), not `ANGLE` (50°), and a
  3HTB pocket build does exactly that, so setting the angle to 180 and back would silently
  narrow it. `Feature.directed` (`angle < ANY_DIRECTION`) is the one thing that reads it — and
  **H4's `.ph4` and `.pml` writers must read `directed`, not `direction is not None`**, or a
  switched-off direction exports as a cone. Changing a type to one that carries no direction
  does drop it, which is why the user guide says so.
- Editing is a **`QStyledItemDelegate` on the first four columns** (the repo's one precedent is
  `ui/inspector.py`), with Optional and Direction as check boxes in their own columns, so
  "(optional)" and "▸" left the Type text. An edit replaces one feature through the store's new
  `set_feature`, so no index moves; only `remove_feature` moves them, and it brings `hidden`
  down with it. `remove_chosen` clears the tree's selection first, since a selection kept
  across the refill would name other features than the ones chosen.
- `Add Feature` is a menu of the eight types, enabled only while something is picked in the
  viewer and one pharmacophore is chosen; the bridge watches `selectionChanged` for it.
- `ui/panel.py` grew by one re-export line and `workspace/session.py` not at all.

### H4: portability — `.ph4` and `.pml`
- `apps/viewer/pharmacophore/formats/ph4.py` and `formats/pml.py`, each reading **and** writing, clean-room
  from the format facts above.
- Export and Import in the viewer's File menu. Our own reader is the acceptance test.
- The user guide states that MOE, Phase and LigandScout round trips are unverified.

### H4 as built (2026-12-08)

**The format facts were researched and written down first**, as H0 wrote down its gates:
[pharmacophore/h4-formats.md](pharmacophore/h4-formats.md) grades the evidence for every claim
(primary, second-hand, our inference, or seen only in Pharmit) and lists what is still a guess.
The plan's own table above was incomplete in ways that mattered, and that file says where.

Where it differs from the bullets above:

- **`chemsuite/chem/pharmacophore/formats/`** is a subpackage, not two loose modules: `ph4.py`,
  `pml.py` and an `__init__.py` that dispatches on the suffix, holds the file-dialog filters and
  writes LF-only through `chemsuite.chem.io.formats.atomic_write` (the viewer's own
  `protein_io.write_text` has no `newline=`, so it writes CRLF on Windows).
- **Export is `File ▸ Export Pharmacophore ▸ <name>`**, a submenu of what the document keeps,
  and `Import Pharmacophore…` beside it (the user's call, 2026-12-08). It needs neither the
  Pharmacophores panel open nor a selection.
- **No bridge and no new command key.** `apps/viewer/ui/pharmacophore_files.py` does the
  whole job: the viewer already holds the store and may import the Qt-free engine, so
  `apps/viewer/commands` is untouched and Import reuses the existing `PHARMACOPHORES` command to
  open the panel. It sits beside `save_structures`/`save_selection`, reports through
  `panel.status`, and takes an explicit *path* so a test skips the dialog.
- **An import lands on the protein in hand** (the focused ligand's, or the only one shown) with
  the file's own coordinates, and refuses with a sentence when there is none or the choice is
  ambiguous. The store, the save format and the drawing path are unchanged.
- **Each format drops a different type of ours**: `.ph4` has no halogen bond, `.pml` has no
  metal. A writer returns a note per thing it could not say, and the status line shows it.
- **A directed feature writes its direction the way each vendor's reader wants it**: a projected
  `Acc2`/`Don2`/`PiN` record right after its own in a `.ph4` (Phase attaches a projection to the
  record before it, and turns an `Aro` with no `PiN` into a hydrophobe), and a `vector` or a
  ring's `plane` in a `.pml`. **A switched-off direction writes none** — `Feature.directed`, the
  trap H3 wrote down for H4.
- **`matchsize` carries `Hypothesis.required`** into a `.ph4`; `.pml` carries `weight` and
  `optional`, which `.ph4` cannot. The cone's half-angle, the label and the origin survive
  neither.
- **The `.pml` is written with LigandScout's own `ElementContainer` nesting** (the user's call),
  not the bare `<pharmacophore>` root the third-party Python writers use; the reader takes
  either, and tolerates pmapper's `name="exclusion"` volume.
- **`scripts/review/pharm_bench.py formats`** writes each sample complex's hypothesis both ways,
  reads both back with our reader, and **reads the `.pml` back with CDPKit** — one independent
  parser, which is more than this plan expected to have. **Run 2026-12-08: CDPKit read every
  feature and every exclusion volume of all five files, per-type counts identical to ours**
  (the table is in [pharmacophore/h4-formats.md](pharmacophore/h4-formats.md) §4). It is not
  LigandScout, MOE or Phase, and the user guide does not pretend otherwise.

### Placing features by hand (2026-12-08)

Decided with the user (2026-12-08). **Tools ▸ Pharmacophores** opens the panel, not the
build dialog. The dialog moves to the panel's **Build…** button. Every ligand the viewer draws
shows **annotation points** (`apps/viewer/pharmacophore/annotate.py`, Qt-free; the bridge is
`apps/viewer/commands/pharmacophore/annotations.py`). Several ligands are annotated at once,
which is the groundwork for a consensus tool. Clicking a point adds its feature to the
chosen pharmacophore if that one is kept on the clicked ligand's protein; otherwise it starts a
new one there (`FROM_MANUAL`).

- **Types are shown by MOE's abbreviations**: Acc, Don, Hyd, Ani, Cat, Aro, Met, XB (`SHORT`),
  and Acc2, Don2, PiN, XB2 for projected ones (`SHORT_PROJECTED`).
- **A projected feature is a feature of its own** (`Feature.projected`, JSON version 2,
  written only when one is present). Its sphere is where the partner sits, `REACH` out
  (2.9 Å for a hydrogen bond, 3.0 Å for a halogen bond, 3.5 Å for a ring; our own numbers). It
  is `PROJECTED_SCALE` = 1.5 times as wide, the ratio of LigandScout's own vector ends. It keeps
  its direction, and the matcher asks nothing of it: a projected target is met only by a
  projected probe feature, which `match_molecule` adds through `perceive.projected`.
- **Projected only where the partner's place is known.** PDB ligands carry no hydrogens, so a
  one-neighbor atom's bisector is its bond axis, while a hydroxyl's partner sits about 70° off
  it. Free rotors (hydroxyl, thiol, ammonium, primary amine) get no projected point. A carbonyl,
  carboxylate or nitro oxygen and an sp2 NH₂ get two, at 120° from the bond in the substituent
  plane. The gate (`tests/apps/viewer/pharmacophore/test_annotate.py`, 80U in 5GNK) is that every protein
  hydrogen-bond partner of a projecting atom lies inside the feature's cone. The 80U hinge
  bond runs 31° off the bisector, so a partner is not *on* the point.
- **Met points only near a metal** (the user's call, 2026-12-08): perception puts ML on
  nearly every O and N, so an annotation point keeps a Met type only within
  `interactions.METAL_MAX` (2.8 Å) of a metal of a shown protein (`annotate.near_metals`).
- **Formats.** In `.ph4` a projected feature is a standalone `Acc2`/`Don2`/`PiN` record,
  written first, because Phase reads a projection right after a D, A or R record as that
  record's direction. How Phase treats one with no record before it is unverified. An orphan projection
  reads back as projected. In `.pml` it is written as the vector it was projected from, and
  reads back as that directed feature.

### H5: matching in the pocket
Score the focused ligand, the current row's conformers (`default_settings()`), or a docking run's
poses against a hypothesis: the fit score, which features matched, the aligned pose drawn in the
pocket, the results in the panel beside the run they scored. Per-item work keeps what finished on
cancel (`Cancelled(partial)`, `keep_partial=True`) and runs in `ctx.run`'s quick lane.

### H6: ligand-based elucidation (gated on H0)
A common-feature hypothesis from several actives already aligned in the pocket (several
proteins' ligands, or rows aligned by Superpose), PharmaGist-style: pivot alignment and a
common-feature consensus. It ships only if it clears H0's gates; otherwise the numbers are
reported and it is deferred.

**Not in H0–H6:** the table and library screen (H7–H11 below, planned 2026-12-23), apo-pocket
hot spots (their own research first), Phase `.phypo` and Catalyst `.chm` writers, Pharmit JSON,
dragging features in 3D.

## The screen: a pharmacophore applied to a table (H7–H11, planned 2026-12-23)

H0–H6 give a chemist a hypothesis in the pocket and nothing to do with it to a table of
compounds. The screen is that: **Chemistry ▸ Similarity ▸ Pharmacophore ▸ 3D Screen…**, the place
ROADMAP §6 Tier 2 has been holding for it beside Gobbi 2D. It also closes H0's **gates 2 and 3**,
which stayed open because both need exactly this screen (CDPKit's matcher on the same library, and
the ten DUD-E targets).

Decided with the user, 2026-12-23:

1. **The engine is shared, not bridged** (H7, done): the Qt-free matcher moves to
   `chemsuite/chem/pharmacophore`, which is what ROADMAP §7 S6 said to do "when the other app comes
   to use it". The table's workers match in their own processes; no viewer need be running.
2. **The hypothesis comes from a file or the open viewer**, and the one used is kept with the table
   document as an asset, so a saved document still says what it was screened against.
3. **Gates first, then the rows, then the file**, as H0, P0, Q0 and V0 did.
4. **The Browser drawing it beside a pose is its own phase** (H11), after the sphere and cone
   geometry is shared.

### H7: the engine becomes shared chemistry (done 2026-12-23)
`model.py`, `perceive.py`, `match.py`, `score.py`, `formats/` and `data/` move to
`chemsuite/chem/pharmacophore` with `scripts/move_modules.py`; `receptor.py` and `annotate.py`
stay in `apps/viewer/pharmacophore` because they read a `Structure`. Tests move with them to
`tests/chem/pharmacophore`, taking the complex fixtures from the viewer's own conftest rather than
copying them. No behavior changes.

### H8: the gates, measured and frozen
A `screen` step in `scripts/review/pharm_bench.py` and `pharmacophore/h7-review.md`:

- **gate 2 (H0's, open):** hit-set agreement with CDPKit, ≥ 90% of its hits on the same hypothesis
  and library, every difference listed by molecule;
- **gate 3 (H0's, open):** ROC-AUC, EF1% and BEDROC on the ten DUD-E targets, above the shape-only
  baseline on at least 7 of 10 and mean EF1% within 20% of CDPKit's;
- **gate 5 (new):** throughput — molecules a second on one core and on the pool, so the dialog can
  be honest about what a 10,000-row table costs;
- **gate 6 (new):** the library prefilter loses nothing. It is a per-type feature count from SMARTS
  alone, no coordinates (`perceive.counts`): a molecule is dropped only when it has fewer features
  of a required type than the hypothesis asks for, which is *necessary* for any match, so recall is
  1.0 by construction. The gate measures that on DUD-E and reports how much of a library it drops.

**What H8 changed, measured on CDK2** ([pharmacophore/h7-review.md](pharmacophore/h7-review.md)):
with the same query and the same conformers, ours hit nothing where CDPKit hit one, and the
matcher was not at fault. Our SMARTS call a ring hydrophobic only when every atom in it is carbon
or a halogen (RDKit's fdef); CDPKit and LigandScout sum atom hydrophobicity, so a pyrimidine
counts for them. CDPKit's CDK2 query has five hydrophobes of nine features, which ours could never
meet — and an imported vendor pharmacophore would have failed in the app the same way. **A
molecule being matched now offers a hydrophobe at the center of every aromatic ring that has none**
(`perceive.probe`, used by `match.match_molecule`; the user's call, 2026-12-23). A hypothesis
chemsuite builds is unchanged, so H1's gate 1 still holds; `perceive.counts` counts what `probe`
offers so the prefilter cannot drop what the matcher hits.

**What H8 measured, once the harness was right** (same review doc). Gates 5 and 6 are met: 49.7
compounds a second a core, and the prefilter dropped no hit on either target. **Gates 2 and 3 are
not met and stay open with a measured gap**: on a four-feature query (3 required) over 50
conformers, ours hit 100 compounds to CDPKit's 131 on CDK2 (22% shared) and 177 to 223 on THRB
(42% shared), and CDPKit enriches about twice as hard (ROC-AUC 0.597 and 0.679 against our 0.524
and 0.547). Ours is not returning noise — 13% of our hits are actives against a 9.1% base rate,
CDPKit's 22% — but it both misses matches and admits compounds CDPKit turns away. **That is the
next piece of engine work and it is not H9's**; the review names where to look.

**What measuring the gap then found (2026-12-23).** The review's own conclusion — that the gap was
the capped seed search and that `match.py` needed a real search over feature mappings — is
**wrong, and was disproved by enumerating that space whole**: it rescues 2 of the 102 CDK2
compounds CDPKit hits and we miss. The gap is the direction check, and one cause of it was a
defect: a donor's direction was the average of its N–H bonds, which for an NH₂ sits 56–59° off
**both** of them, past the 50° a donor's cone allows, so a primary amine or an amide could never
meet a directed donor even in its crystal pose. `perceive.probe` now offers **one donor a
hydrogen** (the matched side only, as the hydrophobe fix was; `perceive.counts` counts the same
way, so gate 6 holds). CDK2 goes to 110 hits, 14.5% actives and 29% agreement, THRB to 200, 13.0%
and 44% — better on both, and **gates 2 and 3 are still not met**. Two further changes were
measured and **reverted because CDK2 and THRB disagree in sign**: widening a cone by the probe's
own uncertainty, and reading the cone from the `.pml`'s geometry. The eight remaining DUD-E
targets are what would settle them.

Two faults in the benchmark had to be fixed before any of it meant anything, and one of them is
also a bug in the app: **a query carrying coincident same-type features cannot be matched by ours
at all** (CDPKit's interaction generator puts several directed donors on one atom), where CDPKit
matches it by ignoring the duplicates. Merging duplicates when a pharmacophore is read is open
work.

### H9: screening the table's rows (done 2026-12-23)
`apps/table/similarity/pharm3d.py` beside `shape3d.py` (a picklable chunk worker, `ordered_map`,
`Cancelled(partial)`), but with a hypothesis in place of references: a pharmacophore is not a
reference molecule and fusing over references means nothing for it, so `similarity/model.py` does
not change. Per row: `probe_of` (stored 3D conformers, or new ones from
`default_settings()`) → `match.best_conformer` → fit score, how many features matched, RMSD, and
the aligned pose when it is asked for, written as the superposed columns are
(`tools/shared/poses.py`). The hypothesis is kept as an asset of its own kind.
The viewer's kept pharmacophores reach the dialog through two new read-only `ViewerBridge` calls
beside `ligand_refs` (`pharmacophore_refs` and `pharmacophore`, the hypothesis as its own JSON),
answered by `apps/viewer/commands/viewer_pharmacophores.py` and read on the table's side by
`apps/table/tools/protein/pharmacophore_refs.py`, which `tests/test_architecture.py`'s
`SHARED_TOOL_MODULES` names beside `ligand_refs` because the viewer session is the protein tool's
document part (the user's call, 2026-12-23).

The dialog is `apps/table/tools/similarity/pharm3d.py`, **Chemistry ▸ Similarity ▸ Pharmacophore ▸
3D Screen…**: Input, a Pharmacophore section with `From the Viewer · A File`, Output (sort, select
at least, keep aligned poses) and a folded More Options (conformers, alignments tried). It is a
`ToolDialog` of its own and not a `SearchDialog`, which is built around references.

### H10: screening a library file (done 2026-12-23)
`apps/table/similarity/pharmscreen.py` on `similarity/screen.py`'s streaming shape, with H8's
counts prefilter in place of the ranking fingerprint: survivors alone are matched, and a heap keeps
the best.

**The two screens are differently shaped, and H10 found out why.** A similarity search has a cheap
way to *rank* a compound — a fingerprint — so it ranks the whole file, keeps the best `top_k`, and
runs the expensive methods on those alone, in two stages. A pharmacophore has no cheap ranking: the
fit score is the matcher's own answer and there is nothing below it. What it has is a cheap way to
*rule a compound out*, its feature counts. So the screen is **one pass**: each batch is filtered by
counts, the survivors are matched, and the heap keeps the best hits while the rest are dropped as
they go by. Keeping every survivor to match at the end would hold most of a catalog in memory,
since a property-matched library passes the counts 90% of the time (H8's gate 6).

`PharmHits` adds `considered` and `matched` to `Hits`, so a screen can say how many compounds the
counts let through and how many of those met the pharmacophore. The heap carries the screen's
columns as text beside the file's own and they are made numbers again when the table is built,
which is what lets a losing row be dropped with its data.

### H11: the Browser draws it (done 2026-12-23)
The pose column already names the asset, so the Browser needed only to read it and draw it.

**The plan's assumption was wrong, in a useful way: no module move was needed.** It said
`apps/viewer/look/pharmacophore.py`'s geometry had to be shared first, but the Browser does not
use the viewer's triangle meshes at all — it builds scenes from `chem/molview/geometry.py`
(spheres and cylinders), which is already shared and Qt-free. So the drawing is made again, in
`apps/table/browser/pharmacophore.py` (~60 lines), from the shared chemistry and the shared
`model.COLORS`; the colors are what make the two applications read as the same pharmacophore.

What it took:

- `chem/molview/geometry.py`: `sphere_part(centers, radii, rgb, alpha)` and `join_parts`, beside
  the `cylinder_part` that was already there for marks with no atoms. `Scene` gained a
  `translucent` count (and a `solid` property): **how many spheres at the end are see-through**.
  Only a run at the end counts — a view draws them in one blended pass after the solid ones, and
  reordering them would break picking's atom indices.
- `apps/table/browser/pharmacophore.py`: a feature is a see-through sphere as wide as its
  tolerance in its type's color, a directed one gets a thin stick along its direction, and an
  exclusion sphere is a small gray one. The part owns **no atom**, so measuring, Ctrl-click and
  the atom names under the pointer still see only the molecule.
- `apps/table/browser/renderer.py`: a second sphere pipeline with blending
  (`SrcAlpha`/`OneMinusSrcAlpha`, depth test on, depth **write** off), following
  `apps/viewer/ui/view.py`'s mesh blend mode. The scene's spheres are drawn as two slices of one
  instance buffer, bound at a byte offset, so no copy is made. The shared
  `RhiView.pipeline` writes alpha but never blended it, which is why the pass is needed at all.
- `tools/browser/tool.py`: `pharmacophore_finder`, beside `reference_finder` — the same shape,
  with the asset's kind deciding which of them answers.
- **One switch for both**: Show Reference now means "draw what the row was fitted to", the
  reference of a superposed row or the pharmacophore of a screened one. No new control.

12 tests, two of them on the GPU in a subprocess: one proves a feature sphere is **blended** over
the carbon behind it (checked against the predicted mix, and it fails with the blend turned off —
the sphere then comes out solid donor blue), and one drives the real panel end to end.

## Constraints to respect

- `apps/viewer/ui` never imports the table, `app.document` or a tool; only
  `apps/viewer/commands` knows both sides. The engine imports neither Qt nor `core.table`.
- No `getattr`/`hasattr` (the budget is full), no blind `except`, no `type: ignore`. Every new
  file under 1,000 lines; `workspace/session.py` (994) and `ui/panel.py` (732) must not grow.
- No new dependency: numpy, scipy, numba and RDKit are already in.
- American spelling in everything the user sees; dialogs on the kit with no helper text, extra
  settings in a folded "More Options", explanations in tooltips.
- `docs/USER_GUIDE.md` updated in the same commit as any phase that changes behavior; both
  roadmaps and `HANDOFF.md` updated as phases land.

## Verification

- Per phase, the targeted run CI would pick:
  `pytest -n 8 --dist loadfile -q -rfE --tb=short $(python scripts/select_tests.py main)`, through
  the `test-runner` agent when it is more than a few files. Always included:
  `tests/apps/viewer/pharmacophore`, `tests/apps/viewer`, `tests/apps/viewer/commands`,
  `tests/test_architecture.py`, `tests/test_import_boundaries.py`.
- `ruff check` and `ruff format` on the touched paths only.
- Formats: a round trip inside chemsuite, and a `.ph4` and `.pml` we wrote read back with every
  field intact.
- Engine: self-match RMSD ≈ 0 on a native complex; a feature added by hand changes the match as
  expected; an exclusion sphere rejects a pose that otherwise fits.
- Benchmark: `scripts/review/pharm_bench.py` (`hypothesis`, `selfmatch`, `speed`, `score`), with
  its numbers in `docs/pharmacophore/h0-review.md` and `h1-review.md`
  and shown to the user before any gate is called met.
- In the app: open `samples/5GNK.cif`, Prepare, focus the ligand, Tools ▸ Pharmacophore… from its
  interactions — spheres and direction cones draw in the pocket; edit a tolerance and a type;
  export `.ph4` and `.pml` and read both back; score the ligand and a docking run's poses; save,
  close and reopen the document, and the hypothesis comes back exactly as it was left.
- Broad or risky parts (`workspace.py`'s save path, `look/mesh.py`, `ui/panel.py`): one push to
  `dev` at the end, with its targeted run green before merging to `main`.
