# Annotate: a protein colored by its family's landmarks

Plan approved 2026-12-08. ROADMAP §7a, "Annotate". The phases are F0–F10 ("F" for family),
kept apart from Alignment's A, Pharmacophores' H, Prepare's P, Loops' L, MD's D and Uni-pKa's U.

**Status (2026-12-08):** F0 is measured in [families/f0-review.md](families/f0-review.md):
- the licences are researched;
- the benchmark is built (330 KLIFS kinases, 474/76/861 UniProt sequences);
- the PKA-only baseline is scored: 84.0% of pocket residues right on the test half, 98.4%
  membership recall.

The licence decisions and the gates there were approved on 2026-12-09 (CLAUDE.md "Decided").

**F1 (2026-12-09): done.** The engine passes every gate on the test half
([families/f1-review.md](families/f1-review.md)):
- membership 100%, with no negatives passing;
- 94.9% of pocket residues and 66.4% of structures right;
- anchors 97.8–99.3%.

Gates 2–3 were revised with the user before that score.

**F2 (2026-12-10): done.**
- The results are kept with the document (`workspace/regions.py`) and colored through
  `workspace/painting.py` and `WorkbenchSession.paint`.
- Structure ▸ Annotate (`tools/macromolecule/regions`) searches and colors every region
  found. The regions are listed in a folding section under the viewer's proteins list
  (`ui/regions.py`), not in a docked pane; since 2026-12-21 they are rows under their chain in
  the Structures list itself.
- Changes asked for by the user on 2026-12-10:
  - regions color carbons only;
  - the activation loop starts after the DFG (PKA 187–208), so the two show together;
  - a region with a nested one shown over it stays ticked.
- The USER_GUIDE section is written.

**F3 (2026-12-10): done.**
- Each kinase domain's row shows its Modi & Dunbrack conformation, worked out from the current
  coordinates (`families/conformation.py`).
- Every gate passes on the test half (`docs/families/f3-review.md`).

**F4 (2026-12-21): class A GPCRs, done; two gates just missed, accepted by the user**
([families/f4-review.md](families/f4-review.md)). H8 is left out, by the plan's rule. With it:
- a chain keeps domains of several families, each with its own numbering;
- where regions overlap, the smaller one's color shows;
- a region can be residues apart from each other (kind `site`).

**F5 and F6 (2026-12-21): nuclear receptors and proteases, done**
([families/f5-review.md](families/f5-review.md), [families/f6-review.md](families/f6-review.md)).
Every membership and active-site gate passes. Missed: the all-residues gate for the LBD (84.6%),
trypsin-like (94.2%) and papain-like (94.0%), and the LBD's charge clamp (90.5%); accepted by the user.

**F7 (2026-12-21): GPCR classes B1, B2 and C, done**
([families/f7-review.md](families/f7-review.md)). Class B is two families, since the secretin
receptors' motifs do not hold in the adhesion receptors. B1 passes every gate. Missed: B2's x.50
(96.97%), W6.53 (31/33) and all residues (94.2%); C's x.50 (96.8%) and all residues (93.2%); accepted.
Class C's Venus flytrap is F9.

**F8 (2026-12-21): GPCR class F, done** ([families/f8-review.md](families/f8-review.md)). Every gate
passes.

**F9 (2026-12-21): class C's Venus flytrap, done** ([families/f9-review.md](families/f9-review.md)).
Missed: 14 of 15 receptors found when held out (not GABA-B2), one of 22 related proteins passing
when held out (GUC2F), and all residues (85.4%, gate 95%); accepted by the user.

**F10 (2026-12-21): Ras-like small GTPases, done** ([families/f10-review.md](families/f10-review.md)).
Missed: members found, 63 of 64 on the test half (98.4%, gate 99%); accepted by the user.

## Context

When a chemist opens a kinase in the Protein Viewer, they want its landmarks shown without
looking anything up: the P-loop, the β3 Lys, the αC helix and its Glu, the gatekeeper, the
hinge, the catalytic loop (HRD), DFG, the activation loop, APE and αD. The viewer has nothing
like this today. KLIFS, DFG, αC, P-loop, Pfam, HMMER and SIFTS appear nowhere in the repo. The
nearest existing pieces are:
- the UniProt facts that come with an AlphaFold fetch (`structure/fetch.py`);
- the sequences and the aligner (`structure/sequence.py`, `macromolecule/align/`);
- the binding site by ligand distance (`look/scene.py binding_site`).

**Decided with the user (2026-12-08):**
- **Offline only.** chemsuite ships its own small reference data for each family, so the search
  works on any structure (an AlphaFold model, a mutant, an edited protein). Nothing is looked up
  online.
- **A docked panel** lists the regions found. Each region has a checkbox that shows its color;
  clicking a region selects its residues.
- **Conformation** (DFG-in/out, αC-in/out, the Modi & Dunbrack states) comes after the regions,
  in a phase of its own.
- **After kinases:** GPCRs, nuclear receptors and proteases, in that order.
- Legends, selection keywords and a sequence-window track are left for later, if asked.

**Naming.** The tool is **Annotate**, Structure ▸ Annotate (decided 2026-12-21; it was Family
Regions). In code it keeps its first name: package `macromolecule/families`, store
`FamilyRegions`, saved key `family_regions`. The Pharmacophores panel's Annotate button is a
different thing: it shows the ligands' annotation points.

**Coloring.** A region colors the ribbon only (decided 2026-12-21): `Display.ribbon`, a color per
residue beside the atoms' own. It colored the carbons before; `painting.lift` moves an older
document's.

**Goal:** the user opens any kinase structure (crystal, AlphaFold, a fragment of the domain),
runs Structure ▸ Annotate, and sees each landmark found, numbered and colorable. A missing
landmark is flagged, never guessed. The document reopens exactly as saved.

## Method

For each chain:
1. **Align.** The chain's full SEQRES (`chain_sequences(s)[k].letters`) is aligned against a
   **profile built from a small, diverse seed MSA** of the family. A single PKA reference would
   miss distant members, because identity across the kinome is only about 25–30%. The alignment
   is end-free, so a domain inside a 1,100-residue chain costs nothing at its ends.
2. **Decide membership.** A hit is a member when its E-value passes the threshold. The E-value
   comes from Gumbel parameters calibrated offline on a shuffled null and shipped with the data,
   so a run is deterministic.
3. **Locate the regions.** Each region is defined as columns of the seed MSA. The data also
   carries an explicit map from column to the reference numbering (PKA numbering for kinases).
   A region's residues are the chain positions aligned to its columns, mapped to residues by
   `chain.residue_at`.
4. **Flag what is missing.** A matched position with `residue_at == -1` is "not modeled". That
   flags a disordered activation loop, or a cut pocket such as the `egfr` fixture's, for free.

**Motifs and multiple domains:**
- **Motifs only inform.** The letters at the anchors (GxGxxG, K, E, HRD, DFG, APE) set the
  confidence and the ⚠ notes, but never reject a hit. HRN, DLG and ALE are real variants, and
  PKA itself has YRD.
- **Two domains per chain.** When a chain holds two domains (JAK's JH2 and JH1, a nuclear
  receptor's DBD and LBD), the first hit is masked and the chain is searched again.

**Numbering trap.** UniProt numbers from the initial Met, so its numbering is literature
numbering + 1 for PKA. The data states its numbering and offset explicitly, and a test checks
the anchor letters.

## What research has to settle (F0)

| Thing | Expected licence (unverified) | Intended use |
|---|---|---|
| Pfam seed alignments and HMMs | CC0 | Seed MSA and region columns, shipped as data |
| UniProt sequences | CC-BY-4.0 | Seed sequences, with credit, shipped |
| KLIFS (85 pocket residues; van Linden et al. 2014) | to check | Ground truth for measurement only, fetched into `samples/families/` |
| KinCore (Modi & Dunbrack) | to check | Conformation labels for measurement only |
| GPCRdb | to check | Generic numbering for measurement only (F4) |
| Region definitions | published literature (Knighton 1991, Kornev & Taylor, Modi & Dunbrack 2019, Ballesteros & Weinstein 1995) | Cited, implemented from the papers |

Nothing from KLIFS, KinCore or GPCRdb ships unless F0 finds that its licence allows it. The
decisions go in CLAUDE.md "Decided".

## What is reused

| Need | Reuse |
|---|---|
| Chain sequences and their residue map | `structure/sequence.py` `chain_sequences`, `ChainSequence.residue_at` |
| Profile against sequence alignment | `align/profile.py` `build`, `column_scores`, `gap_costs`; `align/kernels.py` `gotoh`; the recipe in `align/msa.py` `_merge`. The chain's end gaps must be zeroed by hand: `gap_costs` charges them at `TERMINAL = 0.5` |
| Matrices and loading data | `align/matrices.py` (`matrix().encode`, `Path(__file__).with_name("data")`, cached) |
| Store with the document | `workspace/md_restraints.py` (template), `workspace/workspace.py`, `workspace/file.py` `remap` |
| Stale-sequence check | `workspace/alignments.py` `resolve` |
| Docked panel | `macromolecule/ui/restraints.py`, `tools/macromolecule/md/restraints.py`, `tools/macromolecule/pharmacophore/pharmacophore.py` `open_pharmacophores` |

## Phases (each one a commit on `dev`, usable on its own)

### F0: the licences and the benchmark, first

- **Licences.** Research and record them (table above).
- **Benchmark.** `scripts/review/families_bench.py` (`fetch`, then `score --method`). Its data
  is fetched into `samples/families/`, never committed.
- **The gates**, written down before F1 in `docs/families/f0-review.md`: membership, residue
  correspondence with KLIFS's pocket, the anchors, and the time per chain.

### F1: the Qt-free kinase engine, `chemsuite/macromolecule/families/`

- **`model.py`:**
  - `RegionDef(key, title, kind, columns, rgb, motif)`
  - `Family(key, title, version, profile, ref_number, regions, gumbel, threshold)`
  - `Region(key, title, kind, rgb, residues, missing, found_motif, note)`
  - `DomainHit(family, ref_span, score, evalue, identity, regions, flags)`
  - `ChainHit(chain, label, letters, domains)`
- **`search.py`:** `families()` and
  `search(structure, which=None, *, cancel=None) -> list[ChainHit]`.
- **Data files:**
  - `data/kinase.json` with its licence/NOTICE file beside it, pinned by SHA-256.
  - It is built by `scripts/build_families.py`.
  - The `pyproject.toml` package-data gets `"chemsuite.macromolecule.families" = ["data/*"]`.
- **Docs:** `docs/ARCHITECTURE.md` gets a layout entry.
- **Review:** `docs/families/f1-review.md` reports each gate.

### F2: kept with the document, colored and listed

- **Store** `workspace/regions.py` `FamilyRegions`.
  - **What is stored:** the result is stored, never recomputed on load. Recomputing would change
    an old document whenever the shipped data changes. Each record holds:
    - the chain label and the chain letters;
    - the family key and data version;
    - the score and flags;
    - each region as CA uids (atom uids survive edits), plus its `missing` count.
  - **Stale records:** a record whose chain letters no longer match shows ⚠ "sequence changed".
  - **Wiring:** `MacromoleculeWorkspace` saves the store under `family_regions` (`__init__`,
    `_load`, `capture` with its "nothing to save" check, and `take` for replace and merge).
    `workspace/file.py` `remap` maps its protein ids.
- **Coloring:**
  - **A new session setter.** `WorkbenchSession.paint(protein, atoms, rgb_rows)` sets the
    colors and emits one event. It avoids the select–colour–restore trick in `conservation.py`.
  - **A generic helper,** `workspace/painting.py` (`show`, `hide`, `showing`), reusable by later
    families and features. It snapshots each atom's prior color by uid and restores it only
    where the region's color still shows. Nested regions come back right (hiding the αC Glu
    shows the αC helix again), and colors the user set later are left alone.
  - **Stored as custom colors.** Region paint is held in the display's existing custom colors,
    so it is saved and carried through edits with no change to `look/display.py`.
  - **Checkbox state** is read from `showing()` whenever the look changes, never stored. After
    Color ▸ By Element the boxes uncheck themselves.
- **Panel** `macromolecule/ui/regions.py` `RegionsPanel`, `tool_id = "protein-regions"`:
  - A tree: protein · chain ▸ domain ("Protein kinase · E-value · PKA numbering") ▸ region rows.
  - Each region row has a checkbox with a color swatch, the title, the range as runs
    ("G50–G55"), and a ⚠ note ("not modeled: 3", "DLG for DFG").
  - Click selects the region; double-click frames it.
  - Buttons: Search, Show All, Hide All. Tooltips only, no helper text.
- **Bridge** `tools/macromolecule/regions/regions.py`:
  - The search runs on demand as a QUICK job, so it never runs on load. A result is kept only
    if the display still holds the structure the job was given.
  - Wiring: a `REGIONS` key in `ui/menubar.py` `_tools`, re-exported from `ui/panel.py`, mapped
    in `tools/macromolecule/tool.py`, with a `Tool(...)` entry and a restore function.
- **USER_GUIDE:** an Annotate section in the same commit.

### F3: kinase conformation

`families/conformation.py` takes a `DomainHit` and returns `Conformation(dfg, ac_helix, label)`.
- It uses the geometry published by Modi & Dunbrack 2019, implemented from the paper with no
  code copied: the DFG Phe position and dihedrals, and the β3 Lys–αC Glu salt bridge.
- The state is shown on the domain row.
- The bench checks it against KinCore's labels.

### F4–F6: GPCRs, nuclear receptors, proteases

Each phase adds a data file and its gates to the bench. The engine and the panel stay as they
are, apart from family-specific region kinds.

| Phase | Family | Pfam profiles | Regions |
|---|---|---|---|
| F4 | GPCRs | 7tm_1 (class A); classes B and C in F7 | TM1–7, ICL/ECL loops, H8, DRY, CWxP, NPxxY. Ballesteros–Weinstein numbering (x.50 = the most conserved residue of each helix) is computed from the alignment |
| F5 | Nuclear receptors | PF00104 LBD, PF00105 DBD; often two domains per chain | H1–H12, AF-2/H12, the β-sheet, the ligand-binding pocket lining |
| F6 | Proteases | Trypsin PF00089, papain C1 PF00112, pepsin A1 PF00026 | Catalytic triad or dyad, oxyanion hole, S1–S4 subsites, in chymotrypsin, papain or pepsin numbering |

**Not in this plan:** a 3D legend, selection keywords (`region hinge`), a sequence-window
track, and online lookups.

## Constraints to respect

- `families` and `workspace` stay Qt-free (`tests/test_import_boundaries.py`).
- `macromolecule/ui` imports neither `app.document` nor a tool.
- No getattr/hasattr (the budget is full) and no new dependency.
- Files stay under 1,000 lines: `session.py` is at about 922, and `display.py` (938) is not
  touched.
- American spelling.
- USER_GUIDE, ROADMAP and HANDOFF are updated in the same commits.

## Verification

- **Engine tests,** `tests/macromolecule/families/test_search.py` and `test_model.py`:
  - On the `kinase` fixture (1ATP), chain E is a kinase with LYS 72, GLU 91, MET 120
    (the gatekeeper), D184–G186 and A206–E208. Chain I (PKI) is not a kinase.
  - The `thrombin`, `lysozyme` and `crambin` fixtures are not kinases.
  - On `egfr`, the gatekeeper is MET 790 and the regions it lacks are flagged as not modeled.
  - A chain with two kinase domains has both found.
  - The data's anchor letters, SHA-256 and licence file are checked.
- **Workspace tests,** `tests/macromolecule/workspace/test_regions.py` and `test_painting.py`,
  plus additions to `test_workspace.py` and `test_file.py`:
  - save and load round trip, and merge versus replace;
  - uids survive an edit elsewhere in the structure;
  - the stale-sequence case;
  - nested regions restore correctly, and a user's color is kept.
- **UI tests,** `tests/macromolecule/ui/test_regions.py` and
  `tests/tools/macromolecule/regions/test_regions_ui.py`, plus the TOOLS list in
  `tests/tools/macromolecule/test_protein_tool.py`.
- **How to run:**
  - The mirrored test files only, with `pytest -q -rfE --tb=short`.
  - `ruff check` and `ruff format` on the touched paths.
  - Because F2 touches document save and load, F2 ends with the selected set through the
    test-runner agent.
  - No CI run without asking.
- **By hand:**
  - Open 1ATP and an AlphaFold kinase model, run Structure ▸ Annotate and toggle the regions.
  - Save, reopen, and check that the colors and the panel are the same.
  - Take before and after screenshots.
