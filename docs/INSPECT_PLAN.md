# Inspect: fix structural issues one by one, by group, or all at once (plan, 2026-12-01)

**Not being built (decided 2026-12-23).** Only phase I1's engine, `prepare/fixes.py`, was
written; nothing used it, and it was removed. It is in git at `d1b8c1c`.

## Context

**What Inspect does now:** Tools ▸ Inspect… runs the whole of Prepare as a dry run. It lists Issues and Choices. The only Issues you can act on are missing side chains and buildable gaps (a checkbox each), plus alternate locations and waters (a chooser). Apply then re-prepares the whole structure from the original in one step.

**What the user wants:** a report of every issue, each correctable on its own, in groups or all together, covering alternate locations, missing atoms and the rest.

**Decided with the user (2026-12-01):**
- Repair and chemistry are split.
  - **Issues** are structural defects. Each fix changes the structure at once and is its own undo step.
  - **Choices** (flips, His states, protonation, rotors, waters) stay in Inspect, reviewed as now: hold, Re-survey, then Apply runs Prepare. They are solved together because the hydrogen-bond network couples them.
- A **Leave as in the file** decision is kept with the protein, and a later plain Prepare honors it.
- This round adds four new checks:
  - alternate locations that are linked across residues;
  - zero-occupancy atoms;
  - nonstandard residues (MSE → MET);
  - three that flag only: clashes after building, cis peptides not before Pro, incomplete ligands.

**Scientific order of fixes.** Fixes always run in this order, and the issues are found again between kinds, whatever the user picked:

1. alternate locations and shared sites
2. zero occupancy
3. nonstandard residues
4. unknown residues
5. stubs
6. missing atoms
7. gaps
8. chain ends and caps
9. the flag-only checks, run last on the repaired model

## Design

### Engine (Qt-free): `chemsuite/apps/viewer/prepare/fixes.py` (new)

**Issue list.** `issues(s, library, cancel) -> list[Issue]` builds the list from:
- `inspect.inspect`;
- dry runs of `repair.shared_sites`, `remove_stubs`, `loops.gaps` with `repair.fill_single_gaps`, and `inspect.ends`;
- the new checks.

It does not add hydrogens or run the solve. It reuses `review.Issue` and its ids (`kind:label:atoms`, `review._issue_id`), extended with `actions: tuple[str, ...]` and `default: str`.

**Actions for each kind:**

| Kind | Actions (default first) | Engine |
|---|---|---|
| Alternate location, one group (linked residues) | keep the highest-occupancy letter / each other letter | `repair.one_location` with a new `only=` mask: only the group's atoms lose their letter, and only those whose letter was kept get occupancy 1. Today it resets occupancy for the **whole** structure (`repair.py:70`), which would erase every zero-occupancy atom before that check could see it. Prepare's own call keeps its current behavior. |
| Shared site (1EJG-style) | keep residue X / keep residue Y | `repair.shared_sites` with a new `only=` |
| Zero occupancy | keep (⚠) / delete | `edit.delete` |
| Nonstandard residue | convert to parent for MSE (keep by default for SEP, TPO and others: they are real biology) / keep | new `edit.rename_atoms` + `set_element` + `rename_residues` |
| Unknown residue | leave / delete | `edit.delete` |
| Backbone stub | remove / leave | `repair.remove_stubs` with a new `only=` |
| Missing side-chain atoms | build / leave | `repair.build_missing(only={r})` |
| Gap | build (lone residue or loop) / cap the ends / leave | `fill_single_gaps` or `loops.close_gaps` with every other gap skipped; capping uses a public `cap(s, r, kind)` made from `repair._cap` |
| Chain end cut short | cap / leave | `cap` |
| Break, link, disulfide, metal, clash, cis peptide, incomplete ligand | none (shown only) | — |

**Fix All safeguard.** A gap is ⚠ when it is a loop longer than 4 residues or within 8 Å of a ligand. A ⚠ gap defaults to **cap**, because a modelled loop in a site is a hypothesis.

**Applying fixes.** `fix(s, picks: Mapping[id, action], library, cancel) -> (Structure, list[Done])`:
- sorts the picks by `ORDER`;
- finds the issues again after each kind and matches picks by id;
- skips a pick whose issue has disappeared (for example, an alternate-location choice that removed the missing atoms);
- returns `Done(id, label, text, built_uids)` rows.

**New checks** (in `prepare/checks.py`):

- **Linked alternate locations.** Two alternate-location groups (`Structure.altloc_group`; ligands included) are linked when **mixing** their letters clashes or loses contact and matching letters do not: some heavy-atom pair between A-here and B-there is closer than 2.8 Å, or a hydrogen bond (≤ 3.3 Å) that A–A and B–B both have is lost. Many depositions assign letters per residue, so plain closeness under a shared letter, taken transitively, could chain much of a well-packed structure into one group.
  - The default letter is the highest mean occupancy across the whole group.
  - A member without that letter keeps its own default.
  - Before it ships, measure it on 3HTB and a few high-resolution multi-conformer entries fetched into `samples/inspect/`.
  - **Gate:** the largest group is at most 6 residues and no group spans more than 2% of the residues; and choosing by group adds no clash that choosing residue by residue would not. If the gate fails, it falls back to residue-by-residue choice, and the measurement is recorded.
- **Zero occupancy:** heavy atoms with `occupancy == 0`, one line per residue.
- **Nonstandard residues:** the parent comes from the CCD's `mon_nstd_parent_comp_id`. Read it in `templates.from_block` and store it on the template.
- **Clashes:** non-bonded heavy-atom pairs closer than 2.2 Å, ignoring different-letter alternate partners and 1–3 pairs (cKDTree).
- **Cis peptide:** |ω| < 30° where the next residue is not Pro.
- **Incomplete ligand:** heavy atoms of the CCD template, less its leaving atoms, absent from the residue.

**Performance.** `inspect.missing_atoms` calls `s.active()` for every residue. Compute the mask once and pass it in. `Library.get` can still fetch from the CCD over the network, so the issue list always runs in `ctx.run`, never on the GUI thread.

### Repair log: `workspace/repairs.py` (new)

`RepairLog(protein, done: tuple[Row, ...], left: frozenset[str], built: frozenset[int])`:
- **Leave keys** are `kind:residue label`, without the atom list, which changes when an alternate-location letter changes. A gap is keyed by its two flanking residue labels. Inside Prepare, each key is matched against that step's own issues after the earlier steps (`shared_sites`, `remove_stubs`) have run, so a key still matches when a gap's label shifts.
- saved as JSON under `repairs` in the protein workspace, as reports and reviews are;
- changed only through an undoable `PutRepairs(Op)`, on the pattern of `superpose.MoveRuns`, so undoing a fix also undoes its log line.

Each Fix is `session.edit(label, {protein: s}, extra_ops=[PutRepairs(...)])`.

**Leave is a step too.** Marking Leave is an undoable step made of the `PutRepairs` op alone.

**Prepare reads the log** (`prepare_dialog.prepare_protein`, `inspect_dialog.apply_review`):
- `pipeline.Decisions` gains `left: frozenset[str]`, the issue ids.
- `_repair` skips those items. `build_missing`, gap filling and capping (a new `skip=` on `cap_ends`) leave them alone.
- The report leads with "Repaired in Inspect: …" and "Left as in the file, by hand: …".
- `record_of` carries `log.built` into `carried_built`, so built atoms stay marked as modelled.
- An X-prep or X-min copy's report takes its source's Repaired and Left rows, so the provenance does not stop at the copy.

**Old documents.** A saved review's `skipped` ids turn into `left` entries on first open.

### Bridge: `tools/macromolecule/inspect_fixes.py` (new; `inspect_dialog.py` stays under 1,000 lines)

- `fix_issues(ctx, protein, picks)`:
  - runs `fixes.fix` on the included structure in `ctx.run`, because a loop can take seconds;
  - then applies `pipeline.with_parts_back` and makes one edit, labeled "Fix A/ARG 10: build missing atoms", "Fix 4 issues" or "Fix all issues in 1CRN".
- **No stale writes.** Fix and Fix All are disabled while a fix job runs (`set_busy`). `done` applies its result only if the protein's payload is still the one the job started from (an identity check). Otherwise it drops the result, says so on the status line and finds the issues again. A fix that lands cancels any Choices re-survey still running.
- **Fixes are refused on a prepared protein.** A protein with hydrogens, or a prepared or minimized copy (`DERIVED_FROM`), gets the `problem()` line "{X} is prepared already: inspect {source}". Building heavy atoms beside a hydrogenated protein, or editing a minimized one, would give a half-prepared model. Its issues are still listed.
- After any edit to the protein (a fix, its undo, or an edit elsewhere):
  - the Issues are found again in the background;
  - the Choices are surveyed again in the background (`inspect_protein`), and the Choices section is disabled until that finishes.

### UI: `apps/viewer/ui/inspector.py`, split into `ui/issue_list.py` (new)

- **Issues section:**
  - Lines are grouped by kind, in fix order.
  - An **Action** column has a combo box (a delegate, like `_StateDelegate`) set to the default action.
  - Lines left by hand are muted and show "Leave".
  - Footer: **Fix** (the selected lines; selecting a group header selects the whole group) and **Fix All**.
  - Right-click menu: Fix, Leave as in the File, and the action choices.
  - Clicking a line selects its residue and zooms to it, as now.
  - Every explanation goes in a tooltip (no helper text). ⚠ Only stays.
- **Choices section:** unchanged; **Re-survey**, **Apply** and **Reset** apply to it.

### Docs

- `docs/INSPECT_PLAN.md`: this plan.
- [ROADMAP_VIEWER.md](ROADMAP_VIEWER.md): the Preparation entry.
- `docs/USER_GUIDE.md` §Inspect, §Prepare (Leave is honored) and the Superpose note, each in the commit that changes the behavior.

## Phases (one commit each, targeted tests each time)

1. **I1, engine:**
   - `fixes.py` with actions and order;
   - `only=` on `shared_sites` and `remove_stubs`; `skip=` on `cap_ends`; a public `cap`;
   - `edit.rename_atoms`;
   - the faster `missing_atoms`.
   - Tests in `tests/apps/viewer/prepare/test_fixes.py`:
     - each action on 1CRN with atoms cut out;
     - lysozyme `_looped` (gap build, cap, leave);
     - 3HTB alternate locations;
     - 1EJG shared sites;
     - 5GNK pocket gaps;
     - "fix all" in a jumbled order matches fixing in `ORDER`.
2. **I2, repair log and Prepare honoring Leave:** `repairs.py`, `PutRepairs`, `Decisions.left`, report rows, carrying the built atoms. Tests: undo and redo of a fix restore the log; a plain Prepare after Leave keeps the gap and the uncapped end; Leave a gap whose end touches a stub that Prepare removes, then a plain Prepare: the gap is still left; old reviews migrate; a copy's report carries its source's rows.
3. **I3, UI and bridge:** issue list, Fix and Fix All, finding issues again, background re-survey of Choices. Tests in `test_inspect_ui.py` and `test_inspector.py`: one fix is one undo step; a group fix; Fix All; Leave survives save and reopen; Apply after fixes; an undo during a running fix leaves the undone state in place and drops the fix's result; Fix is refused on a prepared copy. User guide §Inspect rewritten.
4. **I4, new checks:**
   - linked alternate locations, with the `samples/` measurement written to `docs/inspect/i4-altlocs.md`;
   - zero occupancy;
   - MSE → MET, with a parent read from the CCD;
   - the three flag-only checks.

   Tests use fixtures built with `scripts/build_protein_fixtures.py`: an MSE entry, zero-occupancy atoms, a cis non-Pro peptide.

## Verification

- Each phase: the targeted run, `pytest -n 8 --dist loadfile -q -rfE --tb=short $(python scripts/select_tests.py HEAD)`, through the test-runner agent; `ruff check` and `ruff format` on the files touched; `tests/test_architecture.py` (line budgets, no new `getattr`).
- In the real app on 3HTB, 5GNK and a structure with MSE:
  - fix one line, a group, then all;
  - undo each step;
  - save, reopen;
  - Prepare;
  - screenshots of the panel before and after.
- This is a broad change to the Prepare pipeline. At the end: push `dev`, wait for its targeted CI run to pass, then merge to `main` and check the three-OS run once.
- Before I1: the earlier, still uncommitted viewer work (pocket surface, Select menu, report sticks and ghost) is committed on its own, leaving out the other session's pharmacophore files.
