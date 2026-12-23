# chemsuite roadmap: the suite

Rewritten 2026-12-23. chemsuite is a suite of applications, so there is **one open list per
application**, and this page holds only what belongs to neither alone:

- **the table**: [ROADMAP_TABLE.md](ROADMAP_TABLE.md);
- **the Protein Viewer**: [ROADMAP_VIEWER.md](ROADMAP_VIEWER.md);
- **litextractor**: later, and nothing is decided.

What was built, measured and found is in [HISTORY.md](HISTORY.md), whose appendix is the roadmap as
it stood on 2026-12-23 — the record of a year's decisions, and where the section numbers the plans
and a few code comments cite (§6, §7.0b, §7a 5 and the rest) still resolve. What is in flight right
now, machine by machine, is in `HANDOFF.md`. The methods, data and licenses, with their reasons, are
in [DECISIONS.md](DECISIONS.md); the first design is [PLAN.md](PLAN.md).

---

## 1. Packaging and a pilot build — ahead of every feature

Phase 8 of [PLAN.md](PLAN.md), and the oldest unstarted thing in the project. **There is no build:**
no PyInstaller, Briefcase or Nuitka anywhere in the tree, and the only GitHub release is
`pka-weights-1`. A public GPL-3.0 repository of ~189,000 lines of Python and ~4,600 tests
(counted 2026-12-23) that only its author can run has no users, no bug reports from anyone else and
no reputation.

It was step 4 of the old order, meant to wait for the table's power tools; those have been done for
weeks, and it has been outranked by features for a year. Everything on both application roadmaps is
worth more once somebody else can install the app, and nothing on them blocks this.

What it covers: per-OS installers (PyInstaller one-folder, Inno Setup on Windows, `.app` + DMG on
macOS, AppImage on Linux), the size check (installer ≤ 200 MB, unpacked ≤ 550 MB on Windows), the
SBOM, the hashed lockfile and signing hooks, the policy-file documentation, an architecture document
for IT, and a release smoke test on each OS. Two programs ship now, not one: `chemsuite` and
`chemsuite-viewer`, each with its own command in `pyproject.toml`.

## 2. Suite structure

Reviewed 2026-12-23, agreed as the order of work. It spans both applications and the code they
share, so it sits here rather than on either list.

1. **Renames**: `table/document/tools.py` → `tool_api.py`, `table/document/workspace.py` →
   `open_document.py`, `viewer/chem` → `viewer/ligands`, and `viewer/commands/tool.py` split into
   `window.py`, `open_panes.py` and `structures.py`. Move modules with `scripts/move_modules.py`.
2. **`table/analysis` split** into `statistics`, `chemspace`, `reactions`, `structures` and
   `column_math`, with `fingerprints.py` to `descriptors`.

Later: group the 46 files of `viewer/ui`. The viewer's `density` ↔ `look` import cycle was the
first step and is done (2026-12-23), with a layer test for the viewer's engine beside it.

## 3. External validation

chemsuite's internal gates are real and kept honestly: pKa against PROPKA on PKAD-R, the MSA against
MAFFT L-INS-i, the frozen kinase gates, the conformer benchmark against published OMEGA and ConfGenX
numbers, gnina and Vina measured against each other on a real redock. But they live in
`docs/*-review.md` and in the test suite, where nobody outside can cite them.

Until the numbers are published somewhere citable, "as accurate as" cannot be claimed by us or
checked by a user. This needs no new science: it is the existing review documents turned into a
methods write-up with the benchmark sets named, the splits fixed and the comparator versions pinned.

## 4. Automation: no headless path, no scripting, no plugins

The applications can only be driven by a person clicking in a window. `pyproject.toml` declares only
`[project.gui-scripts]`, there is no `chemsuite/__main__.py`, and `argparse` appears nowhere in
`chemsuite/`. Three separate things, in increasing cost:

1. **A headless entry point** — `python -m chemsuite` running a tool over a file without a window,
   for a cluster, a nightly re-score or anyone's CI. The architecture is friendly to it already:
   everything but the Qt packages is Qt-free, so the science is reachable without Qt today; what is
   missing is a command surface over it. The table's macros are the natural shape for it, and a
   command line is listed in [MACRO_PLAN.md](MACRO_PLAN.md) as needing each tool's work separated
   from its dialog.
2. **Macros for the viewer.** The table records and replays since 2026-12-23; the viewer records
   nothing.
3. **A plugin API** — a third party adding a tool without forking. Nothing exists: each
   application's tool registry is a fixed list, and `core/suite.py` is a fixed manifest, both
   deliberately. This is what a community grows on, and the one item here with no partial answer in
   the tree.

This is the axis on which the free incumbents beat chemsuite most clearly: KNIME's whole advantage
over any GUI application is a workflow somebody else can re-run.

## 5. Open questions

- **When does packaging happen?** It is §1 here because every feature is worth more after it. The
  question is only whether anything on the application roadmaps goes ahead of it.
- **Branch protection on `main`** (changes only through a pull request with green CI): noted
  2026-11-10, deliberately still off. Revisit with the pilot build.
- **Which features does the team use most?** This decides how far up external data and the optional
  add-ons belong on the table's list.

## 6. What is already defensible

Worth writing down beside the gaps, because it is what all of the above is in service of: **no free
tool combines a medicinal-chemistry data table and a protein workbench in one installable GPL-3.0
desktop application with its own models applied in numpy.** The free tools each hold a different
part of that ground — a table and plots, or structures and rendering, or workflows — and the
vendors' free offerings come with license terms of their own.

Which tool holds which part, and on what terms, is **not** written down here because it was not
verified: an unverified license claim in a durable document is worse than none. The claim worth
defending is the combination, and it costs nothing to defend — once it ships.
