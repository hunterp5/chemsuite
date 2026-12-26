# The semi-empirical layer: GFN2-xTB, ligand strain first (X0 to X4 built, X5 closed)

**The six gates in [qm/x0-review.md](qm/x0-review.md) are measured and frozen** (the user,
2026-12-24), as every phase of this size has worked (dose E0, density V0, families F0, dock G0,
gbsa G0). **X1 is built and measured** ([qm/x1-review.md](qm/x1-review.md)): a chemist can measure
the strain of every pose a run produced. **X2 is built**: the table measures a column of 3D
structures the same way, and the layer is shared code (`chemsuite/chem/qm/`) now that both
applications use it. **X3 is built**: an ensemble can be ranked by GFN2 instead of by MMFF94,
and a pose measured against the global minimum that finds. **X4a is built and measured**
([qm/x4-review.md](qm/x4-review.md)): a bond's relaxed scan can be walked with GFN2 instead of
MMFF94, and **X4b is built**: **Scan with GFN2** on a picked bond in both torsion panes, drawn
over the force field's own curve, and **X4c** scans it in ALPB water as well. **X5a-0 is
built**: `chem/qm/tautomers.py` ranks a molecule's tautomers by GFN2 in water, with nothing a
chemist can click. Owed by hand and holding nothing up: the PC's half
of gate 4 and of X4a's scan, and a clean timing for X3 ([qm/x2-review.md](qm/x2-review.md),
[qm/x3-review.md](qm/x3-review.md)). **X5a is measured**
([qm/x5-review.md](qm/x5-review.md)): RDKit's canonical tautomer beats it, so there is no tautomer
column, and X5b was closed with it: nothing of the layer is left to build.

[ROADMAP_VIEWER.md](ROADMAP_VIEWER.md) ends on "A question worth answering": chemsuite has no QM or
semi-empirical layer at all — no single-point energy, no optimization, no xtb, nothing a chemist can
run on a ligand. Every energy in the app today is MMFF94 or UFF: `chem/torsions/energy.py` scans a
bond with MMFF94 (UFF where MMFF has no parameters), and `chem/conformers/energies.py` carries
force-field energies, ΔE and Boltzmann populations through an ensemble. Nothing answers the question
a chemist asks of every pose the Dock dialog returns: **is this geometry physically reasonable, or
has the ligand been bent into the site?**

This plan is deliberately narrow. A full QM stack is somebody else's project; what is being built is
**a semi-empirical layer**: no DFT, no basis sets, no Gaussian, no GAMESS. pyscf stays what
[MD_PLAN.md](MD_PLAN.md) D6 makes it — a build-time script in WSL for force constants, never in the
app.

## Decided with the user before any code (2026-12-23)

- **The engine is the `xtb` binary**, GFN2-xTB with GFN-FF available, run as an external program
  over files — exactly the pattern `apps/viewer/dock/gnina.py` and `vina.py` already use. tblite as
  a library and MOPAC/PM7 were both considered and are out: tblite has no optimizer front end, and
  PM7 is weaker on the non-covalent interactions and conformer ranking that medicinal chemistry
  depends on.
- **Nothing of xtb ships.** It is downloaded on request from a release of chemsuite's own, pinned by
  SHA-256, or pointed at in Settings ▸ External — the pattern the extractor's recognition weights
  and the pKa model already use. Not bundled: it would add tens of MB per platform against
  [ROADMAP.md](ROADMAP.md) §1's installer size check, and upstream publishes **no macOS binary at
  all**, so a bundle would mean building one ourselves for the machine this is most often developed
  on.
- **Ligand strain is the first thing it computes**, in both applications. Not torsion profiles, not
  tautomers, not a bare Energy/Optimize tool — a chemist has little reason to open the last of
  those, and strain answers a question nothing else in the app answers.
- **It refuses rather than guesses.** A molecule with no conformer, with implicit hydrogens, with an
  element GFN has no parameters for, or with unpaired electrons is turned down **by name** before a
  process starts; so is a run that did not converge, and so is an "optimization" that ended above
  where it began. Charge and unpaired electrons are the molecule's own, never a default.
- **It lived in `apps/viewer/qm/` until X2** (the user's call, 2026-12-23), and X2 moved it to
  `chemsuite/chem/qm/` with `scripts/move_modules.py`, as planned. It was written as shared code
  and read nothing of the viewer from the start, but `tests/test_import_boundaries.py` holds that
  shared code has two applications using it, and X0 shipped no application surface at all; the
  table's column is its second user. The alternative — exempting it in the layer test — was
  declined: the exemption would have outlived its reason.

## The strain definition

    strain = E(the pose, as it stands) − E(the pose relaxed to its nearest local minimum)

Both energies are GFN2 on the same molecule with the same settings, so everything constant about the
molecule cancels and what is left is the cost of its **geometry**. In kcal/mol, never negative.

**The pose settles first, with its heavy atoms restrained** (X1, measured): at 0.1 Eh/Bohr² its
hydrogens and bond lengths relax into what GFN2 would have made of them while its shape is held —
every ligand measured stayed within 0.15 Å of where the chemist put it. Without that, a docked pose
reads 60 kcal/mol, which is a charge for the hydrogens meeko placed and not a strain. Fixing the
heavy atoms outright was tried and is worse: xtb does not converge on two poses in five. The number
is therefore **calibrated rather than absolute** — a deposited crystal pose reads about 7 kcal/mol
and a Vina pose about 12 — and the user guide says so.

**Local, deliberately.** The other thing people call ligand strain is measured against the global
minimum of a conformer search, and it answers a different question. A global number mixes two things
worth separating — how bad this geometry is, and whether a better conformer exists elsewhere — and
it moves when the conformer generator changes, which makes it partly a property of the search rather
than of the pose. The local number needs no search, cannot be moved by one, and answers what is
actually being asked. Global strain against `chem/conformers`' ensemble is X3: a second, separately
labeled column, never folded into this one.

**No solvent and no entropy in the first number**, which is why it is a strain *energy* and is
labeled as one — the same care [GBSA_PLAN.md](GBSA_PLAN.md) takes in calling its number ΔE rather
than ΔG. A pose and its relaxed form are so nearly the same molecule that a continuum solvent mostly
cancels between them; whether it cancels well enough to leave out is gate 1's business.

## What X0 has built

`chemsuite/chem/qm/`, Qt-free, importing nothing above it:

| Module | What it holds |
|---|---|
| `errors.py` | `QmError`, and `NotInstalled` as its own class so a caller can offer to fetch xtb |
| `elements.py` | GFN's coverage (Z ≤ 86), and naming what falls outside it |
| `molecule.py` | RDKit mol → XYZ, charge and unpaired electrons from the molecule, geometry read back onto a copy |
| `program.py` | Where xtb is and the environment it needs |
| `run.py` | One calculation: single point or optimization, in a folder of its own, with the atoms X1 holds still (`Constraints`, `--input`) |
| `strain.py` | The strain definition above |
| `install.py` | The pinned download and the unpacking |
| `config.py` | Which xtb to run: Settings ▸ External, then the downloaded copy, then `PATH` (X1) |
| `batch.py` | A column of structures at once, and the `StrainSettings` both applications ask with (X2) |
| `ensemble.py` | An ensemble ranked by GFN2, the global minimum that gives, and global strain (X3) |
| `intact.py` | Whether the molecule xtb handed back is the molecule it was given (X4c) |
| `tautomers.py` | Which tautomer a compound is in, by GFN2 in ALPB water, and the column of them (X5a) |

`chem/torsions/` holds the relaxed scan, since that is where the MMFF94 one already was: `gfn2.py`
walks the circle with GFN2 (X4a) and `walk.py` is the bookkeeping both methods share, so one
profile is read at the same angles whichever drew it.

Four details that are not obvious and are the reason the driver is its own code rather than a
`subprocess.run` call:

- **The geometry goes in as XYZ, not a molfile.** A tight-binding method reads nothing from bond
  orders — it builds its Hamiltonian from the elements and where they are — so XYZ carries
  everything GFN2 uses and none of what it would ignore. A ligand whose bond orders were guessed is
  therefore not penalized for the guess.
- **Every run gets a temporary folder of its own.** xtb writes `xtbopt.xyz`, `xtbrestart`,
  `charges`, `wbo`, `xtbtopo.mol` and `.xtboptok` into the working directory whether they were asked
  for or not, and two calculations sharing a folder read each other's `xtbrestart` and answer
  differently for it. `--norestart` is passed as well. This is what makes gate 4 possible.
- **A constraint xtb would not hold is a refusal, not a warning.** Given a constraint list it
  cannot read, xtb *warns* (`-1- userdata_fix: something is wrong in the fixing list`) and then
  optimizes with nothing held at all — exit code 0, a geometry written, and a number nobody asked
  for. chemsuite refuses that run; without it every strain in the app would be one typo away from
  being quietly wrong (X1, measured on 6.7.1).
- **Two environment variables xtb cannot work out for itself.** `XTBPATH` is where it finds its
  parameter files, which a copy in chemsuite's cache has nowhere xtb would look; `OMP_NUM_THREADS`
  caps the threads, because left alone xtb takes every core — wrong twice over, since chemsuite runs
  molecules in parallel itself and a thread count that varies by machine is a number that varies by
  machine.

**`install.ARCHIVES` pins only builds that were run.** The `qm-xtb-1` release (2026-12-26) has
macOS's two; `scripts/build_xtb_release.py` builds them from conda-forge's packages. Windows' and
Linux's `sha256` is still `""`, and `archive()` refuses there with a message telling the chemist to
install xtb themselves, so an unpinned download cannot happen.

## What X0 measured, and what it still owes

All six gates are in [qm/x0-review.md](qm/x0-review.md) with their numbers. In short: chemsuite's
GFN2 minimum lands on the published one to **0.00 kcal/mol and 0.001 Å**; a strain is **1.6 s** for
a median drug-sized ligand at one thread; every awkward molecule is refused by name; the same input
gives a **bit-identical** number twice; charge and spin are derived correctly on all ten charged
ligands; and GFN-FF correlates at 0.94 but disagrees by 4.5 kcal/mol, so it is not offered as a
strain method.

**The current xtb release cannot do this at all.** xtb 6.8.0's conda-forge macOS build fails every
drug-sized optimization inside a second (in the SCF or the optimizer's own step; the cause was not found) while
6.7.1 does all of them; single points are fine on both. `install.VERSION` already reads `6.7.1`,
and the pin is not to be moved to a newer release without running the benchmark again.

Still owed: **the PC's half of gate 4** (the same 50 ligands, compared across machines), and
Windows' and Linux's archives in the `qm-xtb-1` release, once each has been run.

Benchmark set: **LigBoundConf 2.0** (the set the StrainRelief paper used), fetched into git-ignored
`samples/qm/`, never committed. Its Hugging Face card states **Apache-2.0**, which is the first
benchmark set this project has been able to use without treating it as DUD-E and LIT-PCBA are; the
original LigBoundConf it derives from (Tong & Zhao, *JCIM* 2021, DOI 10.1021/acs.jcim.0c01197)
states no license that was found, so nothing of either is committed or shipped all the same.

**It carries no published strain to compare against**, which the first draft of this plan assumed
it did: the SD files hold no tags and not even a molecule name, and the paper's own strain is a
*global* one at `ωB97M-D3(BJ)/def2-TZVPPD`, which is X3's question and not this layer's. What it
does carry is better for gate 1 — the same ligands as deposited and after **a published GFN2-xTB
relaxation** at `crude` — so gate 1 compares chemsuite's own GFN2 minimum against a published GFN2
minimum of the same structure, energy and geometry both. The three files are paired by canonical
SMILES, there being no name, no tag and no shared record count to pair by, and **the two reference
files are swapped against their names**: the review says which is which and how that was found.

### The gates X0 proposes

| # | Gate | Why it is here |
|---|---|---|
| 1 | chemsuite's GFN2 minimum agrees with the published GFN2 minimum of the same structure, within a stated tolerance | The only external check available |
| 2 | Seconds per ligand at default settings, and the drug-size ceiling | Decides whether this can be a per-row column at all |
| 3 | A molecule xtb cannot do — element past Rn, open shell, no convergence — **refuses rather than reports a number** | The rule everywhere else: density V4, pharmacophore, dose |
| 4 | The same input gives the same number twice, on both machines | xtb is threaded, and the threads are pinned for this reason |
| 5 | Charge and unpaired electrons taken from the molecule match what a chemist would set, on a charged-ligand subset | A silent charge error is the classic way this kind of feature lies |
| 6 | GFN-FF against GFN2 on the same set | Settles whether a cheap pre-relaxation tier is worth offering |

Gate 2 is a measurement rather than a target, since the engine is xtb and already exists. Gates 3
and 5 are already held by `tests/chem/qm/`, against a stand-in xtb; the review measures them
against the real binary.

## The phases

1. **X1 — strain on the viewer's poses: built**, and measured in
   [qm/x1-review.md](qm/x1-review.md). **Simulation ▸ Ligand Strain…** measures a run's poses and
   the Poses pane shows a Strain column beside the affinity; strain is not a score and does not
   re-rank. xtb's `ExternalTool` entry and the viewer's `external` tuple arrived together, as
   `tests/core/test_suite.py` requires, with Download… beside the path and a warning on the build
   the review found broken (6.8.0 on macOS) — the run still goes ahead.
2. **X2 — a strain column in the table: built.** **Chemistry ▸ 3D ▸ Ligand Strain…** measures a
   column of 3D structures per row, with `keep_partial=True` so cancelling keeps the finished
   rows, as every per-row tool does. Two things were decided with the user (2026-12-24) that the
   viewer never had to answer, because a docked pose always arrives with meeko's hydrogens and as
   one geometry:
   - **A row with no explicit hydrogens gets them, and the count is said.** `molecule.prepared`
     refuses a molecule with implicit hydrogens by name, which is right for a pose and would empty
     the whole column for an SD file of crystal poses. They are placed on the geometry and the
     restrained step settles them, which is the step X1 measured as the one that absorbs hydrogen
     placement. Never silent: a strain measured on hydrogens chemsuite placed is a slightly
     different claim from one measured as deposited.
   - **The first conformer only**, at 1.6 s a strain: for a generated column the lowest-energy
     geometry, for a pose column the pose. Torsion Strain can afford a First/Least-Strained choice
     at a millisecond a conformer; this cannot.
   The package moved to `chem/qm/` in this phase, and xtb's row on the External page moved with
   it to `chemsuite/ui/shell/settings_xtb.py`, so one path, one download and one cache folder
   serve both applications.
3. **X3 — GFN2 conformer re-ranking and global strain: built.** **Chemistry ▸ 3D ▸ Rank
   Conformers (GFN2)…** relaxes each conformer to its own GFN2 minimum and orders the ensemble
   by that energy, rewriting each conformer's ΔE, population and method label through
   `chem/conformers/energies.annotate` — so the Browser's conformer list and its tooltips
   followed with no change at all. Decided with the user (2026-12-24):
   - **The global minimum is the lowest of the conformers' own GFN2 minima**, each found by a
     free relaxation. Scoring the force field's geometries with GFN2 single points is a third
     of the cost and was declined: it charges the number for where MMFF94 put the hydrogens,
     which X1 measured as worth tens of kcal/mol. Reusing MMFF94's own minimum was declined
     for taking the two halves of one number from two methods.
   - **Its own tool, not another checkbox on Ligand Strain**: it rewrites a structure column,
     which Ligand Strain never does. **One dialog, two columns** — the ensemble to rank and,
     optionally, the poses to measure — so one pass of xtb does both.
   - **An energy window, not a count**, bounds the cost. Since 2026-12-26 it is on energies the
     force field has **relaxed on a copy**, because the ones CONFORGE writes are mostly clashes
     ([qm/x3-review.md](qm/x3-review.md)); how many it keeps is then not known beforehand, so the
     button states the most it can be.
   - **The ranked column holds the relaxed geometries** by default (*As Generated* beside it),
     so each energy belongs to the geometry it is reported for, and **holds only the
     conformers that were ranked**: carrying the rest would put MMFF94 ΔE and GFN2 ΔE in one
     list with no way to tell which is which. Nothing is lost by it — the default output is a
     new column, so the generator's own ensemble stays in the table.

   Global strain is **local plus the gap** between the geometry's own minimum and the best
   one, computed from numbers `batch` already carries (`StrainResults.relaxed`, added here) so
   a pose is never relaxed twice. It is **not** written for the ranked ensemble itself, whose
   first conformer is the global minimum by construction. **The viewer gets no global strain
   in X3**: a docked pose has no ensemble there, and generating one is its own decision.
4. **X4 — GFN2 torsion profiles**, a choice beside MMFF94: **built**. Split in two, because the
   plan held that a relaxed scan "needs a measured cost before it is offered":
   - **X4a — the scan, measured: built** ([qm/x4-review.md](qm/x4-review.md)).
     `chem/torsions/gfn2.py` answers the same question `chem/torsions/energy.py` does, into the
     same `Profile`, read on the same circle (`chem/torsions/walk.py`, the bookkeeping the two
     now share), with GFN2 in place of MMFF94. `run.Constraints` gained the `Dihedral` it holds
     a torsion with. **Nothing a chemist can click ships in X4a.**

     **All six gates are measured** over 30 LigBoundConf ligands, a bond each: every point
     held within **0.81°** of the angle asked for against a 5° tolerance; **24 s a bond** at
     the median, 121 s at the ninetieth and 222 s at the worst, about 19 times MMFF94's; the
     same scan twice **bit-identical** on all 30; nothing refused. And the two methods
     **disagree**, which is what makes the choice worth offering — the profiles sit 3.8
     kcal/mol apart at the median, barriers correlate at 0.57, and GFN2 puts the lowest point
     more than 30° from MMFF94's **on 14 of the 30 bonds**. Both sweeps of the circle stay
     (one way is wrong by 8.9 kcal/mol where it is wrong); the single start stays too, at the
     known cost that on 4 bonds in 30 a second start finds 1 to 5.1 kcal/mol it missed.

     Two things were measured before any of it was designed, and both set the design:
     - **xtb's own `$scan` block does nothing, silently.** On 6.7.1 it writes a frame per step
       and every frame is the geometry it started from at the energy it started at — the bias
       energy climbs while the unbiased energy never moves — and it exits 0 with no warning. A
       caller trusting it would show a chemist a dead-flat profile and call it a measurement. It
       is not used: chemsuite walks the circle itself, one constrained `run.optimize` an angle,
       which also makes the walk's shape its own to choose.
     - **The dihedral constraint is a harmonic bias, not a restraint**, so the optimizer can
       settle short of the angle asked for and report the energy of wherever it stopped. The
       force constant is **2.0 Eh/rad²** rather than xtb's 0.5 (0.6° of drift against 2.5°, at
       no cost in time), and **every point is checked against the angle it was asked for** and
       the profile refused by name past 5°. Same decision as `run._check`'s, which was confirmed
       while measuring this to cover a dihedral list as well as an atom list.
   - **X4b — the method choice in both torsion panes**, decided with the user 2026-12-24:
     MMFF94 stays the default and stays automatic at 1–2 s, GFN2 is picked deliberately and
     scanned on demand. Built on X4a's numbers, not before them. Two more things were decided
     **X4b is built.** Decided with the user on 2026-12-25, once X4a's cost was in hand:
     - **A flat button per bond, not a method setting.** "Scan with GFN2" sits on the pane's
       top line through the `_offer` helper the two panes already use for Fix Bad Torsions and
       Reset Angle — shown only while a bond is picked that has no GFN2 curve yet, hidden where
       xtb is not configured. A remembered MMFF94/GFN2 choice was declined: once set to GFN2
       every pick would cost a minute of xtb, which turns clicking a bond into an expensive
       act with nothing to say so. Asking per bond is what "picked deliberately" means. If
       chemists ask for the choice to be remembered, that is its own phase.
     - **It runs as a named job, cancellable.** A minute is long enough that the status bar,
       the Log and a Cancel are owed, as every other long run in both applications has them;
       MMFF94's quiet off-thread path stays what MMFF94 uses. The MMFF94 curve stays on the
       plot while the GFN2 one is being scanned, so the pane never goes blank.
     - **Both curves are drawn**, GFN2 solid and the force field's faint and dashed, since
       what gate 3 measured — a disagreement on about half the bonds — is the whole reason to
       have spent the minute. `TorsionPlot.show_bond` gained `beside` for it, and the plot's
       **tooltip names which method drew which curve**, there being no explanatory text in a
       pane. Three pieces are shared, both panes needing them: `ui/shell/xtb.py` (which xtb to
       run, for a pane with no `ToolContext` to ask), `ui/shell/pane_button.py` (the flat
       button, which was private to the Browser's pane) and the plot itself. A pane's job
       runner now forwards its options, so the scan can ask for the queue it needs.
   - **X4c — the scan in water, and the reaction check** (built 2026-12-25): the button's menu
     offers In Gas Phase and In Water (ALPB), and **every** `run.optimize` is read back against
     the bonds that went in (`chem/qm/intact.py`), because a gas-phase relaxation reacts most
     zwitterions and exits 0 with another molecule's energy. Measured in
     [qm/x4-review.md](qm/x4-review.md) X4c, which also rechecked X0's frozen gates: no reported
     number moved, and gate 5's wording was changed with the user. The reasons are in
     [DECISIONS.md](DECISIONS.md).
5. **X5 — tautomer and protomer energies** with ALPB solvation. The least well established of the
   three payoffs in the literature, so it gets its own gates, and it is split in two for that
   reason. Decided with the user on 2026-12-25, before any code:
   - **X5a — tautomers, within the molecule's own net charge.** Comparing two forms with the same
     number of protons needs nothing but their two energies. Comparing a protomer against its
     conjugate base needs the free energy of a proton in water, which is fitted rather than
     computed, so it is not X5a's business. **X5a-0 is built**: `chem/qm/tautomers.py`, Qt-free,
     with **nothing a chemist can click**, as X4a shipped — the cost and the accuracy are measured
     before a dialog is offered. **X5a-1, the table's column** (Chemistry ▸ 3D ▸ Tautomers
     (GFN2)…) is built only if the gates below pass.
   - **X5b — protomer energies feeding `chem/ionization`**, which starts only after X5a's review.
     It needs that fitted proton term and it competes with chemsuite's own trained pKa weights;
     if GFN2 does not beat them, X5b's deliverable is a section of the review saying so, and the
     layer closes. **Closed 2026-12-26 with the user, without being built**
     ([qm/x5-review.md](qm/x5-review.md)). It was written down in advance so that this outcome is a result and not a surprise.

   Three things X5a settled, and why:
   - **ΔE, not ΔG.** Electronic energy in ALPB water, labeled as an energy, with the same care
     strain and MM/GBSA are labeled. A tautomer ratio in solution is strictly a free energy and
     the thermal part of it is missing; Hessians, frequencies and thermochemistry stay out of
     scope (below), and **gate 5 measures whether their absence changes the ranking** rather than
     arguing it. Only a failed gate 5 makes them their own phase.
   - **In water, not the gas phase** — the one number in this layer where the solvent is not
     optional. A tautomer equilibrium is a charge-separation equilibrium as often as not, and the
     gas phase is where `intact.py`'s proton transfer happens: these are exactly the molecules it
     was written for. `run.optimize` applies that check itself, so a form that reacted into
     another form is refused by name for free and never counted as its product.
   - **A near-tie is not a dominant form.** Two forms within `NEAR_TIE_KCAL` (1.0 kcal/mol, below
     GFN2's own ~1.7 kcal/mol solvation error) are reported as *chemsuite cannot tell these
     apart*, not as whichever came out lower. The one refusal X5 adds, and the one most likely to
     fire.

   **The benchmark is Tautobase** (Wahl & Sander, *JCIM* 2020, doi:10.1021/acs.jcim.0c00035),
   filtered to its aqueous pairs. Its Figshare record states **CC BY-NC 4.0** and it is published
   as a DataWarrior file, both of which this project bars from the repository, so it is treated
   exactly as SAMPL6–8 and the Novartis sets are: fetched into git-ignored `samples/qm/`, never
   committed, never shipped, never trained on. `scripts/review/qm_bench.py tautomer` reads a
   plain `id,smiles_a,smiles_b,prefers` CSV made from it, and `docs/qm/x5-review.md` says how.

   | # | Gate | Why it is here |
   |---|---|---|
   | 1 | How often GFN2+ALPB picks the measured dominant form, and the ΔE error against the measured ratio | The whole question. A coin flip here ends the phase |
   | 2 | Seconds a molecule at the chosen ensemble size, and the forms a drug-sized ligand enumerates | Decides whether this can be a per-row column at all, as it did for strain (1.6 s) and the scan (24 s) |
   | 3 | A molecule that cannot be done honestly is refused by name, the near-tie among them | The rule everywhere else in this project |
   | 4 | The same input gives the same answer twice, on both machines | xtb is threaded and the threads are pinned for this reason |
   | 5 | Whether a thermal correction changes the ranking, on a subset | Settles whether ΔE is enough |
   | 6 | Against RDKit's canonical tautomer, and against the pKa model's own best microstate | The two answers already in the app. **If neither is beaten, the honest result is to ship nothing** |

   **Measured 2026-12-26 ([qm/x5-review.md](qm/x5-review.md)): RDKit 74%, GFN2 66%, the pKa model
   60%. X5a-1 is not built.**

   Gates 1 and 6 together decide whether X5a-1 is built. A pair whose own two forms were not both
   enumerated is counted apart from the ties and left out of the hit rate: a rate computed over
   the pairs chemsuite happened to enumerate would flatter it.

## Licensing

- **xtb is LGPL-3.0-or-later**, redistributed unmodified and run as a separate program over files.
  The license text and a NOTICE naming the version, the upstream tag and where the corresponding
  source is go into the same folder as the binary, as `apps/viewer/dock/bin` does for AutoDock Vina.
- **xtb is never imported into the app's interpreter** and is never a pip dependency.
- Cite Bannwarth, Ehlert & Grimme, *JCTC* 2019, 15, 1652 for GFN2-xTB; Spicher & Grimme,
  *Angew. Chem. Int. Ed.* 2020, 59, 15665 for GFN-FF.

## Deliberately out of scope

- **A QM stack.** No DFT, no basis sets, no Gaussian, no GAMESS, no ORCA. The one piece of real
  quantum chemistry decided anywhere stays where [MD_PLAN.md](MD_PLAN.md) D6 put it.
- **Open-shell molecules.** xtb can do them; chemsuite refuses them, because nothing in the app
  produces one on purpose and a radical run as a singlet is a wrong number that looks right.
- **Hessians, frequencies and thermochemistry.** xtb computes them cheaply, and none of them is a
  question a medicinal chemist is asking of a pose. If free-energy corrections are ever wanted they
  come with their own plan. X5a is where this line is nearest to binding — a tautomer ratio really
  is a free energy — so it is tested rather than asserted there: **gate 5** measures whether the
  thermal correction changes the ranking, and only a failed gate 5 opens that phase.
- **xtb's own conformer search (CREST).** A separate program with a separate cost, and
  `chem/conformers` already generates ensembles with CONFORGE and ETKDG against a frozen benchmark.

## Answered by the user (2026-12-24)

- **Gas phase, not ALPB water**, as strain's default — and not a field of the dialog either, so
  that one document's strains can be read against each other. ALPB stays in `run.Options` for X5,
  and since 2026-12-25 is offered for torsion scans (X4c).
- **The Download button sits in Settings ▸ External**, beside xtb's path, as REINVENT's priors do:
  the path, the version Test found, the broken-build warning and the download are then in one
  place, and the row had to exist in X1 anyway.
