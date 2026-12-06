# Protein preparation for simulation: a holistic review (2026-12-04)

The question: a chemist loads a co-crystal structure and wants to dock into it, minimize it, run
MD on the complex, and later MM-GBSA and alchemical free energies (TI/RBFE). How sound is
chemsuite's preparation next to what Schrödinger's Protein Preparation Wizard, MOE's QuickPrep,
CHARMM-GUI, the Amber route (pdb4amber, H++/PROPKA, tleap, MCPB.py) and the OpenMM route
(PDBFixer, PDB2PQR) do, and what should change? The priority is **protein–ligand interaction
analysis**: whether a bound ligand stays bound, and how the protein's conformation shifts.

The verdict first, then each stage, then the work ranked.

## 1. Verdict

**For a structure chemsuite accepts, the preparation is sound and in places ahead of the open
tools.** Every stage a commercial wizard runs is here, done the accepted way, and the parts that
decide ligand behavior (protonation, the hydrogen-bond network, bond orders) are benchmarked
against neutron data rather than assumed:

- His flips and tautomers and Asn/Gln flips match or beat Reduce, and match Protoss
  (p1-review §3: His tautomer 63.6% against Reduce 62%, Protoss 59%; Asn 86.2%, Gln 80.4%).
- Ligand and protein protonation are chosen **together**, in the pocket, from a solution pKa
  model of our own. That is the Protoss / Protonate3D design. No open pipeline does it (PDBFixer
  and PDB2PQR leave a ligand as drawn), and PrepWizard does it in steps (Epik, then PROPKA,
  then ProtAssign).
- Loops up to 8 residues are built better than PDBFixer builds them, at every length
  (l0-review).
- The restrained minimization uses PrepWizard's convention: heavy atoms held to 0.3 Å RMSD.
- The M5b gate run of 2026-12-04 kept every finished run stable over 100 ps of explicit-solvent
  MD. Mean Cα RMSD was 0.87 Å, and every ligand stayed within 5 Å.

**The weakness is coverage, not soundness.** Of the 262 benchmark entries, 179 minimize, and
MD then refuses 49 of those for a transition metal. **Only about half of real co-crystal
structures reach a trajectory today.** What stops the rest is exactly what drug targets have:

| Why refused | Entries | What the commercial tools do |
|---|---|---|
| Transition metal (Mn 19, Zn 16, Cu 15, Fe 11, Ni 10, Cd 3, Co 2) | 49 at MD | Zero-order bonds plus metal-aware ligand states (PrepWizard/Epik); MCPB.py bonded models or 12-6-4 ions (Amber) |
| Nonstandard residue (LLP 10, PCA 4, CSO 3, …) | 20 | Templates for common modifications; MSE turned into MET |
| Heme | 18 | Ship heme parameters (Amber's, CHARMM's) |
| Glycan | 14 | GLYCAM (Amber), Glycan Reader (CHARMM-GUI) |
| Covalent ligand | 11 | Covalent residue templates (CovDock, CHARMM-GUI Ligand Reader) |
| Nucleic acid | 8 | OL15/OL3 force fields |

Two further gaps matter specifically for interaction analysis, not for whether a run starts:
the equilibration releases its restraints all at once, and a ligand-stability verdict rests on
one short trajectory. Both are in §3.

Two bugs that the gate run surfaced were fixed today. Their lesson is the reason to keep running
the gate: the box was rebuilt as a rectangle, and phosphate cofactors reached MD neutral. Every
fast check still passed in both cases. Only a whole-set run showed either one.

## 2. Stage by stage

**Reading and ligand chemistry.** Bond orders come from the file or the CCD. A ligand whose
orders are guessed is flagged and blocks simulation. This is better than PDBFixer and equal to
PrepWizard. Ligands with missing atoms are refused (4 entries); rebuilding them from the CCD
would be possible, but those are rare. *Missing:* **the biological assembly.** chemsuite works on the deposited
asymmetric unit, so a ligand at a dimer interface whose partner is a symmetry mate is simulated
half-exposed, and an asymmetric unit with four copies is simulated as four. CHARMM-GUI and
PrepWizard build the assembly; gemmi can apply `pdbx_struct_oper_list`. The M5b gate shows
it: in 4N3M (urate oxidase, I222, a tetramer by symmetry) 5 of the 15 residues within 4.5 Å of
the 8-azaxanthine are a symmetry mate's (Tyr8, Ile54, Ala56, Thr57, Asp58). Run as the
deposited monomer, the ligand left its pocket in one run of three with 1 ns of equilibration
(16.9 Å; the others 1.5 and 1.2 Å).

**Alternate locations and shared sites.** The highest-occupancy location is kept, with an
override per residue, and partly occupied ions, waters and ligands sharing a site keep one
occupant. This is standard. For a ligand modeled in two poses, keeping the one with higher
occupancy is right, but the report should say a second pose existed, since it is the obvious
second starting point for a stability run.

**Missing atoms, residues and loops.** Side chains come from templates, single residues are
built, and loops up to 8 residues come from our own modeler; longer gaps are capped with
ACE/NME. Termini the file cuts are capped; real termini stay charged. All of this is standard
and well measured. *Missing:* a long gap is capped wherever it lies, and **a capped gap within
reach of the ligand** changes the pocket's dynamics (the loop that closes over the ligand is
often the disordered one). It deserves a warning, and an option to graft the gap from an
AlphaFold DB model, which A6 already fetches.

**Waters.** All crystal waters are kept by default; crowded ones are removed; waters near a
ligand have their hydrogens oriented within the hydrogen-bond network. This is better than
PrepWizard's default (delete beyond 5 Å of a het group) for MD. Bridging waters are often what
keeps a ligand in place, and a short run cannot re-hydrate a dry pocket. *Missing for TI/RBFE:*
nothing places water in a buried cavity the crystal left empty. OpenFE and FEP+ both treat
cavity hydration as a known source of error (GCMC, or 3D-RISM placement). This is lower
priority until free energy is built.

**Crystallization additives.** Glycerol, ethylene glycol, PEG, sulfate, phosphate, nitrate,
acetate and buffers are kept and simulated as small molecules. The first M5b rerun showed one
consequence: five nitrates drifting off lysozyme read as a 7.3 Å "ligand" RMSD. They also take
OpenFF time, and they can occupy or perturb the pocket. Common practice is to remove them before
MD unless they are biologically meaningful (a phosphate in a phosphate-binding site, a sulfate
mimicking one). chemsuite already classifies them (`classify.ADDITIVES`), so a default of
**"remove additives, keep ions and the ligand"**, with the removed ones named in the report, is
a small change with a large effect.

**Protonation and the hydrogen-bond network.** Flips, tautomers and rotors are solved jointly.
Titration is off by default, because on the neutron set the textbook forms beat PROPKA, pKAI+
and our own titration; it is available for the pocket or for all residues (p5, p6). This is a
measured choice, not a shortcut. PrepWizard runs PROPKA by default, and our numbers say that
costs about three wrong switches per correct find. Ambiguous sites are marked ⚠.
*Missing:* for a ligand-stability study, an ambiguous pocket His or a ligand near its pKa
**should be run in both states.** The report finds these sites, but nothing yet turns them into
a set of runs (PREPARE_PLAN's "MD: run one simulation per state of each ambiguous site").

**Ligand protonation.** The forms come from chemsuite pKa and are chosen in the pocket. As of
today, phosphate and sulfonyl OH groups are ionized by rule first, which fixed the seven M5b
NaN failures and gives ATP, NADP and FAD their real charges. The ligand handed to the force
field is the form chosen in the complex, which is what Epik's state penalties approximate.
*Missing:* metal-bound ligand states (a zinc-bound sulfonamide or hydroxamate is deprotonated);
these come with the metal model.

**Minimization.** Three stages (hydrogens; side chains and waters; the whole complex with the
ligand held loosely) run in GBn2 implicit solvent, with tightening while heavy atoms end beyond
0.3 Å. Built atoms move freely and metal contacts are restrained. This is equivalent to
PrepWizard's impref, and M5a measured it. **The M5b gate decides whether it is on by
default.**

**Force fields.** ff14SB with TIP3P for protein and water, and OpenFF Sage 2.3 with NAGL
(AM1-BCC-trained) charges for ligands. This is the best-validated open combination for
protein–ligand complexes, and it is what OpenFE uses. Two notes:
- ff19SB with OPC is Amber's current recommendation for conformational dynamics, which is the
  second half of the priority. chemsuite offers ff19SB but cannot place OPC waters. OpenMM's
  `Modeller` may place OPC in recent releases; this is worth checking against the worker's 8.4
  before building anything.
- Sage's torsions are generic. For a ligand whose stability hinges on one rotatable bond,
  bespoke torsions (OpenFF BespokeFit) are the rigorous step. They are expensive and belong
  later.

**Solvation and ions.** A 10 Å rhombic dodecahedron, neutralized, with 0.15 M NaCl: standard.
For studies of large conformational change, 12 Å padding is safer.

**MD protocol.** Minimize; heat from 50 to 300 K over 50 ps; 100 ps of NPT with heavy atoms held
at 2 kcal/mol/Å²; then production with every restraint released at once. Langevin at 1/ps, Monte
Carlo barostat, 2 fs, PME with a 10 Å cutoff, frames unwrapped. *Two gaps for interaction
analysis:*
1. **Restraints should come off in steps**: heavy atoms, then backbone, then Cα, then none, over
   about 1 ns. That is the Desmond relaxation protocol, CHARMM-GUI's equilibration and Amber
   practice. Releasing everything at once is where a marginal pose takes its first kick, and the
   first few hundred picoseconds of a ligand RMSD trace then mix that artifact with real
   behavior.
2. **Hydrogen-mass repartitioning (4 fs) should be the default for production.** It is built
   (`MdSpec.hydrogen_mass`) but off. Conformational shifts need hundreds of nanoseconds, and HMR
   at 4 fs is validated (Hopkins et al., JCTC 2015) and doubles throughput.

**Judging stability.** One trajectory of 100 ps to 1 ns is enough to show that a run is stable,
which is what M5b asks. It is not enough to say a ligand is stable. Practice is several
independent replicas with fresh velocities, ligand RMSD fitted on the pocket (which chemsuite
does correctly: never fitted on the ligand itself) and interaction occupancy per replica. A
short, biased probe such as Binding Pose Metadynamics (Clark et al., JCTC 2016) is the fast
screen for "does this pose hold?". Replicas cost nothing to design in now (the seed is already
in `MdSpec`); BPMD is a later phase.

**Conformational shifts.** RMSD and RMSF per residue are planned (D4). What the priority
needs beyond that is a **reference**: the apo structure, or the same protein with another
ligand, aligned and simulated the same way. With chemsuite's alignment (A0–A6) this means
comparing two trajectories on a common residue map, plus PCA of Cα motion, which projects both
runs onto shared axes. None of it is planned yet.

**MM-GBSA and TI.** GBn2 with ff14SB is the right pairing for single-trajectory MM-GBSA, which
can run in the same worker on the production frames. For TI/RBFE (openfe, §7a 6), the
preparation questions are already answered above: consistent protonation across a congeneric
series (flagged by the plan), pocket hydration, and the ligand's charge model kept fixed.

## 3. The work, ranked by what it buys for interaction analysis

| # | Change | Why | Size |
|---|---|---|---|
| 1 | **Metals in MD** (D6): restrained metal sites first (flat-bottom distance restraints to the contacts M5a already finds), then a bonded or 12-6-4 model; metal-bound ligand states | 49 of 179 minimizable entries; Zn and Mg enzymes are core drug targets | Interim: small; full model: a phase |
| 2 | **Staged restraint release and a ~1 ns equilibration** by default | Removes the start-up artifact from every ligand RMSD trace | Small (stages already exist) |
| 3 | **Replicas**: N runs from one setup, analysis per replica and pooled | A ligand-stability verdict needs them | Small engine, D1/D4 UI |
| 4 | **Remove crystallization additives by default**, named in the report | Cleaner pockets and analysis; less OpenFF time | Small |
| 5 | **Biological assembly** on load or in Prepare, and choice of copies | Interface ligands, oligomeric targets | Medium (gemmi does the operators) |
| 6 | **Covalent ligands**: the ligand plus its residue as one capped molecule for OpenFF | Covalent inhibitors; 11 entries | Medium |
| 7 | **Warn on a capped gap near the ligand**; option to graft it from AlphaFold DB | The pocket's loops are often the missing ones | Small warning; medium graft |
| 8 | **HMR at 4 fs** for production by default | Long runs for conformational change | Tiny |
| 9 | **Both states of an ambiguous pocket site** as two runs | Removes a protonation guess from a stability verdict | Small, after replicas |
| 10 | Apo/holo comparison: common residue map, Cα PCA | The conformational-shift half of the priority | Medium (D4+) |
| 11 | Common modified residues (MSE→MET, PCA, CSO, LLP), hemes, glycans | Coverage | Medium each |
| 12 | OPC placement for ff19SB; cavity hydration for TI | Accuracy refinements | Check first |

Items 2, 4 and 8 are small and change defaults. Items 1 and 3 are where the scientific value is.
None of them overturns a decision already made; each fills a gap the plans already name or
implies.
