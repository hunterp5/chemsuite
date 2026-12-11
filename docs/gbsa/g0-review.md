# MM/GBSA G0: sources, comparator, benchmark and proposed gates

Phase G0 of [GBSA_PLAN.md](../GBSA_PLAN.md), measured 2026-12-11 on Windows.
**The gates at the end are proposed and await the user's approval; nothing in G1 starts until
they are frozen.**

## Sources checked

| What | Source | Finding |
|---|---|---|
| The GB model | Nguyen, Roe & Simmerling, *JCTC* 2013, 9, 2020 (GBn2, Amber's `igb=8`) | The model the plan names. OpenMM implements it as `app.GBn2` / `GBSAGBn2Force`. |
| `MMPBSA.py`'s defaults | AmberTools 26, `MMPBSA_mods/input_parser.py` | **`igb` defaults to 66 (GBNSR6), not 5**, in this version; `saltcon` 0, `surften` 0.0072, `surfoff` 0.0, `probe` 1.4. The benchmark sets `igb=8` explicitly, which also turns the `&gb` namelist on. |
| How `MMPBSA.py` gets the nonpolar term for a GB run | `MMPBSA_mods/createinput.py` (`SanderGBInput`: `gbsa=0`, `cut=999`, `extdiel=80`, `intdiel=1`), `MMPBSA_mods/amber_outputs.py` ("Load the ESURF data from the cpptraj output", `ESURF = surf × surften + surfoff`) | sander computes **no** nonpolar term; ESURF is **cpptraj's LCPO surface area × 0.0072 kcal/mol/Å²**, added afterwards. `gbsa=2` (ICOSA) appears only for a decomposition run (`main.py`). |
| OpenMM's nonpolar term | `openmm/app/data/implicit/gbn2.xml` (`solventArgs = {'SA':'ACE'}`), `openmm/app/internal/customgbforces.py` (`_createEnergyTerms`) | **ACE**, the analytic term `28.3919551·(r+0.14)²·(r/B)⁶` kJ/mol/nm², i.e. 4π × 0.0054 kcal/mol/Å² — a different model *and* a different surface tension from the comparator's. |
| OpenMM's GB radii and screens | `customgbforces.py` (`_mbondi3_radii`, `_mbondi2_radii`, `_SCREEN_PARAMETERS`, `GBSAGBn2Force.getStandardParameters`) | **mbondi3**, assigned from the topology by element and bonded neighbors: H on N 1.3 Å else 1.2 Å, C 1.7 Å, N 1.55 Å, O 1.5 Å, carboxylate O 1.4 Å (a graph rule, so it reaches ligands), ARG HH/HE 1.17 Å (a residue-name rule, so it does not). The GBn2 offset is **0.0195141 nm**, not the 0.009 nm of the older models. |
| The ranking benchmark's license | `openforcefield/protein-ligand-benchmark`, `LICENSE_DATA` and `LICENSE` (read through the GitHub API) | **Data CC BY 4.0**, code MIT. Fetchable, measurable and creditable; fetched into `samples/gbsa/` on request only, never committed, never shipped. A `CREDIT.txt` goes beside it. |
| PDBbind / CASF-2016 | its own pages | **Terms not established**, so **nothing was downloaded** and the set is not used. The openff benchmark covers the need. |

## Comparator

**AmberTools 26's `MMPBSA.py`** (GPL-3.0) in the existing WSL conda env **`AmberTools26`** — the
one `md_analysis_bench.py` already uses for cpptraj, so no new environment. Input:

```
&general startframe=1, endframe=1, interval=1, verbose=2, keep_files=0, /
&gb      igb=8, saltcon=0.0, /
```

Only `scripts/review/gbsa_bench.py` calls it. The app never does, and never will: GBn2 in the
app's own OpenMM worker needs no AmberTools at all.

### Why the comparison is tight

The two sides **read the same Amber topologies**. `amber` builds them with tleap (ff14SB for the
protein, GAFF2 with AM1-BCC charges from antechamber for the ligand, `set default PBRadii
mbondi3`) and runs `MMPBSA.py`; `ours` hands those same `complex/receptor/ligand.prmtop` files to
`openmm.app.AmberPrmtopFile` and evaluates GBn2 there, at the same coordinates. No force-field
difference survives, so every difference that remains is implementation. What chemsuite will
actually build its own systems from (ff14SB + OpenFF Sage 2.3 with NAGL charges) is a separate,
later question — a parameter choice, not a correctness gate.

Three details that had to be right for the comparison to mean anything, each found by running it:

- tleap's `combine {rec lig}` builds the complex; the receptor is cleaned with `pdb4amber --dry`
  first (the benchmark's `protein.pdb` carries ACE/NME caps, which ff14SB knows, and a water,
  which is dropped).
- OpenMM's per-group energies and `MMPBSA.py`'s terms are **not comparable in absolute value**:
  the two partition 1-4 interactions differently (the complex's van der Waals energy is
  −2918 kcal/mol on Amber's side and −2032 on ours). The **three-system difference** is what both
  agree on, and it is the only thing MM/GBSA uses.
- The GBn2 radius is `or + 0.0195141` nm. Using the base class's 0.009 nm makes every radius look
  0.105 Å too small and invents a disagreement that is not there.

## Benchmark

Open Force Field **protein-ligand-benchmark**, target **tyk2** (PDB 4GIH): one prepared
receptor, **13 congeneric ligands** posed in its frame, each with a measured *K*<sub>i</sub>
(Liang et al., *Eur. J. Med. Chem.* 2013, via the set's `ligands.yml`), converted to a ΔG at
300 K. Chlorine is present on every ligand and fluorine on two, which is what exercises the
halogen question below.

`python scripts/review/gbsa_bench.py fetch | split | amber | radii | ours | score tyk2 samples/gbsa`

**All 13 ligands are through both sides** (2026-12-11). `MMPBSA.py` took about 50 s a ligand
and the OpenMM side, on the Reference platform, about 63 s; `amber` and `ours` keep what they
have measured and take `--batch N`, so a stopped run resumes instead of starting again (the
first attempt at the series was stopped part way when the machine ran low on memory).

## What the measurements found

### Term by term, at matched parameters

Worst absolute difference between `MMPBSA.py` and OpenMM over all 13 ligands, in kcal/mol, on
the three-system difference of each term:

| Term | Worst difference | Reading |
|---|---|---|
| ΔE<sub>vdW</sub> | 0.0001 | identical |
| ΔE<sub>elec</sub> | 0.001 | identical to the precision `MMPBSA.py`'s CSV prints |
| ΔE<sub>GB</sub> | 0.11 | 0.3 % of a ~40 kcal/mol term on a 4,700-atom complex |
| ΔE<sub>SA</sub> | 2.16 | **the model difference**: LCPO × 0.0072 against ACE × 0.0054. A near-constant offset, not noise: ΔE<sub>total</sub> differs by −1.85 ± 0.23 kcal/mol across the series |
| every bonded term | 0.0 (worst residual 1.5 × 10⁻¹¹) | the single-trajectory cancellation, confirmed rather than assumed |

### Radii and screens, atom by atom

`parmed` on the prmtop against OpenMM's own `CustomGBForce` parameters, every atom of the
complex:

- **Radii: 0 atoms differ** from tleap's mbondi3 on any of the 13 complexes (4,684–4,694 atoms
  each), ligand atoms included.
- **Screens differ by design.** Measured, ours against the prmtop's: H 1.4260 / 0.85,
  C 1.0586 / 0.72, N 0.7336 / 0.79, O 1.0610 / 0.85, S −0.7035 / 0.96. Ours are GBn2's own set
  (`_SCREEN_PARAMETERS[element][2]` in `customgbforces.py`, the values Nguyen et al. fitted,
  one of them negative); tleap writes the older mbondi screens into the prmtop and `igb=8`
  substitutes its own. The energy agreement above is the evidence that sander does the same.
- **GBn2 has no parameters for Cl, Br or I.** Each chlorine falls on GBn2's default
  α, β, γ = 1.0, 0.8, 4.851 and the default screen 0.5 against the prmtop's 0.8 — 2 atoms on
  every ligand of the series, 3 on the two that also carry fluorine. The radius (Cl 1.7 Å,
  F 1.5 Å) is right; it is the screen and the α, β, γ that are guesses. Amber does
  the same thing, so the two still agree — but the number is less trustworthy on a halogenated
  ligand than on one without, and the app has to say so.

This answers the caveat M0 left open ("GBn2's bonded-atom special cases on ligand atoms … worth a
look in M3 before MM-GBSA numbers are trusted", [simulate/m0-review.md](../simulate/m0-review.md)
gate 3). The radius rules are graph rules and do reach ligand atoms correctly; the gap is the
halogens' α, β, γ, not the bonded cases.

### What the comparator achieves on the series (the bar our engine is measured against)

`MMPBSA.py`, one frame per pose, no entropy, against the measured ΔG of all 13 ligands:

| Measure | `MMPBSA.py` |
|---|---|
| Spearman ρ | **0.769** |
| its 95 % bootstrap interval (10,000 resamples, seed 1) | **0.29 to 0.98** |
| Pearson r of ΔE against ΔG | 0.70 |
| ρ with the weakest ligand (`lig_ejm_43`) left out | 0.71 |

**Read the interval, not the point.** Thirteen congeneric ligands spanning 3.5 kcal/mol of
measured affinity cannot pin a correlation down: ρ could honestly be 0.3. So gate 6 is written
as *at least the comparator's ρ on the same poses* — a paired comparison on identical inputs,
far more sensitive than either ρ alone — and not as an absolute accuracy claim, which this
series could not support.

Our own side, run with ACE rather than the nonpolar term G1 will use, gives ρ = 0.797 and ranks
the series as the comparator does (ρ = 0.989 between the two sets of ΔE). That follows from the
−1.85 ± 0.23 kcal/mol offset above: a near-constant shift barely moves a ranking. It is **not**
evidence that ACE is good enough — a 2 kcal/mol error that cancels in a rank correlation on one
congeneric series is exactly what stops cancelling across different chemistry — but it does mean
gate 6 is not the gate that would catch a nonpolar mistake. Gate 4 is.

## Proposed gates

| # | Gate | Why this number |
|---|---|---|
| 1 | ΔE<sub>vdW</sub> and ΔE<sub>elec</sub> agree with `MMPBSA.py` to **≤ 0.01 kcal/mol** per pose | measured at 0.001; the gate leaves an order of magnitude |
| 2 | ΔE<sub>GB</sub> agrees to **≤ 0.25 kcal/mol** per pose | measured at 0.11 on a 4,700-atom complex |
| 3 | Every bonded term cancels to **≤ 10⁻⁶ kcal/mol** in the three-system difference | measured at 10⁻¹¹ |
| 4 | ΔE<sub>SA</sub> from our own Shrake–Rupley areas × 0.0072 kcal/mol/Å² agrees with `MMPBSA.py`'s LCPO ESURF to **≤ 1.0 kcal/mol**, and the ACE term is off | LCPO and Shrake–Rupley are different surface algorithms at the same surface tension; 1 kcal/mol is tight for that, and far tighter than ACE's 2.03 |
| 5 | GB radii match tleap's mbondi3 on **every atom**, and a ligand carrying Cl, Br or I is **scored with a note naming the fallback**, never silently | measured: 0 of 4,689 differ; the halogens have no GBn2 parameters |
| 6 | Spearman ρ against the measured affinities on tyk2's 13 ligands is **≥ 0.75** — `MMPBSA.py`'s own 0.769, less rounding — on the same poses | a paired comparison on identical inputs: our engine should not rank worse than the reference it reproduces. Not an accuracy claim; the interval on 13 ligands is 0.29–0.98 |
| 7 | **Speed: ≤ 2 s per pose** for a ~4,700-atom complex on the CPU platform, GB build included | the Reference platform took far longer; the CPU platform is what the app uses, and a pose set of 50 should score inside two minutes |
| 8 | Deterministic: the same pose twice gives the same ΔE to **10⁻⁶ kcal/mol on the Reference platform** and to **10⁻² on the CPU platform**, and the CPU and CUDA platforms agree to **≤ 0.05 kcal/mol** | **revised 2026-12-11, with the user's decision** (it read 10⁻⁶ everywhere when frozen). OpenMM sums `CustomGBForce` over its CPU threads in single precision in completion order, so the CPU platform repeats a GB term only to about 3e-4 kcal/mol; Reference is bit-exact and holds the strict clause. Forcing one thread would make the CPU platform exact and put gate 7 at risk, and testing Reference alone would gate a platform the app never uses |
| 9 | A ligand OpenFF cannot parameterize is **refused by name** (a `Problems` entry), never scored as zero | the worker's existing contract for a system it cannot build |

## What G1 found about the gates (2026-12-11, after they were frozen)

Two of the nine met reality when the engine was built:

- **Gate 7 (speed): met, but only with a Context cache.** 0.62 s a pose on a 2,642-atom complex
  (CPU platform) once the systems and their Contexts exist; the first pose of a complex costs
  4.6 s, nearly all of it compiling the `CustomGBForce` kernels. Caching only the systems, as
  the plan first said, would have paid that 4.6 s per pose and failed the gate.
- **Gate 8's first clause cannot be met on the platform the app uses.** Two identical runs of
  one pose differ by **3.4e-4 kcal/mol** on the CPU platform, in the **GB term only** — every
  other term is bit-exact, and the **Reference platform is bit-exact throughout** (spread 0).
  The cause is OpenMM: it sums `CustomGBForce` over its threads in single precision, in
  whatever order they finish. Nothing in chemsuite's own code is nondeterministic, and
  3e-4 kcal/mol is four orders below anything a chemist reads off a ranking.

  **Decided by the user on 2026-12-11**: the repeat clause is 1e-2 kcal/mol on the CPU platform
  and stays 1e-6 on Reference, and gate 8 above is revised to say so. Both halves are asserted
  on a real complex in `test_gbsa.py`, so the strict clause is still tested where it holds
  rather than dropped. The two alternatives were rejected for the reasons in the gate's row:
  one CPU thread would risk gate 7, and testing Reference alone would gate a platform the app
  never uses.

**Gate 7 (speed) was the one number G0 could not measure**, because the engine does not exist
and the Reference platform, which G0 used for exactness, is not what will run it: 63 s a complex
there says nothing about the CPU platform. It is written as the target G1 must hit, and G1
reports the real figure. Every other gate rests on a measurement above.

## What G0 changed in the plan

1. **The nonpolar term is ours, not OpenMM's.** ACE was going to be accepted by default; it is a
   different model from the comparator's at a different surface tension, and it is not inspectable.
   G1 switches it off and uses the Shrake–Rupley kernel T3 already built and gated, at Amber's
   0.0072 kcal/mol/Å².
2. **The halogen gap is a product decision, not an implementation detail.** The plan now says a
   halogenated ligand is scored with a note rather than refused, and the user guide will say what
   the note means.
3. **PDBbind is out of the plan entirely**, and the openff benchmark (CC BY 4.0) is in.
4. **The comparison method changed**: sharing the Amber topologies between the two sides turns
   what would have been a loose "same ballpark" comparison into a 0.01 kcal/mol one, which is why
   the gates above can be strict.
