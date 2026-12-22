# Pharmacophore H0: the gates

Measured 2026-12-01 on win32, Python 3.12.

## Receptor-based hypotheses

| Complex | Ligand | Engine | Features | By type | Exclusions | Seconds |
|---|---|---|---|---|---|---|
| 5GNK.cif | 80U | cdpkit | 17 | AROMATIC 1, HALOGEN_BOND_DONOR 1, HYDROPHOBIC 5, H_BOND_ACCEPTOR 9, H_BOND_DONOR 1 | 32 | 0.92 |
| 5GNK.cif | 80U | chemsuite | 10 | A 3, D 1, H 5, XB 1 | 55 | 0.54 |
| 3QRI.cif | 919 | cdpkit | 29 | AROMATIC 4, HYDROPHOBIC 10, H_BOND_ACCEPTOR 11, H_BOND_DONOR 4 | 69 | 0.48 |
| 3QRI.cif | 919 | chemsuite | 12 | A 2, D 3, H 7 | 52 | 0.08 |
| 1B38.cif | ATP | cdpkit | 23 | HYDROPHOBIC 2, H_BOND_ACCEPTOR 14, H_BOND_DONOR 4, NEGATIVE_IONIZABLE 3 | 30 | 0.17 |
| 1B38.cif | ATP | chemsuite | 12 | A 2, D 5, ML 3, N 2 | 49 | 0.06 |
| 4agc.cif | AXI | cdpkit | 13 | AROMATIC 2, HYDROPHOBIC 5, H_BOND_ACCEPTOR 4, H_BOND_DONOR 2 | 27 | 0.15 |
| 4agc.cif | AXI | chemsuite | 11 | A 2, D 2, H 5, R 2 | 47 | 0.06 |
| 6BBU.cif | D7D | cdpkit | 9 | HYDROPHOBIC 4, H_BOND_ACCEPTOR 3, H_BOND_DONOR 2 | 20 | 0.16 |
| 6BBU.cif | D7D | chemsuite | 4 | A 1, D 2, H 1 | 31 | 0.05 |

The chemsuite rows are H1's `apps/viewer/pharmacophore/receptor.py` (added 2026-12-01; the 0.54 s of the first
row is the import and the SMARTS compiling, which the four after it reuse). They are **fewer
features by design**, which is the next section: interaction-only against CDPKit's whole ligand.
Every one of them is an interaction `chem/interactions.find` reports, so the 4 hydrogen bonds of
80U give 4 polar features where CDPKit's generator gives 10 (9 acceptors and a donor), and the
numbers line up with the interaction counts in the second table below rather than with CDPKit's.
Exclusion spheres are chemsuite's own choice of 4.0 Å around the ligand's heavy atoms
(`receptor.EXCLUSION_NEAR`): 31 to 55 against CDPKit's 20 to 69. At 3.5 Å it would be 9 to 24 and
at 5.0 Å 84 to 121, so 4.0 Å is the setting that puts the wall where CDPKit puts it.

### What the comparator's numbers mean

Beside each hypothesis, the interactions chemsuite's own `chem/interactions.find` reports for the
same ligand (PLIP geometry, the code the receptor-based generator will build on):

| Complex | Ligand | CDPKit features | chemsuite interactions |
|---|---|---|---|
| 5GNK.cif | 80U | 17 (9 acceptor, 5 hydrophobic, 1 donor, 1 aromatic, 1 halogen) | 17 (4 H-bond, 6 hydrophobic, 1 halogen, 6 water bridge) |
| 3QRI.cif | 919 | 29 (11 acceptor, 10 hydrophobic, 4 donor, 4 aromatic) | 15 (5 H-bond, 8 hydrophobic, 2 water bridge) |
| 1B38.cif | ATP | 23 (14 acceptor, 4 donor, 3 negative, 2 hydrophobic) | 29 (9 H-bond, 2 salt bridge, 3 metal, 15 water bridge) |
| 4agc.cif | AXI | 13 (5 hydrophobic, 4 acceptor, 2 donor, 2 aromatic) | 15 (4 H-bond, 7 hydrophobic, 1 π-stack, 1 cation–π, 2 water bridge) |
| 6BBU.cif | D7D | 9 (4 hydrophobic, 3 acceptor, 2 donor) | 6 (3 H-bond, 1 hydrophobic, 2 water bridge) |

**CDPKit's `InteractionPharmacophoreGenerator` keeps the ligand's whole feature set and adds the
environment's**, so 80U contributes nine acceptor features where only four of its acceptors
actually make a hydrogen bond in 5GNK. Ours is **interaction-only**: a feature where the complex
shows an interaction, which is what a chemist draws in a pocket and what LigandScout's
structure-based mode produces. The two therefore cannot be compared on feature counts, and
**gate 2 compares hit sets, not hypotheses** — with CDPKit's own hypothesis fed to both matchers,
so the matcher is what is being measured and not the generator.

Two more things the run settled: hydrophobic perception already agrees closely (5 against 6, 10
against 8, 5 against 7), and chemsuite's water bridges have no CDPKit counterpart, so they are
offered as features the chemist can keep or drop rather than written into a hypothesis by default.

### The margins the gates are called against

- Gate 1, self-match: RMSD ≤ 0.1 Å for the native ligand's own conformer against its own
  hypothesis; a miss is a failure, not a close call.
- Gate 2, agreement: at least 90% of CDPKit's hits on the same hypothesis and library, with every
  difference listed by molecule.
- Gate 3, enrichment: ROC-AUC above the shape-only baseline on at least 7 of the 10 targets, and
  mean EF1% within 20% of CDPKit's.
- Gate 4, speed: within 3× of CDPKit per conformer on one core (G3PS reports its own method about
  2.3× quicker than LigandScout with all features required).

## self-match (gate 1)

Not measured yet: it needs the matcher (H1).

## hit-set agreement with CDPKit (gate 2)

Not measured yet: it needs the matcher (H1).

## enrichment on the ten DUD-E targets (gate 3)

Not measured yet: it needs the matcher (H1).

## speed (gate 4)

Not measured yet: it needs the matcher (H1).
