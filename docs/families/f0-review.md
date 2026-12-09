# Family Regions F0 review: licences, benchmark, baseline, proposed gates

Part of [FAMILY_PLAN.md](../FAMILY_PLAN.md). Measured 2026-12-08. The licence decisions and
the gates below were **approved by the user on 2026-12-09** and are frozen for F1.

## Licences (research 2026-12-08, from primary pages unless marked)

| Thing | Licence | Use |
|---|---|---|
| Pfam seed alignments and HMMs | CC0 ("Pfam is freely available under the Creative Commons Zero licence", [InterPro docs](https://interpro-documentation.readthedocs.io/en/latest/pfam.html)) | Shipped as the seed data, citing Pfam (Mistry et al. 2021; Paysan-Lafosse et al. 2025) |
| UniProtKB sequences | CC BY 4.0 ([FTP LICENSE](https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/LICENSE): redistribution with the copyright statement) | Shipped (PKA, the numbering reference), with the statement in a NOTICE |
| KLIFS data and API | **None stated.** The FAQ says the data is "freely available/open" and asks for a citation | Measurement only, in `samples/families/` |
| KinCore alignments, labels and code | **None stated** (no LICENSE in Kincore-standalone3) | Measurement only (F3); no code read for copying |
| Modi & Dunbrack 2019 PNAS | Article CC BY-NC-ND 4.0; its Zenodo data (2580462) is CC BY 4.0 | Criteria implemented from the paper and cited; the Zenodo labels may be used in F3 |
| GPCRdb | CC BY 4.0 data, Apache-2.0 code ([legal notice](https://docs.gpcrdb.org/legal_notice.html)) | May ship with credit in F4; each file's source is checked then |
| Manning kinome (kinase.com) | Not found (the site answered 403) | Not used |

Seeds come from `https://www.ebi.ac.uk/interpro/api/entry/pfam/<PF>/?annotation=alignment:seed`.
The response is Stockholm, sent gzipped.

| Seed | Members |
|---|---|
| PF00069.32 (Pkinase) | 37 |
| PF07714.24 (PK_Tyr_Ser-Thr) | 111 |

Neither seed holds PKA, so F1 adds mouse PKA (P05132) to the profile.

## Numbering checks

**PKA numbering.** The literature numbering of mouse PKA is its UniProt numbering minus 1,
because UniProt counts the initial Met. So the 0-based index into P05132 is the literature
number. Checked letters:
- K72
- E91
- M120 (the gatekeeper)
- E121–Y122–V123 (the hinge)
- Y164–R165–D166 (PKA has YRD, not HRD)
- D184–F185–G186
- A206–P207–E208

**KLIFS anchors.** The KLIFS pocket positions of the landmarks, read off 1ATP's 85-letter pocket
string:

| Landmark | KLIFS position | 1ATP letter |
|---|---|---|
| β3 Lys | 17 | K |
| αC Glu | 24 | E |
| Gatekeeper | 45 | M |
| Hinge | 46–48 | E Y V |
| Catalytic loop HRD | 68–70 | Y R D |
| DFG | 81–83 | D F G |

APE lies outside KLIFS's 85 positions, so it is checked against the profile's anchor letters
only.

**How canonical KLIFS's own letters are,** over the 311 ePK structures:
- position 17 is K in 293 (94%);
- position 24 is E in 284 (91%).

The rest are pseudokinases, unmodeled residues, and a few places where KLIFS's alignment itself
shifts a strand (CaMKK1 has M at 17 and K at 18). That sets a ceiling on any agreement gate.

## The benchmark

`scripts/review/families_bench.py fetch` then `score --method <m>`. The data is in
`samples/families/`, which is never committed.

**Correspondence set:**
- KLIFS's best structure (by quality score) for each human kinase that has one: 330 kinases.
- Each structure's KLIFS pocket residues (position to author residue number) are mapped through
  1ATP chain E to the PKA number they should get.
- A method is right on a residue when it maps the residue to that PKA number.
- ePK kinases are split in halves by CRC32 of the KLIFS kinase name: tune on one half, report
  the test half once.
- **Seed members are scored apart.** These are the 36 kinases whose UniProt accession is in a
  Pfam seed (WEE1, TTK, AKT1, ERK2, PIM1 and others). F1's profile holds their own sequences.
- KLIFS's "Atypical" group (19: PI3K, PIKK, PI4K, RIO, ADCK) is scored apart.
- KLIFS's "Other" group stays in the ePK halves. It includes divergent kinases and pseudokinases
  (Haspin, BUB1, BUBR1, SgK223), so a low score on them is not by itself an engine failure.
- One structure was skipped: 6z1q has no chain B in its file.

**KLIFS outliers, frozen now from KLIFS's data alone.** These are places where KLIFS's residue
at position 17 or 24 is not K or E, but a K or E sits one or two residues away in the chain:
- 6f7b BUB1 at 24
- 6tlj BUBR1 at 24
- 6cd6 CaMKK1 at 17 and 24
- 7tym IRR at 24
- 8e06 LRRK1 at 17 and 24
- 9y68 LRRK2 at 17 and 24
- 5cen DLK at 24
- 4y85 COT at 24
- 5zcs FRAP at 24
- 9mhf PIK3R4 at 24
- 8zdb RIOK3 at 17
- 7pw7 SMG1 at 24
- 7upm Trb2 at 24

These 16 residues are left out of every method's score. No other miss is excused.

**KLIFS's region ranges** (`REGIONS` in the script, used for the per-region rows only) were taken
from a third-party package (missense-kinase-toolkit). They have not been checked against van
Linden et al.'s table: only the anchor positions above were checked, against 1ATP.

**Membership set:** reviewed human UniProt sequences.

| Set | n | Selection |
|---|---|---|
| Positives | 474 (435 not seed members, 39 seed members) | Pfam PF00069 or PF07714 |
| Borderline | 76 | Any other family of Pfam's protein kinase clan CL0016 (PI3K/PIKK, alpha-kinase, RIO, ABC1, Haspin, APH, Fam20 and others, from `Pfam-A.clans.tsv`); not positives |
| Negatives | 861 | Keyword ATP-binding (KW-0067), in no CL0016 family |

## Baseline: one pairwise alignment to PKA

BLOSUM62 with BLAST's gaps, end-free for correspondence and local for membership. This is what
the existing `align/pairwise.py` gives with no family data, and the bar F1 must clear.

| | ePK tune | ePK test | seed members | atypical |
|---|---|---|---|---|
| structures with ≥95% of pocket right | 35.1% (131) | 39.4% (142) | 27.8% (36) | 0% (19) |
| all pocket residues | 79.4% | 84.0% | 87.8% | 0% |
| β3 Lys (17) | 75.0% | 85.0% | 58.3% | 0% |
| αC Glu (24) | 67.5% | 70.4% | 77.8% | 0% |
| gatekeeper (45) | 86.7% | 91.5% | 100% | 0% |
| hinge (46–48) | 85.2% | 87.3% | 98.1% | 0% |
| DFG (81–83) | 90.6% | 97.2% | 100% | 0% |
| weakest regions | αC 63.2%, IV 65.8%, b.l 68.7% | αC 64.7%, IV 73.1%, b.l 77.7% | III 58.8% | |

Per chain: median 1.3 ms, maximum 414 ms (a 4,128-residue PIKK chain).

**Where the baseline goes wrong.** The errors are alignment errors in the N-lobe. The β3 Lys is
off by 2–12 residues in about 50 of the 300 structures, and the αC helix drifts with it.

**Membership.** The baseline score is the raw local score, with no length correction.
- 98.4% of the positives that are not seed members score above the best negative (100% of the
  seed members).
- The misses are the divergent pseudokinases: PACE1, SG196/POMK, MLKL, SCYL1, RNase L, NRBP2
  and PRAG1.
- The best negative is the 4,400-residue dynein DYH17 (66): a long chain scores well on length
  alone. Hence the planned E-value.
- 1.3% of the borderline set scores above that.

## Gates (approved 2026-12-09)

Gates 2–4 are judged on the ePK test half, with settings frozen on the tune half and seed
members excluded. Gate 1 is judged on the whole membership set. Its threshold comes from the
shuffled null alone, never from these sets, so the set needs no split.

1. **Membership.** At least 99% of the 435 positives that are not seed members pass the E-value
   threshold, and none of the 861 negatives does. The borderline set is reported, not gated: whether atypical kinases get
   their own data is decided after F1.
2. **Correspondence.** At least 95% of all pocket residues right, and at least 85% of structures
   with 95% of their pocket right (the baseline gets 84.0% and 39.4%).
3. **Anchors.** At least 97% each for the β3 Lys, αC Glu, gatekeeper, hinge and DFG, with the
   frozen KLIFS outliers above left out. No other miss is excused.
4. **Speed.** A median of at most 20 ms per chain, and at most 1 s for the longest chain, after
   the numba compile.

If gate 2 or 3 fails with the Pfam seeds alone, the fallback, in order:
- a structure-aware seed (the PDB chains of the seed members, superposed with
  `align/structural.py`);
- then more UniProt seed members, chosen for the groups that miss.
