# This file is part of chemsuite.
# Copyright (C) 2026 Hunter Picard
#
# chemsuite is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# chemsuite is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with chemsuite.  If not, see <https://www.gnu.org/licenses/>.
"""Build ``chemsuite/macromolecule/families/data/<family>.json`` (docs/FAMILY_PLAN.md, F1).

Inputs are fetched by ``scripts/review/families_bench.py fetch`` into ``samples/families/``:
Pfam's seed alignments (CC0) and the reference sequence from UniProtKB (CC BY 4.0).

Each seed becomes a position-specific score matrix the way PSI-BLAST builds one (Altschul et
al., Nucleic Acids Res. 1997, 25, 3389):
- match columns are those where under half the sequences have a gap;
- sequences are weighted by Henikoff & Henikoff's position-based weights (J. Mol. Biol. 1994,
  243, 574);
- each column's frequencies are mixed with pseudocounts from BLOSUM62's target frequencies,
  ``Q = (alpha f + beta g) / (alpha + beta)``, alpha = Neff - 1 and beta = 10;
- scores are half-bits, ``2 log2(Q_a / p_a)``, on BLOSUM62's scale, so BLAST's gap costs fit;
- opening an insertion costs less where the seed's sequences have inserts, and deleting a
  column costs its share of sequences that have a residue there.

The reference sequence is aligned to each profile to give every column its reference number,
then added to the seed and the profile rebuilt. The local score's Gumbel lambda and K are fitted
on random sequences drawn from BLOSUM62's background (seeded, so the build is reproducible), at
several lengths; the largest K is kept, so E-values err high.

    python scripts/build_families.py
"""

from __future__ import annotations

import hashlib
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from itertools import pairwise
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts" / "review")]

from chemsuite.macromolecule.align import matrices  # noqa: E402
from chemsuite.macromolecule.families import data, search  # noqa: E402
from chemsuite.macromolecule.families.model import (  # noqa: E402
    MOTIF,
    RESIDUE,
    SEGMENT,
    SITE,
    Family,
    Profile,
    RegionDef,
)

SAMPLES = ROOT / "samples" / "families"
OUT = data.DATA

GAP_OPEN, GAP_EXTEND = matrices.GAPS["BLOSUM62"]
BETA = 10.0  # PSI-BLAST's pseudocount weight
INSERT_FLOOR = 0.1  # an insertion opens for at least this share of the full cost
#: decided before any membership set was scored (f1-review): about one random chain in 10^5
#: passes
THRESHOLD = 1e-5
NULL_LENGTHS = (100, 300, 1000, 3000)
NULL_SAMPLES = 200
NULL_SEED = 20261209
#: H8 is placed too rarely to be shown outside classes B1 and F (f4-review, f7-review, f8-review)
HELICES = "1234567"

#: the kinase regions in PKA's literature numbering (mouse PKA, UniProt P05132: the 0-based
#: index into its UniProt sequence is the literature number). Extents: Knighton et al., Science
#: 1991, 253, 407; the helices as deposited in 1ATP; the hinge and gatekeeper as KLIFS defines
#: them (van Linden et al., J. Med. Chem. 2014, 57, 249); motifs from Hanks & Hunter, FASEB J.
#: 1995, 9, 576
KINASE_REGIONS = (
    RegionDef("gly_loop", "Glycine-rich loop", MOTIF, 50, 55, (255, 170, 0), "GxGxxG"),
    RegionDef("b3_lys", "β3 Lys", RESIDUE, 72, 72, (0, 90, 255), "K"),
    RegionDef("ac_helix", "αC helix", SEGMENT, 85, 97, (230, 60, 60)),
    RegionDef("ac_glu", "αC Glu", RESIDUE, 91, 91, (255, 0, 255), "E"),
    RegionDef("gatekeeper", "Gatekeeper", RESIDUE, 120, 120, (0, 200, 120)),
    RegionDef("hinge", "Hinge", SEGMENT, 121, 123, (0, 200, 220)),
    RegionDef("ad_helix", "αD helix", SEGMENT, 128, 135, (150, 110, 220)),
    RegionDef("catalytic_loop", "Catalytic loop", MOTIF, 164, 171, (255, 120, 170), "HRDxxxxN"),
    RegionDef("activation_loop", "Activation loop", SEGMENT, 187, 208, (250, 220, 60)),
    RegionDef("dfg", "DFG", MOTIF, 184, 186, (255, 110, 0), "DFG"),
    RegionDef("ape", "APE", MOTIF, 206, 208, (130, 70, 30), "APE"),
)

KINASE = {
    "key": "kinase",
    "title": "Protein kinase",
    "version": "1",
    "numbering": "PKA",
    "reference": ("uniprot", "P05132.fasta"),
    "offset": 0,
    "seeds": ("PF00069", "PF07714"),
    "regions": KINASE_REGIONS,
}

#: class A GPCR regions in the human β2-adrenergic receptor's UniProt numbering (P07550, the
#: first letter is 1). The helices are counted on each chain (``families.generic``), so their
#: ``first``–``last`` are only β2AR's own (GPCRdb, services/residues/adrb2_human; CC BY 4.0,
#: credited in the notice). The motifs are the class A microswitches in Ballesteros–Weinstein
#: numbers (DRY 3.49–3.51, CWxP 6.47–6.50, NPxxY 7.49–7.53, the PIF triad 3.40, 5.50 and 6.44;
#: Zhou et al., eLife 2019, 8, e50279)
TM = ((230, 60, 60), (240, 140, 40), (230, 200, 40), (90, 190, 70), (40, 170, 200),
      (70, 100, 220), (150, 90, 210))  # fmt: skip
LOOP = (175, 175, 185)
GPCR_REGIONS = (
    RegionDef("tm1", "TM1", SEGMENT, 26, 61, TM[0], segment="1"),
    RegionDef("icl1", "ICL1", SEGMENT, 62, 65, LOOP, between=("1", "2")),
    RegionDef("tm2", "TM2", SEGMENT, 66, 97, TM[1], segment="2"),
    RegionDef("d250", "D2.50", RESIDUE, 79, 79, (255, 0, 255), "D"),
    RegionDef("ecl1", "ECL1", SEGMENT, 98, 101, LOOP, between=("2", "3")),
    RegionDef("tm3", "TM3", SEGMENT, 102, 137, TM[2], segment="3"),
    RegionDef("dry", "DRY", MOTIF, 130, 132, (255, 60, 140), "DRY"),
    RegionDef("icl2", "ICL2", SEGMENT, 138, 145, LOOP, between=("3", "4")),
    RegionDef("tm4", "TM4", SEGMENT, 146, 172, TM[3], segment="4"),
    RegionDef("w450", "W4.50", RESIDUE, 158, 158, (0, 120, 90), "W"),
    RegionDef("ecl2", "ECL2", SEGMENT, 173, 195, LOOP, between=("4", "5")),
    RegionDef("tm5", "TM5", SEGMENT, 196, 237, TM[4], segment="5"),
    RegionDef("icl3", "ICL3", SEGMENT, 238, 261, LOOP, between=("5", "6")),
    RegionDef("tm6", "TM6", SEGMENT, 262, 299, TM[5], segment="6"),
    RegionDef("cwxp", "CWxP", MOTIF, 285, 288, (255, 200, 0), "CWxP"),
    RegionDef("ecl3", "ECL3", SEGMENT, 300, 303, LOOP, between=("6", "7")),
    RegionDef("tm7", "TM7", SEGMENT, 304, 328, TM[6], segment="7"),
    RegionDef("npxxy", "NPxxY", MOTIF, 322, 326, (0, 210, 190), "NPxxY"),
    RegionDef("pif", "PIF triad", MOTIF, 121, 282, (255, 110, 0), "PIF", (211, 121, 282)),
)
GPCR_A = {
    "key": "gpcr_a",
    "title": "GPCR class A",
    "version": "1",
    "numbering": "Ballesteros–Weinstein",
    "reference_name": "human β2AR",
    "reference": ("uniprot", "P07550.fasta"),
    "offset": 1,
    "seeds": (),
    "gpcrdb": "adrb2_human",
    "regions": GPCR_REGIONS,
    "credit": "gpcrdb",
    # classes B, C and F reach 7e-7 and must not be numbered as class A; the training receptors
    # all pass 1e-14 (f4-review)
    "threshold": 1e-10,
}


def helices(spans: tuple[tuple[int, int], ...]) -> tuple[RegionDef, ...]:
    """TM1–TM7 and the loops between them, from the reference's own helix ends."""
    loops = ("icl1", "ecl1", "icl2", "ecl2", "icl3", "ecl3")
    out = []
    for k, (first, last) in enumerate(spans, 1):
        out.append(RegionDef(f"tm{k}", f"TM{k}", SEGMENT, first, last, TM[k - 1], segment=str(k)))
        if k < 7:
            out.append(RegionDef(loops[k - 1], loops[k - 1].upper(), SEGMENT, last + 1,
                                 spans[k][0] - 1, LOOP, between=(str(k), str(k + 1))))  # fmt: skip
    return tuple(out)


#: GPCRs of the other classes, in their references' UniProt numbering (helix ends: GPCRdb). A
#: motif is kept when each of its letters holds in 80% of the class's human receptors
#: (``gpcr_cv.py letters``, f7-review).
#: B1: the HETY network H2.50–E3.50–T6.42–Y7.57 (Cell Discov. 2024, s41421-024-00649-0), TM6's
#: PxxG kink and W4.50, in Wootten et al.'s numbers (PNAS 2013, 110, 5211)
GPCR_B1_REGIONS = (
    *helices(((138, 169), (174, 206), (224, 257), (261, 292), (302, 339), (341, 371),
              (377, 405))),
    RegionDef("h8", "H8", SEGMENT, 406, 431, (200, 110, 170), segment="8"),
    RegionDef("w450", "W4.50", RESIDUE, 274, 274, (0, 120, 90), "W"),
    RegionDef("pxxg", "PxxG", MOTIF, 358, 361, (255, 200, 0), "PxxG"),
    RegionDef("hety", "HETY network", MOTIF, 180, 402, (255, 0, 255), "HETY",
              (180, 247, 353, 402)),
)  # fmt: skip
#: B2: the toggle switch W6.53 that reads the tethered agonist (Nature 2022,
#: s41586-022-04619-y)
GPCR_B2_REGIONS = (
    *helices(((858, 889), (894, 917), (923, 958), (966, 989), (1006, 1040), (1048, 1073),
              (1079, 1104))),
    RegionDef("w653", "W6.53", RESIDUE, 1068, 1068, (255, 200, 0), "W"),
)  # fmt: skip
#: C: the allosteric pocket is what lies within 5 Å of mavoglurant in 4OO9 (Doré et al., Nature
#: 2014, 511, 557; ``gpcr_cv.py pocket``); numbers after Pin et al. (Pharmacol. Ther. 2003,
#: 98, 325)
GPCR_C_REGIONS = (
    *helices(((578, 604), (614, 636), (640, 673), (689, 715), (736, 761), (770, 795),
              (797, 828))),
    RegionDef("allosteric", "Allosteric pocket", SITE, 624, 813, (0, 210, 190), "",
              (624, 625, 628, 651, 652, 654, 655, 658, 659, 740, 743, 744, 747, 751, 784, 785,
               788, 802, 805, 806, 809, 810, 813)),
)  # fmt: skip

#: F: the switch R6.32–W7.55 (Wright et al., Nat. Commun. 2019, 10, 667; two receptors have K6.32)
#: and Smoothened's ligand pocket, what lies within 5 Å of vismodegib in 5L7I and in a helix
#: (``gpcr_cv.py pocket``: its nine other residues are in loops and the extracellular domain);
#: numbers after Wang et al. (Nature 2013, 497, 338)
GPCR_F_REGIONS = (
    *helices(((223, 255), (261, 285), (312, 345), (356, 379), (396, 433), (438, 496),
              (514, 537))),
    RegionDef("h8", "H8", SEGMENT, 538, 553, (200, 110, 170), segment="8"),
    RegionDef("switch", "R6.32–W7.55 switch", MOTIF, 451, 535, (255, 0, 255), "RW", (451, 535)),
    RegionDef("ligand", "Ligand pocket", SITE, 230, 525, (0, 210, 190), "",
              (230, 234, 281, 400, 470, 473, 477, 480, 481, 484, 515, 518, 521, 522, 525)),
)  # fmt: skip


def gpcr_spec(key: str, letter: str, numbering: str, entry: str, accession: str, name: str,
              regions: tuple[RegionDef, ...]) -> dict:  # fmt: skip
    """A GPCR class whose cutoff is set apart from the other classes (:func:`set_apart`) and
    whose E-values are for chains with a receptor's composition between TM1 and TM7: the large
    extracellular domains would hide how greasy the helices are."""
    return {"key": key, "title": f"GPCR class {letter}", "version": "1", "numbering": numbering,
            "reference_name": f"human {name}", "reference": ("uniprot", f"{accession}.fasta"),
            "offset": 1, "seeds": (), "gpcrdb": entry, "regions": regions,
            "set_apart": True}  # fmt: skip


GPCR_B1 = gpcr_spec("gpcr_b1", "B1 (secretin)", "class B (Wootten)", "glp1r_human", "P43220",
                    "GLP-1R", GPCR_B1_REGIONS)  # fmt: skip
GPCR_B2 = gpcr_spec("gpcr_b2", "B2 (adhesion)", "class B (Wootten)", "agrl3_human", "Q9HAR2",
                    "ADGRL3", GPCR_B2_REGIONS)  # fmt: skip
GPCR_B1["helices"] = "12345678"
GPCR_C = gpcr_spec("gpcr_c", "C", "class C (Pin)", "grm5_human", "P41594", "mGlu5",
                   GPCR_C_REGIONS)  # fmt: skip
GPCR_F = gpcr_spec("gpcr_f", "F", "class F (Wang)", "smo_human", "Q99835", "Smoothened",
                   GPCR_F_REGIONS)  # fmt: skip
GPCR_F["helices"] = "12345678"

#: The Venus flytrap of the class C receptors, in human mGlu5's UniProt numbering (P41594). Its two
#: lobes cross three times; 1EWK's closed and open copies of mGlu1 show where (``vft_bench.py
#: lobes``). The pocket is what lies within 5 Å of glutamate in 3LMK (``vft_bench.py pocket``)
LOBE_1, LOBE_2 = (90, 140, 220), (235, 160, 70)
VFT_REGIONS = (
    RegionDef("lobe1a", "Lobe 1, first part", SEGMENT, 25, 196, LOBE_1),
    RegionDef("lobe2a", "Lobe 2, first part", SEGMENT, 197, 330, LOBE_2),
    RegionDef("lobe1b", "Lobe 1, second part", SEGMENT, 331, 466, LOBE_1),
    RegionDef("lobe2b", "Lobe 2, second part", SEGMENT, 467, 495, LOBE_2),
    RegionDef("hinge", "Hinge", SITE, 195, 468, (150, 90, 210), members=(
        195, 196, 197, 198, 329, 330, 331, 332, 465, 466, 467, 468)),
    RegionDef("pocket", "Amino-acid pocket", SITE, 64, 396, (0, 210, 190), members=(
        64, 100, 150, 151, 152, 173, 174, 175, 176, 223, 305, 306, 310, 396)),
)  # fmt: skip
VFT = {
    "key": "vft",
    "title": "GPCR class C Venus flytrap",
    "version": "1",
    "numbering": "mGlu5",
    "reference_name": "human mGlu5",
    "reference": ("uniprot", "P41594.fasta"),
    "offset": 1,
    "seeds": ("PF01094",),
    "flytrap": True,
    "regions": VFT_REGIONS,
}

#: nuclear receptor regions in human ERα's UniProt numbering (P03372), the literature's own.
#: The DBD: its zinc ligands, the P- and D-boxes (Schwabe et al., Cell 1993, 75, 567) and the
#: helices as deposited in 1HCQ (its residue 25 is ERα 203)
NR_DBD_REGIONS = (
    RegionDef("finger1", "Zinc finger 1", SEGMENT, 185, 205, (90, 190, 70)),
    RegionDef("zinc1", "Zinc 1 cysteines", MOTIF, 185, 205, (230, 200, 40), "CCCC",
              (185, 188, 202, 205)),
    RegionDef("recognition", "Recognition helix", SEGMENT, 203, 213, (230, 60, 60)),
    RegionDef("p_box", "P-box", SITE, 203, 207, (255, 0, 255), members=(203, 204, 207)),
    RegionDef("finger2", "Zinc finger 2", SEGMENT, 221, 240, (40, 170, 200)),
    RegionDef("zinc2", "Zinc 2 cysteines", MOTIF, 221, 240, (255, 150, 0), "CCCC",
              (221, 227, 237, 240)),
    RegionDef("d_box", "D-box", SEGMENT, 222, 226, (150, 90, 210)),
    RegionDef("helix2", "Helix 2", SEGMENT, 241, 248, (70, 100, 220)),
)  # fmt: skip
NR_DBD = {
    "key": "nr_dbd",
    "title": "Nuclear receptor DBD",
    "version": "1",
    "numbering": "ERα",
    "reference": ("uniprot", "P03372.fasta"),
    "offset": 1,
    "seeds": ("PF00105",),
    "regions": NR_DBD_REGIONS,
}
#: the LBD: the helices of the canonical fold (Wurtz et al., Nat. Struct. Biol. 1996, 3, 87;
#: Brzozowski et al., Nature 1997, 389, 753) with the extents deposited in 1ERE. The ligand
#: pocket is what lies within 5 Å of estradiol in 1GWR, and the AF-2 groove within 4 Å of the
#: TIF2 peptide there (``domain_bench.py contacts``). H1, H6 and the β-sheet (with the pocket's
#: F404, and M421) are left out: they differ too much between receptors to be placed (f5-review)
NR_LBD_REGIONS = (
    RegionDef("h3", "H3", SEGMENT, 339, 363, (240, 140, 40)),
    RegionDef("h45", "H4/H5", SEGMENT, 372, 394, (230, 200, 40)),
    RegionDef("h7", "H7", SEGMENT, 421, 437, (90, 190, 70)),
    RegionDef("h8", "H8", SEGMENT, 442, 455, (40, 190, 150)),
    RegionDef("h9", "H9", SEGMENT, 466, 492, (40, 170, 200)),
    RegionDef("h1011", "H10/H11", SEGMENT, 497, 530, (70, 100, 220)),
    RegionDef("h12", "H12 (AF-2)", SEGMENT, 538, 546, (150, 90, 210)),
    RegionDef("pocket", "Ligand pocket", SITE, 343, 525, (0, 210, 190), members=(
        343, 346, 347, 349, 350, 353, 384, 387, 388, 391, 394, 424, 428, 521, 524,
        525)),
    RegionDef("groove", "Coactivator groove", SITE, 355, 543, (255, 130, 180), members=(
        355, 358, 362, 372, 375, 376, 379, 380, 539, 542, 543)),
    RegionDef("clamp", "Charge clamp", MOTIF, 362, 542, (255, 0, 255), "KE", (362, 542)),
)  # fmt: skip
NR_LBD = {
    "key": "nr_lbd",
    "title": "Nuclear receptor LBD",
    "version": "1",
    "numbering": "ERα",
    "reference": ("uniprot", "P03372.fasta"),
    "offset": 1,
    "seeds": ("PF00104",),
    "regions": NR_LBD_REGIONS,
    # Pfam's domain runs from H3 to H11 only, and places ERα's H6 and H7 off by a residue or two
    "structural": True,
}

#: protease regions in the numbering of each family's archetype. The subsites are the residues
#: within 5 Å of the inhibitor's P residues in the complexes named (``domain_bench.py
#: contacts``), with the pocket's floor where a small side chain leaves it untouched
TRIAD, OXYANION = (230, 40, 40), (255, 170, 0)
S1, S2, S3 = (40, 120, 230), (60, 180, 90), (150, 90, 210)
#: chymotrypsin (P00766; its UniProt numbering is the literature's). 1CHO, with turkey
#: ovomucoid's third domain; the S1 pocket as in Hedstrom, Chem. Rev. 2002, 102, 4501. S3/S4
#: leaves out 174, 175 and 218, in loops that differ too much from one protease to the next
TRYPSIN_REGIONS = (
    RegionDef("triad", "Catalytic triad", MOTIF, 57, 195, TRIAD, "HDS", (57, 102, 195)),
    RegionDef("oxyanion", "Oxyanion hole", RESIDUE, 193, 193, OXYANION, "G"),
    RegionDef("s1_floor", "S1 residue 189", RESIDUE, 189, 189, (255, 0, 255)),
    RegionDef("s1", "S1 pocket", SITE, 189, 228, S1,
              members=(189, 190, 191, 192, 214, 215, 216, 226, 228)),
    RegionDef("s2", "S2", SITE, 57, 215, S2, members=(57, 99, 214, 215)),
    RegionDef("s34", "S3/S4", SITE, 172, 217, S3, members=(172, 215, 216, 217)),
)  # fmt: skip
TRYPSIN = {
    "key": "trypsin",
    "title": "Trypsin-like serine protease",
    "version": "1",
    "numbering": "chymotrypsin",
    "reference": ("uniprot", "P00766.fasta"),
    "offset": 1,
    "seeds": ("PF00089",),
    "regions": TRYPSIN_REGIONS,
    "structural": True,  # Pfam's own alignment misplaces the loops
}
#: papain, numbered from the mature enzyme's first residue (P00784's 134th). 1PE6 (E-64c) and
#: 1POP (leupeptin); S2 with 205, its floor (Turk et al., BBA 2012, 1824, 68)
PAPAIN_REGIONS = (
    RegionDef("triad", "Catalytic triad", MOTIF, 25, 175, TRIAD, "CHN", (25, 159, 175)),
    RegionDef("oxyanion", "Oxyanion hole", RESIDUE, 19, 19, OXYANION, "Q"),
    RegionDef("s1", "S1", SITE, 23, 65, S1, members=(23, 24, 64, 65)),
    RegionDef("s2", "S2 pocket", SITE, 66, 205, S2,
              members=(66, 67, 68, 133, 157, 158, 160, 205)),
    RegionDef("s3", "S3", SITE, 61, 67, S3, members=(61, 66, 67)),
)  # fmt: skip
PAPAIN = {
    "key": "papain",
    "title": "Papain-like cysteine protease",
    "version": "1",
    "numbering": "papain",
    "reference": ("uniprot", "P00784.fasta"),
    "trim": 133,
    "offset": 1,
    "seeds": ("PF00112",),
    "regions": PAPAIN_REGIONS,
}
#: pepsin, numbered from the mature enzyme's first residue (porcine, P00791's 60th). 1PSO, with
#: pepstatin; S4 (12) and S2's 287 and 289 are left out, for most of the family has nothing there
PEPSIN_REGIONS = (
    RegionDef("dtg1", "DTG 32–34", MOTIF, 32, 34, TRIAD, "DTG"),
    RegionDef("dtg2", "DTG 215–217", MOTIF, 215, 217, (255, 110, 0), "DTG"),
    RegionDef("flap", "Flap", SEGMENT, 72, 81, (230, 200, 40)),
    RegionDef("tyr75", "Tyr75", RESIDUE, 75, 75, (255, 0, 255), "Y"),
    RegionDef("s1", "S1", SITE, 30, 120, S1, members=(30, 75, 111, 117, 120)),
    RegionDef("s2", "S2", SITE, 76, 300, S2, members=(76, 77, 218, 222, 300)),
    RegionDef("s3", "S3", SITE, 13, 220, S3, members=(13, 219, 220)),
    RegionDef("s1p", "S1′/S2′", SITE, 35, 291, (0, 200, 220),
              members=(35, 73, 74, 128, 189, 291)),
)  # fmt: skip
PEPSIN = {
    "key": "pepsin",
    "title": "Pepsin-like aspartic protease",
    "version": "1",
    "numbering": "pepsin",
    "reference": ("uniprot", "P00791.fasta"),
    "trim": 59,
    "offset": 1,
    "seeds": ("PF00026",),
    "regions": PEPSIN_REGIONS,
}
#: small GTPases in KRAS's numbering (isoform 4B, P01116-2). The switches as the KRAS literature
#: usually bounds them (30-38, 60-76). The nucleotide pocket is what lies within 5 Å of GppNHp in
#: 6GOD, the switch II pocket what lies within 5 Å of sotorasib in 6OIM (``domain_bench.py
#: contacts``). The hotspots' letters are Ras's own: most Rab proteins have another at 12
RAS_NEAR = 0.8  # KRAS, HRAS and NRAS are over 90% identical, the next relatives under 65%
RAS_REGIONS = (
    RegionDef("p_loop", "P-loop", MOTIF, 10, 17, (255, 170, 0), "GxxxxGK"),
    RegionDef("switch1", "Switch I", SEGMENT, 30, 38, (230, 60, 60)),
    RegionDef("switch2", "Switch II", SEGMENT, 60, 76, (40, 120, 230)),
    RegionDef("dxxg", "DxxG", MOTIF, 57, 60, (255, 110, 0), "DxxG"),
    RegionDef("nkxd", "NKxD", MOTIF, 116, 119, (150, 90, 210), "NKxD"),
    RegionDef("sak", "SAK", MOTIF, 145, 147, (130, 70, 30), "SAx"),
    RegionDef("g12", "Residue 12", RESIDUE, 12, 12, (255, 0, 255), "G", near=RAS_NEAR),
    RegionDef("g13", "Residue 13", RESIDUE, 13, 13, (255, 0, 255), "G", near=RAS_NEAR),
    RegionDef("q61", "Residue 61", RESIDUE, 61, 61, (255, 0, 255), "Q", near=RAS_NEAR),
    RegionDef("nucleotide", "Nucleotide pocket", SITE, 10, 147, (0, 210, 190), members=(
        10, 11, 12, 13, 14, 15, 16, 17, 18, 28, 29, 30, 31, 32, 33, 34, 35, 57, 58, 59, 60, 116,
        117, 119, 120, 144, 145, 146, 147)),
    RegionDef("switch2_pocket", "Switch II pocket", SITE, 9, 103, (60, 180, 90), members=(
        9, 10, 11, 12, 13, 16, 34, 58, 59, 60, 61, 62, 63, 68, 69, 72, 92, 95, 96, 99, 100, 103)),
)  # fmt: skip
RAS = {
    "key": "ras",
    "title": "Ras-like small GTPase",
    "version": "1",
    "numbering": "KRAS",
    "reference_name": "human KRAS",
    "reference": ("uniprot", "P01116-2.fasta"),
    "offset": 1,
    "seeds": ("PF00071",),
    "regions": RAS_REGIONS,
    "structural": True,  # Pfam's domain starts at residue 5 and slips by one at 121 and 122
    "outsiders": True,  # other GTP-binding proteins share the fold and its P-loop
    "fill": True,  # the switches move from one member's model to the next
}

SPECS = {s["key"]: s for s in (KINASE, GPCR_A, GPCR_B1, GPCR_B2, GPCR_C, GPCR_F, VFT,
                                      NR_DBD, NR_LBD, TRYPSIN, PAPAIN, PEPSIN, RAS)}  # fmt: skip

NOTICE = """\
chemsuite's family data (the *.json files beside this notice)

Profiles are built from Pfam seed alignments, which Pfam makes available under the Creative
Commons Zero licence (CC0 1.0): {seeds}.
  Mistry J. et al. Pfam: The protein families database in 2021. Nucleic Acids Res. 2021, 49,
  D412-D419.
  Paysan-Lafosse T. et al. The Pfam protein families database: embracing AI/ML. Nucleic Acids
  Res. 2025, 53, D523-D534.

Reference sequences are from UniProtKB: {references}.
  UniProt's copyright statement, reproduced as it asks:
    We have chosen to apply the Creative Commons Attribution 4.0 International
    (CC BY 4.0) License (https://creativecommons.org/licenses/by/4.0/) to all
    copyrightable parts of our databases.

    All databases and documents in the UniProt FTP directory may be copied and
    redistributed freely, without advance permission, provided that this copyright
    statement is reproduced with each copy.
  The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2025. Nucleic Acids
  Res. 2025, 53, D609-D617.

{credits}The profiles, column maps and null-model parameters were computed from these by
scripts/build_families.py in chemsuite; region extents are cited there.
"""

#: credits for data a family was built with beyond Pfam and UniProt
CREDITS = {
    "alphafold": """\
The nuclear receptor LBD, trypsin-like protease, class C GPCR flytrap and Ras-like small GTPase
profiles (nr_lbd.json, trypsin.json, vft.json, ras.json) are computed from superposed
AlphaFold DB models of human members, (c) DeepMind Technologies Limited, licensed under the
Creative Commons Attribution 4.0 International licence (CC BY 4.0). None of the models is
included.
  Varadi M. et al. AlphaFold Protein Structure Database in 2024. Nucleic Acids Res. 2024, 52,
  D368-D375.
  Jumper J. et al. Highly accurate protein structure prediction with AlphaFold. Nature 2021,
  596, 583-589.

""",
    "gpcrdb": """\
The GPCR profiles and helices (gpcr_a.json, gpcr_b1.json, gpcr_b2.json, gpcr_c.json,
gpcr_f.json) are computed from GPCRdb's residue tables of {receptors} human receptors (their
sequences are UniProtKB's), whose data is licensed under the Creative Commons Attribution 4.0
International licence (CC BY 4.0).
  Pandy-Szekeres G. et al. GPCRdb in 2023: state-specific structure models using AlphaFold2
  and new ligand resources. Nucleic Acids Res. 2023, 51, D395-D402.

""",
}


# --- reading -----------------------------------------------------------------------------


def read_stockholm(path: Path) -> tuple[str, list[str]]:
    """The seed's accession with version and its aligned rows, uppercase, ``-`` for gaps."""
    accession, rows = "", {}
    for line in path.read_text().splitlines():
        if line.startswith("#=GF AC"):
            accession = line.split()[2]
        elif line and not line.startswith(("#", "//")):
            name, letters = line.split()
            rows[name] = rows.get(name, "") + letters
    return accession, [r.upper().replace(".", "-") for r in rows.values()]


def read_fasta(path: Path) -> str:
    return "".join(line.strip() for line in path.read_text().splitlines()[1:])


def reference_of(spec: dict) -> str:
    """The reference sequence, without the residues before the mature protein's first."""
    return read_fasta(SAMPLES.joinpath(*spec["reference"]))[spec.get("trim", 0) :]


# --- profiles ----------------------------------------------------------------------------


def henikoff(codes: np.ndarray) -> np.ndarray:
    """Position-based weights of the rows of ``codes`` (sequences x columns, -1 gaps)."""
    weights = np.zeros(len(codes))
    for column in codes.T:
        present = column >= 0
        kinds, counts = np.unique(column[present], return_counts=True)
        if len(kinds) < 1:
            continue
        per = dict(zip(kinds.tolist(), counts.tolist(), strict=True))
        weights[present] += [1.0 / (len(kinds) * per[c]) for c in column[present].tolist()]
    return weights / weights.sum()


def encode_rows(rows: list[str]) -> np.ndarray:
    table = matrices.matrix()
    out = np.full((len(rows), len(rows[0])), -1, np.int64)
    for k, row in enumerate(rows):
        present = np.array([ch != "-" for ch in row])
        out[k, present] = table.encode(row.replace("-", ""))
    out[out >= 20] = -1  # B, Z, X and stops count as gaps in the frequencies
    return out


def build_profile(name: str, rows: list[str], ref_number: np.ndarray | None,
                  match: np.ndarray | None = None) -> Profile:  # fmt: skip
    """A profile over the *match* columns of *rows* (those most rows have a letter in)."""
    codes = encode_rows(rows)
    letters_present = np.array([[ch != "-" for ch in r] for r in rows])
    if match is None:
        match = letters_present.mean(axis=0) > 0.5
    weights = henikoff(codes[:, match])
    m = codes[:, match]
    width = m.shape[1]
    freqs = np.zeros((width, 20))
    occupancy = np.zeros(width)
    for k in range(len(rows)):
        present = m[k] >= 0
        np.add.at(freqs, (np.flatnonzero(present), m[k][present]), weights[k])
        occupancy[present] += weights[k]
    # inserts: residues in non-match columns between match columns i - 1 and i
    boundary = np.cumsum(match)  # match columns at or before each alignment column
    insert = np.zeros(width + 1)
    for k in range(len(rows)):
        between = ~match & letters_present[k]
        seen = np.unique(boundary[between])
        insert[seen] += weights[k]
    distinct = np.mean([(f > 0).sum() for f in freqs])  # PSI-BLAST's Neff
    alpha = max(distinct - 1.0, 0.0)
    p = np.asarray(matrices.background(), np.float64)
    _, odds = matrices.odds()
    conditional = p[:, None] * odds[:20, :20]  # P(a | b) = p_a exp(lambda S_ab), columns b
    observed = freqs / np.maximum(freqs.sum(axis=1, keepdims=True), 1e-12)
    pseudo = observed @ conditional.T
    q = (alpha * observed + BETA * pseudo) / (alpha + BETA)
    scores = np.full((width, 24), -1.0)
    scores[:, :20] = 2.0 * np.log2(q / p)
    scores[:, 20] = 2.0 * np.log2((q[:, 2] + q[:, 3]) / (p[2] + p[3]))  # B: N or D
    scores[:, 21] = 2.0 * np.log2((q[:, 5] + q[:, 6]) / (p[5] + p[6]))  # Z: Q or E
    scores[:, 22] = 0.0  # X
    scores[:, 23] = -4.0  # a stop: BLOSUM62's own score for it
    insert_open = GAP_OPEN * np.maximum(1.0 - insert, INSERT_FLOOR)
    return Profile(
        name=name,
        scores=np.round(scores, 3),
        insert_open=np.round(insert_open, 3),
        delete_occ=np.round(np.clip(occupancy, 0.05, 1.0), 3),
        ref_number=np.full(width, -1, np.int64) if ref_number is None else ref_number,
        lam=1.0,
        k=1.0,
    )


def family_of(spec: dict, reference: str, profiles: tuple[Profile, ...]) -> Family:
    return Family(spec["key"], spec["title"], spec["version"], spec["numbering"], reference,
                  profiles, spec["regions"], spec.get("threshold", THRESHOLD), GAP_OPEN, GAP_EXTEND,
                  spec["offset"], dict(spec.get("generic", {})),
                  spec.get("reference_name", ""))  # fmt: skip


def place_reference(profile: Profile, reference: str, spec: dict) -> tuple[np.ndarray, str]:
    """Each column's reference number, and the reference's row in the seed's match columns."""
    family = family_of(spec, reference, (profile,))
    codes = matrices.matrix().encode(reference)
    masked = np.zeros(len(codes), bool)
    _, rows, cols = search.align(profile, codes, masked, family, local=False)
    ref_number = np.full(profile.width, -1, np.int64)
    both = (rows >= 0) & (cols >= 0)
    ref_number[rows[both]] = cols[both] + spec["offset"]
    row = "".join(reference[n - spec["offset"]] if n >= 0 else "-" for n in ref_number)
    return ref_number, row


def with_reference(rows: list[str], ref_row: str) -> list[str]:
    """The seed with the reference's match-column row added (it has no inserts there)."""
    match = np.array([[ch != "-" for ch in r] for r in rows]).mean(axis=0) > 0.5
    out = list(rows)
    letters = iter(ref_row)
    out.append("".join(next(letters) if is_match else "-" for is_match in match))
    return out


# --- GPCRdb's alignment --------------------------------------------------------------------


def gpcrdb_rows(spec: dict) -> dict[str, list[dict]]:
    """GPCRdb's residue tables of the receptors the profile is built from: for class A
    the benchmark's tune half and the members of Pfam's 7tm_1 seed, whose test half is never
    read here; every human receptor of the small classes, or the spec's own ``receptors``
    (cross-validation)."""
    from gpcr_bench import training  # scripts/review

    return {name: gpcrdb_table(name) for name in spec.get("receptors") or training(spec["key"])}


def gpcrdb_table(name: str) -> list[dict]:
    path = SAMPLES / "gpcr" / "residues" / f"{name}.json"
    return json.loads(path.read_text(encoding="utf-8"))


def gpcrdb_row(table: list[dict]) -> tuple[list, dict[str, list[int]]]:
    """Each residue with its column ``(helix, number)`` (None between columns), and the
    sequence-based numbers of each helix, from x.50."""
    row: list[tuple[str, tuple[str, int] | None]] = []
    spans: dict[str, list[int]] = {}
    for residue in table:
        number = residue["display_generic_number"] or ""
        helix, _, column = number.replace(".", "x", 1).replace("x", " ", 1).partition(" ")
        if not helix.isdigit():  # none, or an adhesion receptor's GAIN domain (B.S1.50)
            row.append((residue["amino_acid"], None))
            continue
        sequence, _, column = column.partition("x")
        key = (helix, int(column)) if len(column) == 2 else None
        row.append((residue["amino_acid"], key))
        if len(helix) == 1:
            spans.setdefault(helix, []).append(int(sequence) - 50)
    return row, spans


def gpcrdb_profile(spec: dict, reference: str) -> tuple[Profile, dict, np.ndarray]:
    """The profile over GPCRdb's structure-corrected columns (``3.50x50``: a bulge, ``x461``,
    is an insertion), the generic segments, and the receptors' composition."""
    tables = gpcrdb_rows(spec)
    counts: dict[tuple[str, int], int] = {}
    reach: dict[str, list[tuple[int, int]]] = {}
    placed: dict[str, list[tuple[str, tuple[str, int] | None]]] = {}
    for name, table in tables.items():
        row, spans = gpcrdb_row(table)
        for _, key in row:
            if key is not None:
                counts[key] = counts.get(key, 0) + 1
        for helix, places in spans.items():
            reach.setdefault(helix, []).append((-min(places), max(places)))
        placed[name] = row
    order = {h: k for k, h in enumerate(["1", "12", "2", "23", "3", "34", "4", "45", "5", "6",
                                         "7", "8"])}  # fmt: skip
    columns = sorted((c for c, n in counts.items() if n > len(tables) / 2),
                     key=lambda c: (order[c[0]], c[1]))  # fmt: skip
    where = {c: k for k, c in enumerate(columns)}
    # an alignment column for each profile column, and one between each two for what is inserted
    rows, lengths = [], np.zeros((len(tables), len(columns) + 1))
    for k, row in enumerate(placed.values()):
        letters = ["-"] * (2 * len(columns) + 1)
        last = -1
        for letter, key in row:
            if key in where:
                last = where[key]
                letters[2 * last + 1] = letter
            else:
                letters[2 * last + 2] = letter
                lengths[k, last + 1] += 1
        rows.append("".join(letters))
    match = np.arange(2 * len(columns) + 1) % 2 == 1
    ref_number = np.full(len(columns), -1, np.int64)
    mine, _ = gpcrdb_row(gpcrdb_table(spec["gpcrdb"]))  # it may be left out of the receptors
    assert "".join(letter for letter, _ in mine) == reference
    for n, (_, key) in enumerate(mine):
        if key in where:
            ref_number[where[key]] = n + spec["offset"]
    profile = build_profile(
        f"GPCRdb {spec['title'].removeprefix('GPCR ')}", rows, ref_number, match
    )
    profile = replace(profile, insert_extend=np.round(loop_costs(lengths), 3))
    generic = {}
    for helix in spec.get("helices", HELICES):
        x50 = int(ref_number[where[(helix, 50)]])
        before, after = (int(np.median(side)) for side in zip(*reach[helix], strict=True))
        generic[helix] = (x50, before, after)
    counted = ""
    for row in placed.values():
        inside = [k for k, (_, key) in enumerate(row) if key is not None and key[0] in "1234567"]
        whole = "set_apart" not in spec
        lo, hi = (0, len(row)) if whole else (inside[0], inside[-1] + 1)
        counted += "".join(letter for letter, _ in row[lo:hi])
    codes = matrices.matrix().encode(counted)
    composition = np.bincount(codes[codes < 20], minlength=20).astype(np.float64)
    print(f"  {len(tables)} receptors, {len(columns)} columns, segments {generic}")
    return profile, generic, composition


def gpcr_family(spec: dict, others: list[str]) -> tuple[Family, dict]:
    """The calibrated family of a GPCR class, and *spec* with its helices and cutoff: *others*
    are the sequences of the other classes' receptors it is set apart from."""
    reference = reference_of(spec)
    profile, generic, composition = gpcrdb_profile(spec, reference)
    spec = {**spec, "generic": generic}
    family = family_of(spec, reference, (profile,))
    lam, k = calibrate(profile, family, composition)
    if "set_apart" in spec:
        family = family_of(spec, reference, (replace(profile, lam=lam, k=k),))
        spec["threshold"] = set_apart(family, others)
    return family_of(spec, reference, (replace(profile, lam=lam, k=k),)), spec


def set_apart(family: Family, others: list[str]) -> float:
    """The cutoff that keeps *others* out: a power of ten, at least ten times below the best
    E-value any of them reaches, and never above :data:`THRESHOLD`. Decided before any receptor
    was scored (f7-review)."""
    best = THRESHOLD
    for letters in others:
        codes = matrices.matrix().encode(letters)
        hit = search.best_hit(codes, np.zeros(len(codes), bool), family)
        best = best if hit is None else min(best, hit.evalue)
    if best >= THRESHOLD:
        return THRESHOLD
    return float(f"1e{int(np.floor(np.log10(best))) - 1}")


# --- alignments from structures -------------------------------------------------------------


def filled(numbers: dict[int, int]) -> dict[int, int]:
    """*numbers* with the gaps filled where a member has as many residues as the reference
    between two placed ones: a loop that moves is off the crystal's but pairs one way only."""
    out = dict(numbers)
    for (k, n), (after, wanted) in pairwise(sorted(numbers.items())):
        if after - k == wanted - n:
            out |= {k + step: n + step for step in range(1, after - k)}
    return out


def structural_profile(spec: dict, reference: str, members: dict | None = None) -> Profile:
    """The profile over the reference's own residues, from the members ``domain_bench.py``
    superposed on its crystal structure: each member's residue in the column of the reference
    residue it lies on. The benchmark's test half is never read here. *members* are those to
    build from instead, the reference only if it is among them."""
    if members is None:
        from domain_bench import aligned  # scripts/review

        members = aligned(spec["key"])
        members["reference"] = (reference, {k: k + spec["offset"] for k in range(len(reference))})
    if spec.get("fill"):
        members = {a: (letters, filled(numbers)) for a, (letters, numbers) in members.items()}
    counts: dict[int, int] = {}
    for _, numbers in members.values():
        for n in numbers.values():
            counts[n] = counts.get(n, 0) + 1
    columns = sorted(n for n, seen in counts.items() if seen > len(members) / 2)
    where = {n: k for k, n in enumerate(columns)}
    rows, lengths = [], np.zeros((len(members), len(columns) + 1))
    for m, (sequence, numbers) in enumerate(members.values()):
        letters = ["-"] * (2 * len(columns) + 1)
        placed = sorted((k, where[n]) for k, n in numbers.items() if n in where)
        for (k, column), (after, _) in pairwise([*placed, (placed[-1][0] + 1, 0)]):
            letters[2 * column + 1] = sequence[k]
            if after > k + 1:
                letters[2 * column + 2] = sequence[k + 1]
                lengths[m, column + 1] = after - k - 1
        rows.append("".join(letters))
    match = np.arange(2 * len(columns) + 1) % 2 == 1
    print(f"  {spec['key']}: {len(members)} structures, {len(columns)} columns")
    profile = build_profile(f"{spec['title']} structures", rows, np.array(columns), match)
    return replace(profile, insert_extend=np.round(loop_costs(lengths), 3))


def flytrap_family(spec: dict, members: dict, others: list[str]) -> Family:
    """The calibrated family of the class C receptors' Venus flytrap, from the *members*
    ``vft_bench.py`` superposed lobe by lobe, set apart from the *others*."""
    reference = reference_of(spec)
    profile = structural_profile(spec, reference, members)
    lam, k = calibrate(profile, family_of(spec, reference, (profile,)))
    profile = replace(profile, lam=lam, k=k)
    cutoff = set_apart(family_of(spec, reference, (profile,)), others)
    return family_of({**spec, "threshold": cutoff}, reference, (profile,))


def loop_costs(lengths: np.ndarray) -> np.ndarray:
    """What lengthening an insertion costs at each column boundary, from the *lengths* (rows
    x boundaries) of the family's own: a loop of mean length m goes on with probability
    m / (m + 1) at each residue. Where most have none, the full cost."""
    extend = np.full(lengths.shape[1], GAP_EXTEND)
    for k in range(1, lengths.shape[1] - 1):
        seen = lengths[:, k][lengths[:, k] > 0]
        if len(seen) > len(lengths) / 2:
            extend[k] = min(2.0 * np.log2((seen.mean() + 1) / seen.mean()), GAP_EXTEND)
    return extend


# --- the null model ----------------------------------------------------------------------


def calibrate(
    profile: Profile, family: Family, composition: np.ndarray | None = None
) -> tuple[float, float]:
    """Gumbel lambda and K of the local score on random sequences, at several lengths: of
    BLOSUM62's background, or of the family's own *composition*, for membrane proteins, whose
    hydrophobic stretches score against any other membrane protein's."""
    from scipy import stats

    rng = np.random.default_rng(NULL_SEED)
    p = composition if composition is not None else matrices.background()
    p = np.asarray(p, np.float64)
    p = p / p.sum()
    scores = {}
    for length in NULL_LENGTHS:
        values = []
        for _ in range(NULL_SAMPLES):
            codes = rng.choice(20, size=length, p=p).astype(np.int64)
            score, _, _ = search.local_score(profile, codes, np.zeros(length, bool), family)
            values.append(score)
        scores[length] = np.asarray(values)
    lam = float(np.median([1.0 / stats.gumbel_r.fit(v)[1] for v in scores.values()]))
    ks = []
    for length, values in scores.items():
        mu = -np.log(np.mean(np.exp(-lam * values))) / lam  # the location, lambda fixed
        ks.append(np.exp(lam * mu) / (profile.width * length))
        print(f"  {profile.name} n={length}: mean {values.mean():.1f}, K {ks[-1]:.3g}")
    return lam, float(max(ks))


# --- writing -----------------------------------------------------------------------------


def pfam_profile(pf: str, reference: str, spec: dict) -> Profile:
    """The profile of one Pfam seed with the reference added, not calibrated."""
    accession, rows = read_stockholm(SAMPLES / "seeds" / f"{pf}.sto")
    first = build_profile(accession, rows, None)
    _, ref_row = place_reference(first, reference, spec)
    rows = with_reference(rows, ref_row)
    profile = build_profile(accession, rows, None)
    ref_number, _ = place_reference(profile, reference, spec)
    return build_profile(accession, rows, ref_number)


def pfam_family(key: str) -> Family:
    """Family *key* on Pfam's own seed: where ``domain_bench.py`` starts its superpositions."""
    spec = SPECS[key]
    reference = reference_of(spec)
    return family_of(spec, reference, tuple(
        replace(pfam_profile(pf, reference, spec), lam=0.27, k=0.08)
        for pf in spec["seeds"]))  # fmt: skip


def build(spec: dict) -> dict:
    reference = reference_of(spec)
    profiles = []
    made = ([] if "flytrap" in spec else
            [structural_profile(spec, reference)] if "structural" in spec
            else [pfam_profile(pf, reference, spec) for pf in spec["seeds"]])  # fmt: skip
    for profile in made:
        family = family_of(spec, reference, (profile,))
        lam, k = calibrate(profile, family)
        profiles.append((profile, lam, k))
        check_anchors(profile, reference, spec)
    if spec.get("outsiders"):
        from domain_bench import outsiders  # scripts/review

        ((profile, lam, k),) = profiles
        family = family_of(spec, reference, (replace(profile, lam=lam, k=k),))
        cutoff = set_apart(family, list(outsiders(spec["key"])[0].values()))
        spec = {**spec, "threshold": cutoff}
        print(f"  {spec['key']}: cutoff {cutoff:g}")
    if "flytrap" in spec:
        import vft_bench  # scripts/review

        family = flytrap_family(spec, vft_bench.aligned(), list(vft_bench.relatives().values()))
        spec = {**spec, "threshold": family.threshold}
        (profile,) = family.profiles
        profiles.append((profile, profile.lam, profile.k))
        check_anchors(profile, reference, spec)
        print(f"  {spec['key']}: cutoff {family.threshold:g}")
    if "gpcrdb" in spec:
        from gpcr_bench import other_classes  # scripts/review

        family, spec = gpcr_family(spec, other_classes(spec["key"]))
        (profile,) = family.profiles
        profiles.append((profile, profile.lam, profile.k))
        check_anchors(profile, reference, spec)
        print(f"  {spec['key']}: cutoff {family.threshold:g}")
    return {
        "format": data.FORMAT,
        "key": spec["key"],
        "title": spec["title"],
        "version": spec["version"],
        "numbering": spec["numbering"],
        **({"reference_name": spec["reference_name"]} if "reference_name" in spec else {}),
        "reference": reference,
        "offset": spec["offset"],
        "generic": {k: list(v) for k, v in spec.get("generic", {}).items()},
        "threshold": spec.get("threshold", THRESHOLD),
        "gap_open": GAP_OPEN,
        "gap_extend": GAP_EXTEND,
        "letters": matrices.matrix().letters,
        "regions": [
            {
                "key": r.key,
                "title": r.title,
                "kind": r.kind,
                "first": r.first,
                "last": r.last,
                "rgb": list(r.rgb),
                "motif": r.motif,
                **({"members": list(r.members)} if r.members else {}),
                **({"segment": r.segment} if r.segment else {}),
                **({"between": list(r.between)} if r.between else {}),
                **({"near": r.near} if r.near else {}),
            }
            for r in spec["regions"]
        ],  # fmt: skip
        "profiles": [
            {
                "name": p.name,
                "lam": round(lam, 6),
                "k": float(f"{k:.6g}"),
                "scores": p.scores.tolist(),
                "insert_open": p.insert_open.tolist(),
                **({} if p.insert_extend is None else {"insert_extend": p.insert_extend.tolist()}),
                "delete_occ": p.delete_occ.tolist(),
                "ref_number": p.ref_number.tolist(),
            }
            for p, lam, k in profiles
        ],  # fmt: skip
    }


def check_anchors(profile: Profile, reference: str, spec: dict) -> None:
    """Every region number must land on a column of the profile, or no chain can be given it."""
    placed = set(profile.ref_number.tolist())
    for region in spec["regions"]:
        if region.segment or region.between:  # counted on the chain, not read off the profile
            continue
        lost = [n for n in region.numbers if n not in placed]
        if lost:
            print(f"  {profile.name}: {region.title} numbers off the profile: {lost}")
        if region.motif:
            letters = "".join(reference[n - spec["offset"]] for n in region.numbers)
            print(f"  {profile.name}: {region.title} {letters} (motif {region.motif})")
    for name, (x50, _, _) in spec.get("generic", {}).items():
        where = "" if x50 in placed else " (off the profile)"
        print(f"  {profile.name}: {name}.50 is {reference[x50 - spec['offset']]}{x50}{where}")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    seeds, references, credits = [], [], []
    with ProcessPoolExecutor(4) as pool:
        documents = list(pool.map(build, SPECS.values()))
    for spec, document in zip(SPECS.values(), documents, strict=True):
        text = json.dumps(document, separators=(",", ":"), ensure_ascii=False) + "\n"
        path = OUT / f"{spec['key']}.json"
        path.write_text(text, encoding="utf-8", newline="\n")
        sha = hashlib.sha256(path.read_bytes()).hexdigest()
        print(f"{path.name}: {path.stat().st_size} bytes, SHA-256 {sha}")
        if not {"gpcrdb", "structural", "flytrap"} & set(spec):
            seeds += [p["name"] for p in document["profiles"]]
        name = spec["reference"][1].split(".")[0]
        if name not in references:
            references.append(name)
        if ("structural" in spec or "flytrap" in spec) and CREDITS["alphafold"] not in credits:
            credits.append(CREDITS["alphafold"])
        if "credit" in spec:
            receptors = sum(len(gpcrdb_rows(s)) for s in SPECS.values() if "gpcrdb" in s)
            credits.append(CREDITS[spec["credit"]].format(receptors=receptors))
    notice = NOTICE.format(seeds=", ".join(seeds), references=", ".join(references),
                           credits="".join(credits))  # fmt: skip
    (OUT / "NOTICE.txt").write_text(notice, encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
