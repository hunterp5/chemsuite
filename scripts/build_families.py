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
from dataclasses import replace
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
    "gpcrdb": """\
The class A GPCR profile and helices (gpcr_a.json) are computed from GPCRdb's residue tables of
{receptors} human receptors (their sequences are UniProtKB's), whose data is licensed under the
Creative Commons Attribution 4.0 International licence (CC BY 4.0).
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
    """GPCRdb's residue tables of the receptors the profile is built from: the benchmark's tune
    half and the members of Pfam's 7tm_1 seed. The test half is never read here."""
    from gpcr_bench import training  # scripts/review

    return {name: json.loads((SAMPLES / "gpcr" / "residues" / f"{name}.json")
                             .read_text(encoding="utf-8")) for name in training()}  # fmt: skip


def gpcrdb_profile(spec: dict, reference: str) -> tuple[Profile, dict, np.ndarray]:
    """The profile over GPCRdb's structure-corrected columns (``3.50x50``: a bulge, ``x461``,
    is an insertion), the generic segments, and the receptors' composition."""
    tables = gpcrdb_rows(spec)
    counts: dict[tuple[str, int], int] = {}
    reach: dict[str, list[tuple[int, int]]] = {}
    placed: dict[str, list[tuple[str, tuple[str, int] | None]]] = {}
    for name, table in tables.items():
        row = []
        spans: dict[str, list[int]] = {}
        for residue in table:
            number = residue["display_generic_number"] or ""
            helix, _, column = number.replace(".", "x", 1).replace("x", " ", 1).partition(" ")
            sequence, _, column = column.partition("x")
            key = (helix, int(column)) if number and len(column) == 2 else None
            row.append((residue["amino_acid"], key))
            if key is not None:
                counts[key] = counts.get(key, 0) + 1
            if len(helix) == 1:
                spans.setdefault(helix, []).append(int(sequence) - 50)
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
    mine = placed[spec["gpcrdb"]]
    assert "".join(letter for letter, _ in mine) == reference
    for n, (_, key) in enumerate(mine):
        if key in where:
            ref_number[where[key]] = n + spec["offset"]
    profile = build_profile("GPCRdb class A", rows, ref_number, match)
    # a loop of mean length m goes on with probability m / (m + 1) at each residue
    extend = np.full(len(columns) + 1, GAP_EXTEND)
    for k in range(1, len(columns)):
        seen = lengths[:, k][lengths[:, k] > 0]
        if len(seen) > len(tables) / 2:
            extend[k] = min(2.0 * np.log2((seen.mean() + 1) / seen.mean()), GAP_EXTEND)
    profile = replace(profile, insert_extend=np.round(extend, 3))
    generic = {}
    for helix in "1234567":  # H8 is placed too rarely to be shown (f4-review)
        x50 = int(ref_number[where[(helix, 50)]])
        before, after = (int(np.median(side)) for side in zip(*reach[helix], strict=True))
        generic[helix] = (x50, before, after)
    codes = matrices.matrix().encode("".join(a for row in placed.values() for a, _ in row))
    composition = np.bincount(codes[codes < 20], minlength=20).astype(np.float64)
    print(f"  {len(tables)} receptors, {len(columns)} columns, segments {generic}")
    return profile, generic, composition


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


def build(spec: dict) -> dict:
    reference = read_fasta(SAMPLES.joinpath(*spec["reference"]))
    profiles = []
    for pf in spec["seeds"]:
        accession, rows = read_stockholm(SAMPLES / "seeds" / f"{pf}.sto")
        first = build_profile(accession, rows, None)
        _, ref_row = place_reference(first, reference, spec)
        rows = with_reference(rows, ref_row)
        profile = build_profile(accession, rows, None)
        ref_number, _ = place_reference(profile, reference, spec)
        profile = build_profile(accession, rows, ref_number)
        family = family_of(spec, reference, (profile,))
        lam, k = calibrate(profile, family)
        profiles.append((profile, lam, k))
        check_anchors(profile, reference, spec)
    if "gpcrdb" in spec:
        profile, generic, composition = gpcrdb_profile(spec, reference)
        spec["generic"] = generic
        family = family_of(spec, reference, (profile,))
        profiles.append((profile, *calibrate(profile, family, composition)))
        check_anchors(profile, reference, spec)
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
    for spec in (KINASE, GPCR_A):
        document = build(spec)
        text = json.dumps(document, separators=(",", ":"), ensure_ascii=False) + "\n"
        path = OUT / f"{spec['key']}.json"
        path.write_text(text, encoding="utf-8", newline="\n")
        sha = hashlib.sha256(path.read_bytes()).hexdigest()
        print(f"{path.name}: {path.stat().st_size} bytes, SHA-256 {sha}")
        if spec["seeds"]:
            seeds += [p["name"] for p in document["profiles"]]
        references.append(spec["reference"][1].split(".")[0])
        if "credit" in spec:
            credits.append(CREDITS[spec["credit"]].format(receptors=len(gpcrdb_rows(spec))))
    notice = NOTICE.format(seeds=", ".join(seeds), references=", ".join(references),
                           credits="".join(credits))  # fmt: skip
    (OUT / "NOTICE.txt").write_text(notice, encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
