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
"""Measure Annotate's GPCR classes B1, B2, C and F (docs/families/f7-review.md, f8-review.md),
whose 15, 33, 22 and 11 human receptors are too few to hold half of them out::

    python scripts/review/gpcr_bench.py fetch
    python scripts/review/gpcr_cv.py letters     # which motifs hold across a class
    python scripts/review/gpcr_cv.py pocket      # mGlu5's pocket in 4OO9, Smoothened's in 5L7I
    python scripts/review/gpcr_cv.py cross       # 5-fold, and one receptor family left out
    python scripts/review/gpcr_cv.py membership  # the shipped profiles on other proteins

**Cross-validation** makes everything again without the receptors it scores: the profile, the
helices' reach, the E-values and the cutoff (which reads only the other classes' receptors
outside the fold too). It measures the way the profiles are made; those that ship are made from
every human receptor. Numbers are GPCRdb's sequence-based ones, as for class A.
"""

from __future__ import annotations

import argparse
import contextlib
import io
import sys
import time
import zlib
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from families_bench import RCSB, ROOT, cached, read_fasta
from gpcr_bench import (
    CLASSES,
    FOLDS,
    SMALL,
    human,
    is_member,
    other_classes,
    truth,
)

WORKERS = 6
KEPT = 0.8  # a motif's letter must hold in this share of its class
#: the landmarks proposed for each class, before their letters were counted
PROPOSED = {
    "gpcr_b1": {"HETY": ("2.50", "3.50", "6.42", "7.57"), "PxxG": ("6.47", "6.50"),
                "W4.50": ("4.50",)},
    "gpcr_b2": {"HETY": ("2.50", "3.50", "6.42", "7.57"), "PxxG": ("6.47", "6.50"),
                "W4.50": ("4.50",), "W6.53": ("6.53",)},
    "gpcr_c": {"K3.50 lock": ("3.50", "6.35"), "W6.50": ("6.50",),
               "PKxY": ("7.50", "7.51", "7.53")},
    "gpcr_f": {"R6.32–W7.55 switch": ("6.32", "7.55")},
}  # fmt: skip
#: what ships as a landmark of each class
MOTIFS = {
    "gpcr_b1": {"HETY network": ("2.50", "3.50", "6.42", "7.57"),
                "PxxG": ("6.47", "6.48", "6.49", "6.50"), "W4.50": ("4.50",)},
    "gpcr_b2": {"W6.53": ("6.53",)},
    "gpcr_c": {"Pocket": ()},  # read off the reference's table
    "gpcr_f": {"R6.32–W7.55 switch": ("6.32", "7.55"), "Pocket": ()},
}  # fmt: skip
X50 = tuple(f"{h}.50" for h in "1234567")


@cache
def folds() -> dict[str, int]:
    """Each receptor's fold: its class sorted by a hash of the name, dealt out in turn."""
    out = {}
    for c in CLASSES.values():
        names = sorted((r["entry_name"] for r in human(c)), key=lambda n: zlib.crc32(n.encode()))
        out.update({name: k % FOLDS for k, name in enumerate(names)})
    return out


@cache
def pocket_labels(key: str) -> tuple[str, ...]:
    from build_families import SITE, SPECS

    _, labels = truth(SPECS[key]["gpcrdb"])
    region = next(r for r in SPECS[key]["regions"] if r.kind == SITE)
    return tuple(labels[n - 1] for n in region.members)


def fitted(key: str, left_out: tuple[str, ...]):
    """The family made without the receptors named."""
    from build_families import SPECS, gpcr_family

    spec = {**SPECS[key], "receptors": [r["entry_name"] for r in human(CLASSES[key])
                                        if r["entry_name"] not in left_out]}  # fmt: skip
    others = other_classes(key, lambda r: r["entry_name"] not in left_out)
    with contextlib.redirect_stdout(io.StringIO()):
        return gpcr_family(spec, others)[0]


def score_one(job) -> list[dict]:
    """The receptors of one group, each read by the family made without it, and whose domain it
    is when every family searches it."""
    from chemsuite.macromolecule.families import data, generic, search

    key, names, families, rivals = job
    family = families[key] if key else None
    shipped = [f for f in data.families() if f.key not in SMALL]
    out = []
    for name in names:
        letters, want = truth(name)
        row = {"name": name, "key": key}
        if family is not None:
            search.scan(letters[:400], family)  # the kernels load before anything is timed
            start = time.perf_counter()
            found = search.scan(letters, family)
            row["seconds"] = time.perf_counter() - start
            got = [""] * len(letters)
            for numbering, _ in found:
                for k, label in enumerate(generic.labels(numbering, family)):
                    got[k] = label or got[k]
            row["found"] = bool(found)
            row["right"] = [(w, g == w, g) for g, w in zip(got, want, strict=True) if w]
        if rivals:
            hits = [(f, *one) for f in (*shipped, *families.values())
                    for one in search.scan(letters, f)]  # fmt: skip
            row["kept"] = sorted({f.key for f, _, _ in search.apart(hits)})
        out.append(row)
    return out


def table(rows: list[dict]) -> None:
    print("| | " + " | ".join(SMALL) + " |\n|---" + "|---" * len(SMALL) + "|")

    def line(title: str, pick) -> None:
        cells = []
        for key in SMALL:
            values = [ok for r in rows if r["key"] == key for ok in pick(key, r)]
            cells.append(f"{100 * np.mean(values):.1f}% ({sum(values)}/{len(values)})"
                         if values else "–")  # fmt: skip
        print(f"| {title} | " + " | ".join(cells) + " |")

    def at(labels):
        return lambda _, r: [ok for w, ok, _ in r["right"] if w in labels]

    line("found", lambda _, r: [r["found"]])
    line("x.50 of TM1–7", at(X50))
    line("all of TM1–7", lambda _, r: [ok for w, ok, _ in r["right"] if w[0] in "1234567"])
    for title in dict.fromkeys(t for motifs in MOTIFS.values() for t in motifs):
        line(title, lambda key, r, t=title: at(MOTIFS[key].get(t, ()) or pocket_labels(key))(key, r)
             if t in MOTIFS[key] else [])  # fmt: skip
    for h in "1234567":
        line(f"TM{h}", lambda _, r, h=h: [ok for w, ok, _ in r["right"] if w.startswith(h + ".")])
    line("H8", lambda key, r: [ok for w, ok, _ in r["right"] if w.startswith("8.")]
         if key in ("gpcr_b1", "gpcr_f") else [])  # fmt: skip
    for key in SMALL:
        mine = [r for r in rows if r["key"] == key]
        worst = sorted((np.mean([ok for w, ok, _ in r["right"] if w[0] != "8"]), r["name"])
                       for r in mine)[:6]  # fmt: skip
        missed = [f"{r['name']} {w}" for r in mine for w, ok, _ in r["right"]
                  if w in X50 and not ok]  # fmt: skip
        ms = [1000 * r["seconds"] for r in mine]
        print(f"{key}: median {np.median(ms):.1f} ms, max {max(ms):.1f}; worst "
              + ", ".join(f"{n} {100 * s:.0f}%" for s, n in worst))  # fmt: skip
        print(f"  x.50 missed: {', '.join(missed) or 'none'}")


def cross() -> None:
    fold = folds()
    groups = [tuple(n for n, f in fold.items() if f == k) for k in range(FOLDS)]
    of = {r["entry_name"]: (key, r["receptor_family"]) for key in SMALL
          for r in human(CLASSES[key])}  # fmt: skip
    # one that is most of its class leaves too little to make a profile of
    subfamilies = sorted(s for s, n in Counter(of.values()).items()
                         if n <= len(human(CLASSES[s[0]])) / 2)  # fmt: skip
    key_of = {r["entry_name"]: k for k in SMALL for r in human(CLASSES[k])}
    with ProcessPoolExecutor(WORKERS) as pool:
        fits = {
            (k, key): pool.submit(fitted, key, groups[k]) for k in range(FOLDS) for key in SMALL
        }
        apart = {s: pool.submit(fitted, s[0], tuple(n for n, g in of.items() if g == s))
                 for s in subfamilies}  # fmt: skip
        jobs = []
        for k, group in enumerate(groups):
            families = {key: fits[k, key].result() for key in SMALL}
            print(f"fold {k}: cutoffs", {key: f.threshold for key, f in families.items()})
            for key in (*SMALL, None):
                names = [n for n in group if key_of.get(n) == key]
                jobs.append(pool.submit(score_one, (key, names, families, True)))
        held = [pool.submit(score_one, (s[0], [n for n, g in of.items() if g == s],
                                        {s[0]: job.result()}, False))
                for s, job in apart.items()]  # fmt: skip
        rows = [r for job in jobs for r in job.result()]
        left = [r for job in held for r in job.result()]
    print("\n5-fold cross-validation\n")
    table([r for r in rows if r["key"]])
    named = defaultdict(Counter)
    classes = {r["entry_name"]: c for c in CLASSES.values() for r in human(c)}
    for r in rows:
        named[classes[r["name"]]]["+".join(r["kept"]) or "none"] += 1
    print("\nwhat each class is called when every family searches it")
    for c, seen in named.items():
        print(f"  {c}: {dict(seen)}")
    for r in rows:
        own = next((k for k, c in CLASSES.items() if c == classes[r["name"]]), None)
        if set(r["kept"]) - {own}:
            print(f"    {r['name']}: {r['kept']}")
    print("\nOne receptor family left out at a time\n")
    table(left)


def letters() -> None:
    """How often each proposed motif letter holds in its class."""
    for key, motifs in PROPOSED.items():
        seen = defaultdict(Counter)
        receptors = human(CLASSES[key])
        for r in receptors:
            for letter, label in zip(*truth(r["entry_name"]), strict=True):
                seen[label][letter] += 1
        for title, labels in motifs.items():
            tops = [(n, *seen[n].most_common(1)[0]) for n in labels]
            keep = all(count >= KEPT * len(receptors) for _, _, count in tops)
            print(f"{key} {title}: {'kept' if keep else 'dropped'}; "
                  + ", ".join(f"{a}{n} {c}/{len(receptors)}" for n, a, c in tops))  # fmt: skip


def pocket() -> None:
    """The residues within 5 Å of the ligand in the crystals the pockets were read from, whose
    receptors keep UniProt's numbers; their fused proteins start at 1000."""
    from chemsuite.macromolecule.structure import io as files

    for code, ligand, entry in (("4oo9", "2U8", "grm5_human"), ("5l7i", "VIS", "smo_human")):
        path = ROOT / "gpcr" / "pdb" / f"{code}.cif"
        cached(path, RCSB.format(code.upper()))
        s = files.read(path)
        of = np.asarray(s.residue_of)
        held = np.isin(of, np.flatnonzero(np.array([str(n) for n in s.res_name]) == ligand))
        xyz = s.xyz(0)
        near = np.linalg.norm(xyz[:, None] - xyz[held][None], axis=-1).min(axis=1) <= 5.0
        sequence, labels = truth(entry)
        numbers = sorted({int(s.res_seq[r]) for r in np.unique(of[near & ~held])})
        print(code, [(n, sequence[n - 1] + labels[n - 1]) for n in numbers if n < 1000])


def others() -> None:
    """The shipped profiles on proteins of no GPCR class, and on the receptors GPCRdb does not
    list in one (taste, olfactory and vomeronasal receptors and a few orphans)."""
    listed = {r["entry_name"].upper() for c in CLASSES.values() for r in human(c)}
    clan = read_fasta(ROOT / "gpcr" / "borderline.fasta")
    groups = {
        "class A": {r["entry_name"]: r["sequence"] for r in human(CLASSES["gpcr_a"])},
        "in no class": {k: v for k, v in clan.items() if k.split("|")[2] not in listed},
        "other membrane proteins": read_fasta(ROOT / "gpcr" / "negatives.fasta"),
    }
    with ProcessPoolExecutor(WORKERS) as pool:
        for title, group in groups.items():
            names = list(group)
            parts = [names[k :: 4 * WORKERS] for k in range(4 * WORKERS)]
            for key in SMALL:
                jobs = [pool.submit(is_member, key, [group[n] for n in part]) for part in parts]
                passed = [n for part, job in zip(parts, jobs, strict=True)
                          for n, yes in zip(part, job.result(), strict=True) if yes]  # fmt: skip
                print(f"{title}, {key}: {len(passed)} of {len(names)} pass", *passed[:20])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("step", choices=("letters", "pocket", "cross", "membership"))
    step = parser.parse_args().step
    {"letters": letters, "pocket": pocket, "cross": cross, "membership": others}[step]()


if __name__ == "__main__":
    main()
