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
"""Dose-response gates against R's drc (``docs/DOSE_PLAN.md``, ``docs/dose/e0-review.md``).

    python scripts/review/dose_bench.py make [--out samples/dose] [--curves 2000] [--seed 1]
    python scripts/review/dose_bench.py drc  [--out samples/dose]
    python scripts/review/dose_bench.py compare [--out samples/dose] [--workers 8]

``make`` writes the benchmark sets: ``points.csv`` (curve, conc, resp; concentrations in µM)
and ``truth.json`` (each curve's design, true parameters and kind). The synthetic curves span
typical designs (8–12 concentrations, 3-fold or half-log steps, 1–3 replicates, noise 3–15% of
the span), plus the edge cases each phase must flag: flat, incomplete, extrapolated, steep, an
outlier, and activation.

``drc`` fits every curve with drc's ``LL2.4`` (the four-parameter log-logistic with log(e) as a
parameter, so its Wald CI is on the log scale), converged to ``relTol`` 1e-12 (drc's default,
1e-7, stops short on about 1 curve in 20), in the WSL conda env ``cs-dose-bench`` and writes
``drc.csv``: hill (−b), bottom (c), top (d), log10 IC50, its SE and 95% CI, or the error.

``compare`` fits the same curves with chemsuite's engine (``chemsuite.apps.table.doseresponse``) and
prints each E1 gate of ``docs/dose/e0-review.md`` as JSON, measured, with its threshold and verdict.

Nothing here is imported by the app, and nothing it writes is committed: ``samples/`` is local.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
from pathlib import Path

import numpy as np

ENV = "cs-dose-bench"
STEPS = {"3-fold": math.log10(3.0), "half-log": 0.5}

R_SCRIPT = r"""
suppressPackageStartupMessages(library(drc))
args <- commandArgs(trailingOnly = TRUE)
points <- read.csv(args[1])
rows <- list()
for (id in unique(points$curve)) {
  d <- points[points$curve == id, ]
  row <- tryCatch({
    m <- drm(resp ~ conc, data = d, fct = LL2.4(), control = drmc(relTol = 1e-12, maxIt = 10000))
    co <- coef(summary(m))
    ci <- confint(m, "e", level = 0.95)
    data.frame(curve = id, ok = 1,
               hill = -co["b:(Intercept)", 1], bottom = co["c:(Intercept)", 1],
               top = co["d:(Intercept)", 1],
               log10_ic50 = co["e:(Intercept)", 1] / log(10),
               se_log10 = co["e:(Intercept)", 2] / log(10),
               ci_low = ci[1, 1] / log(10), ci_high = ci[1, 2] / log(10),
               sse = sum(residuals(m)^2), error = "")
  }, error = function(err) {
    data.frame(curve = id, ok = 0, hill = NA, bottom = NA, top = NA, log10_ic50 = NA,
               se_log10 = NA, ci_low = NA, ci_high = NA, sse = NA,
               error = gsub("[\r\n,]", " ", conditionMessage(err)))
  })
  rows[[length(rows) + 1]] <- row
}
write.csv(do.call(rbind, rows), args[2], row.names = FALSE)
"""


def four_pl(x, bottom, top, log_ic50, hill):
    """The model of the plan: ``x`` is log10(concentration)."""
    return bottom + (top - bottom) / (1.0 + 10.0 ** ((log_ic50 - x) * hill))


def design(rng: np.random.Generator) -> dict:
    n = int(rng.choice([8, 10, 12]))
    step_name = str(rng.choice(list(STEPS)))
    highest = float(rng.choice([1.0, 10.0, 30.0, 100.0]))  # µM
    logs = math.log10(highest) - STEPS[step_name] * np.arange(n)[::-1]
    return {"n": n, "step": step_name, "replicates": int(rng.integers(1, 4)),
            "log_conc": logs.tolist()}  # fmt: skip


def synthetic(rng: np.random.Generator, kind: str) -> dict:
    d = design(rng)
    logs = np.array(d["log_conc"])
    lo, hi = logs[0], logs[-1]
    hill = float(np.exp(rng.normal(np.log(1.1), 0.3)))
    bottom, top = float(rng.normal(0, 4)), float(rng.normal(100, 4))
    noise = float(rng.uniform(0.03, 0.15)) * (top - bottom)
    inner = (lo + 2 * (hi - lo) / (len(logs) - 1), hi - 2 * (hi - lo) / (len(logs) - 1))
    log_ic50 = float(rng.uniform(*inner))
    if kind == "flat":
        top, noise = bottom + float(rng.uniform(0, 15)), float(rng.uniform(2, 6))
    elif kind == "incomplete":
        log_ic50 = float(hi - rng.uniform(0.0, 0.3))
    elif kind == "extrapolated":
        log_ic50 = float(hi + rng.uniform(0.5, 1.5))
    elif kind == "steep":
        hill = float(rng.uniform(4, 8))
    elif kind == "activation":
        bottom, top = top, bottom  # falls with concentration: written as top < bottom
    x = np.repeat(logs, d["replicates"])
    y = four_pl(x, bottom, top, log_ic50, hill) + rng.normal(0, noise, len(x))
    if kind == "outlier":
        i = int(rng.integers(len(y)))
        y[i] += float(rng.choice([-1, 1])) * 5 * noise
    truth = {"bottom": bottom, "top": top, "log10_ic50": log_ic50, "hill": hill,
             "noise": noise}  # fmt: skip
    return {"kind": kind, "design": d, "truth": truth, "x": x.tolist(), "y": y.tolist()}


EDGE_KINDS = ("flat", "incomplete", "extrapolated", "steep", "outlier", "activation")


def make(out: Path, curves: int, seed: int) -> None:
    rng = np.random.default_rng(seed)
    sets = [synthetic(rng, "complete") for _ in range(curves)]
    sets += [synthetic(rng, kind) for kind in EDGE_KINDS for _ in range(50)]
    out.mkdir(parents=True, exist_ok=True)
    with (out / "points.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["curve", "conc", "resp"])
        for i, curve in enumerate(sets):
            for x, y in zip(curve["x"], curve["y"], strict=True):
                writer.writerow([i, f"{10.0**x:.10g}", f"{y:.10g}"])
    truth = [{k: v for k, v in c.items() if k not in ("x", "y")} for c in sets]
    (out / "truth.json").write_text(json.dumps(truth, indent=1), encoding="utf-8")
    print(f"{len(sets)} curves ({curves} complete, {len(sets) - curves} edge cases) in {out}")


def wsl_path(path: Path) -> str:
    resolved = path.resolve()
    return f"/mnt/{resolved.drive[0].lower()}{resolved.as_posix()[2:]}"


def drc(out: Path) -> None:
    (out / "drc_fit.R").write_text(R_SCRIPT, encoding="utf-8", newline="\n")
    w = wsl_path(out)
    shell = (f"source ~/miniconda3/etc/profile.d/conda.sh && conda activate {ENV} && "
             f"Rscript {w}/drc_fit.R {w}/points.csv {w}/drc.csv")  # fmt: skip
    done = subprocess.run(["wsl", "-e", "bash", "-lc", shell], capture_output=True, text=True)
    if done.returncode:
        raise SystemExit(done.stdout[-2000:] + done.stderr[-2000:])
    with (out / "drc.csv").open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    failed = sum(row["ok"] != "1" for row in rows)
    print(f"drc fitted {len(rows) - failed} of {len(rows)} curves; wrote {out / 'drc.csv'}")


def _canonical(hill: float, bottom: float, top: float) -> tuple[float, float, float]:
    """drc's fit written as ours: top ≥ bottom, the sign of hill giving the direction."""
    return (-hill, top, bottom) if top < bottom else (hill, bottom, top)


def _close(a: float, b: float) -> bool:
    return abs(a - b) <= max(1e-3 * abs(b), 1e-2)


def _unidentifiable(c, d, t) -> bool:
    """Whether either fit of a curve is shallow, steep, wide in CI or at the hill bound."""
    from chemsuite.apps.table.doseresponse.model import HILL_BOUND

    ours_bad = {"shallow", "steep", "wide CI"} & set(c.verdict.flags) or (
        abs(c.fit.hill) >= HILL_BOUND * 0.999
    )
    hill = abs(float(d["hill"]))
    width = float(d["ci_high"]) - float(d["ci_low"])
    return bool(ours_bad or not t.shallow <= hill <= t.steep or not width <= t.wide_ci)


def _agreement(complete, theirs, ours, t):
    """Gate 1 as amended on 2026-12-11: agreement with drc on the complete curves where both
    converge and neither fit is unidentifiable; and the curves left out whose disagreement
    our own fit does not flag (there should be none)."""
    from chemsuite.apps.table.doseresponse.model import HILL_BOUND

    agree, compared, misses, left_out, unflagged_left_out = 0, 0, [], 0, []
    for i in complete:
        d, c = theirs[i], ours[i]
        if d["ok"] != "1" or c is None or not c.fit.ok:
            continue
        hill, bottom, top = _canonical(float(d["hill"]), float(d["bottom"]), float(d["top"]))
        if abs(hill) >= HILL_BOUND:
            continue
        f = c.fit
        same = (abs(f.log_ic50 - float(d["log10_ic50"])) <= 1e-3 and _close(f.hill, hill)
                and _close(f.top, top) and _close(f.bottom, bottom))  # fmt: skip
        if _unidentifiable(c, d, t):
            left_out += 1
            # the amendment's check: a disagreement left out carries a flag of our own
            if not same and not ({"shallow", "steep", "wide CI"} & set(c.verdict.flags)
                                 or abs(f.hill) >= HILL_BOUND * 0.999):  # fmt: skip
                unflagged_left_out.append(i)
            continue
        compared += 1
        agree += same
        if not same:
            misses.append((i, round(f.log_ic50 - float(d["log10_ic50"]), 5),
                           round(f.sse - float(d["sse"]), 6)))  # fmt: skip
    return agree, compared, misses, left_out, unflagged_left_out


def compare(out: Path, workers: int) -> None:
    import time
    from concurrent.futures import ProcessPoolExecutor

    from chemsuite.apps.table.doseresponse.batch import Settings, fit_curve, fit_set
    from chemsuite.apps.table.doseresponse.model import HILL_BOUND
    from chemsuite.apps.table.doseresponse.points import Points

    truth = json.loads((out / "truth.json").read_text(encoding="utf-8"))
    with (out / "points.csv").open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    with (out / "drc.csv").open(encoding="utf-8") as handle:
        theirs = {int(r["curve"]): r for r in csv.DictReader(handle)}
    conc: dict[int, list[float]] = {}
    resp: dict[int, list[float]] = {}
    for r in rows:
        conc.setdefault(int(r["curve"]), []).append(float(r["conc"]))
        resp.setdefault(int(r["curve"]), []).append(float(r["resp"]))
    points = [Points.of(conc[i], resp[i]) for i in range(len(truth))]
    asymptotic, profile = Settings(), Settings(profile=True)
    ours, crashes = [], []
    for i, p in enumerate(points):
        try:
            ours.append(fit_curve(p, asymptotic))
        except Exception as err:  # noqa: BLE001 (the gate counts every failure)
            ours.append(None)
            crashes.append(f"{i}: {err!r}")
    complete = [i for i, t in enumerate(truth) if t["kind"] == "complete"]

    gate1 = _agreement(complete, theirs, ours, asymptotic.thresholds)
    agree, compared, misses, left_out, unflagged_left_out = gate1
    # Gate 2: never a worse optimum
    worse = []
    for i, c in enumerate(ours):
        d = theirs[i]
        if c is None or not c.fit.ok or d["ok"] != "1":
            continue
        if abs(float(d["hill"])) >= HILL_BOUND or abs(c.fit.hill) >= HILL_BOUND * 0.999:
            continue
        if c.fit.sse > float(d["sse"]) * (1 + 1e-6) + 1e-9:
            worse.append((i, c.fit.sse, float(d["sse"])))

    # Gate 3: coverage, both CI methods
    def covered(curves) -> float:
        hits = [c.fit.ci[0] <= truth[i]["truth"]["log10_ic50"] <= c.fit.ci[1]
                for i, c in zip(complete, curves, strict=True)]  # fmt: skip
        return sum(hits) / len(hits)

    start = time.perf_counter()
    profiled = [fit_curve(points[i], profile) for i in complete]
    profile_ms = (time.perf_counter() - start) / len(complete) * 1000
    # Gate 4: cost, 10,000 compounds of 10 concentrations × 2 replicates
    rng = np.random.default_rng(7)
    logs = np.repeat(1.0 - 0.5 * np.arange(10)[::-1], 2)
    big = [Points.of(10.0**logs, four_pl(logs, 0, 100, rng.uniform(-3, 0.5), 1.0)
                     + rng.normal(0, 6, len(logs))) for _ in range(10_000)]  # fmt: skip
    with ProcessPoolExecutor(workers) as pool:
        list(pool.map(abs, range(workers)))  # start the workers
        start = time.perf_counter()
        fit_set(big, asymptotic, executor=pool)
        batch_s = time.perf_counter() - start

    # Gate 5: edge cases
    def share(kind: str, test) -> float:
        ids = [i for i, t in enumerate(truth) if t["kind"] == kind]
        return sum(bool(ours[i] is not None and test(ours[i])) for i in ids) / len(ids)

    edge = {
        "flat class 4 and >": share("flat", lambda c: c.verdict.curve_class.lstrip("−") == "4"
                                    and c.verdict.qualifier == ">"),
        "extrapolated flagged or >": share("extrapolated", lambda c: "extrapolated"
                                           in c.verdict.flags or c.verdict.qualifier == ">"),
        "incomplete class 2 or flagged": share("incomplete", lambda c: c.verdict.curve_class
                                               .lstrip("−").startswith("2")
                                               or "incomplete" in c.verdict.flags),
        "steep flagged": share("steep", lambda c: "steep" in c.verdict.flags),
        "falling: hill < 0": share("activation", lambda c: c.fit.hill < 0),
        "rising (complete): hill > 0": share("complete", lambda c: c.fit.hill > 0),
    }  # fmt: skip
    report = {
        "1 agreement": {"agree": agree, "compared": compared, "share": agree / compared,
                        "left out (unidentifiable)": left_out,
                        "left-out misses without our flag": unflagged_left_out[:10],
                        "gate": ">= 0.99, every left-out miss flagged",
                        "pass": agree / compared >= 0.99 and not unflagged_left_out,
                        "first misses (curve, dlogIC50, dSSE)": misses[:10]},
        "2 never worse": {"worse": len(worse), "pass": not worse, "first": worse[:10]},
        "3 coverage": {"asymptotic": covered([ours[i] for i in complete]),
                       "profile": covered(profiled), "gate": "0.93-0.97",
                       "pass": all(0.93 <= v <= 0.97 for v in
                                   (covered([ours[i] for i in complete]), covered(profiled)))},
        "4 cost": {"10k asymptotic s": round(batch_s, 2), "gate s": 10, "pass": batch_s < 10,
                   "profile ms per compound": round(profile_ms, 2),
                   "profile in batch (<= 20 ms)": profile_ms <= 20},
        "5 edge cases": {"crashes": crashes, **{k: round(v, 3) for k, v in edge.items()},
                         "pass": not crashes and edge["flat class 4 and >"] == 1
                         and edge["falling: hill < 0"] == 1
                         and edge["rising (complete): hill > 0"] == 1
                         and all(edge[k] >= 0.9 for k in ("extrapolated flagged or >",
                                 "incomplete class 2 or flagged", "steep flagged"))},
    }  # fmt: skip
    print(json.dumps(report, indent=1, ensure_ascii=False))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("command", choices=("make", "drc", "compare"))
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--out", type=Path, default=Path("samples/dose"))
    parser.add_argument("--curves", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()
    if args.command == "make":
        make(args.out, args.curves, args.seed)
    elif args.command == "drc":
        drc(args.out)
    else:
        compare(args.out, args.workers)


if __name__ == "__main__":
    main()
