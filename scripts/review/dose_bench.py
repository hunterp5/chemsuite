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

``make`` writes the benchmark sets: ``points.csv`` (curve, conc, resp; concentrations in µM)
and ``truth.json`` (each curve's design, true parameters and kind). The synthetic curves span
typical designs (8–12 concentrations, 3-fold or half-log steps, 1–3 replicates, noise 3–15% of
the span), plus the edge cases each phase must flag: flat, incomplete, extrapolated, steep, an
outlier, and activation.

``drc`` fits every curve with drc's ``LL2.4`` (the four-parameter log-logistic with log(e) as a
parameter, so its Wald CI is on the log scale) in the WSL conda env ``cs-dose-bench`` and writes
``drc.csv``: hill (−b), bottom (c), top (d), log10 IC50, its SE and 95% CI, or the error.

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
    m <- drm(resp ~ conc, data = d, fct = LL2.4())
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


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("command", choices=("make", "drc"))
    parser.add_argument("--out", type=Path, default=Path("samples/dose"))
    parser.add_argument("--curves", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()
    if args.command == "make":
        make(args.out, args.curves, args.seed)
    else:
        drc(args.out)


if __name__ == "__main__":
    main()
