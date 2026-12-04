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

"""Safety and DMPK endpoints chemsuite ships, applied in numpy (Qt-free).

Each endpoint is a model fitted by **chemsuite's own Auto QSAR engine**
(:mod:`chemsuite.qsar`) and shipped as a ``.csqm`` archive in :mod:`.models`. There is no new
modelling here and no new runtime dependency: the prediction loop is
:mod:`chemsuite.qsar.shipped`, which :mod:`chemsuite.permeability` uses too, and it runs on
numpy alone — the app never loads scikit-learn or a pickle to predict. docs/ADMET_PLAN.md holds
the design, the license chain and the measured accuracy.

Two endpoints, and the honest reading of each:

* **hERG blockade** — how strongly the compound blocks the cardiac potassium channel, as pIC50.
  The endpoint chemists ask about first, and the one whose public data needs the most caveat:
  every public compilation aggregates patch clamp and radioligand binding across cell lines and
  temperatures under one number, and **a third of the training values sit on round imputed
  thresholds** — 14% on exactly 5.0, which means "IC50 greater than 10 µM", not "IC50 of
  10 µM". A prediction near 4.5 to 5.0 therefore reads as *no measurable block* rather than as
  a number. Above about 5.0 (10 µM) is usually read as a liability worth measuring.
* **Human microsomal clearance** — whether human liver microsomes turn the compound over.
  **A classification, not a number**, because 31% of the public values sit exactly on the
  assay's lower limit of quantitation: those are the compounds that did not turn over, and a
  censored column cannot be scored honestly as a regression. The two classes are *Stable* and
  *Cleared*, split at that limit.

Every prediction travels with an interval (or a class set) and a distance to the training set,
because a safety number with no error bar is the thing a chemist is right to distrust — and
because these models, like every ADMET model, are only worth reading inside the chemistry they
were fitted on.
"""

from __future__ import annotations

from chemsuite.qsar.shipped import Endpoint, find

__all__ = ["COMMON", "ENDPOINTS", "Endpoint", "by_id"]


ENDPOINTS: tuple[Endpoint, ...] = (
    Endpoint(
        "herg",
        "hERG blockade",
        "hERG pIC50",
        "regression",
        "pIC50",
        "herg.csqm",
        "How strongly the compound blocks the cardiac hERG potassium channel. Above about 5.0 "
        "(an IC50 of 10 µM) is usually read as a liability worth measuring. A third of the "
        "training values are imputed thresholds, so a prediction near 4.5 to 5.0 means no "
        "measurable block rather than a precise number.",
    ),
    Endpoint(
        "hlm_clint",
        "Human microsomal clearance",
        "HLM Clearance",
        "classification",
        "",
        "hlm_clint.csqm",
        "Whether human liver microsomes turn the compound over: Stable, or Cleared. A class "
        "rather than a rate because a third of the measured values sit on the assay's lower "
        "limit, which a rate could not report honestly.",
    ),
)

#: The endpoints a dialog checks first. Both of them today; the tuple stays because a held-back
#: or weaker endpoint added later should not be on by default.
COMMON = ("herg", "hlm_clint")


def by_id(endpoint_id: str) -> Endpoint:
    """The endpoint with this id."""
    return find(ENDPOINTS, endpoint_id, "ADMET")
