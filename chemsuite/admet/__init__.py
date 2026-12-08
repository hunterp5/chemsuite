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

* **hERG blockade** — whether the compound blocks the cardiac potassium channel: *Clear*, or
  *Blocker*. **A class, not a pIC50**, for two reasons that both come from the data. Every
  public compilation aggregates patch clamp and radioligand binding across cell lines and
  temperatures under one number, and **14% of the training values sit on exactly 5.00**, which
  in those sources means "IC50 above 10 µM" rather than a measurement of 10 µM; the class
  boundary is drawn strictly above 5.0 (10 µM, the conventional liability line), which puts
  every one of those censored non-blockers on the *Clear* side instead of scattering them
  across it. And the 21,313 values span only 0.872 log units, barely above the 0.5 log that
  pooled hERG IC50 reproduces to between laboratories, so a regression's error sat near the
  noise floor: it ranked well but its 0.44 log mean error is a 2.8-fold error in IC50, which is
  not a number to put in front of a chemist. docs/ADMET_PLAN.md holds both measurements.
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
        "hERG",
        "classification",
        "",
        "herg.csqm",
        "Whether the compound blocks the cardiac hERG potassium channel: Clear, or Blocker, "
        "split at an IC50 of 10 µM. A class rather than a pIC50 because the public values span "
        "barely more than the assay's own reproducibility, and 14% of them are the censored "
        '"above 10 µM" rather than a measurement.',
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
