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
"""The Method section of each similarity search: one panel per way of comparing molecules.

Each search method has a dialog of its own in Chemistry ▸ Similarity (2026-12-21), so a panel
here fills one dialog's Method section and its More Options, and makes the engine's single
:class:`~chemsuite.apps.table.similarity.model.Method`. The references, the rows, the file screen
and the output are the same for all of them and live in :mod:`.search`.
"""

from __future__ import annotations

from PySide6.QtCore import QObject, Qt, Signal
from PySide6.QtWidgets import QComboBox, QDoubleSpinBox, QSpinBox

from chemsuite.apps.table.descriptors.fingerprints import (
    ASYMMETRIC_METRICS,
    DEFAULT_KIND,
    KINDS,
    METRICS,
)
from chemsuite.apps.table.similarity import model as sm

SUBSTRUCTURES = {
    sm.MCS: "Common Substructure (MCS)",
    sm.SCAFFOLD: "Same Scaffold",
    sm.GENERIC_SCAFFOLD: "Same Generic Scaffold",
}
SHAPES = {sm.SHAPE: "Shape", sm.COLOR: "Shape + Features", sm.FIELD: "Field + Shape"}
#: the Gobbi 2D pharmacophore fingerprint, which the Pharmacophore dialog searches with
PHARMACOPHORE = "pharm2d"


def _combo(choices: dict[str, str]) -> QComboBox:
    box = QComboBox()
    for key, title in choices.items():
        box.addItem(title, key)
    return box


def _weight() -> QDoubleSpinBox:
    box = QDoubleSpinBox()
    box.setRange(0.0, 1.0)
    box.setSingleStep(0.1)
    box.setDecimals(2)
    return box


class MethodPanel(QObject):
    """One method's settings: its own rows in *section*, the rest in *more* (folded).

    A subclass builds its rows in :meth:`_build`, answers :meth:`method` with what the engine
    takes, and reads a remembered one back in :meth:`_restore`.
    """

    changed = Signal()

    def __init__(self, section, more) -> None:
        super().__init__(section)
        self.section, self.more = section, more
        self._build()
        self._update()

    # -- what a subclass provides -------------------------------------------------------------
    def _build(self) -> None:
        """Add the panel's rows to its section (and to More Options)."""
        raise NotImplementedError

    def method(self) -> sm.Method:
        """What the rows describe (raises ``ValueError`` on settings the engine refuses)."""
        raise NotImplementedError

    def _restore(self, method: sm.Method) -> None:
        """Show *method*'s own settings again (the shared ones are read here)."""

    def has_3d(self) -> bool:
        """Whether the method superposes in 3D, so poses can be kept."""
        return False

    def prefilter(self) -> int:
        """How many rows the fingerprint ranking passes on to an expensive method (0: all)."""
        return 0

    def recorded(self) -> dict:
        """The panel's settings, for a macro (see ``ToolDialog.recordable``)."""
        return {}

    # -- the search ---------------------------------------------------------------------------
    def search(self, fuse: str) -> sm.Search:
        """The search the dialog will run. One method, so there is no consensus to combine."""
        return sm.Search((self.method(),), fuse=fuse, consensus=sm.NONE, prefilter=self.prefilter())

    def set_search(self, search: sm.Search) -> None:
        """Show the settings of a search remembered from the last run."""
        self._restore(search.methods[0])
        self._update()

    # -- shared rows ----------------------------------------------------------------------------
    def _prefilter_row(self) -> QSpinBox:
        """How many rows go on to a method that costs seconds each."""
        self.prefilter_rows = QSpinBox()
        self.prefilter_rows.setRange(0, 1_000_000)
        self.prefilter_rows.setSpecialValueText("Every row")
        self.prefilter_rows.setValue(500)
        self.more.row(
            "Prefilter",
            self.prefilter_rows,
            help="This method takes seconds a row, so it scores only this many rows, the ones "
            "an ECFP4 fingerprint ranks best; the rest are left blank.",
        )
        self._follow(self.prefilter_rows)
        return self.prefilter_rows

    # -- plumbing ---------------------------------------------------------------------------
    def _follow(self, *widgets) -> None:
        """Report a change of each widget, and follow a combo with :meth:`_update`."""
        for widget in widgets:
            if isinstance(widget, QComboBox):
                widget.currentIndexChanged.connect(lambda _i: self._update())
            else:
                widget.valueChanged.connect(lambda _v: self.changed.emit())

    def _update(self) -> None:
        self._follow_settings()
        self.changed.emit()

    def _follow_settings(self) -> None:
        """Show the settings the chosen method has; a panel with settings overrides this."""


class MetricPanel(MethodPanel):
    """A fingerprint panel: the metric row, Tversky's weights, and the method they make.

    The fingerprint itself is the subclass's (:meth:`fingerprint`): Fingerprint Search offers
    every listed kind, Pharmacophore Search searches with Gobbi's alone.
    """

    def _metric_row(self, *, help: str) -> QComboBox:
        """A similarity metric, with Tversky's weights in More Options."""
        self.metric = _combo({**METRICS, **ASYMMETRIC_METRICS})
        self.section.row("Similarity", self.metric, help=help)
        self.alpha = _weight()
        self.alpha.setValue(0.5)
        self.more.row(
            "Tversky α", self.alpha, help="The weight of the bits only the reference has."
        )
        self.beta = _weight()
        self.beta.setValue(0.5)
        self.more.row("Tversky β", self.beta, help="The weight of the bits only the row has.")
        self._follow(self.metric)
        self._follow(self.alpha, self.beta)
        return self.metric

    def fingerprint(self) -> str:
        """Which fingerprint the rows are compared by."""
        raise NotImplementedError

    def recorded(self) -> dict:
        return {"similarity": self.metric, "tversky_alpha": self.alpha, "tversky_beta": self.beta}

    def method(self) -> sm.Method:
        return sm.Method(
            kind=sm.FINGERPRINT,
            fingerprint=self.fingerprint(),
            metric=self.metric.currentData(),
            alpha=self.alpha.value(),
            beta=self.beta.value(),
        )

    def _restore(self, method: sm.Method) -> None:
        self.metric.setCurrentIndex(max(0, self.metric.findData(method.metric)))
        self.alpha.setValue(method.alpha)
        self.beta.setValue(method.beta)

    def _follow_settings(self) -> None:
        tversky = self.metric.currentData() in ASYMMETRIC_METRICS
        self.more.set_row_visible(self.alpha, tversky)
        self.more.set_row_visible(self.beta, tversky)


class FingerprintPanel(MetricPanel):
    """Fingerprint similarity: a kind of fingerprint, compared by a metric."""

    def _build(self) -> None:
        self.kind = QComboBox()
        for kind in (k for k in KINDS.values() if k.listed):
            self.kind.addItem(kind.title, kind.key)
            if kind.help:
                self.kind.setItemData(self.kind.count() - 1, kind.help, Qt.ItemDataRole.ToolTipRole)
        self.kind.setCurrentIndex(self.kind.findData(DEFAULT_KIND))
        self.section.row(
            "Fingerprint",
            self.kind,
            help="Which bits each molecule is reduced to before the two are compared.",
        )
        self._follow(self.kind)
        self._metric_row(
            help="Tanimoto, Dice and Cosine treat the row and the reference alike. Tversky "
            "weighs the bits only the reference has (α) and those only the row has (β), in "
            "More Options: α 1, β 0 asks how much of the reference the row contains."
        )

    def fingerprint(self) -> str:
        return str(self.kind.currentData())

    def recorded(self) -> dict:
        return {"fingerprint": self.kind, **super().recorded()}

    def _restore(self, method: sm.Method) -> None:
        super()._restore(method)
        self.kind.setCurrentIndex(max(0, self.kind.findData(method.fingerprint)))


class PharmacophorePanel(MetricPanel):
    """The Gobbi 2D pharmacophore fingerprint: features and the bonds between them."""

    def _build(self) -> None:
        self._metric_row(
            help="Tanimoto, Dice and Cosine treat the row and the reference alike. Tversky "
            "weighs the features only the reference has (α) and those only the row has (β), in "
            "More Options."
        )

    def fingerprint(self) -> str:
        return PHARMACOPHORE


class SubstructurePanel(MethodPanel):
    """What the two molecules share: their largest common substructure, or their scaffold."""

    def _build(self) -> None:
        self.substructure = _combo(SUBSTRUCTURES)
        self.section.row(
            "Compare by",
            self.substructure,
            help="Common Substructure: the largest substructure the two share, as a share of "
            "their heavy atoms (an atom Tanimoto). Same Scaffold: 1 when the Bemis–Murcko "
            "scaffolds are the same, else 0; the generic one ignores elements and bond orders.",
        )
        self._follow(self.substructure)
        self.timeout = QSpinBox()
        self.timeout.setRange(1, 600)
        self.timeout.setSuffix(" s")
        self.timeout.setValue(2)
        self.more.row("MCS time limit", self.timeout, help="Per row: the best substructure so far.")
        self._follow(self.timeout)
        self._prefilter_row()

    def method(self) -> sm.Method:
        return sm.Method(kind=self.substructure.currentData(), mcs_timeout=self.timeout.value())

    def recorded(self) -> dict:
        return {
            "compare_by": self.substructure,
            "time_limit": self.timeout,
            "prefilter": self.prefilter_rows,
        }

    def _restore(self, method: sm.Method) -> None:
        self.substructure.setCurrentIndex(max(0, self.substructure.findData(method.kind)))
        self.timeout.setValue(method.mcs_timeout)

    def prefilter(self) -> int:
        return self.prefilter_rows.value() if self._expensive() else 0

    def _expensive(self) -> bool:
        return self.substructure.currentData() in sm.EXPENSIVE

    def _follow_settings(self) -> None:
        mcs = self.substructure.currentData() == sm.MCS
        self.more.set_row_visible(self.timeout, mcs)
        self.more.set_row_visible(self.prefilter_rows, self._expensive())


class ShapePanel(MethodPanel):
    """3D: each row superposed onto the reference and scored by the fit."""

    def _build(self) -> None:
        self.shape = _combo(SHAPES)
        self.section.row(
            "Fit",
            self.shape,
            help="Each row is superposed onto the reference (as Superpose does) and scored by "
            "the fit: shape overlap; shape plus donors, acceptors, rings and charges (0–2); or "
            "electrostatic field plus shape. The references must have 3D coordinates; a row "
            "with only 2D gets conformers first.",
        )
        self._follow(self.shape)
        self.conformers = QSpinBox()
        self.conformers.setRange(1, 300)
        self.conformers.setValue(30)
        self.more.row(
            "Conformers for 2D rows",
            self.conformers,
            help="Generated as Generate Conformers does (CONFORGE where installed, else ETKDG); "
            "a row with 3D is fitted as it is stored.",
        )
        self.color_weight = _weight()
        self.color_weight.setValue(0.5)
        self.more.row(
            "Feature weight",
            self.color_weight,
            help="The share of the features in the fit: 0 is shape only, 1 features only.",
        )
        self.field_weight = _weight()
        self.field_weight.setValue(0.5)
        self.more.row(
            "Field weight",
            self.field_weight,
            help="The share of the field in the fit: 0 is shape only, 1 field only.",
        )
        self._follow(self.conformers, self.color_weight, self.field_weight)
        self._prefilter_row()

    def method(self) -> sm.Method:
        return sm.Method(
            kind=self.shape.currentData(),
            conformers=self.conformers.value(),
            color_weight=self.color_weight.value(),
            field_weight=self.field_weight.value(),
        )

    def _restore(self, method: sm.Method) -> None:
        self.shape.setCurrentIndex(max(0, self.shape.findData(method.kind)))
        self.conformers.setValue(method.conformers)
        self.color_weight.setValue(method.color_weight)
        self.field_weight.setValue(method.field_weight)

    def has_3d(self) -> bool:
        return True

    def recorded(self) -> dict:
        return {
            "fit": self.shape,
            "conformers": self.conformers,
            "feature_weight": self.color_weight,
            "field_weight": self.field_weight,
            "prefilter": self.prefilter_rows,
        }

    def prefilter(self) -> int:
        return self.prefilter_rows.value()

    def _follow_settings(self) -> None:
        kind = self.shape.currentData()
        self.more.set_row_visible(self.color_weight, kind == sm.COLOR)
        self.more.set_row_visible(self.field_weight, kind == sm.FIELD)
