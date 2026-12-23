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

"""Adding or editing one measure of a protein's runs (MD_ANALYSIS_PLAN, T1).

Each set of atoms is typed in the selection language, or taken from the viewer's selection with
Use Selection (kept by uid, so later edits elsewhere in the protein leave it on the same atoms).
The dialog's only text is what stops it: atoms missing, or a selection that cannot be read.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QGridLayout,
    QHBoxLayout,
    QLineEdit,
    QPushButton,
    QSpinBox,
    QWidget,
)

from chemsuite.apps.viewer.simulate.analysis import engine
from chemsuite.apps.viewer.simulate.analysis.engine import MeasureError
from chemsuite.apps.viewer.workspace.md_measures import (
    ABOVE,
    ALL_KINDS,
    ALONE,
    ATOMS,
    AVERAGE,
    BELOW,
    BY_ATOM,
    BY_RESIDUE,
    CENTROID,
    CONTACT_KINDS,
    CONTACTS,
    COUNT,
    DCCM,
    DEFAULTS,
    DISTANCE,
    DYNAMIC_KINDS,
    FIRST,
    GEOMETRY,
    IN_COMPLEX,
    LIGAND_TORSIONS,
    MASS,
    MOST_COMPONENTS,
    NEAREST,
    NO_WEIGHT,
    OVERVIEW,
    PCA,
    RESIDUES,
    RG,
    RMSD,
    RMSF,
    SASA,
    SECONDARY,
    SETS,
    STRUCTURE,
    TITLES,
    TORSIONS,
    WATERS,
    AtomSet,
    Measure,
)
from chemsuite.core.wording import plural
from chemsuite.ui.widgets.dialogs import ToolDialog

from ...context import ViewerContext
from ...window import dialog_parent, macromolecule_workspace
from . import run

#: what a new measure's atom sets start as
STARTS = {RMSD: ("polymer and name CA", "polymer and name CA"),
          RMSF: ("polymer and name CA", "polymer and name CA"),
          CONTACTS: ("ligand", "polymer"), RG: ("polymer and not hydrogen",),
          SASA: ("polymer",), SECONDARY: ("polymer",), TORSIONS: ("polymer",),
          PCA: ("polymer and name CA", "polymer and name CA"),
          DCCM: ("polymer and name CA", "polymer and name CA"),
          COUNT: ("water and within 3.5 of ligand",)}  # fmt: skip
#: the kinds that follow a ligand chosen by name
BY_LIGAND = (OVERVIEW, LIGAND_TORSIONS)
#: what each interaction kind of a Contacts measure counts, for its tooltip
KIND_HELP = {
    "hbond": "Donor and acceptor 2.5–3.5 Å apart (H···A at most 2.5 Å and D–H···A at least "
    "100° where the hydrogen is present).",
    "salt": "Opposite charges within 4 Å.",
    "pi": "Two aromatic rings' centers within 5.5 Å, stacked face to face or edge to face.",
    "cation_pi": "A positive charge within 6 Å of an aromatic ring's center, over its face.",
    "hydrophobic": "Two carbons on hydrophobic groups within 4 Å.",
    "halogen": "A carbon-bound halogen within 4 Å of an acceptor, C–X···A at least 140°.",
    "metal": "A metal ion and an atom coordinating it within 2.8 Å.",
    "water": "Two hydrogen bonds through one water, keyed by the two ends whichever water it "
    "is. A run that kept its solvent bridges through its own waters too; otherwise only the "
    "structure's own waters count.",
    "clash": "Two atoms whose van der Waals shells overlap by 0.6 Å or more (0.4 Å more for a "
    "polar pair), more than four bonds apart and in different residues.",
}
SELECTION_HELP = (
    "Atoms in the selection language (resi 50-60 and name CA, chain A and backbone, "
    "ligand, $site), or Use Selection for the atoms selected in the viewer. A point of "
    "several atoms is their centroid."
)
EACH_FRAME_HELP = (
    "Read the selection again on every frame, so words such as within 3.5 of follow the run "
    "(water and within 3.5 of ligand holds the waters near the ligand in each frame, the run's "
    "own waters included when it kept them). A frame where it holds nothing gives no value. "
    "Not for atoms taken with Use Selection."
)


def set_titles(kind: str) -> tuple[str, ...]:
    if kind in (RMSD, RMSF, PCA, DCCM):
        return ("Measure", "Fit On")
    if kind == CONTACTS:
        return ("Set A", "Set B")
    if SETS[kind] == 1:
        return ("Atoms",)
    return tuple(f"Point {k + 1}" for k in range(SETS[kind]))


class AtomField(QWidget):
    """A set of atoms: text in the selection language, or the viewer's selection by uid."""

    changed = Signal()

    def __init__(self, picked=None, each_frame: str = "") -> None:
        """*each_frame* "" offers no Each Frame, "optional" offers it, "always" holds it on."""
        super().__init__()
        self._uids: tuple[int, ...] = ()
        self._picked = picked
        self._always = each_frame == "always"
        self.text = QLineEdit()
        self.text.setToolTip(SELECTION_HELP)
        self.text.textEdited.connect(self._typed)
        self.use = QPushButton("Use Selection")
        self.use.setToolTip("The atoms selected in the viewer now, kept by atom.")
        self.use.clicked.connect(self.use_selection)
        self.use.setVisible(not self._always)
        self.each: QCheckBox | None = None
        row = QHBoxLayout(self)
        row.setContentsMargins(0, 0, 0, 0)
        row.addWidget(self.text, 1)
        if each_frame:
            self.each = QCheckBox("Each Frame")
            self.each.setToolTip(EACH_FRAME_HELP)
            self.each.setChecked(self._always)
            self.each.setEnabled(not self._always)
            self.each.toggled.connect(lambda *_: self.changed.emit())
            row.addWidget(self.each)
        row.addWidget(self.use)

    def _typed(self, _text: str) -> None:
        self._uids = ()
        self._update_each()
        self.changed.emit()

    def _update_each(self) -> None:
        if self.each is not None and not self._always:
            self.each.setEnabled(not self._uids)
            if self._uids:
                self.each.setChecked(False)

    def use_selection(self) -> None:
        got = self._picked() if self._picked is not None else None
        if got:
            uids, words = got
            self.set_atoms(AtomSet(uids=uids), words)

    def set_atoms(self, atoms: AtomSet, words: str = "") -> None:
        self._uids = atoms.uids
        self.text.setText(words if atoms.uids else atoms.text)
        if self.each is not None and not self._always:
            self.each.setChecked(atoms.dynamic)
        self._update_each()
        self.changed.emit()

    def atoms(self) -> AtomSet:
        if self._uids:
            return AtomSet(uids=self._uids)
        dynamic = self.each is not None and self.each.isChecked()
        return AtomSet(self.text.text().strip(), dynamic=dynamic)


def _spin(low: float, high: float, step: float, value: float, suffix: str) -> QDoubleSpinBox:
    box = QDoubleSpinBox()
    box.setRange(low, high)
    box.setSingleStep(step)
    box.setDecimals(1)
    box.setSuffix(suffix)
    box.setValue(value)
    return box


def _combo(choices, current) -> QComboBox:
    box = QComboBox()
    for key, title in choices:
        box.addItem(title, key)
    box.setCurrentIndex(max(box.findData(current), 0))
    return box


class MeasureDialog(ToolDialog):
    """A new measure of *kind* for *protein*, or *measure* edited."""

    def __init__(
        self, ctx: ViewerContext, protein: str, kind: str, measure: Measure | None = None
    ) -> None:
        verb = "Edit" if measure is not None else "Add"
        super().__init__(dialog_parent(ctx), f"{verb} {TITLES[kind]}", guide="analyzing-a-run")
        self.ctx, self.protein, self.kind, self.measure = ctx, protein, kind, measure
        params = dict(DEFAULTS[kind]) | (dict(measure.params) if measure is not None else {})
        inputs = self.section("Input")
        self.name = inputs.row("Name", QLineEdit(measure.name if measure is not None else ""),
                               help="The measure's name in the tables. Left empty, one is "
                               "made from its atoms.")  # fmt: skip
        self.name.textEdited.connect(lambda *_: self.refresh())
        self.fields: list[AtomField] = []
        starts = STARTS.get(kind, ())
        each = "always" if kind == COUNT else "optional" if kind in DYNAMIC_KINDS else ""
        for k, title in enumerate(set_titles(kind)):
            field = AtomField(self.picked, each)
            if measure is not None:
                field.set_atoms(measure.atoms[k], self.words(measure.atoms[k]))
            elif k < len(starts):
                field.set_atoms(AtomSet(starts[k]))
            field.changed.connect(self.refresh)
            inputs.row(title, field, help=SELECTION_HELP)
            self.fields.append(field)
        self.ligand: QComboBox | None = None
        if kind in BY_LIGAND:
            self.ligand = QComboBox()
            for _residue, label in self._ligands():
                self.ligand.addItem(label, label)
            self.ligand.setCurrentIndex(max(self.ligand.findData(params["ligand"]), 0))
            inputs.row(
                "Ligand",
                self.ligand,
                help="The ligand whose RMSD, interactions and poses are followed."
                if kind == OVERVIEW
                else "The ligand whose rotatable bonds are followed: "
                "single bonds out of rings, amides and symmetric ends such as CF3 left out.",
            )
        self._method(kind, params)

    def _method(self, kind: str, params: dict) -> None:
        self.reference = self.per = self.cutoff = self.side = None
        self.color = self.clusters = None
        self.kinds: dict[str, QCheckBox] = {}
        self.weight = self.context = self.components = None
        self.between = self.count = None
        if kind == COUNT:
            self.count = self.section("Method").row(
                "Count", _combo(((ATOMS, "Atoms"), (RESIDUES, "Residues"),
                                 (WATERS, "Waters")), params["count"]),
                help="How many atoms the selection holds in each frame, how many residues they "
                "belong to, or how many of those residues are waters.",
            )  # fmt: skip
        elif kind == CONTACTS:
            self._contacts(params)
        elif kind in (RG, SASA, SECONDARY):
            self._structural(kind, params)
        elif kind == PCA:
            self._pca(params)
        elif kind == RMSD:
            method = self.section("Method")
            self.reference = method.row(
                "Reference",
                _combo(((FIRST, "First Frame"), (STRUCTURE, "Structure"),
                        (AVERAGE, "Average Structure")), params["reference"]),
                help="Measured against the first frame analyzed, the structure as shown (the "
                "crystal, as prepared), or the run's average structure.",
            )  # fmt: skip
        elif kind == RMSF:
            method = self.section("Method")
            self.per = method.row(
                "Per", _combo(((BY_RESIDUE, "Residue"), (BY_ATOM, "Atom")), params["per"]),
                help="A residue's RMSF is the mean of its measured atoms'.",
            )  # fmt: skip
            output = self.section("Output")
            self.color = output.row("", QCheckBox("Color Protein"),
                                     help="Color each residue by its RMSF: blue under 0.75 Å, "
                                     "then 1.25, 2 and 3 Å, red beyond.")  # fmt: skip
            self.color.setChecked(bool(params["color"]))
        elif kind in GEOMETRY:
            method = self.section("Method")
            unit = " Å" if kind == DISTANCE else "°"
            high = 100.0 if kind == DISTANCE else 360.0
            self.cutoff = method.row(
                "Cutoff", _spin(0.0, high, 0.5, float(params["cutoff"]), unit),
                help="The share of frames at or below (or above) it goes in the summary, and "
                "a histogram opens with the frames table. 0 for none.",
            )  # fmt: skip
            self.cutoff.setSpecialValueText("None")
            self.side = method.row("Count Frames", _combo(((BELOW, "At or Below"),
                                   (ABOVE, "At or Above")), params["side"]))  # fmt: skip
            self.cutoff.valueChanged.connect(lambda *_: self.refresh())
            if kind == DISTANCE:
                self.between = method.row(
                    "Between", _combo(((CENTROID, "Centroids"), (NEAREST, "Nearest Atoms")),
                                      params["between"]),
                    help="The distance between the two points' centroids, or between the "
                    "closest atom of one and the closest of the other in each frame.",
                )  # fmt: skip
        elif kind == OVERVIEW:
            more = self.section("More Options", collapsed=True)
            self.cutoff = more.row(
                "Cluster Cutoff", _spin(0.5, 10.0, 0.5, float(params["cutoff"]), " Å"),
                help="Ligand poses within this heavy-atom RMSD of a cluster's center (fitted "
                "on the pocket) join it (the GROMOS method).",
            )  # fmt: skip
            output = self.section("Output")
            self.color = output.row("", QCheckBox("Color by RMSF"),
                                     help="Color each residue of the protein by how far its "
                                     "α-carbon moved about its mean place: blue under 0.75 Å, "
                                     "then 1.25, 2 and 3 Å, red beyond.")  # fmt: skip
            self.clusters = output.row("", QCheckBox("Cluster Rows"),
                                       help="A row in this table per cluster of the ligand's "
                                       "poses, largest first: the representative pose, its "
                                       "frame and the share of frames.")  # fmt: skip
            self.color.setChecked(bool(params["color"]))
            self.clusters.setChecked(bool(params["clusters"]))

    def _contacts(self, params: dict) -> None:
        method = self.section("Method")
        chosen = str(params["kinds"])
        on = set(CONTACT_KINDS) if chosen == ALL_KINDS else set(chosen.split(","))
        boxes = QWidget()
        grid = QGridLayout(boxes)
        grid.setContentsMargins(0, 0, 0, 0)
        for k, (key, title) in enumerate(CONTACT_KINDS.items()):
            box = QCheckBox(title)
            box.setToolTip(KIND_HELP[key])
            box.setChecked(key in on)
            box.toggled.connect(lambda *_: self.refresh())
            grid.addWidget(box, k // 2, k % 2)
            self.kinds[key] = box
        method.row("Kinds", boxes, help="The interactions of Set A with Set B that are counted, "
                   "found in each frame by PLIP's criteria, as for a pose.")  # fmt: skip
        self.per = method.row(
            "Per", _combo(((BY_RESIDUE, "Residue Pair"), (BY_ATOM, "Atom Pair")), params["per"]),
            help="An interaction is counted once per frame for the two residues (or atoms) it "
            "joins; its occupancy is the share of frames it holds in.",
        )  # fmt: skip
        output = self.section("Output")
        self.color = output.row("", QCheckBox("Color Protein"),
                                 help="Color each residue in an interaction by the highest "
                                 "occupancy among them: pale yellow under 25%, then 50% and "
                                 "75%, dark red beyond.")  # fmt: skip
        self.color.setChecked(bool(params["color"]))

    def _structural(self, kind: str, params: dict) -> None:
        if kind == RG:
            self.weight = self.section("Method").row(
                "Weight", _combo(((MASS, "Mass"), (NO_WEIGHT, "None")), params["weight"]),
                help="Each atom weighted by its mass (cpptraj's radgyr), or all alike.",
            )  # fmt: skip
            return
        if kind == SASA:
            method = self.section("Method")
            self.context = method.row(
                "Context", _combo(((IN_COMPLEX, "In the Complex"), (ALONE, "Alone")),
                                  params["context"]),
                help="The atoms' surface with everything else in the complex around them "
                "(water left out: it is the solvent), or with nothing but themselves. The two "
                "differ by the area the complex buries. Shrake–Rupley, 960 points per atom, a "
                "1.4 Å probe and Bondi's radii.",
            )  # fmt: skip
            self.per = method.row(
                "Per", _combo(((BY_RESIDUE, "Residue"), (BY_ATOM, "Atom")), params["per"]),
                help="The table of mean areas has a row per residue, or per atom.",
            )  # fmt: skip
            tip = (
                "Color each residue by its mean area: dark blue under 10 Å², then 30, 60 "
                "and 100 Å², red beyond."
            )
        else:
            tip = "Color each residue by the state it is in most often: helix, strand or coil."
        self.color = self.section("Output").row("", QCheckBox("Color Protein"), help=tip)
        self.color.setChecked(bool(params["color"]))

    def _pca(self, params: dict) -> None:
        method = self.section("Method")
        self.components = QSpinBox()
        self.components.setRange(1, MOST_COMPONENTS)
        self.components.setValue(int(params["components"]))
        method.row("Components", self.components,
                   help="The principal components whose scores go in the frames table and "
                   "whose motion can be played; the variance table lists the first 20 "
                   "whatever this is.")  # fmt: skip
        self.weight = method.row(
            "Weight", _combo(((NO_WEIGHT, "None"), (MASS, "Mass")), params["weight"]),
            help="The covariance of the atoms' positions as they are (cpptraj's covar), or "
            "each weighted by the square root of its mass (mwcovar). The frames are fitted on "
            "the Fit On atoms onto the run's average structure first.",
        )  # fmt: skip
        self.color = self.section("Output").row(
            "", QCheckBox("Color Protein"),
            help="Color each residue by its share of the first component, relative to the "
            "residue that moves most in it: blue under 10%, then 25, 50 and 75%, red beyond.",
        )  # fmt: skip
        self.color.setChecked(bool(params["color"]))

    def kinds_setting(self) -> str:
        """The kinds checked, as the measure's ``kinds`` setting."""
        on = [key for key, box in self.kinds.items() if box.isChecked()]
        return ALL_KINDS if len(on) == len(CONTACT_KINDS) else ",".join(on)

    # -- the viewer ---------------------------------------------------------------------------
    def _ligands(self) -> list[tuple[int, str]]:
        found = run.structure_of(self.ctx, self.protein)
        return run.ligand_choices(found[0]) if found is not None else []

    def picked(self) -> tuple[tuple[int, ...], str] | None:
        """The protein's atoms selected in the viewer, by uid, and in words."""
        shown = macromolecule_workspace(self.ctx).session().display(self.protein)
        if shown is None:
            return None
        chosen = np.flatnonzero(shown.selected & shown.active)
        if not len(chosen):
            return None
        return tuple(int(u) for u in shown.structure.uid[chosen]), self.words(
            AtomSet(uids=tuple(int(u) for u in shown.structure.uid[chosen]))
        )

    def words(self, atoms: AtomSet) -> str:
        """*atoms* in words: its text, or the atoms it names."""
        if not atoms.uids:
            return atoms.text
        found = run.structure_of(self.ctx, self.protein)
        return describe_uids(found[0], atoms.uids) if found is not None else ""

    # -- the measure --------------------------------------------------------------------------
    def made(self) -> Measure:
        params: dict = {}
        if self.reference is not None:
            params["reference"] = self.reference.currentData()
        if self.per is not None:
            params["per"] = self.per.currentData()
        if self.cutoff is not None:
            params["cutoff"] = float(self.cutoff.value())
        if self.side is not None:
            params["side"] = self.side.currentData()
        if self.color is not None:
            params["color"] = self.color.isChecked()
        if self.clusters is not None:
            params["clusters"] = self.clusters.isChecked()
        if self.kinds:
            params["kinds"] = self.kinds_setting() or ALL_KINDS
        if self.weight is not None:
            params["weight"] = self.weight.currentData()
        if self.components is not None:
            params["components"] = int(self.components.value())
        if self.context is not None:
            params["context"] = self.context.currentData()
        if self.between is not None:
            params["between"] = self.between.currentData()
        if self.count is not None:
            params["count"] = self.count.currentData()
        if self.ligand is not None:
            label = self.ligand.currentData()
            params["ligand"] = label if isinstance(label, str) else ""
        atoms = tuple(field.atoms() for field in self.fields)
        name = self.name.text().strip() or self.default_name(atoms)
        key = self.measure.key if self.measure is not None else ""
        return Measure(key, self.protein, self.kind, name, atoms, params)

    def default_name(self, atoms: tuple[AtomSet, ...]) -> str:
        if self.kind in BY_LIGAND and self.ligand is not None and self.ligand.currentText():
            title = "Overview" if self.kind == OVERVIEW else "Torsions"
            return f"{title} {self.ligand.currentText()}"
        if self.kind in GEOMETRY:
            return engine.default_name(self.kind, [self.words(a) for a in atoms])
        if atoms and atoms[0].text:
            return f"{TITLES[self.kind]} {atoms[0].text}"
        return TITLES[self.kind]

    def problem(self) -> str:
        for field, title in zip(self.fields, set_titles(self.kind), strict=True):
            if field.atoms().empty:
                return f"Choose the atoms of {title}"
        if self.kinds and not self.kinds_setting():
            return "Choose a kind of interaction"
        found = run.structure_of(self.ctx, self.protein)
        if found is None:
            return f"{self.protein} is not in this document"
        s, model = found
        try:
            engine.resolve(s, self.made(), s.active(), run.named_masks(self.ctx, self.protein, s),
                           model)  # fmt: skip
        except MeasureError as err:
            return str(err)
        return ""

    def verb(self) -> str:
        return "Save" if self.measure is not None else "Add"

    def run(self):
        kept = macromolecule_workspace(self.ctx).md_measures
        made = self.made()
        if self.measure is not None:
            kept.put(replace(made, key=self.measure.key))
        else:
            kept.add(made)
        return None


def describe_uids(s, uids) -> str:
    """Atoms named by uid, in words: one or two atoms by name, more by their residues."""
    index = s.indices(np.asarray(uids, np.int64))
    found = index[index >= 0]
    gone = len(index) - len(found)
    lost = f" ({gone} missing)" if gone else ""
    if not len(found):
        return f"{plural(len(index), 'atom')}, all missing"
    if len(found) <= 2:
        return " + ".join(s.atom_label(int(i)) for i in found) + lost
    residues = np.unique(s.residue_of[found])
    if len(residues) == 1:
        return f"{plural(len(found), 'atom')} of {s.residue_label(int(residues[0]))}{lost}"
    first, last = s.residue_label(int(residues[0])), s.residue_label(int(residues[-1]))
    return f"{plural(len(found), 'atom')} of {first} to {last}{lost}"


def open_measure(ctx: ViewerContext, protein: str, kind: str, measure: Measure | None = None):
    return ctx.show_dialog(MeasureDialog(ctx, protein, kind, measure))
