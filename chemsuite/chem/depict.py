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

"""2D structure pictures for table cells, tooltips and exports (Qt-free).

A molecule keeps the 2D coordinates it was drawn with (e.g. from ChemDraw via SDF) so chemists
see their own orientation. Molecules with no coordinates, or with 3D coordinates, get a fresh
2D layout (CoordGen, which lays out macrocycles and bridged rings far better than the default).
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence

from rdkit import Chem, rdBase
from rdkit.Chem import rdChemReactions, rdCIPLabeler, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Geometry import Point2D

rdDepictor.SetPreferCoordGen(True)

#: Bond length in device pixels at scale 1: keeps small molecules from being blown up so a
#: column of compounds reads at one consistent size; large ones still shrink to fit.
_BOND_PX = 22.0
#: Property carrying an atom's index in the molecule as given, while hydrogens are removed.
_SOURCE = "_depictSourceAtom"
#: The CIP labeler's budget: well past what drug-like molecules and peptides need (it reports
#: under 10,000 comparisons for most), and about a tenth of a second at worst.
_CIP_BUDGET = 100_000


def pinned_layout(mol: Chem.Mol, pinned: Mapping[int, Point2D] | None = None) -> None:
    """Give *mol* RDKit's own 2D layout, with the *pinned* atoms (index → position) kept
    exactly where they are put; ``canonOrient`` is off, so the pins set the orientation.

    The app prefers CoordGen (set above), which treats pinned atoms only as a rough guide, so
    that preference is lifted meanwhile. Raises RDKit's ``ValueError``/``RuntimeError`` when
    the pins cannot be honored.
    """
    prefer = rdDepictor.GetPreferCoordGen()
    rdDepictor.SetPreferCoordGen(False)
    try:
        with rdBase.BlockLogs():
            if pinned:
                rdDepictor.Compute2DCoords(mol, coordMap=dict(pinned), canonOrient=False)
            else:
                rdDepictor.Compute2DCoords(mol)
    finally:
        rdDepictor.SetPreferCoordGen(prefer)


def depiction_mol(mol: Chem.Mol) -> Chem.Mol:
    """*mol* itself if it has 2D coordinates, else a copy with a computed 2D layout.

    3D structures (conformers) are drawn without their explicit hydrogens, as chemists draw.
    Each kept atom of such a copy remembers its index in *mol* (see :func:`drawn_highlight`), since
    removing hydrogens renumbers the rest.
    """
    if mol.GetNumConformers() and not mol.GetConformer().Is3D():
        return mol
    with rdBase.BlockLogs():
        if mol.GetNumConformers():
            copy = Chem.Mol(mol)
            for atom in copy.GetAtoms():
                atom.SetIntProp(_SOURCE, atom.GetIdx())
            copy = Chem.RemoveHs(copy)
        else:
            copy = Chem.Mol(mol)
    copy.RemoveAllConformers()
    with rdBase.BlockLogs():
        rdDepictor.Compute2DCoords(copy)
    return copy


def _drawn_index(shown: Chem.Mol) -> dict[int, int] | None:
    """Where each atom of the molecule as given ended up in *shown*; None when unchanged."""
    first = shown.GetAtomWithIdx(0) if shown.GetNumAtoms() else None
    if first is None or not first.HasProp(_SOURCE):
        return None
    return {atom.GetIntProp(_SOURCE): atom.GetIdx() for atom in shown.GetAtoms()}


#: The strongest highlight: a warm orange that reads on white and on the dark theme's base.
_HIGHLIGHT = (0.93, 0.44, 0.18)
#: What a faded highlight blends toward, light theme and dark.
_PAPER, _INK = (1.0, 1.0, 1.0), (0.12, 0.12, 0.12)
#: How far each weaker rank fades toward the background, and as far as fading goes.
_FADE_STEP, _FADE_MOST = 0.34, 0.68
#: How far the other marks fade back while one atom is emphasized, and how much larger the
#: emphasized atom's highlight is drawn than RDKit's own (0.3 of a bond).
_FADE_BEHIND, _EMPHASIS_RADIUS = 0.6, 0.5


def graded_colors(
    atoms: Sequence[tuple[int, float | None]], dark: bool = False
) -> dict[int, tuple[float, float, float]]:
    """A highlight color per atom of *atoms* (``(index, score)``, best first): the best site in
    full strength, each weaker score fainter.

    Atoms of equal score share a color — symmetry-equivalent atoms score identically, and
    shading them differently would invent a ranking the model did not make. Atoms with no score
    at all are all drawn in full strength.
    """
    background = _INK if dark else _PAPER
    colors: dict[int, tuple[float, float, float]] = {}
    rank = 0
    last: float | None = atoms[0][1] if atoms else None
    for atom, score in atoms:
        if score != last:
            rank += 1
        last = score
        colors[atom] = _faded(background, min(_FADE_MOST, _FADE_STEP * rank))
    return colors


def scored_colors(
    atoms: Sequence[tuple[int, float]], dark: bool = False
) -> dict[int, tuple[float, float, float]]:
    """A highlight color per atom of *atoms* (``(index, score)``), shaded by how the score
    compares with the best one: the best atom in full strength, an atom of half its score
    halfway faded.

    This is the shading for a view that marks *every* scored atom, where
    :func:`graded_colors` — which steps one notch per distinct score and so bottoms out after
    three of them — would draw a dozen atoms in the same faint tint. Scores at or below zero,
    and every atom when the best score is not above zero, are drawn as faint as the shading
    goes rather than left unmarked: the caller chooses which atoms are worth marking at all.
    """
    background = _INK if dark else _PAPER
    best = max((score for _, score in atoms), default=0.0)
    colors: dict[int, tuple[float, float, float]] = {}
    for atom, score in atoms:
        share = max(0.0, min(1.0, score / best)) if best > 0 else 0.0
        colors[atom] = _faded(background, _FADE_MOST * (1.0 - share))
    return colors


def emphasized(
    colors: Mapping[int, tuple[float, float, float]], atom: int, dark: bool = False
) -> dict[int, tuple[float, float, float]]:
    """*colors* with *atom* drawn in full strength and every other atom faded back toward the
    background, keeping their shading relative to each other: one atom brought forward with
    the rest still there for context. *atom* indexes the drawing, as *colors* does."""
    background = _INK if dark else _PAPER
    paper_red, paper_green, paper_blue = background
    keep = 1.0 - _FADE_BEHIND
    shown = {
        index: (
            red * keep + paper_red * _FADE_BEHIND,
            green * keep + paper_green * _FADE_BEHIND,
            blue * keep + paper_blue * _FADE_BEHIND,
        )
        for index, (red, green, blue) in colors.items()
    }
    shown[atom] = _HIGHLIGHT
    return shown


def emphasis_radii(atom: int) -> dict[int, float]:
    """The highlight radius for *atom* when it is emphasized (see :func:`emphasized`), for
    :func:`render_png`'s *highlight_radii*."""
    return {atom: _EMPHASIS_RADIUS}


def drawn_index(shown: Chem.Mol, atom: int) -> int | None:
    """*atom* of the molecule as given, as an atom of *shown*, or None when it is not drawn
    (a hydrogen left out of a 3D structure)."""
    where = _drawn_index(shown)
    if where is None:
        return atom if 0 <= atom < shown.GetNumAtoms() else None
    return where.get(atom)


def drawn_highlight(
    shown: Chem.Mol,
    atoms: Sequence[tuple[int, float | None]],
    dark: bool = False,
    shade: Callable[[Sequence[tuple[int, float]], bool], dict] = graded_colors,
) -> tuple[list[int], dict[int, tuple[float, float, float]]]:
    """The atoms of *shown* to highlight and their colors, from ``(atom, score)`` pairs that
    index the molecule as given (best first). *shade* is :func:`graded_colors`, one notch per
    rank, or :func:`scored_colors`, by the score itself."""
    where = _drawn_index(shown)
    kept: list[tuple[int, float | None]] = []
    for atom, score in atoms:
        if where is None:
            if atom < shown.GetNumAtoms():
                kept.append((atom, score))
        elif atom in where:
            kept.append((where[atom], score))
    return [atom for atom, _ in kept], shade(kept, dark)


def drawn_notes(shown: Chem.Mol, notes: Mapping[int, str]) -> dict[int, str]:
    """*notes* (keyed by the molecule as given) keyed by the atoms of *shown* instead, for
    :func:`render_png`; an atom that is not drawn, such as a hydrogen left out of a 3D
    structure, drops out."""
    where = _drawn_index(shown)
    if where is None:
        return {atom: text for atom, text in notes.items() if atom < shown.GetNumAtoms()}
    return {where[atom]: text for atom, text in notes.items() if atom in where}


def _faded(background: tuple[float, float, float], fade: float) -> tuple[float, float, float]:
    """The highlight color blended *fade* of the way toward *background*."""
    red, green, blue = _HIGHLIGHT
    paper_red, paper_green, paper_blue = background
    keep = 1.0 - fade
    return (
        red * keep + paper_red * fade,
        green * keep + paper_green * fade,
        blue * keep + paper_blue * fade,
    )


def fitted_size(
    mol: Chem.Mol, max_width: int, max_height: int, *, min_width: int = 56, min_height: int = 40
) -> tuple[int, int]:
    """The box (in pixels at scale 1) that holds *mol* drawn at the normal bond length, no
    larger than ``max_width x max_height``: a small molecule gets a small box instead of a
    large empty one, and a large one fills the box (shrinking only as much as it must)."""
    shown = depiction_mol(mol)
    if not shown.GetNumConformers() or shown.GetNumAtoms() == 0:
        return max_width, max_height
    positions = shown.GetConformer().GetPositions()[:, :2]
    lengths = [
        float(((positions[b.GetBeginAtomIdx()] - positions[b.GetEndAtomIdx()]) ** 2).sum()) ** 0.5
        for b in shown.GetBonds()
    ]
    bond = sum(lengths) / len(lengths) if lengths else 1.5
    extent = (positions.max(axis=0) - positions.min(axis=0)) / max(bond, 1e-6) * _BOND_PX
    margin = 1.6 * _BOND_PX  # room for atom labels and padding on both sides
    width = min(max_width, max(min_width, round(extent[0] + margin)))
    height = min(max_height, max(min_height, round(extent[1] + margin)))
    return int(width), int(height)


def render_png(
    mol: Chem.Mol,
    width: int,
    height: int,
    *,
    scale: float = 1.0,
    dark: bool = False,
    highlight_atoms: list[int] | None = None,
    highlight_bonds: list[int] | None = None,
    highlight_colors: Mapping[int, tuple[float, float, float]] | None = None,
    highlight_radii: Mapping[int, float] | None = None,
    atom_notes: Mapping[int, str] | None = None,
    attachments: bool = False,
    stereo_labels: bool = False,
) -> bytes:
    """PNG bytes of *mol* centered in a transparent ``width x height`` pixel box.

    *scale* is the device pixel ratio (2 on Retina/HiDPI screens), so lines and labels stay the
    same physical size on every display. Highlight indices refer to :func:`depiction_mol`'s
    atoms and bonds (the same as *mol*'s unless *mol* is 3D); *highlight_colors* gives an atom
    a color of its own (see :func:`graded_colors`) instead of the one color for all, and
    *highlight_radii* a larger or smaller highlight (in bond lengths; RDKit's own is 0.3).
    *atom_notes* writes a small label beside the atoms it names (see :func:`drawn_notes`),
    leaving the molecule given untouched. With *attachments*, dummy atoms (``*``) are drawn
    as attachment points (a wavy line) and methyl
    groups are written out, as for a substituent. With *stereo_labels*, stereocenters and
    double bonds are labeled with their CIP descriptors (see :func:`cip_labeled`).
    """
    shown = depiction_mol(mol)
    if stereo_labels:
        shown = cip_labeled(shown)
    if atom_notes:
        # a copy: depiction_mol gives back a 2D molecule as it is, and the notes are this
        # drawing's, not a property of the caller's (cached) molecule
        shown = Chem.Mol(shown)
        for atom, text in atom_notes.items():
            if 0 <= atom < shown.GetNumAtoms():
                shown.GetAtomWithIdx(int(atom)).SetProp("atomNote", str(text))
    drawer = rdMolDraw2D.MolDraw2DCairo(max(int(width), 1), max(int(height), 1))
    options = drawer.drawOptions()
    if dark:
        rdMolDraw2D.SetDarkMode(options)
    options.clearBackground = False
    options.dummiesAreAttachments = attachments
    options.explicitMethyl = attachments  # a substituent's lone carbon reads as CH3, not a stub
    options.padding = 0.06
    options.fixedBondLength = _BOND_PX * scale
    options.bondLineWidth = max(1.0, 1.4 * scale)
    options.minFontSize = int(9 * scale)
    options.maxFontSize = int(15 * scale)
    options.addStereoAnnotation = stereo_labels
    with rdBase.BlockLogs():
        try:
            rdMolDraw2D.PrepareAndDrawMolecule(
                drawer,
                shown,
                highlightAtoms=highlight_atoms or [],
                highlightBonds=highlight_bonds or [],
                highlightAtomColors=dict(highlight_colors or {}),
                highlightAtomRadii={int(a): float(r) for a, r in (highlight_radii or {}).items()},
            )
        except (RuntimeError, ValueError):  # e.g. a structure that cannot be kekulized
            drawer = rdMolDraw2D.MolDraw2DCairo(max(int(width), 1), max(int(height), 1))
            drawer.drawOptions().clearBackground = False
            drawer.drawOptions().prepareMolsBeforeDrawing = False
            drawer.DrawMolecule(shown)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


def cip_labeled(mol: Chem.Mol) -> Chem.Mol:
    """A copy of *mol* whose stereocenters and double bonds carry CIP labels from RDKit's
    true CIP ranking (Hanson et al., JCIM 2018), which also tells pseudoasymmetric centers
    (r/s) that the legacy ranking misses; the drawing shows them as (R), (S), (E), (Z).

    A structure too symmetric to rank within the budget keeps the legacy labels the drawing
    assigns itself. Centers in an AND/OR group are drawn with the group (and1, or1) instead.
    """
    copy = Chem.Mol(mol)
    with rdBase.BlockLogs():
        try:
            rdCIPLabeler.AssignCIPLabels(copy, maxRecursiveIterations=_CIP_BUDGET)
        except (RuntimeError, ValueError):
            return Chem.Mol(mol)
    return copy


def render_reaction_png(
    rxn: rdChemReactions.ChemicalReaction,
    width: int,
    height: int,
    *,
    scale: float = 1.0,
    dark: bool = False,
) -> bytes | None:
    """PNG bytes of *rxn* (reactants, arrow with agents above it, products) in a transparent
    ``width x height`` box, drawn as :func:`render_png` draws molecules; None if RDKit cannot
    draw it. Atom map numbers are left out: in a cell they are clutter, and the sketcher shows
    them."""
    copy = rdChemReactions.ChemicalReaction(rxn)
    for template in [*copy.GetReactants(), *copy.GetAgents(), *copy.GetProducts()]:
        for atom in template.GetAtoms():
            atom.SetAtomMapNum(0)
    drawer = rdMolDraw2D.MolDraw2DCairo(max(int(width), 1), max(int(height), 1))
    options = drawer.drawOptions()
    if dark:
        rdMolDraw2D.SetDarkMode(options)
    options.clearBackground = False
    options.padding = 0.04
    options.fixedBondLength = _BOND_PX * scale
    options.bondLineWidth = max(1.0, 1.4 * scale)
    options.minFontSize = int(9 * scale)
    options.maxFontSize = int(15 * scale)
    options.addStereoAnnotation = False
    with rdBase.BlockLogs():
        try:
            drawer.DrawReaction(copy)
        except (RuntimeError, ValueError):
            return None
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


def alignment_core(text: str) -> Chem.Mol | None:
    """The core that drawings are aligned to, from SMILES (or SMARTS), with 2D coordinates.

    None when *text* reads as neither.
    """
    text = text.strip()
    if not text:
        return None
    with rdBase.BlockLogs():
        core = Chem.MolFromSmiles(text) or Chem.MolFromSmarts(text)
        if core is None:
            return None
        core.UpdatePropertyCache(strict=False)
        try:
            rdDepictor.Compute2DCoords(core)
        except (RuntimeError, ValueError):
            return None
    return core


def aligned_mol(mol: Chem.Mol, core: Chem.Mol) -> Chem.Mol:
    """A copy of *mol* laid out so the atoms matching *core* sit where they do in *core*.

    Molecules without the core keep their usual drawing, so a column can be aligned even when
    only some rows share it. The molecule itself (and its saved coordinates) is not changed.
    """
    shown = depiction_mol(mol)
    with rdBase.BlockLogs():
        if not shown.HasSubstructMatch(core):
            return shown
        copy = Chem.Mol(shown)
        try:
            rdDepictor.GenerateDepictionMatching2DStructure(copy, core, acceptFailure=True)
        except (RuntimeError, ValueError):
            return shown
    return copy
