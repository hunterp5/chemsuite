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

"""The Trajectory Analysis pane in the app: its measures, presets and the viewer's measurements
(MD_ANALYSIS_PLAN, T1).

Analyze… in the Simulations pane opens it on a run. A protein with nothing to measure yet starts
with the Standard preset (the Overview, D4's analysis), so one click still gives D4's result.
"""

from __future__ import annotations

from chemsuite.apps.viewer.simulate.analysis import engine
from chemsuite.apps.viewer.workspace.md_measures import (
    ABOVE,
    ALL_KINDS,
    ALONE,
    ANGLE,
    AVERAGE,
    BY_ATOM,
    CONTACT_KINDS,
    CONTACTS,
    COUNT,
    DCCM,
    DIHEDRAL,
    DISTANCE,
    FIRST,
    GEOMETRY,
    LIGAND_TORSIONS,
    MASS,
    NEAREST,
    NO_WEIGHT,
    OVERVIEW,
    PCA,
    RG,
    RMSD,
    RMSF,
    SASA,
    SECONDARY,
    STRUCTURE,
    TORSIONS,
    AtomSet,
    MdMeasures,
    Measure,
)
from chemsuite.core.wording import plural

from ...context import ViewerContext
from ...window import macromolecule_workspace, say
from . import modes, run
from .measure_dialog import describe_uids, open_measure

#: the kinds of a measurement of two, three and four atoms
BY_POINTS = {2: DISTANCE, 3: ANGLE, 4: DIHEDRAL}
CALPHAS = "polymer and name CA"
LIGAND_HEAVY = "ligand and not hydrogen"
PROTEIN_HEAVY = "polymer and not hydrogen"
POCKET = "byres (polymer within 5 of ligand) and not hydrogen"
REFERENCE_TITLES = {FIRST: "first frame", STRUCTURE: "structure", AVERAGE: "average structure"}


def _measures(ctx: ViewerContext) -> MdMeasures:
    return macromolecule_workspace(ctx).md_measures


# -- presets and measurements --------------------------------------------------------------------
def preset_measures(ctx: ViewerContext, protein: str, preset: str) -> list[Measure]:
    """The measures of *preset* for *protein*: Standard, its Overview; Stability, RMSDs of the
    protein's α-carbons and (with a ligand) of the ligand on its pocket, the α-carbons' RMSF
    coloring the protein, the protein's radius of gyration, SASA and secondary structure, and
    (with a ligand) its SASA in the complex, its torsions and its hydrogen bonds; Ligand
    Interactions (with a ligand), its contacts of every kind with everything else (the protein,
    metals, waters and other ligands, as the Overview's), coloring the protein by their
    occupancy."""
    from chemsuite.apps.viewer.ui.md_analysis import LIGAND_INTERACTIONS, STABILITY, STANDARD

    found = run.structure_of(ctx, protein)
    choices = run.ligand_choices(found[0]) if found is not None else []
    ligand = choices[0][1] if choices else ""
    if preset == STANDARD:
        name = f"Overview {ligand}" if ligand else "Overview"
        return [Measure("", protein, OVERVIEW, name, (), {"ligand": ligand})]
    if preset == LIGAND_INTERACTIONS:
        if not ligand:
            return []
        mine = ligand_selection(found[0], choices[0][0])
        sides = (AtomSet(mine), AtomSet(f"not ({mine})"))  # every partner, as the Overview's
        return [Measure("", protein, CONTACTS, f"Contacts {ligand}", sides, {"color": True})]
    if preset != STABILITY:
        return []
    calphas = (AtomSet(CALPHAS), AtomSet(CALPHAS))
    out = [Measure("", protein, RMSD, "RMSD Cα", calphas)]
    if ligand:
        on_pocket = (AtomSet(LIGAND_HEAVY), AtomSet(POCKET))
        out.append(Measure("", protein, RMSD, "RMSD Ligand on Pocket", on_pocket,
                           {"reference": STRUCTURE}))  # fmt: skip
    out.append(Measure("", protein, RMSF, "RMSF Cα", calphas, {"color": True}))
    out.append(Measure("", protein, RG, "Radius of Gyration", (AtomSet(PROTEIN_HEAVY),)))
    out.append(Measure("", protein, SASA, "SASA Protein", (AtomSet("polymer"),)))
    out.append(Measure("", protein, SECONDARY, "Secondary Structure", (AtomSet("polymer"),)))
    if ligand:
        mine = ligand_selection(found[0], choices[0][0])
        out.append(Measure("", protein, SASA, f"SASA {ligand}", (AtomSet(mine),)))
        out.append(Measure("", protein, LIGAND_TORSIONS, f"Torsions {ligand}", (),
                           {"ligand": ligand}))  # fmt: skip
        sides = (AtomSet(mine), AtomSet(f"not ({mine})"))
        out.append(Measure("", protein, CONTACTS, f"H-Bonds {ligand}", sides,
                           {"kinds": "hbond", "per": BY_ATOM}))  # fmt: skip
    return out


def ligand_selection(s, residue: int) -> str:
    """The selection of one ligand residue of *s*: its chain, number and name."""
    chain = str(s.chain_name[s.chain_of[residue]])
    seq = f"{int(s.res_seq[residue])}{str(s.icode[residue])}"
    return f"chain {chain} and resi {seq} and resn {s.res_name[residue]}"


def add_preset(ctx: ViewerContext, protein: str, preset: str) -> list[Measure]:
    """Add *preset*'s measures to *protein*'s."""
    made = [_measures(ctx).add(m) for m in preset_measures(ctx, protein, preset)]
    if made:
        say(ctx, f"Added {plural(len(made), 'measure')} to {protein}")
    return made


def from_measurements(ctx: ViewerContext, protein: str) -> list[Measure]:
    """A distance, angle or dihedral for each of the viewer's measurements on *protein*'s atoms
    alone, those already measured left out."""
    session = macromolecule_workspace(ctx).session()
    found = run.structure_of(ctx, protein)
    if found is None:
        return []
    s = found[0]
    kept = {(m.kind, tuple(a.uids for a in m.atoms)) for m in _measures(ctx).of(protein)}
    made = []
    for points in session.measurements:
        kind = BY_POINTS.get(len(points))
        if kind is None or any(p[0] != protein for p in points):
            continue
        uids = tuple((int(p[1]),) for p in points)
        if (kind, uids) in kept:
            continue
        atoms = tuple(AtomSet(uids=u) for u in uids)
        name = engine.default_name(kind, [describe_uids(s, u) for u in uids])
        made.append(_measures(ctx).add(Measure("", protein, kind, name, atoms)))
        kept.add((kind, uids))
    if made:
        say(ctx, f"Added {plural(len(made), 'measure')} from the viewer's measurements")
    else:
        say(ctx, f"No new distance, angle or dihedral is measured on {protein}")
    return made


# -- describing ----------------------------------------------------------------------------------
def describe(ctx: ViewerContext, measure: Measure) -> str:
    """The atoms *measure* uses, in words."""
    if measure.kind in (OVERVIEW, LIGAND_TORSIONS):
        return measure.get("ligand") or "The first ligand"
    found = run.structure_of(ctx, measure.protein)
    words = []
    for atoms in measure.atoms:
        if atoms.uids:
            words.append(describe_uids(found[0], atoms.uids) if found is not None else
                         plural(len(atoms.uids), "atom"))  # fmt: skip
        else:
            words.append(f"{atoms.text} (each frame)" if atoms.dynamic else atoms.text)
    if measure.kind in (RMSD, RMSF, PCA, DCCM):
        return f"{words[0]}, fitted on {words[1]}"
    return " – ".join(words)


def _geometry_settings(measure: Measure) -> str:
    out = ["Nearest atoms"] if measure.get("between") == NEAREST else []
    cutoff = float(measure.get("cutoff"))
    if cutoff > 0:
        unit = "Å" if measure.kind == DISTANCE else "°"
        side = "≥" if measure.get("side") == ABOVE else "≤"
        out.append(f"frames {side} {cutoff:g} {unit}")
    text = ", ".join(out)
    return text[:1].upper() + text[1:]


def settings(measure: Measure) -> str:
    """*measure*'s settings, in words."""
    if measure.kind == RMSD:
        return f"Against the {REFERENCE_TITLES[measure.get('reference')]}"
    if measure.kind == RMSF:
        per = "Per atom" if measure.get("per") == BY_ATOM else "Per residue"
        return f"{per}, colors" if measure.get("color") else per
    if measure.kind == RG:
        return "Unweighted" if measure.get("weight") == NO_WEIGHT else "Mass-weighted"
    if measure.kind == SASA:
        where = "Alone" if measure.get("context") == ALONE else "In the complex"
        per = "per atom" if measure.get("per") == BY_ATOM else "per residue"
        return f"{where}, {per}, colors" if measure.get("color") else f"{where}, {per}"
    if measure.kind == SECONDARY:
        return "Colors" if measure.get("color") else ""
    if measure.kind in (TORSIONS, LIGAND_TORSIONS, DCCM):
        return ""
    if measure.kind == PCA:
        out = [plural(int(measure.get("components")), "component")]
        if measure.get("weight") == MASS:
            out.append("mass-weighted")
        if measure.get("color"):
            out.append("colors")
        return ", ".join(out)
    if measure.kind == CONTACTS:
        kinds = str(measure.get("kinds"))
        named = "All kinds" if kinds == ALL_KINDS else ", ".join(
            CONTACT_KINDS[k] for k in kinds.split(","))  # fmt: skip
        per = "per atom" if measure.get("per") == BY_ATOM else "per residue"
        return f"{named}, {per}, colors" if measure.get("color") else f"{named}, {per}"
    if measure.kind == COUNT:
        return f"Counting {measure.get('count')}"
    if measure.kind in GEOMETRY:
        return _geometry_settings(measure)
    out = [f"Clusters at {float(measure.get('cutoff')):g} Å"]
    if measure.get("color"):
        out.append("RMSF colors")
    if measure.get("clusters"):
        out.append("cluster rows")
    return ", ".join(out)


# -- the pane ------------------------------------------------------------------------------------
def runs(ctx: ViewerContext):
    from chemsuite.apps.viewer.ui.md_analysis import Run

    out = []
    for record in reversed(tuple(macromolecule_workspace(ctx).md_runs)):
        out.append(Run(record.key, run.run_label(record), record.protein))
    return out


def _panel(ctx: ViewerContext):
    from chemsuite.apps.viewer.ui.md_analysis import AnalysisPanel

    panel = ctx.find_panel(AnalysisPanel.tool_id)
    return panel if isinstance(panel, AnalysisPanel) else None


def show_analysis(ctx: ViewerContext, key: str | list[str] | None = None, *, seed: bool = True):
    """Open the Trajectory Analysis pane (or bring the open one forward) on the run *key* (or
    several runs of one protein); with *seed*, a protein with nothing to measure gets the
    Standard preset."""
    from chemsuite.apps.viewer.ui.md_analysis import STANDARD, AnalysisPanel, Calls

    from ...open_panes import SIMULATIONS_ID
    from ...window import TOOL_ID

    workspace = macromolecule_workspace(ctx)
    first = key[0] if isinstance(key, list) and key else key
    record = workspace.md_runs.get(first) if isinstance(first, str) else None
    if seed and record is not None and not workspace.md_measures.of(record.protein):
        for measure in preset_measures(ctx, record.protein, STANDARD):
            workspace.md_measures.add(measure)
    panel = _panel(ctx)
    if panel is None:
        calls = Calls(
            runs=lambda: runs(ctx),
            problem=lambda chosen, skip, stride: run.problem_runs(ctx, chosen, skip, stride),
            analyze=lambda chosen, skip, stride: run.analyze_runs(ctx, chosen, skip, stride),
            add=lambda protein, kind: open_measure(ctx, protein, kind),
            edit=lambda measure: open_measure(ctx, measure.protein, measure.kind, measure),
            preset=lambda protein, preset: add_preset(ctx, protein, preset),
            from_measurements=lambda protein: from_measurements(ctx, protein),
            describe=lambda measure: describe(ctx, measure),
            settings=settings,
            modes=modes.titles,
            play_mode=lambda protein, index: modes.play(ctx, protein, index),
        )
        panel = AnalysisPanel(workspace.md_measures, calls, key, workspace.md_runs.changed)
        beside = ctx.find_panel(SIMULATIONS_ID) or ctx.find_panel(TOOL_ID)
        ctx.add_panel(panel, panel.title(), beside=beside)
    else:
        panel.fill_runs(key)
    return panel


def refresh(ctx: ViewerContext) -> None:
    """Tell the open pane an analysis finished (its modes may have changed)."""
    panel = _panel(ctx)
    if panel is not None:
        panel.refresh()


def restore_analysis(ctx: ViewerContext, state: dict):
    """Reopen the pane with the document, on the runs it had ticked (``run`` alone: older)."""
    keys = state.get("runs")
    if isinstance(keys, list) and keys and all(isinstance(k, str) for k in keys):
        return show_analysis(ctx, keys, seed=False)
    key = state.get("run")
    return show_analysis(ctx, key if isinstance(key, str) else None, seed=False)
