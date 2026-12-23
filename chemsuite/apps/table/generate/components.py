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
"""REINVENT's own scoring components, as an objective can name them.

Phase 2 put chemsuite into a run as **one ordinary ``ExternalProcess`` component** so that
REINVENT's own could sit beside it in the same ``[stage.scoring]`` block. This is the catalog of
the ones chemsuite offers, read off the 4.9.34 install's registry
(``reinvent.scoring.config.get_registry``) rather than its documentation, and checked against
``configs/SCORING.md`` for the spelling each one is written with.

Three rules shape it.

- **At most one editable parameter**, never two. Everything else REINVENT needs is written from
  :attr:`Component.fixed`, so a row in the objective grid is a component and at most one box, and
  every number chemsuite does not ask for is recorded here instead of being invisible.
- **A component's number is transformed inside REINVENT**, from a registry with no linear ramp,
  so only the curve shapes :mod:`chemsuite.apps.table.generate.scoring` can render exactly are
  allowed (:data:`RENDERABLE`). The two linear ramps and the bell curve are refused rather than
  approximated.
- **Only what needs nothing but REINVENT itself.** Anything wanting a second install, a database
  file chemsuite does not build, or a license the project will not take is left out, each with
  its reason in :data:`NOT_OFFERED` — a list, not a silence, so the next person can see what was
  weighed.

The three components that are not scorers at all are not here: ``CustomAlerts`` and
``ReactionFilter`` are filters and ``MatchingSubstructure`` is a penalty that multiplies the whole
score, so none of them takes a transform or a weight and none is an endpoint.
:mod:`chemsuite.apps.table.generate.constraints` holds those.
"""

from __future__ import annotations

from dataclasses import dataclass

#: the component takes nothing from the chemist
NO_PARAM = ""
#: one SMARTS pattern
SMARTS = "smarts"
#: one or more reference structures, as SMILES
SMILES = "smiles"

#: the desirability shapes :mod:`chemsuite.apps.table.generate.scoring` renders into REINVENT's own
#: transform registry. The soft ``maximize``/``minimize``/``target`` ramps and ``gaussian`` are
#: absent because REINVENT has nothing that draws them: see that module for what each becomes.
RENDERABLE = ("sigmoid", "reversesigmoid", "doublesigmoid", "maximize", "minimize", "target")
#: of those, the ones REINVENT can only draw as a step, so the row's **Step** is forced on
STEP_ONLY = ("maximize", "minimize", "target")

PROPERTIES = "Physical properties"
SYNTHESIS = "Synthesizability"
CHEMINFORMATICS = "Cheminformatics"
SHAPE = "3D shape"
FRAGMENT = "Fragment (Linker)"
GROUPS = (PROPERTIES, SYNTHESIS, CHEMINFORMATICS, SHAPE, FRAGMENT)

#: what a duplicate of chemsuite's own descriptor says for itself, since both are offered
DUPLICATE = (
    "REINVENT's own; the Descriptor kind computes the same property with every curve shape "
    "and a histogram."
)


@dataclass(frozen=True)
class Component:
    """One of REINVENT's scoring components, and how chemsuite writes it.

    *name* is the key written into the config, in upstream's own spelling — REINVENT lowercases
    it and drops ``-`` and ``_`` before looking it up, so the spelling is for the chemist reading
    the config, not for the parser.
    """

    name: str
    title: str
    group: str
    #: the one thing the chemist fills in: :data:`NO_PARAM`, :data:`SMARTS` or :data:`SMILES`
    param: str = NO_PARAM
    #: what REINVENT calls that parameter
    param_name: str = ""
    #: the parameters chemsuite always writes, which the dialog never asks for
    fixed: tuple[tuple[str, object], ...] = ()
    #: the generators this suits; empty means all of them
    generators: tuple[str, ...] = ()
    #: it embeds a conformer per molecule, so it costs far more than the rest
    slow: bool = False
    note: str = ""
    #: how an endpoint names it, where two entries share one component (PMI's two properties);
    #: empty means *name* itself
    id: str = ""

    @property
    def key(self) -> str:
        """How an endpoint names this component: unique even where two share a *name*."""
        return self.id or self.name

    def tip(self) -> str:
        """The tooltip: what it is, and what chemsuite fixed on the chemist's behalf."""
        parts = [self.note] if self.note else []
        if self.slow:
            parts.append("Embeds a 3D conformer for every molecule of every batch, so it is slow.")
        if self.fixed:
            said = ", ".join(f"{key} = {_shown(value)}" for key, value in self.fixed)
            parts.append(f"chemsuite writes {said}.")
        return " ".join(parts)


def _shown(value: object) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    return f'"{value}"' if isinstance(value, str) else str(value)


def _plain(name: str, title: str, note: str = DUPLICATE) -> Component:
    """A component that takes no parameters and scores the whole molecule."""
    return Component(name, title, PROPERTIES, note=note)


def _fragment(name: str, title: str, note: str = "") -> Component:
    """One of the fragment descriptors, which score only what LinkInvent invented."""
    return Component(name, title, FRAGMENT, generators=("linker",), note=note)


#: Every component offered, in the order a chemist meets them. The physical properties duplicate
#: chemsuite's own descriptors on purpose — a chemist following REINVENT's documentation should
#: find the name it uses — and say so in their tooltip.
COMPONENTS: tuple[Component, ...] = (
    _plain("QED", "QED"),
    _plain("SlogP", "SlogP"),
    _plain("MolecularWeight", "Molecular weight"),
    Component(
        "TPSA",
        "TPSA",
        PROPERTIES,
        fixed=(("includeSandP", False),),
        note=DUPLICATE,
    ),
    _plain("GraphLength", "Graph length"),
    _plain("LargestRingSize", "Largest ring size"),
    _plain("NumAtomStereoCenters", "Stereocenters"),
    _plain("HBondAcceptors", "H-bond acceptors"),
    _plain("HBondDonors", "H-bond donors"),
    _plain("NumRotBond", "Rotatable bonds"),
    _plain("Csp3", "Fraction sp3"),
    _plain("numsp", "sp atoms"),
    _plain("numsp2", "sp2 atoms"),
    _plain("numsp3", "sp3 atoms"),
    _plain("NumHeavyAtoms", "Heavy atoms"),
    _plain("NumHeteroAtoms", "Heteroatoms"),
    _plain("NumRings", "Rings"),
    _plain("NumAromaticRings", "Aromatic rings"),
    _plain("NumAliphaticRings", "Aliphatic rings"),
    Component("SAScore", "Synthetic accessibility", SYNTHESIS, note=DUPLICATE),
    Component(
        "TanimotoSimilarity",
        "Similarity to reference",
        CHEMINFORMATICS,
        param=SMILES,
        param_name="smiles",
        fixed=(
            ("radius", 2),
            ("use_counts", True),
            ("use_features", False),
            ("aggregation", "max"),
        ),
        note="Morgan (ECFP4) Tanimoto to the nearest of the reference structures.",
    ),
    Component(
        "GroupCount",
        "Substructure count",
        CHEMINFORMATICS,
        param=SMARTS,
        param_name="smarts",
        note="How many times the SMARTS matches.",
    ),
    Component(
        "PMI",
        "Shape (NPR1)",
        SHAPE,
        fixed=(("property", "npr1"),),
        slow=True,
        note="The first normalized principal moment of inertia: rod to sphere.",
        id="PMI:npr1",
    ),
    Component(
        "PMI",
        "Shape (NPR2)",
        SHAPE,
        fixed=(("property", "npr2"),),
        slow=True,
        note="The second normalized principal moment of inertia: disc to sphere.",
        id="PMI:npr2",
    ),
    Component(
        "MolVolume",
        "Molecular volume",
        SHAPE,
        fixed=(("grid_spacing", 0.2), ("box_margin", 2.0)),
        slow=True,
        note="The volume of the embedded conformer.",
    ),
    # The fragment descriptors, which cap the attachment points with hydrogen and score only the
    # linker LinkInvent invented. ``configs/SCORING.md`` documents them for LinkInvent alone, so
    # they are offered there alone; the registry's ``FragmentDistanceMatrix`` is not documented
    # at all and is left out.
    _fragment("FragmentQed", "Fragment QED"),
    _fragment("FragmentMolecularWeight", "Fragment molecular weight"),
    _fragment("FragmentSlogP", "Fragment SlogP"),
    _fragment("FragmentTPSA", "Fragment TPSA"),
    _fragment("FragmentNumHeavyAtoms", "Fragment heavy atoms"),
    _fragment("FragmentNumHeteroAtoms", "Fragment heteroatoms"),
    _fragment("FragmentNumRings", "Fragment rings"),
    _fragment("FragmentNumAromaticRings", "Fragment aromatic rings"),
    _fragment("FragmentNumAliphaticRings", "Fragment aliphatic rings"),
    _fragment("FragmentNumRotBond", "Fragment rotatable bonds"),
    _fragment("FragmentNumAtomStereoCenters", "Fragment stereocenters"),
    _fragment("FragmentHBondAcceptors", "Fragment H-bond acceptors"),
    _fragment("FragmentHBondDonors", "Fragment H-bond donors"),
    _fragment("FragmentCsp3", "Fragment fraction sp3"),
    _fragment("Fragmentnumsp", "Fragment sp atoms"),
    _fragment("Fragmentnumsp2", "Fragment sp2 atoms"),
    _fragment("Fragmentnumsp3", "Fragment sp3 atoms"),
    _fragment(
        "FragmentEffectiveLength",
        "Fragment effective length",
        "The shortest path between the two attachment points.",
    ),
    _fragment(
        "FragmentGraphLength",
        "Fragment graph length",
        "The longest topological distance inside the linker.",
    ),
    _fragment(
        "FragmentLengthRatio",
        "Fragment length ratio",
        "Effective length over graph length, as a percentage.",
    ),
)

#: Why each of the registry's other components is not offered. Written down rather than left to
#: be rediscovered: several are a decision, not an oversight.
NOT_OFFERED: dict[str, str] = {
    "ROCSSimilarity": "needs the OpenEye toolkit, which is proprietary",
    "Qptuna": "QPTUNA's license is not one this project takes",
    "ChemProp": "chemprop needs torch, which stays out of every interpreter chemsuite drives",
    "ChemProp2": "chemprop needs torch, which stays out of every interpreter chemsuite drives",
    "DockStream": "an external install and configuration of its own",
    "Icolos": "an external install and configuration of its own",
    "Maize": "an external install and configuration of its own",
    "REST": "needs a prediction server chemsuite knows nothing about",
    "CAZP": "needs an AiZynthFinder configuration: still an open question in GENERATE_PLAN.md",
    "SynthSense": "needs an AiZynthFinder configuration: an open question in GENERATE_PLAN.md",
    "RingPrecedence": "needs a precedence database chemsuite does not build",
    "FingerprintPrecedence": "needs a precedence database chemsuite does not build",
    "RDKitDescriptors": "the Descriptor kind offers the whole catalog, with a histogram",
    "CustomAlerts": "the Alerts kind offers real alert sets rather than a list of SMARTS",
    "MMP": "answers with a category, which needs a value mapping no desirability curve draws",
    "TanimotoDistance": "a deprecated alias of TanimotoSimilarity: use a falling curve instead",
    "PathFPSimilarity": "TanimotoSimilarity covers similarity to a reference set",
    "FragmentDistanceMatrix": "in the registry but not in REINVENT's own documentation",
    "MyScorer": "upstream's worked example, not a real component",
    "ExternalProcess": "that is how chemsuite itself is scored",
}

_BY_KEY = {item.key: item for item in COMPONENTS}


def by_key(key: str) -> Component | None:
    """The component an endpoint names, or ``None``."""
    return _BY_KEY.get(key)


def component_choices(generator: str = "") -> list[tuple[str, str]]:
    """Every component *generator* can use, as (key, title), in the catalog's order.

    An empty *generator* offers all of them, which is what a dialog shows before one is chosen.
    """
    return [
        (item.key, item.title)
        for item in COMPONENTS
        if not item.generators or not generator or generator in item.generators
    ]


def component_problem(key: str, param: str, generator: str = "") -> str:
    """Why this component cannot be scored as named, or ``""``."""
    found = by_key(key)
    if found is None:
        return f"There is no REINVENT component called {key!r}."
    if found.generators and generator and generator not in found.generators:
        from .config import GENERATOR_BY_KEY

        named = [GENERATOR_BY_KEY[key].title for key in found.generators if key in GENERATOR_BY_KEY]
        suits = " or ".join(named or list(found.generators))
        return f"{found.title} only scores what {suits} generates."
    if found.param == NO_PARAM:
        return ""
    if not param.strip():
        wanted = "a SMARTS pattern" if found.param == SMARTS else "at least one structure"
        return f"{found.title} needs {wanted}."
    return _param_problem(found, param)


def _param_problem(found: Component, param: str) -> str:
    from rdkit import Chem, rdBase

    with rdBase.BlockLogs():
        if found.param == SMARTS:
            if Chem.MolFromSmarts(param.strip()) is None:
                return f"{param.strip()!r} is not a SMARTS pattern."
            return ""
        bad = [text for text in reference_smiles(param) if Chem.MolFromSmiles(text) is None]
    if bad:
        return f"{bad[0]!r} is not a structure {found.title} can compare against."
    return ""


def reference_smiles(param: str) -> list[str]:
    """The structures in a :data:`SMILES` parameter: one per line, or separated by commas."""
    text = param.replace(",", "\n")
    return [part.strip() for part in text.split("\n") if part.strip()]


def param_value(found: Component, param: str) -> object:
    """What REINVENT is given for this component's editable parameter."""
    if found.param == SMILES:
        return reference_smiles(param)
    return param.strip()
