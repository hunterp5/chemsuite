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
"""Chemistry ▸ Similarity ▸ Fingerprint…, Pharmacophore ▸ Gobbi 2D… and 3D Screen…, Substructure…,
3D Shape…, Diverse Subset…; Analyze ▸ Cluster…

One dialog per search method since 2026-12-21, in place of the single Search… dialog that
offered all of them at once: a chemist sees what each method asks for without unfolding
anything, and each dialog remembers its own last run.
"""

from __future__ import annotations

from chemsuite.apps.table.document.tool_api import Tool, ToolContext, shown

SIMILARITY = ("Chemistry", "Similarity")
PHARMACOPHORE = (*SIMILARITY, "Pharmacophore")


def _dialog(name: str):
    def make(ctx: ToolContext):
        from . import cluster, diverse, pharm3d, search

        cls = {
            "fingerprint": search.FingerprintSearchDialog,
            "pharm2d": search.PharmacophoreSearchDialog,
            "pharm3d": pharm3d.PharmacophoreScreenDialog,
            "substructure": search.SubstructureSearchDialog,
            "shape": search.ShapeSearchDialog,
            "diverse": diverse.DiverseSubsetDialog,
            "cluster": cluster.ClusterDialog,
        }[name]
        return cls(ctx)

    return make


def _search(tool_id: str, title: str, tip: str, menu: tuple[str, ...] = SIMILARITY) -> Tool:
    """One search method's menu entry. Every one of them can also screen a library file, so
    none of them needs a structure column in the table."""
    return Tool(
        id=tool_id,
        title=title,
        menu=menu,
        open=shown(_dialog(tool_id.removeprefix("similarity_"))),
        dialog=_dialog(tool_id.removeprefix("similarity_")),
        requires=("rdkit",),
        tip=tip,
    )


TOOLS = (
    _search(
        "similarity_fingerprint",
        "Fingerprint…",
        "Score rows, or screen a library file, against one or more structures by fingerprint "
        "similarity (ECFP4 and nine others, Tanimoto to Tversky).",
    ),
    _search(
        "similarity_pharm2d",
        "Gobbi 2D…",
        "Score rows, or screen a library file, by Gobbi's 2D pharmacophore fingerprint: pairs "
        "and triplets of donors, acceptors, charges, rings and hydrophobes, and the bonds "
        "between them.",
        menu=PHARMACOPHORE,
    ),
    _search(
        "similarity_pharm3d",
        "3D Screen…",
        "Screen the rows against a 3D pharmacophore — one the Protein Viewer keeps, or a MOE "
        ".ph4 or LigandScout .pml file — by aligning each row's conformers onto it; the "
        "aligned poses can be kept.",
        menu=PHARMACOPHORE,
    ),
    _search(
        "similarity_substructure",
        "Substructure…",
        "Score rows, or screen a library file, by what they share with the references: the "
        "largest common substructure, or the same Bemis–Murcko scaffold.",
    ),
    _search(
        "similarity_shape",
        "3D Shape…",
        "Superpose rows onto the references in 3D and score the fit by shape, shape plus "
        "features, or electrostatic field; the aligned poses can be kept.",
    ),
    Tool(
        id="diverse_subset",
        title="Diverse Subset…",
        menu=SIMILARITY,
        open=shown(_dialog("diverse")),
        dialog=_dialog("diverse"),
        requires=("rdkit",),
        tip="Pick compounds that cover the chemistry (MaxMin), optionally adding to a selection.",
    ),
    Tool(
        id="cluster",
        title="Cluster…",
        menu=("Analyze",),
        open=shown(_dialog("cluster")),
        dialog=_dialog("cluster"),
        requires=("rdkit", "sklearn", "scipy"),
        tip="Group compounds by fingerprints, number columns or scaffold.",
    ),
)
