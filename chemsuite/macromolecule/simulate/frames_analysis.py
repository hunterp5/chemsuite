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

"""What a run did, measured frame by frame for the chemist (MD_PLAN, D4).

The frames here are the structure's: one position per atom of the
:class:`~chemsuite.macromolecule.structure.model.Structure`, already fitted on the α-carbons
onto it, as the player reads them (``tools/macromolecule/md/played.py``). So the measures are named
by the structure's own residues, and a cluster's representative frame is a pose in the
structure's frame.

* **RMSD** against the first frame analyzed, the way :mod:`.analyse` measures the gate: the
  protein's α-carbons fitted on themselves, the pocket's heavy atoms fitted on the α-carbons,
  and the ligand's heavy atoms fitted on the **pocket** — never on the ligand, which would hide
  a ligand that has left.
* **RMSF** of each residue's α-carbon about its mean position.
* **Interactions** of the ligand with everything near it, per frame
  (:func:`chemsuite.macromolecule.chem.interactions.find`), keyed by their kind and partner
  residue; the share of frames each holds is its occupancy. The waters the run added are not in
  the frames, so only contacts with the structure's own waters count.
* **Clusters** of the ligand's poses by the GROMOS algorithm (Daura et al., *Angew. Chem. Int.
  Ed.* 1999, 38, 236): the frame with the most others within the cutoff is a cluster's center,
  it and those are taken out, and so on until none is left. Each center is its cluster's
  representative frame.

Qt-free: numpy, scipy and the structure.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np
from scipy.spatial import cKDTree

from chemsuite.core.jobs import CancelToken, check
from chemsuite.macromolecule.chem import interactions as contacts
from chemsuite.macromolecule.structure.model import AMINO, NUCLEIC, Structure

from .analyse import ALPHA, POCKET, displacement, fitted

#: Å: two ligand poses this close (heavy-atom RMSD, fitted on the pocket) are one cluster
CUTOFF = 2.0
#: frames clustered at most; past it an even subset is, and the rest join their nearest center
MOST_CLUSTERED = 2000
#: an interaction in fewer frames than this share has no column of its own
MIN_OCCUPANCY = 0.05
#: interaction columns at most, the most occupied kept
MOST_CONTACT_COLUMNS = 40

FRAME, TIME = "Frame", "Time (ns)"
RMSD_PROTEIN, RMSD_POCKET, RMSD_LIGAND = "RMSD Protein (Å)", "RMSD Pocket (Å)", "RMSD Ligand (Å)"
CLUSTER = "Cluster"


@dataclass(frozen=True)
class Cluster:
    """One family of ligand poses: its number (1 the largest), its representative frame (an
    index into the frames analyzed), how many frames it holds and their share."""

    number: int
    center: int
    size: int
    share: float


@dataclass(frozen=True)
class RunAnalysis:
    """A run measured, one value per frame analyzed unless said otherwise."""

    frame_ps: float
    first: int  # the index of the first frame analyzed, among the frames read
    rmsd_protein: tuple[float, ...]
    rmsd_pocket: tuple[float, ...] = ()
    rmsd_ligand: tuple[float, ...] = ()
    #: the residues with an α-carbon, and the RMSF of each (Å)
    rmsf_residues: tuple[int, ...] = ()
    rmsf: tuple[float, ...] = ()
    #: per interaction ("Hydrogen Bond A/ASP 855"), whether it holds in each frame; the most
    #: occupied first
    contacts: dict[str, tuple[bool, ...]] = field(default_factory=dict)
    cluster: tuple[int, ...] = ()  # each frame's cluster number (none without a ligand)
    clusters: tuple[Cluster, ...] = ()
    stride: int = 1  # every stride-th frame read was analyzed, from *first*

    @property
    def n_frames(self) -> int:
        return len(self.rmsd_protein)

    def occupancy(self, contact: str) -> float:
        held = self.contacts.get(contact, ())
        return sum(held) / len(held) if held else 0.0

    def frame_number(self, index: int) -> int:
        """The number the player shows for frame *index* of those analyzed (from 1)."""
        return self.first + index * self.stride + 1

    def frame_index(self, index: int) -> int:
        """The index among the frames read of frame *index* of those analyzed."""
        return self.first + index * self.stride

    def to_columns(self) -> dict[str, list]:
        """The frames table: a row per frame, the interactions held in at least
        :data:`MIN_OCCUPANCY` of them as 0/1 columns (the most occupied, at most
        :data:`MOST_CONTACT_COLUMNS`)."""
        numbers = [self.frame_number(i) for i in range(self.n_frames)]
        out: dict[str, list] = {
            FRAME: numbers,
            TIME: [round(k * self.frame_ps / 1000.0, 6) for k in numbers],
            RMSD_PROTEIN: list(self.rmsd_protein),
        }
        if self.rmsd_ligand:
            out[RMSD_POCKET] = list(self.rmsd_pocket)
            out[RMSD_LIGAND] = list(self.rmsd_ligand)
        if self.cluster:
            out[CLUSTER] = list(self.cluster)
        kept = [c for c in self.contacts if self.occupancy(c) >= MIN_OCCUPANCY]
        for contact in kept[:MOST_CONTACT_COLUMNS]:
            out[contact] = [int(h) for h in self.contacts[contact]]
        return out

    def most_mobile(self, count: int = 3) -> list[int]:
        """The residues whose α-carbons moved most, most first."""
        order = np.argsort(np.asarray(self.rmsf))[::-1][:count]
        return [self.rmsf_residues[int(i)] for i in order]


def alpha_carbons(s: Structure, active: np.ndarray) -> np.ndarray:
    """The indices of the active α-carbons (C4' of a nucleic acid)."""
    kind = s.res_kind[s.residue_of]
    trace = ((s.name == ALPHA) & (kind == AMINO)) | ((s.name == "C4'") & (kind == NUCLEIC))
    return np.flatnonzero(trace & active)


def pocket_atoms(
    s: Structure, xyz: np.ndarray, ligand: np.ndarray, active: np.ndarray
) -> np.ndarray:
    """The polymer heavy atoms within :data:`~.analyse.POCKET` of the ligand's in *xyz*."""
    polymer = np.isin(s.res_kind[s.residue_of], (AMINO, NUCLEIC)) & (s.element != 1) & active
    heavy = np.flatnonzero(polymer)
    if not len(ligand) or not len(heavy):
        return np.zeros(0, int)
    near = cKDTree(xyz[ligand]).query(xyz[heavy], distance_upper_bound=POCKET)[0]
    return heavy[near <= POCKET]


def analyse_frames(
    s: Structure,
    frames: np.ndarray,
    frame_ps: float,
    *,
    ligand: int = -1,
    active: np.ndarray | None = None,
    first: int = 0,
    stride: int = 1,
    cutoff: float = CUTOFF,
    progress: Callable[[int, int], None] | None = None,
    cancel: CancelToken | None = None,
) -> RunAnalysis:
    """Measure *frames* ``(k, n, 3)`` of *s* (fitted on its α-carbons, :data:`frame_ps` apart),
    the residue *ligand* as the ligand (-1 for none). *first* is the index of ``frames[0]``
    among the frames read and *stride* the step between the frames given, so frame numbers
    match the player's. *progress* hears (frames done,
    frames) as the interactions are found, the slow part; *cancel* is checked at each frame."""
    frames = np.asarray(frames, dtype=np.float32)  # a played run's, up to its memory cap
    if frames.ndim != 3 or frames.shape[1:] != (s.n_atoms, 3) or not len(frames):
        raise ValueError(f"frames of {s.n_atoms} atoms are (k, n, 3), at least one")
    active = s.active() if active is None else np.asarray(active, dtype=bool)
    reference = frames[0].astype(np.float64)
    carbons = alpha_carbons(s, active)
    if len(carbons) < 3:
        carbons = np.flatnonzero(active & (s.element != 1))
    trace = frames[:, carbons].astype(np.float64)
    rmsf = np.sqrt(((trace - trace.mean(axis=0)) ** 2).sum(axis=2).mean(axis=0))
    result = RunAnalysis(
        frame_ps=frame_ps,
        first=first,
        rmsd_protein=displacement(frames, reference, carbons, carbons),
        rmsf_residues=tuple(int(r) for r in s.residue_of[carbons]),
        rmsf=tuple(float(v) for v in rmsf),
        stride=stride,
    )
    if ligand < 0:
        return result
    mine = s.residue_of == ligand
    heavy = np.flatnonzero(mine & (s.element != 1) & active)
    pocket = pocket_atoms(s, reference, heavy, active)
    on = pocket if len(pocket) >= 3 else carbons
    poses = np.stack([fitted(frame.astype(np.float64), reference, on)[heavy] for frame in frames])
    cluster, clusters = gromos(poses, cutoff)
    return RunAnalysis(
        frame_ps=frame_ps,
        first=first,
        rmsd_protein=result.rmsd_protein,
        rmsd_pocket=displacement(frames, reference, pocket, carbons),
        rmsd_ligand=displacement(frames, reference, heavy, on),
        rmsf_residues=result.rmsf_residues,
        rmsf=result.rmsf,
        contacts=held_contacts(s, frames, mine, active, progress, cancel),
        cluster=cluster,
        clusters=clusters,
        stride=stride,
    )


def held_contacts(
    s: Structure,
    frames: np.ndarray,
    query: np.ndarray,
    active: np.ndarray,
    progress: Callable[[int, int], None] | None = None,
    cancel: CancelToken | None = None,
) -> dict[str, tuple[bool, ...]]:
    """Each interaction of the *query* atoms, and whether it holds in each frame; the most
    occupied first."""
    held: dict[str, set[int]] = {}
    for k, frame in enumerate(frames):
        check(cancel)
        if progress is not None:
            progress(k, len(frames))
        found = contacts.find(s.with_coords(frame), query, active)
        for kind, partner in zip(found.kind.tolist(), found.b.tolist(), strict=True):
            label = s.residue_label(int(s.residue_of[partner]))
            held.setdefault(f"{contacts.NAMES[kind]} {label}", set()).add(k)
    order = sorted(held, key=lambda c: (-len(held[c]), c))
    return {c: tuple(k in held[c] for k in range(len(frames))) for c in order}


def pairwise_rmsd(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """The RMSD between every pose of *a* ``(i, m, 3)`` and every pose of *b* ``(j, m, 3)``."""
    x, y = a.reshape(len(a), -1), b.reshape(len(b), -1)
    d2 = (x * x).sum(1)[:, None] + (y * y).sum(1)[None, :] - 2.0 * x @ y.T
    return np.sqrt(np.maximum(d2, 0.0) / a.shape[1])


def gromos(
    poses: np.ndarray, cutoff: float = CUTOFF, most: int = MOST_CLUSTERED
) -> tuple[tuple[int, ...], tuple[Cluster, ...]]:
    """Each pose's cluster number (1 the largest) and the clusters, by GROMOS on *poses*
    ``(k, m, 3)``. Past *most* poses an even subset is clustered and every other pose joins the
    cluster of its nearest center."""
    k = len(poses)
    if not k or poses.shape[1] == 0:
        return (), ()
    chosen = np.unique(np.linspace(0, k - 1, min(k, most)).round().astype(int))
    near = pairwise_rmsd(poses[chosen], poses[chosen]) <= cutoff
    left = np.ones(len(chosen), bool)
    centers: list[int] = []  # indices into chosen
    while left.any():
        counts = (near & left[None, :]).sum(axis=1)
        counts[~left] = -1
        center = int(np.argmax(counts))
        centers.append(center)
        left &= ~near[center]
    # every pose joins the cluster of its nearest center
    nearest = np.argmin(pairwise_rmsd(poses, poses[chosen[centers]]), axis=1)
    sizes = np.bincount(nearest, minlength=len(centers))
    order = [int(c) for c in np.argsort(-sizes, kind="stable") if sizes[c]]  # largest first
    number = np.zeros(len(centers), int)
    number[order] = np.arange(1, len(order) + 1)
    clusters = tuple(
        Cluster(int(number[c]), int(chosen[centers[c]]), int(sizes[c]), float(sizes[c] / k))
        for c in order
    )
    return tuple(int(number[n]) for n in nearest), clusters
