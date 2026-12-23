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
"""Protein test files (``tests/data/protein``, made by ``scripts/build_protein_fixtures.py``)."""

from __future__ import annotations

from dataclasses import replace
from functools import cache
from pathlib import Path

import pytest

from chemsuite.apps.viewer.ligands import molecules
from chemsuite.apps.viewer.structure import components, io
from chemsuite.apps.viewer.structure.model import Structure

DATA = Path(__file__).resolve().parents[2] / "data" / "protein"


def only_ligand(s: Structure) -> int:
    (residue,) = molecules.ligand_residues(s)
    return int(residue)


def without_file_components(s: Structure) -> Structure:
    """``s`` as read from a file that defines none of its components (a PDB file, say)."""
    return replace(s, meta={k: v for k, v in s.meta.items() if k != components.META_KEY})


@cache
def load(name: str) -> Structure:
    return io.read(DATA / name)


@pytest.fixture
def crambin() -> Structure:
    return load("1crn.cif.gz")


@pytest.fixture
def lysozyme() -> Structure:
    """T4 lysozyme L99A/M102Q with 2-propylphenol (JZ4), waters and alternate locations."""
    return load("3htb.cif.gz")


@pytest.fixture
def kinase() -> Structure:
    """Protein kinase A with ATP, two Mn and an inhibitor peptide (chains E and I)."""
    return load("1atp.cif.gz")


@pytest.fixture
def dfg_out() -> Structure:
    """VEGFR2 with a type II inhibitor (3BE2): DFG-out, BBAminus."""
    return load("3be2.cif.gz")


@pytest.fixture
def gpcr() -> Structure:
    """The β2-adrenergic receptor with T4 lysozyme in ICL3 (2RH1): a class A GPCR."""
    return load("2rh1.cif.gz")


@pytest.fixture
def glp1r() -> Structure:
    """The GLP-1 receptor with a peptide agonist (5NX2): a class B1 GPCR, with P6.47 mutated."""
    return load("5nx2.cif.gz")


@pytest.fixture
def mglu5() -> Structure:
    """mGlu5 with mavoglurant and T4 lysozyme in ICL2 (4OO9): a class C GPCR."""
    return load("4oo9.cif.gz")


@pytest.fixture
def fzd4() -> Structure:
    """Frizzled-4 with no ligand and rubredoxin in ICL3 (6BD4): a class F GPCR."""
    return load("6bd4.cif.gz")


@pytest.fixture
def flytrap() -> Structure:
    """mGlu5's extracellular domain with glutamate (3LMK, chain A alone)."""
    return load("3lmk_a.cif.gz")


@pytest.fixture
def kras_g12c() -> Structure:
    """KRAS G12C with sotorasib and GDP (6OIM, without its waters)."""
    return load("6oim.cif.gz")


@pytest.fixture
def thrombin() -> Structure:
    """Insertion codes, and PPACK (0G6) bound covalently to His57 and Ser195."""
    return load("1ppb.cif.gz")


@pytest.fixture
def nmr() -> Structure:
    """Ubiquitin, two NMR models, with hydrogens."""
    return load("1d3z_2models.cif.gz")


@pytest.fixture
def egfr() -> Structure:
    """EGFR T790M cut to the pocket of LXX-6-34 (80U): covalent on Cys797, a halogen bond."""
    return load("5gnk_pocket.cif.gz")
