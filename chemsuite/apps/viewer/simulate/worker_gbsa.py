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

"""The MM/GBSA half of the OpenMM worker: three systems, one geometry (``docs/GBSA_PLAN.md``).

The third part of the script :mod:`.worker` assembles, appended after :mod:`.worker_md` and
sharing its helpers (``_send``, ``Problems``, ``_build``, ``_platform``) and adding its request
to ``OPS``. A separate file because the whole script would otherwise pass the 1,000 lines
``tests/test_architecture.py`` allows.

Requests
    ``gbsa`` ``{"parts", "forcefield", "platform", "device"}``
        ``parts`` is three entries — ``complex``, ``receptor``, ``ligand`` — each a
        :class:`~.spec.SystemSpec` JSON and its positions (flat, ångströms), which the app made
        with :func:`.gbsa.split` so that all three carry one set of parameters and the small
        molecules keep the charges the ``charges`` op computed. Each is built in **vacuum**, a
        GBn2 force is added to it, and its energy is reported term by term in kcal/mol:
        ``{"complex": {...}, "receptor": {...}, "ligand": {...}}`` with ``vdw``, ``elec``,
        ``gb`` and ``bonded``. The nonpolar term is **not** here: the app measures it from its
        own surface (:func:`.gbsa.nonpolar`).

Why the GB force is built by hand, rather than by naming ``implicit/gbn2.xml`` as a
minimisation does: that file's script hard-codes ``SA='ACE'`` and offers no argument to turn it
off, so a system built from it carries OpenMM's analytic nonpolar term — 0.0054 kcal/mol/Å² on
an approximate surface, which G0 measured 2.16 kcal/mol away from the comparator's. Asking
``GBSAGBn2Force`` for the same force with ``SA=None`` is the only way to get the polar term
alone, and it is the same class, with the same parameters, that the XML would have used
(``getStandardParameters`` assigns mbondi3 radii, which G0 checked atom for atom against
tleap's).

Nothing here is imported by the app: the text is sent to the worker's interpreter.
"""

from __future__ import annotations

#: kcal/mol in a kJ/mol — OpenMM reports kJ, every number a chemist sees here is kcal
KCAL = 1.0 / 4.184
#: the dielectrics and salt the comparator runs with (`MMPBSA_mods/createinput.py`:
#: ``extdiel=80.0``, ``intdiel=1.0``, ``saltcon=0``), so that the gates compare like with like
SOLUTE_DIELECTRIC = 1.0
SOLVENT_DIELECTRIC = 80.0

GBSA_SCRIPT = r'''
# -- MM/GBSA ------------------------------------------------------------------------------------
GBSA_KCAL = 1.0 / 4.184
GBSA_SOLUTE_DIELECTRIC = 1.0
GBSA_SOLVENT_DIELECTRIC = 80.0
#: the bonded forces, whose energies cancel in the three-system difference and are reported
#: only so that the cancellation can be shown
GBSA_BONDED = ("HarmonicBondForce", "HarmonicAngleForce", "PeriodicTorsionForce",
               "CMAPTorsionForce", "CustomTorsionForce", "RBTorsionForce")
_GBSA_BUILT = {}
#: Contexts, by (system, platform, device, whether the charges are zeroed). A CustomGBForce's
#: kernels are compiled when its Context is made, which costs most of a second: with one pose
#: that is the whole cost, and with a pose set it would be paid again for every pose. The
#: receptor's Context is the one that matters — it is the same for every pose of a run.
_GBSA_CONTEXTS = {}
#: how many Contexts to keep. Each holds platform memory, so this is small: the three parts of
#: one complex, in both their forms, and the same again for the complex a second ligand makes.
GBSA_CONTEXTS_KEPT = 12


def _gbsa_zeroed(system):
    """*system* with every charge, and every exception's charge product, set to zero: its
    nonbonded energy is then the van der Waals term alone."""
    import copy

    import openmm

    bare = copy.deepcopy(system)
    for force in bare.getForces():
        if isinstance(force, openmm.NonbondedForce):
            for i in range(force.getNumParticles()):
                _, sigma, epsilon = force.getParticleParameters(i)
                force.setParticleParameters(i, 0.0, sigma, epsilon)
            for e in range(force.getNumExceptions()):
                p, q, _, sigma, epsilon = force.getExceptionParameters(e)
                force.setExceptionParameters(e, p, q, 0.0, sigma, epsilon)
    return bare


def _gbsa_system(spec, ff):
    """*spec* built in vacuum with a GBn2 force that has no nonpolar term: its key, the system,
    the same system with its charges zeroed, the force groups each energy is read from, and its
    number of atoms. Built systems are kept by their request, as ``build`` keeps its own, so a
    pose set rescored against one receptor builds and zeroes that receptor once."""
    import copy
    import hashlib
    import json

    import openmm
    from openmm.app.internal.customgbforces import GBSAGBn2Force

    key = hashlib.sha256(json.dumps([spec, ff], sort_keys=True).encode("utf-8")).hexdigest()
    if key in _GBSA_BUILT:
        return _GBSA_BUILT[key]
    vacuum = dict(ff)
    vacuum["solvent"] = "vacuum"
    made = _build(spec, vacuum)
    system = copy.deepcopy(made.system)
    nonbonded = [f for f in system.getForces() if isinstance(f, openmm.NonbondedForce)]
    if len(nonbonded) != 1:
        raise Problems([("system", "a GBn2 system needs exactly one NonbondedForce")])
    nonbonded = nonbonded[0]
    # as implicit/gbn2.xml does, less its SA='ACE': the polar term alone
    force = GBSAGBn2Force(solventDielectric=GBSA_SOLVENT_DIELECTRIC,
                          soluteDielectric=GBSA_SOLUTE_DIELECTRIC, SA=None)
    for i, p in enumerate(GBSAGBn2Force.getStandardParameters(made.topology)):
        charge = nonbonded.getParticleParameters(i)[0]
        force.addParticle([charge, p[0], p[1], p[2], p[3], p[4]])
    force.finalize()
    force.setNonbondedMethod(openmm.CustomGBForce.NoCutoff)
    system.addForce(force)
    groups = {}
    for i, each in enumerate(system.getForces()):
        each.setForceGroup(i)
        groups.setdefault(type(each).__name__, []).append(i)
    kept = (key, system, _gbsa_zeroed(system), groups, made.topology.getNumAtoms())
    while len(_GBSA_BUILT) >= KEEP * 3:
        dropped = next(iter(_GBSA_BUILT))
        del _GBSA_BUILT[dropped]
        for held in [c for c in _GBSA_CONTEXTS if c[0] == dropped]:
            del _GBSA_CONTEXTS[held]
    _GBSA_BUILT[key] = kept
    return kept


def _gbsa_context(key, system, zeroed, platform, device):
    """The Context for *system* (*zeroed*: the charge-free copy), made once and kept."""
    import openmm

    where = (key, platform, device, zeroed)
    if where not in _GBSA_CONTEXTS:
        while len(_GBSA_CONTEXTS) >= GBSA_CONTEXTS_KEPT:
            del _GBSA_CONTEXTS[next(iter(_GBSA_CONTEXTS))]
        plat, properties = _platform(platform, device)
        _GBSA_CONTEXTS[where] = openmm.Context(system, openmm.VerletIntegrator(0.001), plat,
                                               properties)
    return _GBSA_CONTEXTS[where]


def _gbsa_energies(made, positions, platform, device):
    """The energy of a built part at *positions*, by term, in kcal/mol.

    Electrostatics and van der Waals share one NonbondedForce, so the part is evaluated twice:
    once as it stands, and once with every charge zeroed, which leaves the van der Waals energy
    alone. Both Contexts are kept between poses (:data:`_GBSA_CONTEXTS`).
    """
    from openmm import unit

    key, system, bare, groups, _n = made

    def energies(which, zeroed):
        context = _gbsa_context(key, bare if zeroed else system, zeroed, platform, device)
        context.setPositions(positions)
        out = {}
        for name, indices in which.items():
            state = context.getState(getEnergy=True, groups=set(indices))
            out[name] = (state.getPotentialEnergy()
                         .value_in_unit(unit.kilojoule_per_mole) * GBSA_KCAL)
        return out

    full = energies(groups, False)
    vdw = energies({"NonbondedForce": groups["NonbondedForce"]}, True)["NonbondedForce"]
    return {
        "vdw": vdw,
        "elec": full["NonbondedForce"] - vdw,
        "gb": full.get("CustomGBForce", 0.0),
        "bonded": sum(value for name, value in full.items() if name in GBSA_BONDED),
    }


def gbsa(request):
    """The three parts' energies, each at its own positions."""
    import numpy

    ff = request["forcefield"]
    platform = request.get("platform", "")
    device = int(request.get("device", -1))
    out = {}
    for which in ("complex", "receptor", "ligand"):
        part = request["parts"][which]
        made = _gbsa_system(part["system"], ff)
        n = made[4]
        flat = part["positions"]
        if len(flat) != 3 * n:
            raise Problems([("system", "%s has %d atoms and %d coordinates"
                                       % (which, n, len(flat)))])
        xyz = numpy.asarray(flat, dtype=float).reshape(n, 3) / NM  # nm
        out[which] = _gbsa_energies(made, xyz, platform, device)
    return out


OPS["gbsa"] = lambda request, inbox, ident: gbsa(request)
'''
