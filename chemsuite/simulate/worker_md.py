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

"""The dynamics half of the OpenMM worker: solvation, and a run.

This is the second part of the script :mod:`.worker` assembles — one string, appended to that
one before ``main()`` is called, sharing its helpers (``_send``, ``Problems``, ``build``,
``_forcefield``, ``_topology``, ``_platform``) and adding its two requests to ``OPS``. It is a
separate file because the whole script would otherwise pass 1,000 lines, which
``tests/test_architecture.py`` does not allow.

Requests
    ``solvate`` ``{"system", "forcefield", "solvation", "positions"}``
        The complex put in a periodic box of water with counter-ions, by
        ``app.Modeller.addSolvent``. Replies with the solvated
        :class:`~.spec.SystemSpec` JSON, its positions, and what was added. The original atoms
        keep their order and come first, so the uids of the atoms before solvation still name
        them; every atom after that is one the run added.
    ``md`` ``{"system", "forcefield", "protocol", "positions", "free", "trajectory"}``
        Minimize, heat, equilibrate under restraints and produce, writing DCD frames to
        ``trajectory`` with OpenMM's own writer. Sends
        ``{"stage", "step", "time_ps", "energy", "temperature"}`` events and stops between
        reports when asked. A transition metal in the system is refused: restraints hold one
        through a minimization, but a bare nonbonded ion overbinds in dynamics, and the bonded
        model is a later phase.

Nothing here is imported by the app: the text is sent to the worker's interpreter.
"""

from __future__ import annotations

#: the equilibration restraint's energy, in OpenMM's expression language. ``periodicdistance``,
#: not ``(x-x0)^2``: the CUDA platform wraps coordinates into the box as it runs, so a plain
#: difference reads a whole box length the moment a restrained atom crosses a boundary, which
#: kicks it at thousands of kJ/mol/nm and blows the run up a few hundred steps in. It showed on
#: the GPU only, which is why ``tests/simulate/test_worker.py`` measures the expression itself
#: rather than trusting a run to catch it.
RESTRAINT_ENERGY = "0.5*held*k*periodicdistance(x, y, z, x0, y0, z0)^2"

_SCRIPT = r'''
# -- solvation ----------------------------------------------------------------------------------
#: the water models ``Modeller.addSolvent`` can place. OPC is not among them (and its fourth
#: site is not placed by chemsuite either), so explicit solvent means TIP3P, which is what Sage
#: was fitted against.
SOLVATABLE = ("tip3p", "spce", "tip4pew", "tip5p")
#: residue kinds, as spec.py names them
WATER_KIND, ION_KIND = "water", "ion"
#: the uid of an atom the run added (trajectory.ADDED): no deposited atom is behind it
ADDED_UID = -1
#: K: heating starts here and ramps to the set temperature, rather than starting at it
HEAT_FROM = 50.0
#: transition metals that need a bonded model before they can move (worker.SOFT_METALS is the
#: app's own list; this is the same set by atomic number)
METALS = frozenset([
    21, 22, 23, 24, 25, 26, 27, 28, 29, 30,
    39, 40, 41, 42, 43, 44, 45, 46, 47, 48,
    72, 73, 74, 75, 76, 77, 78, 79, 80,
])


def solvate(request):
    from openmm import app, unit
    from openmm.app.element import Element

    spec, ff = request["system"], request["forcefield"]
    wanted = request["solvation"]
    water = ff["water"]
    if water not in SOLVATABLE:
        raise Problems([("system", f"{water} water cannot be placed by OpenMM's Modeller: "
                                   "use ff14SB with TIP3P for an explicit-solvent run")])
    problems = []
    forcefield = _forcefield(spec, ff, problems)
    topology, residues, _residue_of = _topology(spec)
    templates = _templates(spec, ff, forcefield, residues, problems)
    if problems:
        raise Problems(problems)
    flat = request["positions"]
    n = topology.getNumAtoms()
    if len(flat) != 3 * n:
        raise ValueError(f"{len(flat) // 3} positions for {n} atoms")
    # one Quantity wrapping the list, not a list of Quantities: Modeller converts the whole
    # thing with value_in_unit, and a list of Quantities leaves its radius a Quantity too
    start = [_vec3(flat, i) for i in range(n)] * unit.angstrom
    modeller = app.Modeller(topology, start)
    box = wanted.get("box")
    if box:
        modeller.addSolvent(
            forcefield, model=water,
            boxSize=_vec(box) * unit.angstrom,
            positiveIon=wanted["positive"], negativeIon=wanted["negative"],
            ionicStrength=float(wanted["ionic_strength"]) * unit.molar,
            neutralize=bool(wanted["neutralize"]), residueTemplates=templates,
        )
    else:
        modeller.addSolvent(
            forcefield, model=water,
            padding=float(wanted["padding"]) * unit.angstrom,
            boxShape=wanted["shape"],
            positiveIon=wanted["positive"], negativeIon=wanted["negative"],
            ionicStrength=float(wanted["ionic_strength"]) * unit.molar,
            neutralize=bool(wanted["neutralize"]), residueTemplates=templates,
        )
    return _solvated(spec, modeller, n)


def _vec3(flat, i):
    from openmm import Vec3

    return Vec3(flat[3 * i], flat[3 * i + 1], flat[3 * i + 2])


def _vec(three):
    from openmm import Vec3

    return Vec3(float(three[0]), float(three[1]), float(three[2]))


def _solvated(spec, modeller, before):
    """The solvated system as a spec, built from *spec* and what the Modeller now holds.
    ``addSolvent`` rebuilds the topology with the original atoms first, in their own order, so
    everything from *before* on is new."""
    from openmm import unit

    topology = modeller.topology
    positions = modeller.positions.value_in_unit(unit.angstrom)
    atoms = list(topology.atoms())
    if len(atoms) < before:
        raise ValueError("solvation lost atoms")
    rows = spec["residues"]
    kept = {"uid": list(spec["atoms"]["uid"]), "element": list(spec["atoms"]["element"]),
            "name": list(spec["atoms"]["name"]), "formal": list(spec["atoms"]["formal"])}
    columns = {c: list(rows[c]) for c in
               ("name", "chain", "seq", "icode", "kind", "label", "first", "count")}
    waters = 0
    positive = 0
    negative = 0
    for residue in topology.residues():
        indices = [a.index for a in residue.atoms()]
        if not indices or min(indices) < before:
            continue  # one of the original residues: already in the columns
        charges = {"NA": 1, "K": 1, "LI": 1, "RB": 1, "CS": 1,
                   "CL": -1, "BR": -1, "F": -1, "I": -1}
        is_water = residue.name in ("HOH", "WAT")
        formal = 0 if is_water else charges.get(residue.name.upper(), 0)
        if is_water:
            waters += 1
        elif formal > 0:
            positive += 1
        elif formal < 0:
            negative += 1
        for k, atom in enumerate(residue.atoms()):
            kept["uid"].append(ADDED_UID)
            kept["element"].append(atom.element.atomic_number)
            kept["name"].append(atom.name)
            kept["formal"].append(formal if k == 0 else 0)
        columns["name"].append(residue.name)
        columns["chain"].append(residue.chain.id or "S")
        columns["seq"].append(_as_int(residue.id, len(columns["seq"])))
        columns["icode"].append("")
        columns["kind"].append(WATER_KIND if is_water else ION_KIND)
        columns["label"].append(f"{residue.chain.id or 'S'}/{residue.name} {residue.id}")
        columns["first"].append(min(indices))
        columns["count"].append(len(indices))
    bonds = [[b[0].index, b[1].index, 1] for b in topology.bonds()]
    # the whole of each vector: a dodecahedron's third is (d/2, d/2, d/√2), and its diagonal
    # alone describes a rectangle with the same volume and the wrong periodic images
    vectors = topology.getPeriodicBoxVectors().value_in_unit(unit.angstrom)
    box = [[float(x) for x in v] for v in vectors]
    edges = [sum(x * x for x in v) ** 0.5 for v in box]
    out = dict(spec)
    out["atoms"] = kept
    out["residues"] = columns
    out["bonds"] = sorted([sorted(pair[:2]) + [pair[2]] for pair in bonds])
    out["box"] = box  # the solvated system is periodic, and says so
    return {"system": out,
            "positions": [float(v) for xyz in positions for v in xyz],
            "added": {"waters": waters, "positive": positive, "negative": negative,
                      "box": edges},
            "atoms": len(atoms)}


def _as_int(value, fallback):
    try:
        return int(value)
    except (TypeError, ValueError):
        return fallback


# -- a run --------------------------------------------------------------------------------------
def md(request, inbox, ident):
    import time

    import openmm
    from openmm import app, unit

    spec = request["system"]
    protocol = request["protocol"]
    _refuse_metals(spec)
    made = build({**request, "dynamics": True})
    platform, properties = _platform(request.get("platform") or "")
    flat = request["positions"]
    n = made.system.getNumParticles()
    if len(flat) != 3 * n:
        raise ValueError(f"{len(flat) // 3} positions for {n} atoms")
    system = _runnable(made, protocol, request.get("free", []), flat)
    timestep = float(protocol["timestep_fs"]) * unit.femtosecond
    temperature = float(protocol["temperature"]) * unit.kelvin
    integrator = openmm.LangevinMiddleIntegrator(
        temperature, float(protocol["friction"]) / unit.picosecond, timestep
    )
    seed = int(protocol.get("seed") or 0)
    if seed:
        integrator.setRandomNumberSeed(seed)
    if protocol.get("barostat") and made.topology.getPeriodicBoxVectors() is not None:
        system.addForce(openmm.MonteCarloBarostat(
            float(protocol["pressure"]) * unit.bar, temperature, 25
        ))
    context = openmm.Context(system, integrator, platform, properties)
    context.setPositions([_vec3(flat, i) for i in range(n)] * unit.angstrom)
    if made.topology.getPeriodicBoxVectors() is not None:
        context.setPeriodicBoxVectors(*made.topology.getPeriodicBoxVectors())

    phases = []
    run = _Dynamics(context, integrator, protocol, made, inbox, ident, temperature)
    began = time.perf_counter()
    iterations = int(protocol.get("minimize_iterations") or 0)
    if iterations:
        openmm.LocalEnergyMinimizer.minimize(context, 10.0, iterations)
        phases.append(run.phase("minimize", 0.0, time.perf_counter() - began))
    if not inbox.stop.is_set():
        integrator.setTemperature(HEAT_FROM * unit.kelvin)
        context.setVelocitiesToTemperature(HEAT_FROM * unit.kelvin, seed or 1)
        phases.append(run.go("heat", float(protocol["heat_ps"]), restrained=True, ramp=True))
    if not inbox.stop.is_set():
        phases.append(run.go("equilibrate", float(protocol["equilibrate_ps"]), restrained=True))
    frames = 0
    if not inbox.stop.is_set():
        run.release()
        produced, frames = run.produce(request["trajectory"])
        phases.append(produced)
    # the versions go with the run: a trajectory in a document should say what produced it
    return {"phases": [p for p in phases if p is not None], "frames": frames,
            "platform": platform.getName(), "stopped": inbox.stop.is_set(),
            "solvated_atoms": n,
            "versions": sorted(hello()["versions"].items())}


def _refuse_metals(spec):
    """A transition metal is refused, by name. Minimisation holds one with restraints
    (SIMULATE_PLAN M5a); dynamics needs a bonded or dummy-atom model, which is a later phase."""
    rows = spec["residues"]
    atoms = spec["atoms"]
    found = []
    for r, kind in enumerate(rows["kind"]):
        if kind != ION_KIND:
            continue
        first = rows["first"][r]
        for i in range(first, first + rows["count"][r]):
            if atoms["element"][i] in METALS:
                found.append((rows["label"][r], "a transition metal needs a bonded force-field "
                                                "model before it can be run, which chemsuite "
                                                "does not have yet"))
                break
    if found:
        raise Problems(found)


def _runnable(made, protocol, free, start):
    """A copy of the built system with the equilibration restraints added, each atom pulled to
    where it started (*start*, a flat list in angstroms). One global parameter, ``held``,
    scales them all, so a single context serves every step: production sets it to 0 rather than
    rebuilding the system."""
    import openmm

    system = copy.deepcopy(made.system)
    for force in system.getForces():
        force.setForceGroup(0)
    loose = {int(i) for i in free}
    restraint = openmm.CustomExternalForce(RESTRAINT_ENERGY)
    restraint.addGlobalParameter("held", 1.0)
    for parameter in ("k", "x0", "y0", "z0"):
        restraint.addPerParticleParameter(parameter)
    stage = protocol.get("restraints") or {}
    constants = [float(stage.get(c, 0.0)) for c in RESTRAINED]
    for i, c in zip(made.heavy, made.classes):
        if i in loose or constants[c] <= 0:
            continue
        x, y, z = start[3 * i] / NM, start[3 * i + 1] / NM, start[3 * i + 2] / NM
        restraint.addParticle(i, [constants[c], x, y, z])
    restraint.setForceGroup(1)
    system.addForce(restraint)
    return system


class _Dynamics:
    """One run's context, and the steps it goes through."""

    def __init__(self, context, integrator, protocol, made, inbox, ident, temperature):
        self.context, self.integrator = context, integrator
        self.protocol, self.made = protocol, made
        self.inbox, self.ident = inbox, ident
        self.temperature = temperature
        self.dof = _degrees_of_freedom(made.system)

    def release(self):
        """Let the restrained atoms go, for production."""
        self.context.setParameter("held", 0.0)

    def phase(self, step, ps, seconds, drift=0.0, temperatures=()):
        from openmm import unit

        state = self.context.getState(getEnergy=True, getForces=True, groups={0})
        energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        volume = state.getPeriodicBoxVolume().value_in_unit(unit.nanometer ** 3)
        mean = sum(temperatures) / len(temperatures) if temperatures else 0.0
        return {"step": step, "ps": ps, "seconds": seconds, "energy": energy,
                "temperature": mean, "drift": drift, "volume": volume,
                "max_force": _largest_force(state)}

    def go(self, step, ps, restrained=False, ramp=False):
        """Run *step* for *ps*, reporting as it goes. None when there is nothing to do.

        *ramp* raises the thermostat's target from :data:`HEAT_FROM` to the set temperature
        across the step, which is what "heat" means: giving a structure its full kinetic energy
        at once is how a strained contact becomes a hole in the protein.
        """
        import time

        from openmm import unit

        if ps <= 0:
            return None
        self.context.setParameter("held", 1.0 if restrained else 0.0)
        total = _steps(self.protocol, ps)
        every = max(_steps(self.protocol, float(self.protocol["report_ps"])), 1)
        wanted = self.temperature.value_in_unit(unit.kelvin)
        began = time.perf_counter()
        temperatures = []
        energies = []
        done = 0
        while done < total and not self.inbox.stop.is_set():
            chunk = min(every, total - done)
            if ramp:
                share = min((done + chunk) / total, 1.0)
                at = HEAT_FROM + (wanted - HEAT_FROM) * share
                self.integrator.setTemperature(at * unit.kelvin)
            self.integrator.step(chunk)
            done += chunk
            temperatures.append(self._temperature())
            energies.append(self._energy())
            _send({"id": self.ident, "event": {
                "stage": step, "step": done, "time_ps": done * self._ps_per_step(),
                "energy": energies[-1], "temperature": temperatures[-1]}})
        if ramp:
            self.integrator.setTemperature(self.temperature)
        half = temperatures[len(temperatures) // 2:]
        seconds = time.perf_counter() - began
        return self.phase(step, done * self._ps_per_step(), seconds,
                          _drift(energies), half)

    def produce(self, path):
        """Production, writing a DCD frame every ``frame_ps``. Returns the phase and the frames
        written."""
        import time

        from openmm import app, unit

        protocol = self.protocol
        ps = float(protocol["produce_ps"])
        frame_steps = max(_steps(protocol, float(protocol["frame_ps"])), 1)
        total = _steps(protocol, ps)
        wanted = max(total // frame_steps, 1)
        keep = _kept_atoms(self.made, protocol.get("strip"),
                           int(self.protocol.get("complex_atoms") or 0))
        topology = self.made.topology if keep is None else _subset(self.made.topology, keep)
        began = time.perf_counter()
        temperatures = []
        energies = []
        frames = 0
        done = 0
        with open(path, "wb") as f:
            dcd = app.DCDFile(f, topology, float(protocol["timestep_fs"]) * unit.femtosecond,
                              firstStep=0, interval=frame_steps)
            while frames < wanted and not self.inbox.stop.is_set():
                self.integrator.step(frame_steps)
                done += frame_steps
                # not enforcePeriodicBox: wrapping cuts molecules at the boundary and jumps
                # the whole complex by a box length the moment it crosses one, which ruins both
                # an RMSD against the start and a view overlaid on the structure. The frame
                # keeps its box vectors, so a viewer can wrap for drawing if it wants to.
                state = self.context.getState(getPositions=True, getEnergy=True,
                                              enforcePeriodicBox=False)
                xyz = state.getPositions(asNumpy=True)
                vectors = state.getPeriodicBoxVectors()
                dcd.writeModel(xyz if keep is None else xyz[keep],
                               periodicBoxVectors=vectors)
                frames += 1
                temperatures.append(self._temperature())
                energies.append(
                    state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
                _send({"id": self.ident, "event": {
                    "stage": "produce", "step": done, "time_ps": done * self._ps_per_step(),
                    "energy": energies[-1], "temperature": temperatures[-1]}})
        seconds = time.perf_counter() - began
        half = temperatures[len(temperatures) // 2:]
        return self.phase("produce", done * self._ps_per_step(), seconds,
                          _drift(energies), half), frames

    def _ps_per_step(self):
        return float(self.protocol["timestep_fs"]) / 1000.0

    def _energy(self):
        """The system's own potential energy, the restraints left out (group 1)."""
        from openmm import unit

        state = self.context.getState(getEnergy=True, groups={0})
        return state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

    def _temperature(self):
        from openmm import unit

        state = self.context.getState(getEnergy=True)
        kinetic = state.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole)
        if self.dof <= 0:
            return 0.0
        return 2.0 * kinetic / (self.dof * 0.0083144621)  # kB in kJ/mol/K


def _largest_force(state):
    """The largest force on any atom (kJ/mol/nm). A minimised system's is under about 1e4; an
    atom held by a restraint inside a clash shows up here before the run turns to NaN."""
    from openmm import unit

    forces = state.getForces(asNumpy=True).value_in_unit(
        unit.kilojoule_per_mole / unit.nanometer)
    return float((forces ** 2).sum(axis=1).max() ** 0.5)


def _steps(protocol, ps):
    return max(int(round(ps * 1000.0 / float(protocol["timestep_fs"]))), 1)


def _drift(energies):
    """The energy's change over the second half of a step: a stable run holds steady."""
    half = energies[len(energies) // 2:]
    return float(half[-1] - half[0]) if len(half) > 1 else 0.0


def _degrees_of_freedom(system):
    """Three per particle with mass, less the constraints, less three for the centre of mass
    when it is removed — the figure the kinetic energy is turned into a temperature with."""
    import openmm

    dof = 0
    for i in range(system.getNumParticles()):
        if system.getParticleMass(i).value_in_unit(openmm.unit.dalton) > 0:
            dof += 3
    dof -= system.getNumConstraints()
    for i in range(system.getNumForces()):
        if isinstance(system.getForce(i), openmm.CMMotionRemover):
            dof -= 3
            break
    return dof


def _kept_atoms(made, strip, complex_atoms):
    """The atoms a frame holds: None for all of them, or the first *complex_atoms* when the
    solvent is stripped. Solvation appends what it adds, so the complex is exactly the atoms
    the system had before it (waters and ions the chemist's own file held are part of it, and
    are kept)."""
    if not strip or complex_atoms <= 0:
        return None
    return list(range(min(complex_atoms, made.system.getNumParticles())))


def _subset(topology, keep):
    """A topology of just *keep*, for the DCD's atom count. Bonds are not needed: a DCD holds
    coordinates and nothing else."""
    from openmm import app

    wanted = set(keep)
    out = app.Topology()
    out.setPeriodicBoxVectors(topology.getPeriodicBoxVectors())
    chains = {}
    residues = {}
    for atom in topology.atoms():
        if atom.index not in wanted:
            continue
        chain = atom.residue.chain
        if chain.index not in chains:
            chains[chain.index] = out.addChain(chain.id)
        if atom.residue.index not in residues:
            residues[atom.residue.index] = out.addResidue(
                atom.residue.name, chains[chain.index], atom.residue.id
            )
        out.addAtom(atom.name, atom.element, residues[atom.residue.index])
    return out


OPS["solvate"] = lambda request, inbox, ident: solvate(request)
OPS["md"] = lambda request, inbox, ident: md(request, inbox, ident)
'''


#: the script the worker runs, the restraint's expression defined at the top of it so that the
#: app and the worker use one string and a test can measure it
MD_SCRIPT = f"RESTRAINT_ENERGY = {RESTRAINT_ENERGY!r}\n{_SCRIPT}"
