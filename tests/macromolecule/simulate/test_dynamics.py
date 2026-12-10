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

"""What a run asks for, and what it reports when it is over."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import pytest

from chemsuite.macromolecule.simulate.dynamics import (
    C1264,
    EQUILIBRATION_RESTRAINT,
    MODEL,
    PLAIN,
    PRODUCE,
    REFUSE,
    RESTRAIN,
    SETTLING,
    STEPS,
    MdResult,
    MdSpec,
    MetalSite,
    MetalWatch,
    Phase,
)
from chemsuite.macromolecule.simulate.nonbonded import NONE, NonbondedSpec
from chemsuite.macromolecule.simulate.spec import DIVERGED, KCAL_PER_A2, SPCE, TIP3P, SpecError
from chemsuite.macromolecule.simulate.trajectory import Trajectory

NAN = float("nan")


def _trajectory(frames: int = 2, **kwargs) -> Trajectory:
    return Trajectory(Path("run.dcd"), n_atoms=10, n_frames=frames, interval_ps=1.0, **kwargs)


def test_a_run_round_trips_through_json() -> None:
    spec = MdSpec(heat_ps=10.0, equilibrate_ps=20.0, produce_ps=200.0, minimize_iterations=100,
                  temperature=310.0, pressure=1.5, barostat=False, timestep_fs=4.0,
                  hydrogen_mass=3.0, friction=2.0, frame_ps=5.0, report_ps=2.0, seed=7,
                  strip=True, metals=REFUSE)  # fmt: skip
    assert MdSpec.from_json(spec.to_json()) == spec
    assert MdSpec.from_json(MdSpec().to_json()) == MdSpec()


def test_the_conditions_a_chemist_sets_round_trip_and_old_runs_read_as_they_ran() -> None:
    spec = MdSpec(heat_from=100.0, barostat_every=50, release=((0.5, 1.0, 1.0), (0.5, 0.0, 0.5)),
                  nonbonded=NonbondedSpec(cutoff=12.0, ewald_tolerance=1e-5,
                                          constraints="allbonds", rigid_water=False))  # fmt: skip
    assert MdSpec.from_json(spec.to_json()) == spec
    # a run saved before these could be set ran with what are now the defaults
    old = {k: v for k, v in MdSpec().to_json().items()
           if k not in ("heat_from", "barostat_every", "release", "nonbonded")}  # fmt: skip
    assert MdSpec.from_json(old) == MdSpec()
    assert MdSpec().heat_from == 50.0 and MdSpec().barostat_every == 25
    assert MdSpec().release == ((0.4, 1.0, 1.0), (0.3, 0.0, 1.0), (0.3, 0.0, 0.25))
    assert MdSpec().nonbonded == NonbondedSpec(10.0, 5e-4, "hbonds", True)
    # a schedule that is not one falls back
    assert MdSpec.from_json({"release": [[1.0, "x", 0.0]]}).release == MdSpec().release


def test_the_12_6_4_model_needs_tip3p() -> None:
    modeled = MdSpec(metals=MODEL, metal_model=C1264)
    assert "TIP3P" in modeled.water_problem(SPCE)
    assert modeled.water_problem(TIP3P) == ""
    assert MdSpec(metals=MODEL, metal_model=PLAIN).water_problem(SPCE) == ""
    assert MdSpec().water_problem(SPCE) == ""  # metals held, not modeled


def test_the_default_run_is_a_nanosecond_at_300_k_keeping_the_whole_box() -> None:
    spec = MdSpec()
    assert (spec.heat_ps, spec.equilibrate_ps, spec.produce_ps) == (50.0, 1000.0, 1000.0)
    assert spec.total_ps == 2050.0 and spec.temperature == 300.0 and spec.barostat
    assert not spec.strip  # the solvent is kept, so solvent analysis stays possible
    # 4 fs on heavier hydrogens (openfe's 3 amu)
    assert (spec.timestep_fs, spec.hydrogen_mass) == (4.0, 3.0)
    assert spec.frames == 100 and spec.steps_of(spec.produce_ps) == 250_000


def test_a_step_over_2_fs_needs_heavier_hydrogens() -> None:
    with pytest.raises(SpecError, match="heavier hydrogens"):
        MdSpec(timestep_fs=4.0, hydrogen_mass=0.0)
    assert MdSpec(timestep_fs=2.0, hydrogen_mass=0.0).timestep_fs == 2.0


def test_the_steps_and_frames_follow_the_timestep() -> None:
    spec = MdSpec(produce_ps=100.0, frame_ps=10.0, timestep_fs=2.0)
    assert spec.steps_of(1.0) == 500 and spec.steps_of(0.002) == 1
    assert spec.steps_of(0.0) == 1  # never zero: a step asked for is a step run
    assert spec.frames == 10
    assert replace(spec, timestep_fs=4.0).steps_of(1.0) == 250


def test_equilibration_holds_the_complex_at_two_kcal_and_lets_the_water_move() -> None:
    held = EQUILIBRATION_RESTRAINT * KCAL_PER_A2
    assert SETTLING.backbone == SETTLING.side_chains == held
    assert SETTLING.ligands == SETTLING.ions == held
    assert SETTLING.waters == 0.0  # the water is what is being settled
    assert MdSpec().restraints == SETTLING


@pytest.mark.parametrize(
    "kwargs, says",
    [
        ({"produce_ps": 0.0}, "produces for a positive time"),
        ({"heat_ps": -1.0}, "produces for a positive time"),
        ({"minimize_iterations": -1}, "not negative"),
        ({"timestep_fs": 0.0}, "timestep and the friction are positive"),
        ({"friction": 0.0}, "timestep and the friction are positive"),
        ({"temperature": 0.0}, "above absolute zero"),
        ({"pressure": 0.0}, "pressure is positive"),
        ({"hydrogen_mass": -1.0}, "not negative"),
        ({"frame_ps": 0.0}, "positive interval"),
        ({"report_ps": -1.0}, "positive interval"),
        ({"produce_ps": 10.0, "frame_ps": 20.0}, "writes no frame"),
        ({"metals": "bonded"}, "held, modeled or refused"),
        ({"metals": MODEL, "metal_model": "bonded"}, "no metal model"),
        ({"model_every_metal": True}, "only in a run that models metals"),
        ({"heat_from": 0.0}, "Heating starts above absolute zero"),
        ({"heat_from": 400.0}, "at most at the temperature"),
        ({"barostat_every": 0}, "every step or less often"),
        ({"release": ()}, "one or more segments"),
        ({"release": ((1.0, 1.0),)}, "one or more segments"),
        ({"release": ((0.0, 1.0, 1.0), (1.0, 0.0, 0.0))}, "positive share"),
        ({"release": ((0.5, 1.0, 1.0),)}, "add up to the whole"),
        ({"release": ((1.0, 2.0, 1.0),)}, "by 0 to 1"),
        ({"nonbonded": NonbondedSpec(constraints=NONE)}, "needs bonds to hydrogen constrained"),
    ],
)
def test_a_run_that_cannot_be_run_is_refused(kwargs, says) -> None:
    with pytest.raises(SpecError, match=says):
        MdSpec(**kwargs)


def test_a_pressure_of_zero_is_allowed_without_the_barostat() -> None:
    assert MdSpec(barostat=False, pressure=0.0).pressure == 0.0


def test_a_malformed_saved_run_falls_back_rather_than_failing_to_open() -> None:
    d = MdSpec()
    assert MdSpec.from_json({"heat_ps": "soon", "seed": -1, "strip": "yes"}) == d
    assert MdSpec.from_json({"barostat": None, "restraints": "held"}) == d
    assert MdSpec.from_json({}) == d
    assert MdSpec.from_json({"strip": True}).strip
    # a run saved before metals could be held holds them; a mode not known falls back too
    assert MdSpec.from_json({}).metals == RESTRAIN == MdSpec.from_json({"metals": "x"}).metals
    assert MdSpec.from_json({"metal_model": "x"}).metal_model == C1264
    with pytest.raises(SpecError, match="A run is a JSON object"):
        MdSpec.from_json([])
    with pytest.raises(SpecError, match="name and what moves"):
        MdSpec.from_json({"restraints": {"backbone": 1.0}})


def test_shortening_a_run_keeps_a_frame_in_it() -> None:
    short = MdSpec().shortened(5.0)
    assert short.produce_ps == 5.0 and short.frame_ps == 5.0 and short.frames == 1
    assert MdSpec().shortened(100.0).frame_ps == 10.0  # already shorter than the run


def test_a_phase_is_titled_and_its_speed_is_per_day() -> None:
    phase = Phase(PRODUCE, ps=100.0, seconds=60.0)
    assert phase.title == "Produce"
    assert phase.ns_per_day == pytest.approx(0.1 * 24 * 60)  # 0.1 ns a minute
    assert Phase("minimize", ps=0.0, seconds=1.0).ns_per_day == 0.0
    assert set(STEPS) == {"minimize", "heat", "equilibrate", "produce"}


def test_a_result_round_trips_through_json() -> None:
    result = MdResult(_trajectory(), (Phase(PRODUCE, 10.0, 2.0, -5.0, 300.0, 1.0, 20.0, 9.0),),
                      platform="CUDA", versions=(("openmm", "8.4.0"),),
                      solvated_atoms=31463,
                      metals=(MetalSite("A/ZN 301", 4, ("A/LIG 401",)),))  # fmt: skip
    again = MdResult.from_json(result.to_json())
    assert again == result and again.phases[0].max_force == 9.0
    assert again.seconds == 2.0 and again.produced is not None


def test_a_result_warns_about_what_a_chemist_should_look_at() -> None:
    good = Phase(PRODUCE, 10.0, 2.0, energy=-5.0, temperature=299.0, max_force=3e3)
    assert MdResult(_trajectory(), (good,)).warnings(300.0) == []

    # a run that never got to production, or wrote nothing
    assert "Production never began" in MdResult(_trajectory(), ()).warnings(300.0)
    assert "No frame was written" in MdResult(_trajectory(0), (good,)).warnings(300.0)
    assert MdResult(_trajectory(), (good,), stopped=True).warnings(300.0)[0].startswith("Stopped")

    # the thermostat did not hold
    hot = replace(good, temperature=380.0)
    assert "not 300 K" in MdResult(_trajectory(), (hot,)).warnings(300.0)[0]

    # NaN anywhere, and a force still large at the end: the two signs of divergence
    blown = MdResult(_trajectory(), (replace(good, energy=NAN),)).warnings(300.0)
    assert any("diverged" in w for w in blown)
    forced = MdResult(_trajectory(), (replace(good, max_force=DIVERGED * 2),)).warnings(300.0)
    assert any("kJ/mol/nm is left at the end" in w for w in forced)


def test_a_result_does_not_warn_about_energy_drift() -> None:
    # with a thermostat and a barostat the potential energy is not conserved, and a box still
    # settling shows a drift that means nothing about stability
    drifting = Phase(PRODUCE, 4.0, 1.3, energy=-430_341.0, temperature=299.8, drift=2608.0,
                     volume=315.5, max_force=2.5e3)  # fmt: skip
    assert MdResult(_trajectory(4), (drifting,)).warnings(300.0) == []


def test_a_result_reports_what_production_did() -> None:
    heat = Phase("heat", 2.0, 0.6, temperature=240.0)
    produce = Phase(PRODUCE, 4.0, 1.3, temperature=299.8)
    result = MdResult(_trajectory(4), (heat, produce))
    assert result.produced == produce and result.seconds == pytest.approx(1.9)
    assert result.temperature_held(300.0) and not result.temperature_held(200.0)


def test_a_held_metal_site_is_named_in_the_warnings() -> None:
    """The interim metal model imposes a site's geometry: every result that used it says so,
    and names a ligand held to the metal, whose movement is then not its own."""
    good = Phase(PRODUCE, 10.0, 2.0, energy=-5.0, temperature=299.0, max_force=3e3)
    sites = (MetalSite("A/ZN 301", 4), MetalSite("A/ZN 302", 3, ("A/LIG 401",)))
    said = MdResult(_trajectory(), (good,), metals=sites).warnings(300.0)
    assert said == [
        "A/ZN 301: 4 contacts held by restraints, its geometry imposed",
        "A/ZN 302: 3 contacts held by restraints, its geometry imposed; A/LIG 401 held to it, "
        "so its movement is not free",
    ]
    assert MetalSite.from_json({"label": 3}) is None
    assert MetalSite.from_json({"label": "A/ZN 1", "contacts": "4"}) == MetalSite("A/ZN 1", 0)


def test_a_run_that_models_metals_comes_back_as_saved() -> None:
    spec = MdSpec(metals=MODEL, metal_model=PLAIN, model_every_metal=True)
    assert MdSpec.from_json(spec.to_json()) == spec
    assert not MdSpec.from_json({}).model_every_metal


def test_a_modeled_metal_site_and_its_watch_come_back_as_saved() -> None:
    watch = MetalWatch(("heat", "produce"), (4, 5), (3.4, 2.7), ((2.1, 2.2), (2.1, 2.3)),
                       (2.05, 2.15))  # fmt: skip
    site = MetalSite("A/ZN 301", 2, (), MODEL, PLAIN, watch)
    assert MetalSite.from_json(site.to_json()) == site
    assert MetalSite.from_json({"label": "A/ZN 1", "treatment": "x"}).treatment == RESTRAIN
    assert MetalWatch.from_json({"cn": [4, "five", 5], "contact_d": "no"}) == MetalWatch(cn=(4, 5))


def test_a_modeled_metal_site_says_what_simulated_it() -> None:
    site = MetalSite("A/ZN 301", 4, treatment=MODEL, model=PLAIN)
    assert (
        site.warning
        == "A/ZN 301: simulated with the force field's 12-6 ion, not held by restraints"
    )
