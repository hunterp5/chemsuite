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
"""REINVENT's own scoring components, as chemsuite offers them.

The catalog was read off the 4.9.34 install's registry; what is checked here is that it stays
self-consistent and that a component nothing can score is refused before a run rather than after
it starts (``docs/generate/phase5.md``).
"""

from __future__ import annotations

from chemsuite.apps.table.generate import components as comp


class TestTheCatalog:
    def test_every_component_has_a_unique_key(self) -> None:
        keys = [item.key for item in comp.COMPONENTS]
        assert len(keys) == len(set(keys))

    def test_two_entries_may_share_one_component(self) -> None:
        """PMI is one component with two properties, so two entries name the same block."""
        both = [item for item in comp.COMPONENTS if item.name == "PMI"]
        assert [item.key for item in both] == ["PMI:npr1", "PMI:npr2"]
        assert {dict(item.fixed)["property"] for item in both} == {"npr1", "npr2"}

    def test_a_component_asking_for_something_says_what_reinvent_calls_it(self) -> None:
        for item in comp.COMPONENTS:
            assert bool(item.param) == bool(item.param_name), item.key

    def test_every_group_is_one_of_the_named_ones(self) -> None:
        assert {item.group for item in comp.COMPONENTS} <= set(comp.GROUPS)

    def test_the_fragment_components_are_offered_for_linker_alone(self) -> None:
        """Upstream documents them as LinkInvent's, capping the attachment points with H."""
        fragments = [item for item in comp.COMPONENTS if item.group == comp.FRAGMENT]
        assert fragments
        assert all(item.generators == ("linker",) for item in fragments)

    def test_nothing_offered_is_also_refused(self) -> None:
        offered = {item.name for item in comp.COMPONENTS}
        assert not offered & set(comp.NOT_OFFERED)

    def test_the_external_engines_are_refused_with_a_reason(self) -> None:
        for name in ("ROCSSimilarity", "Qptuna", "ChemProp", "Maize", "SynthSense"):
            assert comp.NOT_OFFERED[name]


class TestWhatACampaignMayUse:
    def test_de_novo_is_offered_everything_but_the_fragment_components(self) -> None:
        keys = dict(comp.component_choices("denovo"))
        assert "SAScore" in keys
        assert "FragmentQed" not in keys

    def test_linker_is_offered_the_fragment_components_too(self) -> None:
        keys = dict(comp.component_choices("linker"))
        assert "FragmentQed" in keys
        assert "SAScore" in keys

    def test_with_no_generator_chosen_everything_is_offered(self) -> None:
        assert len(comp.component_choices()) == len(comp.COMPONENTS)

    def test_each_choice_is_a_key_and_a_title(self) -> None:
        for key, title in comp.component_choices("denovo"):
            assert comp.by_key(key) is not None
            assert title.strip()


class TestWhatIsRefused:
    def test_a_component_this_install_does_not_have(self) -> None:
        assert "no REINVENT component" in comp.component_problem("Nonesuch", "")

    def test_a_fragment_component_under_the_wrong_generator(self) -> None:
        said = comp.component_problem("FragmentQed", "", "denovo")
        assert "Linker" in said

    def test_a_fragment_component_under_linker_is_fine(self) -> None:
        assert comp.component_problem("FragmentQed", "", "linker") == ""

    def test_a_component_wanting_a_smarts_without_one(self) -> None:
        assert "SMARTS" in comp.component_problem("GroupCount", "  ")

    def test_a_smarts_that_is_not_one(self) -> None:
        assert "not a SMARTS" in comp.component_problem("GroupCount", "[F,Cl")

    def test_a_smarts_that_is_one(self) -> None:
        assert comp.component_problem("GroupCount", "[F,Cl]") == ""

    def test_a_component_wanting_references_without_any(self) -> None:
        assert "structure" in comp.component_problem("TanimotoSimilarity", "")

    def test_a_reference_that_is_not_a_structure(self) -> None:
        said = comp.component_problem("TanimotoSimilarity", "c1ccccc1, not-a-molecule")
        assert "not-a-molecule" in said

    def test_a_component_that_asks_for_nothing_needs_nothing(self) -> None:
        assert comp.component_problem("QED", "") == ""


class TestTheParameters:
    def test_references_are_split_on_lines_and_commas(self) -> None:
        assert comp.reference_smiles("CCO, c1ccccc1\nCCN") == ["CCO", "c1ccccc1", "CCN"]

    def test_blank_entries_are_dropped(self) -> None:
        assert comp.reference_smiles(" CCO ,, \n\n") == ["CCO"]

    def test_a_similarity_parameter_becomes_a_list(self) -> None:
        found = comp.by_key("TanimotoSimilarity")
        assert comp.param_value(found, "CCO, CCN") == ["CCO", "CCN"]

    def test_a_smarts_parameter_stays_one_string(self) -> None:
        found = comp.by_key("GroupCount")
        assert comp.param_value(found, " [F,Cl] ") == "[F,Cl]"

    def test_the_tooltip_says_what_chemsuite_fixed(self) -> None:
        said = comp.by_key("TanimotoSimilarity").tip()
        assert "radius = 2" in said
        assert "use_counts = true" in said

    def test_a_slow_component_says_so(self) -> None:
        assert "slow" in comp.by_key("MolVolume").tip()


class TestTheShapesItCanDraw:
    def test_the_three_s_curves_and_the_three_steps(self) -> None:
        assert set(comp.RENDERABLE) == {
            "sigmoid",
            "reversesigmoid",
            "doublesigmoid",
            "maximize",
            "minimize",
            "target",
        }

    def test_the_bell_curve_is_not_one_of_them(self) -> None:
        """REINVENT has no gaussian transform: its exponential decay is a cusp."""
        assert "gaussian" not in comp.RENDERABLE

    def test_the_step_only_shapes_are_renderable(self) -> None:
        assert set(comp.STEP_ONLY) <= set(comp.RENDERABLE)
