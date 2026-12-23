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
"""Which rows are shown, as one macro step: the filter cards, the search bar and the advanced
search together, so that a step leaves the same filters whatever was on before it."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import replace
from typing import TYPE_CHECKING, Any

from chemsuite.apps.table.macros.model import ANY, MacroError, Step
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.criteria import CriteriaFilter, CriteriaSearch
from chemsuite.apps.table.model.table.filters import OidFilter, SearchFilter
from chemsuite.apps.table.model.table.search import named_columns, parse_terms, rename_columns
from chemsuite.core.wording import plural

from ...grid.advanced_search import FILTER_KEY as ADVANCED
from ...grid.list_actions import FILTER_KEY as LIST
from ...grid.search_bar import FILTER_KEY as SEARCH

if TYPE_CHECKING:
    from ..main_window import MainWindow

FILTERS = "rows.filter"
#: the cards that take a column of any kind
_ANY_KIND = ("text", "category")


def read(window: MainWindow) -> Step:
    """The step that sets the filters now on."""
    table = window.workspace.table
    inputs: dict[str, str] = {}
    cards = window.filters.active_states()
    for card in cards:
        name = card["column"]
        inputs[name] = ANY if card["kind"] in _ANY_KIND else table.kind(name)
    search = window.search.applied()
    if search is not None:
        if search["column"] is not None:
            inputs[search["column"]] = table.kind(search["column"])
        for name in _named(search, table):
            inputs.setdefault(name, ANY)
    advanced = table.filters.get(ADVANCED)
    criteria = advanced.search if isinstance(advanced, CriteriaFilter) else None
    if criteria is not None:
        inputs.update({name: table.kind(name) for name in criteria.columns if name in table})
    settings = {
        "cards": cards,
        "search": search,
        "advanced": None if criteria is None else criteria.to_json(),
    }
    on = bool(cards or search or criteria)
    return Step(FILTERS, "Set Filters" if on else "Show All Rows", settings, inputs)


def unrepeatable(window: MainWindow) -> str:
    """The filter now on that no other table can have, named ("" with none)."""
    filters = window.workspace.table.filters
    rows = filters.get(LIST)
    if isinstance(rows, OidFilter):
        return f"Show Only “{rows.label}”"
    flt, search = filters.get(SEARCH), window.search.applied()
    if not isinstance(flt, SearchFilter) or flt.terms is None or search is None:
        return ""
    # a column it names is gone: the text no longer says what the filter does
    same = parse_terms(search["text"], window.workspace.table.column_names) == flt.terms
    return "" if same else f"Search for “{search['text']}”"


def _named(search: Mapping[str, Any], table: Table) -> list[str]:
    """The columns the search's text names (``pIC50>7``)."""
    column = search["column"]
    if search["mode"] != "contains" or (column is not None and table.kind(column) == "structure"):
        return []
    return named_columns(parse_terms(search["text"], table.column_names))


def apply(window: MainWindow, step: Step, names: Mapping[str, str]) -> None:
    """Set *step*'s filters in place of those on; structure searches end later, as jobs of the
    window (see :func:`settle`). Raises :class:`MacroError` when one does not fit."""
    settings = step.settings
    try:
        cards = [{**card, "column": names.get(card["column"], card["column"])}
                 for card in settings["cards"]]  # fmt: skip
        search = _search(settings["search"], names)
        saved = settings["advanced"]
        advanced = None if saved is None else _renamed(CriteriaSearch.from_json(saved), names)
    except (KeyError, TypeError, AttributeError):
        raise MacroError(f"The settings of “{step.title}” are not readable.") from None
    except ValueError as err:
        raise MacroError(f"The filters cannot be set: {err}.") from None
    window.lists.show_all()
    skipped = window.filters.load_cards(cards)
    if cards:
        window.filter_dock.show()  # it says why rows are hidden
    if skipped:
        raise MacroError(f"{plural(skipped, 'filter')} cannot be set on this table.")
    window.search.set_applied(search)
    panel = window.advanced_search
    if advanced is None:
        panel.show_all()
        return
    panel.set_search(advanced)
    if not panel.run("show"):
        raise MacroError(panel.status.text())


def settle(window: MainWindow) -> None:
    """The step's searches have ended: filter by what they found now, not after the pause that
    typing gets."""
    window.filters.apply_now()


def _search(saved: Any, names: Mapping[str, str]) -> dict[str, Any] | None:
    if saved is None:
        return None
    text, column, mode = saved["text"], saved["column"], saved["mode"]
    if not isinstance(text, str) or mode not in ("contains", "whole", "regex"):
        raise TypeError("search")
    if mode == "contains":
        text = rename_columns(text, names)
    return {**saved, "text": text, "column": names.get(column, column)}


def _renamed(search: CriteriaSearch, names: Mapping[str, str]) -> CriteriaSearch:
    criteria = tuple(
        _renamed(item, names)
        if isinstance(item, CriteriaSearch)
        else replace(item, column=names.get(item.column, item.column))
        for item in search.criteria
    )
    return replace(search, criteria=criteria)


__all__ = ["FILTERS", "apply", "read", "settle", "unrepeatable"]
