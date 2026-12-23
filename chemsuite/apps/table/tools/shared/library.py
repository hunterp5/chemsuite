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
"""Building a library in a window of its own: building blocks read from files, the products'
table, and the message when it opens. Used by Reactions > Enumerate and Fragments > R-Group
Library."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from pathlib import Path

import numpy as np

from chemsuite.apps.table.analysis.reactions import Library, TemplateError
from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.macros.files import MARK
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import StructureColumn
from chemsuite.chem.io.formats import read_filter
from chemsuite.core.mols import parse_structure
from chemsuite.core.wording import plural

MAX_COMBINATIONS = 2_000_000
FILE = MARK  # the combo item that asks for a file (a macro knows a path by it)
PRODUCT = "Product"
FILE_FILTER = read_filter(reactions=False) + ";;All files (*)"


def load_blocks(path: Path, wanted: Callable[[list[str]], bool] | None = None) -> list[str]:
    """The distinct structures of the first usable structure column in *path*, as text.

    With *wanted*, a column whose values it refuses is passed over: a saved set of prepared
    reagents holds the reagents beside their fragments, and only the fragments can be used as
    substituents. Structure columns are tried first and then, since a delimited file's
    structure column is recognized by its header (``SMILES``, ``Structure``…) and a saved
    ``Fragment`` column is not, every other column.
    """
    from chemsuite.apps.table.model.load import load_table

    table = load_table(path)
    columns = [(name, table.column(name)) for name in table.column_names]
    rows = np.arange(len(table))

    def texts(data) -> list[str]:
        return list(dict.fromkeys(t for t in data.displays(rows) if t))

    structures = [(name, data) for name, data in columns if isinstance(data, StructureColumn)]
    for _name, data in structures:
        found = texts(data)
        if found and (wanted is None or wanted(found)):
            return found
    if wanted is not None:  # a header the file readers do not know as structures
        for name, data in columns:
            if (name, data) in structures:
                continue
            found = texts(data)
            if found and wanted(found):
                return found
    raise TemplateError(f"{path.name} has no structure column.")


def library_table(
    blocks: list[list], library: Library, names: Sequence[str] | None = None
) -> Table:
    """One row per product: the building blocks it came from and the product. *names* titles
    the building-block columns (a named template's roles); without it they are numbered."""
    data: dict[str, object] = {}
    for i, block in enumerate(blocks):
        texts = [block[k] if isinstance(block[k], str) else "" for k in library.blocks[i]]
        title = names[i] if names is not None and i < len(names) else f"Reactant {i + 1}"
        data[title if title not in data else f"{title} {i + 1}"] = StructureColumn.from_texts(texts)
    blobs = [parse_structure(t)[0] for t in library.products]
    data[PRODUCT] = StructureColumn.from_parsed(blobs, library.products)
    return Table.from_values(data)


def finish_library(
    ctx: ToolContext,
    blocks: list[list],
    library: Library,
    names: Sequence[str] | None = None,
) -> None:
    if not library.products:
        ctx.show_message(
            f"Could not enumerate a product from {plural(library.combinations, 'combination')}:"
            " check that each building block has the group its reactant needs"
        )
        return
    ctx.open_table(
        library_table(blocks, library, names),
        f"{len(library.products):,} products from {library.combinations:,} combinations",
    )
    ctx.show_message(
        f"Enumerated {plural(len(library.products), 'product')} from "
        f"{plural(library.combinations, 'combination')}; {library.failed:,} gave none"
    )
