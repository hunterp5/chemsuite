# chemsuite

A desktop medicinal chemistry workbench for working with compound tables: plotting, descriptors,
conformers and SAR analysis. Built with Python, PySide6 and RDKit. Licensed under GPLv3.

How to use it: [docs/USER_GUIDE.md](docs/USER_GUIDE.md). The design is in
[docs/PLAN.md](docs/PLAN.md); what is left to build is in [docs/ROADMAP.md](docs/ROADMAP.md) for
the suite, [docs/ROADMAP_TABLE.md](docs/ROADMAP_TABLE.md) for the table and
[docs/ROADMAP_VIEWER.md](docs/ROADMAP_VIEWER.md) for the Protein Viewer.

When you add a tool or change how something works, update the user guide in the same change.
Build tool dialogs from `chemsuite.ui.widgets.dialogs` (header, Input / Method / Output sections, footer),
so every dialog is laid out the same way.

## Development setup

```bash
python3.12 -m venv .venv
source .venv/bin/activate            # Windows: .venv\Scripts\Activate.ps1
pip install -e ".[dev]"
```

## Checks (the same ones CI runs)

```bash
ruff check chemsuite tests scripts
ruff format --check chemsuite tests scripts
python scripts/check_gpl_headers.py      # add --fix to insert missing headers
pytest                                   # unit, property-based and architecture tests
pytest -m bench -s                       # performance targets at 200k rows
```

## Layout

| Path | Contents |
|---|---|
| `chemsuite/apps/table/` | The table (`chemsuite`): its window, tools and data work. `tools/` has one folder per menu feature. |
| `chemsuite/apps/viewer/` | The Protein Viewer (`chemsuite-viewer`). |
| `chemsuite/apps/extractor/` | extractor (`chemsuite-extractor`): structures and their data out of articles and patents |
| `chemsuite/bridge/` | What the table and the viewer tell each other. |
| `chemsuite/ui/` | The Qt they share: dialogs, docks, settings, 3D base. |
| `chemsuite/chem/` | The chemistry they share. Must never import Qt (enforced by tests). |
| `chemsuite/core/` | Jobs, settings, files, locks, downloads. Must never import Qt. |
| `tests/` | pytest suite; `tests/apps/table/model/table/test_bench.py` holds the performance gates. |
