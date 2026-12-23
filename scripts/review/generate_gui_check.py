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
"""The Design menu against a real REINVENT install, through the app's own windows.

``generate_check.py`` drives ``chemsuite/apps/table/generate`` directly, so it proves the engine and
the TOML against the installed REINVENT; it never opens a dialog. This script is the other half: the
real ``GenerateDialog``, ``OptimizeDialog`` and ``TuneDialog`` on a real ``MainWindow``, with the
paths set the way Settings ▸ External sets them, each run reaching REINVENT and its molecules
landing in a table. It renders offscreen, so it needs no display::

    CHEMSUITE_REINVENT_PYTHON=/home/me/miniconda3/envs/reinvent4/bin/python \\
    CHEMSUITE_REINVENT_PRIORS=//wsl.localhost/Ubuntu/home/me/reinvent/priors \\
    python scripts/review/generate_gui_check.py OUT_DIR --wsl [--only generate,optimize,tune]

What it drives, in order, writing a PNG of every window it opens into *OUT_DIR*:

1. **Settings ▸ External** — the two REINVENT rows and the priors folder, each Test pressed.
2. **Design ▸ Generate…** — all four generators, each one's molecules opened as a new window.
3. **Design ▸ Optimize…** — a short campaign watched in the Campaign pane, a second one stopped
   mid-run, then the document saved and reopened with its campaigns.
4. **Design ▸ Fine-tune…** — a prior trained on the window's own rows, the model listed in the
   Models pane, sampled from in Generate, then saved and reopened.

It never reads or writes the user's own settings: ``CHEMSUITE_CONFIG_DIR`` and
``CHEMSUITE_CACHE_DIR`` are pointed inside *OUT_DIR* before Qt starts.
"""

from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[2]))

#: molecules a fine-tune trains on, and the rows Optimize and Generate start from. Real
#: CHEMBL ligands, so a fine-tune is learning something rather than copying one structure.
SERIES = [
    "O=S(=O)(c1cccc2cnccc12)N1CCCNCC1",
    "CC(=O)Oc1ccccc1C(=O)O",
    "Cn1c(=O)c2c(ncn2C)n(C)c1=O",
    "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
    "CC(=O)Nc1ccc(O)cc1",
    "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
    "COc1cc2nc(N3CCN(C(=O)c4ccco4)CC3)nc(N)c2cc1OC",
    "CN1CCN(CCCN2c3ccccc3Sc3ccc(Cl)cc32)CC1",
    "OC(=O)c1ccccc1Nc1ccccc1",
    "CCN(CC)CCNC(=O)c1ccc(N)cc1",
    "Clc1ccccc1C1=NCC(=O)Nc2ccc(Cl)cc21",
    "CC(C)(C)NCC(O)c1ccc(O)c(CO)c1",
    "COc1ccc2cc(ccc2c1)C(C)C(=O)O",
    "CN(C)CCCN1c2ccccc2Sc2ccccc21",
    "Nc1ccc(cc1)S(=O)(=O)Nc1ccccn1",
    "CC1(C)SC2C(NC(=O)Cc3ccccc3)C(=O)N2C1C(=O)O",
    "OCCN1CCN(CCCN2c3ccccc3Sc3ccc(Cl)cc32)CC1",
    "CC(C)NCC(O)COc1ccccc1OCC=C",
    "Cc1onc(-c2ccccc2)c1C(=O)NC1C(=O)N2C1SC(C)(C)C2C(=O)O",
    "CCCCNC(=O)c1ccc(N)cc1",
    "Nc1nc(=O)n(cc1)C1OC(CO)C(O)C1O",
    "CC(Cc1ccc(O)cc1)NC",
    "COc1ccccc1OCC(O)CNC(C)C",
    "CN1C2CCC1C(C(=O)OC)C(OC(=O)c1ccccc1)C2",
    "CCc1nc2ccccc2n1Cc1ccc(cc1)-c1ccccc1C(=O)O",
    "OC(=O)C1CCCN1C(=O)C(CCc1ccccc1)NC(C)C(=O)O",
    "CC(C)(N)Cc1ccccc1",
    "NC(=O)c1cccnc1",
    "CC(=O)Nc1ccccc1C(=O)O",
    "OC1CCN(CCCC(=O)c2ccc(F)cc2)CC1c1ccccc1",
    "Cc1ccccc1NC(=O)CN(CC)CC",
    "COC(=O)c1ccccc1O",
    "Nc1ccccc1C(=O)O",
    "CC(C)NCC(O)c1ccc(O)c(NC=O)c1",
    "CCOC(=O)c1ccc(N)cc1",
    "ClC1=C(Cl)C(=O)c2ccccc2C1=O",
    "CC1=C(C(=O)Nc2ccccc2)S(=O)(=O)c2ccccc21",
    "CCCN(CCC)CCc1cccc2c1CCC2",
    "COc1cc(cc(OC)c1OC)C(=O)N1CCN(C)CC1",
    "OC(c1ccccc1)(c1ccccc1)C1CCN(CCc2ccccc2)CC1",
]
#: the seeds each generator is given, in REINVENT's own markup (as generate_check.py uses)
SEEDS: dict[str, list[str]] = {
    "analogs": [SERIES[0]],
    "rgroups": ["[*:0]Cc2ccc1cncc(C[*:1])c1c2"],
    "linker": ["Oc1cncc(*)c1|*c1ccoc1"],
    "denovo": [],
}
STAGES = ("settings", "generate", "optimize", "continue", "tune")


def say(text: str) -> None:
    print(text, flush=True)


if hasattr(sys.stdout, "reconfigure"):  # the menu names carry ▸, which cp1252 cannot encode
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")


# -- the harness ---------------------------------------------------------------------------------


def private_dirs(out: Path) -> None:
    """Point Qt and chemsuite at this run's own folders, before anything imports Qt."""
    # The real platform draws real text; offscreen has no fonts and every glyph is a box. Windows
    # and macOS render a hidden widget without showing it, so nothing appears on screen anyway.
    if sys.platform not in ("win32", "darwin"):
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    os.environ["CHEMSUITE_CONFIG_DIR"] = str(out / "config")
    os.environ["CHEMSUITE_CACHE_DIR"] = str(out / "cache")
    os.environ["CHEMSUITE_POLICY"] = str(out / "no-policy.json")


def no_modal_dialogs() -> list[str]:
    """Nobody is at the keyboard: a modal question would hang the run. Record them instead."""
    from PySide6.QtWidgets import QFileDialog, QInputDialog, QMessageBox

    seen: list[str] = []

    def record(owner: str, name: str, answer):
        def stand_in(*args, **kwargs):
            seen.append(f"{owner}.{name}: {args[1:3]!r}")
            return answer

        return stand_in

    for name in ("question", "warning", "critical", "information"):
        setattr(QMessageBox, name, record("QMessageBox", name, QMessageBox.StandardButton.Ok))
    for name, answer in (
        ("getInt", (0, False)),
        ("getText", ("", False)),
        ("getItem", ("", False)),
    ):
        setattr(QInputDialog, name, record("QInputDialog", name, answer))
    for name in ("getOpenFileName", "getOpenFileNames", "getSaveFileName"):
        setattr(QFileDialog, name, record("QFileDialog", name, ("", "")))
    QFileDialog.getExistingDirectory = record("QFileDialog", "getExistingDirectory", "")
    return seen


def application():
    from PySide6.QtWidgets import QApplication

    app = QApplication.instance() or QApplication(sys.argv[:1])
    app.setApplicationName("chemsuite")
    app.setOrganizationName("chemsuite")
    return app


def new_window(rows: list[str] | None = None):
    """A main window, as the app opens one, on *rows* (a structure column and a name)."""
    from chemsuite.apps.table.document.main_window import MainWindow, Workspace
    from chemsuite.apps.table.grid.cells import StructureImages
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.table.model.table.columns import StructureColumn
    from chemsuite.ui.shell.jobs import JobRunner

    table = Table()
    molecules = rows or []
    if molecules:
        table.add_rows(
            {
                "Structure": StructureColumn.from_texts(molecules),
                "Name": [f"CHEMBL-{index + 1}" for index in range(len(molecules))],
            },
            undoable=False,
        )
    runner = JobRunner()
    return MainWindow(runner, StructureImages(), Workspace(table))


def context(window):
    from chemsuite.apps.table.document.tool_api import ToolContext

    return ToolContext(window)


def pump(seconds: float = 0.0) -> None:
    """Let Qt deliver what is waiting (and, with *seconds*, keep doing so for that long)."""
    from PySide6.QtCore import QCoreApplication, QEvent, QEventLoop, QTimer

    end = time.monotonic() + seconds
    while True:
        QCoreApplication.processEvents(QEventLoop.ProcessEventsFlag.AllEvents, 50)
        QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
        if time.monotonic() >= end:
            return
        loop = QEventLoop()
        QTimer.singleShot(20, loop.quit)
        loop.exec()


def wait_for_job(job, timeout: float, *, watch=None) -> str:
    """Run the event loop until *job* ends, calling *watch* as it goes. Returns its state."""
    from PySide6.QtCore import QEventLoop, QTimer

    loop = QEventLoop()
    job.done.connect(loop.quit)
    deadline = QTimer()
    deadline.setSingleShot(True)
    deadline.timeout.connect(loop.quit)
    deadline.start(int(timeout * 1000))
    ticker = QTimer()
    if watch is not None:
        ticker.timeout.connect(watch)
        ticker.start(500)
    loop.exec()
    ticker.stop()
    pump()
    return str(getattr(job, "state", "?"))


def shot(widget, out: Path, name: str) -> None:
    """Write *widget* to ``name.png``, as a reviewer would look at it."""
    pump()
    widget.resize(widget.sizeHint().expandedTo(widget.size()))
    pump()
    picture = widget.grab()
    path = out / f"{name}.png"
    if picture.isNull() or not picture.save(str(path)):
        say(f"    (could not grab {name})")
        return
    say(f"    wrote {path.name} ({picture.width()}x{picture.height()})")


def windows():
    from chemsuite.apps.table.document import main_window

    return list(main_window._windows)


def click(dialog):
    """Press the dialog's own primary button, as a chemist does, and hand back its job."""
    if not dialog.primary.isEnabled():
        raise AssertionError(f"the button is disabled: {dialog.problem()!r}")
    dialog.primary.click()
    pump()
    return dialog.job


# -- 1. Settings ▸ External ----------------------------------------------------------------------


def set_up(python: str, priors: Path, *, wsl: bool, out: Path) -> int:
    """Fill the two REINVENT rows the way a chemist does, and press each Test."""
    from chemsuite.apps.table.document.external import TableTools
    from chemsuite.apps.table.generate.config import PRIORS_TOOL, PYTHON_TOOL, WSL_TOOL
    from chemsuite.core.suite import TABLE
    from chemsuite.ui.shell.settings_dialog import SettingsDialog
    from chemsuite.ui.shell.settings_hub import settings_hub

    window = new_window(SERIES[:3])
    dialog = SettingsDialog(window, page="tools", app=TABLE, tools=TableTools)
    key = WSL_TOOL if wsl else PYTHON_TOOL
    dialog.tools.edits[key].setText(python)
    dialog.tools.edits[PRIORS_TOOL].setText(str(priors))
    pump()

    failed = 0
    for tool_id in (key, PRIORS_TOOL):
        start = time.monotonic()
        ok, message = dialog.tools.test(tool_id)
        say(f"  Test {tool_id}: ok={ok} {message!r} ({time.monotonic() - start:.1f} s)")
        if not ok:
            failed += 1
    shot(dialog, out, "01-settings-external")
    dialog.accept()  # OK, which is what stores the paths
    pump()

    stored = settings_hub().settings.tool_paths
    say(f"  stored: {[item for item in stored.items() if item[0].startswith('generate')]}")
    if stored.get(key) != python or stored.get(PRIORS_TOOL) != str(priors):
        say("  FAILED: the paths did not reach the settings")
        failed += 1
    window.workspace.mark_saved(
        window.workspace.table.history.checkpoint(), window.workspace.lists.revision
    )
    window.close()
    return failed


# -- 2. Design ▸ Generate… -----------------------------------------------------------------------


def generate_each(out: Path, per_input: int) -> int:
    """Open Design ▸ Generate… for each generator and let its molecules land in a new window."""
    from chemsuite.apps.table.generate.config import GENERATORS
    from chemsuite.apps.table.tools.generate.dialog import GenerateDialog

    failed = 0
    for item in GENERATORS:
        seeds = SEEDS[item.key]
        window = new_window(seeds or SERIES[:3])
        dialog = window.open_tool("generate")  # Design ▸ Generate…, as the menu opens it
        assert isinstance(dialog, GenerateDialog)
        dialog.generator.setCurrentIndex(dialog.generator.findData(item.key))
        dialog.per_input.setValue(per_input)
        pump()
        problem = dialog.problem()
        if problem:
            say(f"  {item.key}: the dialog refuses it: {problem!r}")
            failed += 1
            window.close()
            continue
        say(f"  {item.key}: button says {dialog.verb()!r}")
        shot(dialog, out, f"02-generate-{item.key}")
        before = len(windows())
        start = time.monotonic()
        state = wait_for_job(click(dialog), timeout=600)
        taken = time.monotonic() - start
        opened = [w for w in windows()[before:]]
        rows = len(opened[-1].workspace.table) if opened else 0
        say(
            f"  {item.key}: job {state} in {taken:.1f} s, "
            f"{len(opened)} window opened, {rows} rows; "
            f"status {window.statusBar().currentMessage()!r}"
        )
        if opened:
            shot(opened[-1], out, f"02-generate-{item.key}-table")
        if not rows:
            say(f"  {item.key}: FAILED: no molecules reached a table")
            failed += 1
        for extra in [*opened, window]:
            extra.workspace.mark_saved(
                extra.workspace.table.history.checkpoint(), extra.workspace.lists.revision
            )
            extra.close()
        pump()
    return failed


# -- 3. Design ▸ Optimize… -----------------------------------------------------------------------


def an_objective():
    """What a chemist builds in the grid: drug-likeness up, no PAINS alert."""
    from chemsuite.apps.table.column_math.mpo import Desirability
    from chemsuite.apps.table.generate.objective import ALERTS, DESCRIPTOR, Endpoint, Objective

    return Objective(
        (
            Endpoint(DESCRIPTOR, "QED", Desirability("QED", "maximize", 0.3, 0.9)),
            Endpoint(ALERTS, "PAINS", Desirability("PAINS", "minimize", 0, 1, hard=True)),
        )
    )


def pane_of(window, kind):
    """The tool panel of *kind* docked in *window*, if one is open."""
    found = window.findChildren(kind)
    return found[-1] if found else None


def a_campaign(window, out: Path, steps: int, label: str, *, stop_after: float = 0.0) -> tuple:
    """Run one campaign from Design ▸ Optimize…, watching the Campaign pane. Returns (key, part)."""
    from chemsuite.apps.table.tools.generate.campaign import PART_KEY, Campaigns
    from chemsuite.apps.table.tools.generate.campaign_panel import CampaignPanel
    from chemsuite.apps.table.tools.generate.optimize_dialog import OptimizeDialog

    dialog = window.open_tool("optimize")  # Design ▸ Optimize…
    assert isinstance(dialog, OptimizeDialog)
    dialog.generator.setCurrentIndex(dialog.generator.findData("denovo"))
    dialog.grid.set_objective(an_objective())
    dialog.steps.setValue(steps)
    dialog.batch.setValue(32)
    # phases 5 and 6 in the one campaign: REINVENT's own component beside chemsuite's endpoints,
    # the Must-contain penalty, a strategy that is not the default, and an inception memory
    dialog.contains.setText("c1ccccc1")
    dialog.strategy.setCurrentIndex(dialog.strategy.findData("mauli"))
    dialog.filters.kind.setCurrentIndex(dialog.filters.kind.findData("PenalizeSameSmiles"))
    dialog.inception.memory.setValue(10)
    dialog.inception.sample.setValue(2)
    pump()
    hidden = not dialog.filters.section.form.isRowVisible(dialog.filters.bucket)
    say(f"  {label}: PenalizeSameSmiles hides the bucket row: {hidden}")
    problem = dialog.problem()
    if problem:
        say(f"  {label}: the dialog refuses it: {problem!r}")
        return "", None
    say(f"  {label}: button says {dialog.verb()!r}")
    shot(dialog, out, f"03-optimize-{label}-dialog")

    part: Campaigns = context(window).document_part(PART_KEY, Campaigns)
    before = {campaign.key for campaign in part.all()}
    job = click(dialog)
    pump()
    new = [campaign for campaign in part.all() if campaign.key not in before]
    key = new[0].key if new else ""
    pane = pane_of(window, CampaignPanel)
    say(f"  {label}: pane open={pane is not None}, campaign {key!r} in the document")

    seen: list[int] = []
    midway = {"done": False}

    def watch() -> None:
        campaign = part.find(key)
        if campaign is None:
            return
        seen.append(campaign.steps)
        if campaign.steps >= 2 and not midway["done"]:
            midway["done"] = True
            if pane is not None:
                say(f"    mid-run: {pane.headline.text()!r}")
                shot(pane, out, f"03-optimize-{label}-pane-running")
            if stop_after:
                say(f"    stopping it from the pane (stop enabled={pane.stop_button.isEnabled()})")
                pane.stop_run()

    start = time.monotonic()
    state = wait_for_job(job, timeout=1800, watch=watch)
    taken = time.monotonic() - start
    campaign = part.find(key)
    say(
        f"  {label}: job {state} in {taken:.1f} s; campaign {campaign.status} "
        f"at step {campaign.steps} of {campaign.wanted}, best {campaign.best:.3f}, "
        f"{campaign.kept:,} molecules kept of {campaign.sampled:,}"
    )
    say(f"    the curve grew: {seen[:4]} … {seen[-2:]}")
    say(f"    the pane says: {campaign.message!r}")
    if pane is not None:
        shot(pane, out, f"03-optimize-{label}-pane-done")
    return key, part


def continue_run(out: Path, steps: int) -> int:
    """The Campaign pane's Continue: a finished campaign carried on from its checkpoint."""
    from chemsuite.apps.table.tools.generate.campaign_panel import CampaignPanel
    from chemsuite.apps.table.tools.generate.optimize_dialog import OptimizeDialog

    failed = 0
    window = new_window(SERIES[:3])
    first, part = a_campaign(window, out, steps, "first")
    if not first:
        return 1
    pane = pane_of(window, CampaignPanel)
    pane.show_campaign(first)
    pump()
    campaign = part.find(first)
    say(f"  checkpoint on this machine: {campaign.checkpoint() is not None}")
    if not pane.continue_button.isEnabled():
        say("  FAILED: Continue is off for a finished campaign that left a checkpoint")
        return failed + 1

    pane.continue_run()
    pump()
    dialog = next((w for w in windows() if isinstance(w, OptimizeDialog)), None)
    if dialog is None:
        say("  FAILED: Continue opened no dialog")
        return failed + 1
    say(f"  the dialog came back: button {dialog.verb()!r}")
    say(f"    Must contain {dialog.contains.text()!r}")
    say(f"    endpoints {[item.name for item in dialog.grid.objective().endpoints]}")
    say(f"    carrying on from {Path(dialog.options().continue_from).parent.name}")
    shot(dialog, out, "03b-continue-dialog")
    dialog.steps.setValue(max(2, steps // 2))

    before = {c.key for c in part.all()}
    job = click(dialog)
    pump()
    new = [c for c in part.all() if c.key not in before]
    if not new:
        say("  FAILED: Continue started no campaign")
        return failed + 1
    state = wait_for_job(job, timeout=1800)
    carried = part.find(new[0].key)
    say(
        f"  carried on: job {state}, {carried.status} at step {carried.steps} of "
        f"{carried.wanted}, best {carried.best:.3f}"
    )
    if carried.status != "done":
        say(f"  FAILED: the continued campaign is {carried.status}: {carried.message!r}")
        failed += 1
    if pane is not None:
        shot(pane, out, "03b-continue-pane")
    window.workspace.mark_saved(
        window.workspace.table.history.checkpoint(), window.workspace.lists.revision
    )
    window.close()
    return failed


def optimize_run(out: Path, steps: int) -> int:
    """A campaign watched to the end, one stopped mid-run, then saved and reopened."""
    from chemsuite.apps.table.tools.generate.campaign import DONE, STOPPED
    from chemsuite.apps.table.tools.generate.campaign_panel import CampaignPanel

    failed = 0
    window = new_window(SERIES[:3])
    finished, part = a_campaign(window, out, steps, "full")
    if not finished or part.find(finished).status != DONE:
        say("  FAILED: the campaign did not finish")
        failed += 1
    elif not part.find(finished).kept:
        say("  FAILED: a finished campaign kept no molecules")
        failed += 1

    stopped, part = a_campaign(window, out, steps * 20, "stopped", stop_after=2)
    if not stopped or part.find(stopped).status != STOPPED:
        say(f"  FAILED: the stopped campaign is {part.find(stopped).status if stopped else '?'}")
        failed += 1
    elif not part.find(stopped).kept:
        say("  FAILED: a stopped campaign kept no molecules (phase 0 §5 says it should)")
        failed += 1

    pane = pane_of(window, CampaignPanel)
    shot(window, out, "03-optimize-window")

    # saved and reopened: the campaigns, and the pane on the one it was showing
    path = out / "campaigns.csd"
    pane.show_campaign(finished)
    window.workspace.mark_saved(
        window.workspace.table.history.checkpoint(), window.workspace.lists.revision
    )
    window._save_to(path)
    pump()
    say(f"  saved {path.name} ({path.stat().st_size:,} bytes)")
    again = new_window()
    again.open_path(path)
    pump(5.0)
    from chemsuite.apps.table.tools.generate.campaign import PART_KEY, Campaigns

    back: Campaigns = context(again).document_part(PART_KEY, Campaigns)
    names = [(c.key, c.status, c.steps, c.kept) for c in back.all()]
    say(f"  reopened: {len(names)} campaign(s) {names}")
    reopened = pane_of(again, CampaignPanel)
    showing = reopened.current().key if reopened and reopened.current() else None
    say(f"  the pane came back on {showing!r} (it was showing {finished!r})")
    if len(names) != 2:
        say("  FAILED: the campaigns did not come back with the document")
        failed += 1
    if showing != finished:
        say("  FAILED: the pane did not reopen on the campaign it was showing")
        failed += 1
    if reopened is not None:
        shot(reopened, out, "03-optimize-pane-reopened")
    for each in (again, window):
        each.workspace.mark_saved(
            each.workspace.table.history.checkpoint(), each.workspace.lists.revision
        )
        each.close()
    return failed


# -- 4. Design ▸ Fine-tune… ----------------------------------------------------------------------


def tune_run(out: Path, epochs: int) -> int:
    """A prior fine-tuned on the window's rows, listed in the pane, then sampled from."""
    from chemsuite.apps.table.tools.generate.dialog import GenerateDialog
    from chemsuite.apps.table.tools.generate.models import PART_KEY, TunedModels
    from chemsuite.apps.table.tools.generate.models_panel import ModelsPanel
    from chemsuite.apps.table.tools.generate.tune_dialog import TuneDialog

    failed = 0
    window = new_window(SERIES)
    dialog = window.open_tool("fine_tune")  # Design ▸ Fine-tune…
    assert isinstance(dialog, TuneDialog)
    dialog.generator.setCurrentIndex(dialog.generator.findData("denovo"))
    dialog.epochs.setValue(epochs)
    dialog.name.setText("Series")
    pump()
    problem = dialog.problem()
    if problem:
        say(f"  the dialog refuses it: {problem!r}")
        return 1
    say(f"  button says {dialog.verb()!r}, on {len(dialog.molecules())} molecules")
    shot(dialog, out, "04-tune-dialog")

    part: TunedModels = context(window).document_part(PART_KEY, TunedModels)
    start = time.monotonic()
    state = wait_for_job(click(dialog), timeout=3600)
    taken = time.monotonic() - start
    models = part.all()
    say(f"  job {state} in {taken:.1f} s; {len(models)} model(s) in the document")
    if not models:
        say("  FAILED: no model was kept")
        return failed + 1
    model = models[0]
    say(
        f"  {model.title!r}: {model.epochs} epochs, kept epoch {model.best_epoch} "
        f"(loss {model.best_loss:.3f}), {model.size / 1e6:.0f} MB at {model.path}"
    )
    say(f"  exists={model.exists}; status bar {window.statusBar().currentMessage()!r}")
    if not model.exists:
        say("  FAILED: the model file is not where the document says")
        failed += 1
    pane = pane_of(window, ModelsPanel)
    say(f"  Models pane open={pane is not None}, showing {pane.current().title if pane else '?'!r}")
    if pane is not None:
        shot(pane, out, "04-tune-models-pane")

    # Generate from the fine-tuned model: the one check only the real install can make
    generate = window.open_tool("generate")
    assert isinstance(generate, GenerateDialog)
    generate.generator.setCurrentIndex(generate.generator.findData("denovo"))
    generate.model.set_value(model.path)
    generate.per_input.setValue(20)
    pump()
    chosen = generate.model.value()
    say(f"  Generate ▸ Model is {chosen!r} (empty would be the stock prior)")
    if chosen != model.path:
        say("  FAILED: the fine-tuned model could not be chosen")
        failed += 1
    shot(generate, out, "04-tune-generate-with-model")
    before = len(windows())
    state = wait_for_job(click(generate), timeout=900)
    opened = windows()[before:]
    rows = len(opened[-1].workspace.table) if opened else 0
    say(f"  sampled from the fine-tuned model: job {state}, {rows} rows")
    if not rows:
        say("  FAILED: the fine-tuned model generated nothing")
        failed += 1

    path = out / "models.csd"
    window.workspace.mark_saved(
        window.workspace.table.history.checkpoint(), window.workspace.lists.revision
    )
    window._save_to(path)
    pump()
    again = new_window()
    again.open_path(path)
    pump(5.0)
    back: TunedModels = context(again).document_part(PART_KEY, TunedModels)
    kept = [(m.title, m.exists) for m in back.all()]
    say(f"  reopened: {len(kept)} model(s) {kept}")
    if len(kept) != 1 or not kept[0][1]:
        say("  FAILED: the model did not come back with the document")
        failed += 1
    reopened = pane_of(again, ModelsPanel)
    if reopened is not None:
        shot(reopened, out, "04-tune-models-pane-reopened")
    for each in [*opened, again, window]:
        each.workspace.mark_saved(
            each.workspace.table.history.checkpoint(), each.workspace.lists.revision
        )
        each.close()
    return failed


# -- the script ----------------------------------------------------------------------------------


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="where the PNGs and this run's config folder go")
    parser.add_argument("--wsl", action="store_true", help="the interpreter is a Linux path")
    parser.add_argument("--only", default=",".join(STAGES), help=f"stages to run: {STAGES}")
    parser.add_argument("--per-input", type=int, default=20, help="molecules asked of Generate")
    parser.add_argument("--steps", type=int, default=12, help="steps a campaign runs for")
    parser.add_argument("--epochs", type=int, default=6, help="epochs a fine-tune runs for")
    args = parser.parse_args(argv[1:])

    python = os.environ.get("CHEMSUITE_REINVENT_PYTHON", "").strip()
    priors = os.environ.get("CHEMSUITE_REINVENT_PRIORS", "").strip()
    if not python or not priors:
        say("set CHEMSUITE_REINVENT_PYTHON and CHEMSUITE_REINVENT_PRIORS")
        return 2
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    private_dirs(out)

    application()
    modal = no_modal_dialogs()
    stages = [name for name in args.only.split(",") if name.strip()]
    unknown = [name for name in stages if name not in STAGES]
    if unknown:
        say(f"unknown stage(s): {unknown}")
        return 2

    failed = 0
    say(f"REINVENT: {python} ({'WSL' if args.wsl else 'native'})")
    say(f"priors:   {priors}")
    if "settings" in stages:
        say("Settings ▸ External")
        failed += set_up(python, Path(priors), wsl=args.wsl, out=out)
    else:  # the later stages need the paths stored anyway
        from chemsuite.apps.table.generate.config import PRIORS_TOOL, PYTHON_TOOL, WSL_TOOL
        from chemsuite.ui.shell.settings_hub import settings_hub

        def store(settings) -> None:
            settings.tool_paths[WSL_TOOL if args.wsl else PYTHON_TOOL] = python
            settings.tool_paths[PRIORS_TOOL] = priors

        settings_hub().update(store)
    if "generate" in stages:
        say("Design ▸ Generate…")
        failed += generate_each(out, args.per_input)
    if "optimize" in stages:
        say("Design ▸ Optimize…")
        failed += optimize_run(out, args.steps)
    if "continue" in stages:
        say("Design ▸ Campaign ▸ Continue")
        failed += continue_run(out, args.steps)
    if "tune" in stages:
        say("Design ▸ Fine-tune…")
        failed += tune_run(out, args.epochs)

    from chemsuite.apps.table.generate.runner import close_workers

    close_workers()
    if modal:
        say(f"modal dialogs nobody could answer: {modal}")
    say(f"\n{'FAILED' if failed else 'ok'}: {failed} problem(s); PNGs in {out}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
