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

"""Resume, Extend… and the platform chosen per run (MD_PLAN D5), on the fake OpenMM worker."""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import numpy as np

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.shell.jobs import VIEWER
from chemsuite.macromolecule.simulate import pipeline, runner
from chemsuite.macromolecule.simulate.config import Interpreter
from chemsuite.macromolecule.simulate.trajectory import count_frames, write_dcd
from chemsuite.macromolecule.ui.md_runs import details
from chemsuite.macromolecule.workspace.md_runs import DONE, STOPPED
from chemsuite.tools.macromolecule import tool
from chemsuite.tools.macromolecule.md import simulate
from chemsuite.tools.macromolecule.md.extend_dialog import ExtendDialog
from chemsuite.tools.macromolecule.md.simulate_dialog import SimulateDialog
from chemsuite.tools.macromolecule.md.simulate_fields import platform_key
from tests.gui import gui

from .test_minimise_ui import fake, opened, prepare, wait  # noqa: F401 - fixtures
from .test_simulate_ui import SHORT, dedicated  # noqa: F401 - fixtures

pytestmark = gui


def _checkpointed(folder: Path, frames: int, time_ps: float) -> None:
    """Frames and a checkpoint, as a real worker leaves them (the fake writes neither)."""
    atoms = len(json.loads((folder / pipeline.SYSTEM).read_text())["atoms"]["uid"])
    write_dcd(folder / pipeline.TRAJECTORY, np.zeros((frames + 1, atoms, 3), np.float32),
              box=np.full((frames + 1, 6), 40.0))  # one frame past the checkpoint  # fmt: skip
    (folder / pipeline.STATE).write_text("<State/>", encoding="utf-8")
    (folder / pipeline.CHECKPOINT).write_text(
        json.dumps({"frames": frames, "step": int(time_ps * 250), "time_ps": time_ps}),
        encoding="utf-8",
    )


def test_a_stopped_run_resumes_and_a_finished_one_extends(opened, qtbot, dedicated) -> None:  # noqa: F811
    ctx = ToolContext(opened, VIEWER)
    prepare(opened, qtbot)
    wait(qtbot, simulate.simulate_protein(ctx, "1CRN", SHORT))
    runs = tool.macromolecule_workspace(ctx).md_runs
    (record,) = runs
    assert (Path(record.folder) / pipeline.REQUEST).is_file()  # what a resume needs is kept
    assert not simulate.can_resume(ctx, record.key)  # the fake left no checkpoint
    _checkpointed(Path(record.folder), 2, 20.0)
    panel = simulate.show_simulations(ctx, record.key)
    assert panel.stop.text() == "Stop" and not panel.stop.isEnabled()  # done: nothing to resume
    assert panel.extend.isEnabled()
    assert dict(details(record))["Checkpoint"] == "at 0.02 ns"

    runs.put(replace(record, status=STOPPED))
    panel.fill(record.key)
    assert panel.stop.text() == "Resume" and panel.stop.isEnabled()
    panel.stop_or_resume()
    job = simulate._JOBS[record.key]
    wait(qtbot, job)
    (record,) = runs
    assert record.status == DONE and len(dedicated) == 2
    assert record.protocol["produce_ps"] == 100.0  # what it asked for
    # the frame written after the checkpoint was cut off before the worker went on
    assert count_frames(Path(record.folder) / pipeline.TRAJECTORY) == 2

    dialog = ExtendDialog(ctx, record.key)
    dialog.more.setValue(0.0)
    assert dialog.problem() == "Choose how much more production to run"
    dialog.more.setValue(0.5)
    assert dialog.problem() == ""
    wait(qtbot, dialog.run())
    dialog.close()
    (record,) = runs
    assert record.status == DONE and record.protocol["produce_ps"] == 520.0  # 20 ps + 0.5 ns


def test_the_platform_and_each_gpu_can_be_chosen_for_a_run(opened, dedicated) -> None:  # noqa: F811
    where = Interpreter("py")  # what the dedicated fixture says is set up
    runner._SEEN[where] = runner.Hello("3.12", {}, (
        runner.Platform("CUDA", True, "RTX A", ("RTX A", "RTX B")),
        runner.Platform("OpenCL", False, "none"),
        runner.Platform("CPU", True, ""),
    ))  # fmt: skip
    try:
        assert simulate.platform_choices() == [
            ("Auto", "", -1), ("CUDA · 0: RTX A", "CUDA", 0), ("CUDA · 1: RTX B", "CUDA", 1),
            ("CPU", "CPU", -1)]  # fmt: skip
        dialog = SimulateDialog(ToolContext(opened, VIEWER))
        box = dialog.fields.platform
        box.setCurrentIndex(box.findData(platform_key("CUDA", 1)))
        settings = dialog.fields.settings()
        assert (settings.platform, settings.device) == ("CUDA", 1)
        dialog.close()
    finally:
        runner._SEEN.pop(where, None)
