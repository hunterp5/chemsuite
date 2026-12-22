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
"""A fake REINVENT environment, so the worker can be tested where REINVENT cannot be installed.

:func:`fake_interpreter` writes an executable that chemsuite starts exactly as it would start the
real thing. It honours ``-c``: the script chemsuite passes is the real
:data:`chemsuite.apps.table.generate.worker.SCRIPT`, run against a stub ``reinvent`` package. So the
protocol, the event stream, the log file, the exit codes and the cancel-by-SIGTERM path are all
exercised, with a recorded CSV in place of a sampling run.

Unlike ``tests/apps/table/retro/fake.py``, whose shim is a ``/bin/sh`` script and so skips its whole
suite on Windows, this builds a real virtual environment with a stub ``reinvent`` package in it, so
the tests run on both platforms. Windows is one of the two machines this project is developed on,
and the cancel path is the one most worth testing there.

The seed structures are the knobs, as retro's targets are:

====================  ==========================================================
first seed            behaviour
====================  ==========================================================
``FAIL``              REINVENT exits 1 after logging, writing no CSV
``CRASH``             the child dies at once, before any log line
``SLOW``              it keeps logging for 30 s, so a test can cancel it
``PARTIAL``           it writes some rows, then waits to be stopped
anything else         the recorded rows, then a clean exit
====================  ==========================================================

A ``staged_learning`` config has no seeds to signal with for de novo, so its knob is the
``FAKE_REINVENT_LEARN`` environment variable (:func:`learning_environment`): ``""`` runs the
config's steps and exits cleanly, ``fail`` exits 1 after two steps, and ``wait`` keeps stepping
slowly so a test can cancel it. ``transfer_learning`` has the same knob under
``FAKE_REINVENT_TUNE`` (:func:`tuning_environment`), with the same three settings.
"""

from __future__ import annotations

import sys
import venv
from pathlib import Path

from chemsuite.apps.table.generate import worker as worker_module

#: the fake runs chemsuite's own worker script, never a copy of it
assert worker_module.SCRIPT

VERSION = "REINVENT 4.9.34 (C) AstraZeneca 2017, 2023 using PyTorch 2.13.0+cu126."

#: a stand-in for REINVENT's console entry point, reached as ``reinvent.Reinvent.main_script``
_STUB = r'''
"""A stub REINVENT: parses the TOML chemsuite wrote and writes a recorded CSV."""

import os
import sys
import time
import tomllib

VERSION = "REINVENT 4.9.34 (C) AstraZeneca 2017, 2023 using PyTorch 2.13.0+cu126."
#: the prior's own embedded hash is stale upstream, so a real run always logs this
HASH_NOISE = "ERROR: %s has invalid hash:"


def _log(text):
    sys.stderr.write(text + "\n")
    sys.stderr.flush()


def _smiles():
    """The recorded molecules, SMILES only: what a learning step pretends to have sampled."""
    recorded = os.environ.get("FAKE_REINVENT_ROWS", "")
    rows = [line for line in recorded.splitlines() if line][1:]
    return [line.split(",")[0] for line in rows] or ["c1ccccc1"]


def _learn(config, parameters):
    """A staged_learning run: a log line and a batch of rows a step, and a checkpoint.

    The checkpoint is written each step rather than only at the end, which is where this differs
    from REINVENT: a real run writes it when it is signalled, and Windows cannot deliver a signal
    to a handler, so a cancel test would have nothing to look at.
    """
    mode = os.environ.get("FAKE_REINVENT_LEARN", "")
    stage = config["stage"][0]
    steps = int(stage["max_steps"])
    batch = int(parameters.get("batch_size", 4))
    names = [
        item["name"]
        for item in stage["scoring"]["component"][0]["ExternalProcess"]["endpoint"]
    ]
    header = ["Agent", "Prior", "Target", "Score", "SMILES", "SMILES_state"]
    for name in names:
        header += [name, "%s (raw)" % name]
    header.append("step")
    molecules = _smiles()

    path = "%s_1.csv" % parameters["summary_csv_prefix"]
    with open(path, "w", encoding="utf-8", newline="\n") as out:
        out.write(",".join(header) + "\n")
        out.flush()
        for step in range(1, (300 if mode == "wait" else steps) + 1):
            score = min(0.5 + 0.01 * step, 0.99)
            for index in range(batch):
                smiles = molecules[(step + index) % len(molecules)]
                # the last of each batch does not parse, as a real run's batch has some
                state = 0 if index == batch - 1 else 1
                row = [
                    "%.2f" % (40.0 - 0.1 * step),
                    "38.00",
                    "36.00",
                    "%.3f" % (score if state else 0.0),
                    smiles,
                    str(state),
                ]
                for _ in names:
                    row += ["%.3f" % score, "%.3f" % (score * 10.0)]
                row.append(str(step))
                out.write(",".join(row) + "\n")
            out.flush()
            with open(stage["chkpt_file"], "w", encoding="utf-8") as chkpt:
                chkpt.write("step %d\n" % step)
            _log(
                "Score: %.2f Agent NLL: %.2f Valid:  %d%% Step: %d"
                % (score, 40.0 - 0.1 * step, 100 * (batch - 1) // batch, step)
            )
            if mode == "fail" and step >= 2:
                _log("RuntimeError: the fake was asked to fail")
                raise SystemExit(1)
            if mode == "wait":
                time.sleep(0.1)
    _log("Finished REINVENT")


def _tune(config, parameters):
    """A transfer_learning run: an epoch's line, a checkpoint on each save epoch, a model.

    The epoch line is tqdm's, which is what a real run prints (its bar's description), and the
    closing line is REINVENT's own verdict, which it logs only when there was a validation set.
    """
    mode = os.environ.get("FAKE_REINVENT_TUNE", "")
    epochs = int(parameters["num_epochs"])
    every = int(parameters.get("save_every_n_epochs", 1))
    output = parameters["output_model_file"]
    with open(parameters["smiles_file"], encoding="utf-8") as handle:
        training = [line.strip() for line in handle if line.strip()]
    _log("Read %d input SMILES from %s" % (len(training), parameters["smiles_file"]))
    if "pairs" in parameters:
        _log("Number of training pairs: %d" % (len(training) * 2))

    best = 0
    for epoch in range(1, (300 if mode == "wait" else epochs) + 1):
        _log("Epoch %d|##########|00:0%d" % (epoch, epoch % 10))
        if epoch % every == 0 or epoch == epochs:
            with open("%s.%d.chkpt" % (output, epoch), "w", encoding="utf-8") as chkpt:
                chkpt.write("a model, after %d epochs\n" % epoch)
            best = epoch
        if mode == "fail" and epoch >= 2:
            _log("RuntimeError: the fake was asked to fail")
            raise SystemExit(1)
        if mode == "wait":
            time.sleep(0.1)

    with open(output, "w", encoding="utf-8") as model:
        model.write("a model, after %d epochs\n" % epochs)
    if parameters.get("validation_smiles_file"):
        # The best epoch is the second-to-last save in the fake, so a test can tell the
        # checkpoint that was kept from the final model.
        best = max(1, best - every)
        _log("Best validation loss (0.812) was at epoch %d" % best)
    _log("Finished REINVENT")


def main_script():
    args = [a for a in sys.argv[1:] if a]
    if "--version" in args:
        sys.stdout.write(VERSION + "\n")
        return
    device = "cpu"
    if "-d" in args:
        device = args[args.index("-d") + 1]
        del args[args.index("-d") : args.index("-d") + 2]
    with open(args[-1], "rb") as handle:
        config = tomllib.load(handle)
    parameters = config["parameters"]

    if config.get("run_type") == "transfer_learning":
        _log("Started REINVENT %s on a fake" % VERSION)
        _log(HASH_NOISE % parameters["input_model_file"])
        _log("Using device %s" % device)
        _log("Starting Transfer Learning")
        _tune(config, parameters)
        return

    if config.get("run_type") == "staged_learning":
        _log("Started REINVENT %s on a fake" % VERSION)
        _log(HASH_NOISE % parameters["prior_file"])
        _log("Using device %s" % device)
        _log("Starting Staged Learning")
        _learn(config, parameters)
        return

    seeds = []
    smiles_file = parameters.get("smiles_file", "")
    if smiles_file:
        with open(smiles_file, encoding="utf-8") as handle:
            seeds = [line.strip() for line in handle if line.strip()]
    first = seeds[0] if seeds else ""

    if first == "CRASH":
        os._exit(3)

    _log("Started REINVENT %s on a fake" % VERSION)
    _log(HASH_NOISE % parameters["model_file"])
    _log("Using device %s" % device)
    _log("Starting Sampling")

    if first == "FAIL":
        _log("RuntimeError: the fake was asked to fail")
        raise SystemExit(1)

    recorded = os.environ.get("FAKE_REINVENT_ROWS", "")
    rows = [line for line in recorded.splitlines() if line]
    header = rows[0] if rows else "SMILES,SMILES_state,NLL"
    body = rows[1:]

    if first == "SLOW":
        for _ in range(300):
            _log("Step: still going")
            time.sleep(0.1)

    with open(parameters["output_file"], "w", encoding="utf-8", newline="\n") as out:
        out.write(header + "\n")
        kept = body[: len(body) // 2] if first == "PARTIAL" else body
        for line in kept:
            out.write(line + "\n")
        out.flush()
        _log("Collected %d molecules" % len(kept))
        if first == "PARTIAL":
            for _ in range(300):
                _log("Step: waiting to be stopped")
                time.sleep(0.1)

    _log("Finished REINVENT")
'''


def fake_interpreter(folder: Path) -> Path:
    """Build an interpreter with a stub REINVENT in it, and return its python.

    It is a real virtual environment with the stub package in its ``site-packages``, rather than
    a shell shim: the worker is started with ``-I``, which ignores ``PYTHONPATH``, and its script
    is a long multi-line string that no ``.cmd`` could carry through ``%*`` intact. A venv also
    makes the fake faithful — ``sys.executable`` inside the worker really is an interpreter that
    has REINVENT installed, which is how it finds the entry point.
    """
    folder = Path(folder)
    python = _venv_python(folder)
    if not python.is_file():
        venv.EnvBuilder(with_pip=False, symlinks=sys.platform != "win32").create(folder)
    package = _site_packages(folder) / "reinvent"
    package.mkdir(parents=True, exist_ok=True)
    (package / "__init__.py").write_text("", encoding="utf-8")
    (package / "Reinvent.py").write_text(_STUB, encoding="utf-8")
    return python


def _venv_python(folder: Path) -> Path:
    if sys.platform == "win32":
        return folder / "Scripts" / "python.exe"
    return folder / "bin" / "python"


def _site_packages(folder: Path) -> Path:
    if sys.platform == "win32":
        return folder / "Lib" / "site-packages"
    found = sorted(folder.glob("lib/python*/site-packages"))
    return found[0] if found else folder / "lib" / "site-packages"


#: what a de novo run's CSV looks like, headed as REINVENT heads it
RECORDED_DENOVO = "\n".join(
    [
        "SMILES,SMILES_state,NLL",
        "COCC(=O)NCCC1CCCN(C(=O)c2c(C)csc2C)C1,1,38.43",
        "O=C(NCc1cccs1)C1(Cc2ccc3c(c2)OCO3)CCOCC1,1,31.49",
        "c1ccccc1BROKEN,0,12.00",
        "CCOC(=O)N1CCCN(S(=O)(=O)c2cccc3cnccc23)CCN(C)CC1,1,17.29",
    ]
)

#: an analog run's CSV: the input itself comes back first, as beamsearch always returns it
RECORDED_ANALOGS = "\n".join(
    [
        "SMILES,SMILES_state,Input_SMILES,Tanimoto,NLL",
        "O=S(=O)(c1cccc2cnccc12)N1CCCNCC1,1,O=S(=O)(c1cccc2cnccc12)N1CCCNCC1,1.0,2.29",
        "O=S(=O)(c1cccc2cnccc12)N1CCNCC1,1,O=S(=O)(c1cccc2cnccc12)N1CCCNCC1,0.883,3.09",
        "O=C1CCN(S(=O)(=O)c2cccc3cnccc23)CCCO1,1,O=S(=O)(c1cccc2cnccc12)N1CCCNCC1,0.680,11.12",
    ]
)


def recorded_environment(monkeypatch, rows: str = RECORDED_DENOVO) -> None:
    """Put the recorded CSV where the stub will find it."""
    monkeypatch.setenv("FAKE_REINVENT_ROWS", rows)


def learning_environment(monkeypatch, mode: str = "", rows: str = RECORDED_DENOVO) -> None:
    """Put the recorded molecules in place and tell the stub how a campaign should go."""
    recorded_environment(monkeypatch, rows)
    monkeypatch.setenv("FAKE_REINVENT_LEARN", mode)


def tuning_environment(monkeypatch, mode: str = "") -> None:
    """Tell the stub how a fine-tune should go: cleanly, ``fail``, or ``wait`` to be stopped."""
    monkeypatch.setenv("FAKE_REINVENT_TUNE", mode)
