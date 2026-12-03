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
"""The script that runs in REINVENT's own interpreter and drives its command line.

The script is passed with ``python -I -c`` (through ``wsl.exe -e`` for a WSL interpreter), so no
file is written and the interpreter ignores ``PYTHONPATH`` and the user site directory: it sees
only its own environment. It speaks :mod:`chemsuite.core.jobs.lines`' JSON-lines protocol, so
chemsuite gets that module's timeouts, stderr tails and death diagnosis for free.

It imports nothing of REINVENT's. It launches REINVENT's documented entry point as a child
process and translates what it prints into events, which keeps the TOML and the command line as
the whole interface and keeps ``torch`` on the far side of two process boundaries.

**Why the child is launched and not imported.** The worker's one real job is the cancel.
``docs/generate/phase0.md`` §5b measured that terminating ``wsl.exe`` from Windows kills the Linux
process outright: the molecules survive but the checkpoint is lost, because the process is never
signalled. The worker runs *inside* WSL, so it knows its child's native pid and can send it a
plain SIGTERM, which §5 measured does write the checkpoint. That is why a thin wrapper exists
instead of chemsuite running ``reinvent`` itself.
"""

from __future__ import annotations

ARGS = ("-I", "-c")

#: how REINVENT's console entry point is reached without a shim on ``PATH``: its ``reinvent``
#: script is exactly this call, and spelling it out means the interpreter we were given is the one
#: that runs it, whatever its environment's scripts folder is called.
BOOT = "from reinvent.Reinvent import main_script; main_script()"

SCRIPT = r'''
"""chemsuite's REINVENT worker: JSON lines in, JSON lines out."""

import json
import os
import queue
import signal
import subprocess
import sys
import threading
import time

BOOT = "from reinvent.Reinvent import main_script; main_script()"
POLL_S = 0.05
#: a stopped run has this long to write its checkpoint before it is killed outright
STOP_GRACE_S = 25.0
#: an idle run says so this often, so chemsuite does not time it out
HEARTBEAT_S = 10.0
#: how much of the run's own log is carried back when it fails
TAIL_LINES = 40

# Replies go here; fd 1 becomes stderr so no library can write into the stream.
_replies = os.fdopen(os.dup(1), "w", encoding="utf-8", newline="\n")
os.dup2(2, 1)
sys.stdout = sys.stderr


def _reply(payload):
    _replies.write(json.dumps(payload) + "\n")
    _replies.flush()


#: the REINVENT child while one is running, so a signal can take it down with us
_running = []


def _farewell(signum, frame):
    """Take REINVENT with us if we are terminated: it holds a GPU, and nothing else would
    reap it once chemsuite has stopped reading this worker."""
    del frame
    for child in _running:
        try:
            child.kill()
        except OSError:
            pass
    raise SystemExit(128 + signum)


def _event(ident, body):
    # The id matters: chemsuite drops a line whose id is not the request's, events included,
    # and every event it does see restarts the request's silence timer.
    _reply({"id": ident, "event": body})


def _read_stdin(inbox):
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        try:
            inbox.put(json.loads(line))
        except ValueError:
            pass
    inbox.put(None)


def _read_output(stream, into):
    for line in stream:
        into.put(line.rstrip("\n"))
    into.put(None)


def _child(args):
    """REINVENT, started in this interpreter's own environment."""
    return subprocess.Popen(
        [sys.executable, "-c", BOOT] + list(args),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        stdin=subprocess.DEVNULL,
        text=True,
        encoding="utf-8",
        errors="replace",
        bufsize=1,
    )


def _notable(line):
    """Whether a log line is worth sending on as an event.

    REINVENT logs one ERROR for an intact prior whose embedded hash is stale (phase 0 section 5a),
    so nothing here decides success or failure; this only picks what the status bar shows.
    """
    # "Epoch" is transfer learning's: tqdm's own bar carries it, and so does a CUDA run's
    # per-epoch memory line (phase 4), which is all the progress that run type prints.
    for mark in (
        "Starting",
        "Step:",
        "Epoch",
        "epoch",
        "Sampled",
        "Collected",
        "Finished",
        "Time taken",
    ):
        if mark in line:
            return True
    return False


def _run(ident, args, log_path, inbox):
    """Run REINVENT, streaming its log, until it exits or chemsuite asks it to stop."""
    try:
        child = _child(args)
    except OSError as err:
        return {"id": ident, "ok": False, "error": "Could not start REINVENT: %s" % err}

    _running.append(child)
    lines = queue.Queue()
    threading.Thread(target=_read_output, args=(child.stdout, lines), daemon=True).start()
    log = None
    if log_path:
        try:
            log = open(log_path, "w", encoding="utf-8", newline="\n")
        except OSError:
            log = None

    tail = []
    stopped_at = None
    ended = False
    beat = time.monotonic()
    while True:
        while True:
            try:
                line = lines.get_nowait()
            except queue.Empty:
                break
            if line is None:
                ended = True
                break
            tail.append(line)
            del tail[:-TAIL_LINES]
            if log is not None:
                log.write(line + "\n")
                log.flush()
            if _notable(line):
                beat = time.monotonic()
                _event(ident, {"kind": "log", "text": line[:400]})
        if ended and child.poll() is not None:
            break
        if time.monotonic() - beat > HEARTBEAT_S:
            # Sampling can run for minutes with nothing to say, and silence is what chemsuite
            # times a request out on.
            beat = time.monotonic()
            _event(ident, {"kind": "alive"})
        if stopped_at is None:
            try:
                message = inbox.get_nowait()
            except queue.Empty:
                message = False
            if message is None:
                message = {"op": "quit"}
            if message and message.get("op") == "stop":
                # SIGTERM, not a kill: REINVENT writes its checkpoint on it (phase 0 section 5).
                stopped_at = time.monotonic()
                _event(ident, {"kind": "stopping"})
                try:
                    child.send_signal(signal.SIGTERM)
                except OSError:
                    pass
            elif message and message.get("op") == "quit":
                try:
                    child.kill()
                except OSError:
                    pass
                stopped_at = time.monotonic()
        elif time.monotonic() - stopped_at > STOP_GRACE_S:
            try:
                child.kill()
            except OSError:
                pass
        time.sleep(POLL_S)

    code = child.wait()
    _running.remove(child)
    if log is not None:
        log.close()
    done = {
        "id": ident,
        "ok": code == 0 or stopped_at is not None,
        "returncode": code,
        "stopped": stopped_at is not None,
    }
    if code != 0 and stopped_at is None:
        done["error"] = "REINVENT stopped (exit code %d)." % code
        done["tail"] = "\n".join(tail)
    return done


def _version():
    try:
        done = subprocess.run(
            [sys.executable, "-c", BOOT, "--version"],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            stdin=subprocess.DEVNULL,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
    except OSError as err:
        return "", "Could not start REINVENT: %s" % err
    text = (done.stdout or "").strip().splitlines()
    if done.returncode != 0:
        return "", (text[-1] if text else "exit code %d" % done.returncode)
    return (text[0] if text else ""), ""


def main():
    for number in (signal.SIGTERM, signal.SIGINT):
        signal.signal(number, _farewell)
    inbox = queue.Queue()
    threading.Thread(target=_read_stdin, args=(inbox,), daemon=True).start()
    _reply({"id": 0, "ok": True, "ready": True, "python": sys.version.split()[0]})
    while True:
        message = inbox.get()
        if message is None or message.get("op") == "quit":
            return
        ident = message.get("id", 0)
        op = message.get("op", "")
        if op == "probe":
            version, error = _version()
            _reply({"id": ident, "ok": not error, "version": version, "error": error})
        elif op == "sample":
            args = []
            device = message.get("device", "")
            if device:
                args += ["-d", device]
            args.append(message.get("toml", ""))
            _reply(_run(ident, args, message.get("log", ""), inbox))
        elif op == "stop":
            _reply({"id": ident, "ok": True, "stopped": True})
        else:
            _reply({"id": ident, "ok": False, "error": "unknown op %r" % op})


main()
'''


def command(python: str, wsl: bool = False, launcher: str = "wsl.exe") -> list[str]:
    """Argv that starts the worker in *python* (a Linux path run through *launcher*, the
    ``wsl.exe`` set in Settings, when *wsl*)."""
    native = [str(python), *ARGS, SCRIPT]
    return [launcher, "-e", *native] if wsl else native
