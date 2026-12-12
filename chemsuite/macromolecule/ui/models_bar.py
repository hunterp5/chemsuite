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
"""Stepping through a protein's models: the NMR models of a file, or a run's frames.

A slim bar under the 3D view, shown only while a visible protein has more than one model or
plays a run (MD_PLAN, D2): previous and next, the model or frame shown (type a number to jump to
it) of how many, play (a loop), and a slider to scrub. A run's frames are stepped in place of
the models, the simulated time shown beside the count, and Stop Playing goes back to the
structure. When several shown proteins have steps, a list picks which one the bar steps. It
reads and changes the session only, so the tree, sequence and view follow.
"""

from __future__ import annotations

from collections.abc import Callable

from PySide6.QtCore import QEvent, QSignalBlocker, QSize, Qt, QTimer
from PySide6.QtGui import QAction
from PySide6.QtWidgets import QComboBox, QLabel, QSizePolicy, QSlider, QSpinBox, QToolBar

from chemsuite.app.shell.glyphs import glyph
from chemsuite.macromolecule.look.display import Display

from ..workspace import played
from .session import SessionSignals

#: models shown per second while playing
FPS = 10


class ModelsBar(QToolBar):
    def __init__(self, signals: SessionSignals, parent=None) -> None:
        super().__init__(parent)
        self.session = signals.session
        self.setIconSize(QSize(15, 15))
        self.setMovable(False)
        self._glyphs: dict[QAction, str] = {}
        self._ids: list[str] = []

        self.protein = QComboBox()
        self.protein.setToolTip("Which structure's models to step through")
        self.protein.currentIndexChanged.connect(self.refresh)
        self._protein_action = self.addWidget(self.protein)
        self.previous = self._add(
            "previous", "Previous Model", "one back ([)", lambda: self.step(-1)
        )
        self.position = QSpinBox()
        self.position.setKeyboardTracking(False)
        self.position.setButtonSymbols(QSpinBox.ButtonSymbols.NoButtons)
        self.position.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.position.setToolTip("Model shown; type a number to jump to it")
        self.position.valueChanged.connect(lambda value: self.go(value - 1))
        self.addWidget(self.position)
        self.count = QLabel()
        self.count.setContentsMargins(4, 0, 4, 0)
        self.addWidget(self.count)
        self.next = self._add("next", "Next Model", "one on (])", lambda: self.step(1))
        self.play = self._add("play", "Play", "step through the models in a loop",
                              self.set_playing, checkable=True)  # fmt: skip
        self.slider = QSlider(Qt.Orientation.Horizontal)
        self.slider.setToolTip("Drag to scrub through the models")
        self.slider.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        self.slider.valueChanged.connect(self.go)
        self.addWidget(self.slider)
        self.leave = self._add("close", "Stop Playing", "show the structure again",
                               self.stop_playing)  # fmt: skip

        self._timer = QTimer(self)
        self._timer.setInterval(1000 // FPS)
        self._timer.timeout.connect(self._tick)
        signals.proteinsChanged.connect(self.refresh)
        signals.sceneChanged.connect(self.refresh)
        self._restyle()
        self.refresh()

    def _add(self, name: str, text: str, tip: str, slot: Callable, *, checkable=False) -> QAction:
        action = self.addAction(text)
        action.setToolTip(f"{text}: {tip}")
        action.setCheckable(checkable)
        (action.toggled if checkable else action.triggered).connect(slot)
        self._glyphs[action] = name
        return action

    # which protein
    def candidates(self) -> list[Display]:
        """The shown proteins with more than one model, or playing a run."""
        return [d for d in self.session.displays if d.visible and (_steps(d) > 1 or d.playing)]

    def current(self) -> Display | None:
        shown = self.session.display(self.protein.currentData() or "")
        return shown if shown is not None and shown in self.candidates() else None

    def refresh(self) -> None:
        candidates = self.candidates()
        ids = [d.id for d in candidates]
        if ids != self._ids:
            with QSignalBlocker(self.protein):
                keep = self.protein.currentData()
                self.protein.clear()
                for shown in candidates:
                    self.protein.addItem(shown.name, shown.id)
                self.protein.setCurrentIndex(max(self.protein.findData(keep), 0))
            self._ids = ids
        self._protein_action.setVisible(len(candidates) > 1)
        self.setVisible(bool(candidates))
        shown = self.current()
        if shown is None:
            self.play.setChecked(False)
            return
        n, k = _steps(shown), _at(shown)
        with QSignalBlocker(self.position), QSignalBlocker(self.slider):
            self.position.setRange(1, n)
            self.position.setValue(k + 1)
            self.slider.setRange(0, n - 1)
            self.slider.setValue(k)
        what = "Frame" if shown.playing else "Model"
        # a PCA's mode has no time between its frames
        time = f" · {(k + 1) * shown.frame_ps / 1000:.2f} ns" if shown.frame_ps > 0 else ""
        self.count.setText(f"of {n}{time}")
        self.position.setToolTip(f"{what} shown; type a number to jump to it")
        self.slider.setToolTip(f"Drag to scrub through the {what.lower()}s")
        self.previous.setText(f"Previous {what}")
        self.previous.setToolTip(f"Previous {what}: one back ([)")
        self.next.setText(f"Next {what}")
        self.next.setToolTip(f"Next {what}: one on (])")
        self.play.setToolTip(f"Play: step through the {what.lower()}s in a loop")
        self.leave.setVisible(shown.playing)
        self.previous.setEnabled(k > 0)
        self.next.setEnabled(k < n - 1)

    # stepping
    def go(self, step: int) -> None:
        shown = self.current()
        if shown is None:
            return
        if shown.playing:
            played.set_frame(self.session, shown.id, step)
        else:
            self.session.set_model(shown.id, step)

    def step(self, delta: int) -> None:
        shown = self.current()
        if shown is not None:
            self.go(min(max(_at(shown) + delta, 0), _steps(shown) - 1))

    def stop_playing(self) -> None:
        shown = self.current()
        if shown is not None:
            self.play.setChecked(False)
            played.stop(self.session, shown.id)

    def set_playing(self, on: bool) -> None:
        if on and self.current() is not None:
            self._timer.start()
        else:
            self._timer.stop()
        self.play.setText("Pause" if self._timer.isActive() else "Play")
        self._glyphs[self.play] = "pause" if self._timer.isActive() else "play"
        self._restyle()

    @property
    def playing(self) -> bool:
        return self._timer.isActive()

    def _tick(self) -> None:
        shown = self.current()
        if shown is None:
            self.play.setChecked(False)
            return
        self.go((_at(shown) + 1) % _steps(shown))

    # the theme
    def changeEvent(self, event: QEvent) -> None:
        super().changeEvent(event)
        if event.type() == QEvent.Type.PaletteChange:
            self._restyle()

    def _restyle(self) -> None:
        ink = self.palette().text().color()
        for action, name in self._glyphs.items():
            action.setIcon(glyph(name, ink))


def _steps(shown: Display) -> int:
    """How many positions the bar steps through: the run's frames, or the models."""
    return shown.n_frames if shown.playing else shown.n_models


def _at(shown: Display) -> int:
    return shown.frame if shown.playing else shown.model
