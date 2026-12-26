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
"""A plot panel: the plot, its options, selection linking and hover cards.

The options (kind, columns, bins, fits…) live in a popup, :class:`PlotOptions`, opened from the
settings button on the panel's dock title bar (see ``PanelDock``), so the plot keeps the room.

2D kinds draw with pyqtgraph; 3D kinds (3D Scatter, 3D Landscape) on the GPU in the same panel
(``scene3d``), so switching between any two kinds keeps the pane, its toolbar, title, columns,
cards and selection, and only swaps the drawing.

The panel follows the table: it redraws (debounced) when cells, columns or filters change, and
plots only the rows the table shows. Selecting in the plot sets the shared selection; selecting
elsewhere highlights the matching points here.
"""

from __future__ import annotations

from collections.abc import Callable
from concurrent.futures import Executor
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QEvent, QPoint, QPointF, QSize, Qt, QTimer, Signal
from PySide6.QtGui import QAction, QActionGroup, QColor, QCursor, QGuiApplication, QImage
from PySide6.QtWidgets import (
    QFrame,
    QLabel,
    QStackedWidget,
    QToolBar,
    QVBoxLayout,
    QWidget,
)

from chemsuite.apps.table.chemspace.medchem_space import GUIDES
from chemsuite.apps.table.model.selection import Selection
from chemsuite.apps.table.model.table import Changed, Table
from chemsuite.apps.table.model.table.columns import STRUCTURE, TEXT
from chemsuite.apps.table.model.table.scopes import shown_oids
from chemsuite.apps.table.plotdata.ink import ink
from chemsuite.apps.table.plotdata.stats import AGGREGATES
from chemsuite.apps.table.sar.constellation import SUMMARIES
from chemsuite.ui.shell import graphics
from chemsuite.ui.shell.glyphs import glyph
from chemsuite.ui.widgets.export_image import save_image
from chemsuite.ui.widgets.panel import OptionsPopup, ToolPanel

from .axis_look import dress_axes, fit_view
from .box import BoxRenderer
from .cards import (
    SIZES,
    CardContent,
    CardControls,
    CardOptions,
    HoverCard,
    ImageProvider,
    PinnedCards,
    pinned_size,
)
from .constellation import ConstellationRenderer, CoreFinder, core_image
from .controls import STATE_KEYS, PlotControls
from .dose import DoseRenderer
from .export import Output, export_plot, picture
from .export_dialog import PlotExportDialog
from .finder import Finder, Runner
from .graph import GRAPH_KINDS, NETWORK, TMAP, GraphFinder, GraphRenderer
from .gtm import GTM, GtmRenderer
from .heatmap import HeatmapRenderer
from .kind_rows import CONSTELLATION, KINDS, KINDS_3D
from .live_resize import LivePlotWidget
from .log_axis import PlotAxis
from .matrix import ScatterMatrix
from .obspred import ObsPredRenderer
from .pane_grid import PaneGrid
from .parallel import ParallelRenderer
from .point_labels import PointLabels
from .radar import RadarRenderer
from .references import ReferenceLines
from .renderers import RENDERERS
from .right_axis import RightAxis
from .spec import DOSE, HEATMAP, MATRIX, OBSPRED, PARALLEL, Hover, PlotSpec
from .theme_ink import follow_theme as follow_theme  # for the tools that draw their own plots
from .theme_ink import paint_axes, plot_ink, saved_on_paper
from .trellis import Trellis
from .view_box import BOX, LASSO, ZOOM, SelectViewBox

#: what the first mode button does and looks like, in 2D and in 3D
MOVE_MODE = {
    False: (
        "pan",
        "Pan and Zoom",
        "Drag to pan, scroll or right-drag to zoom; click a point to select it",
    ),
    True: ("rotate", "Turn", "Drag to turn, scroll to zoom; click a point to select it"),
}
REBUILD_DELAY_MS = 150
#: left, top, right, bottom space round the plot, so the axis titles do not touch the edges
AXIS_MARGINS = (6, 6, 10, 6)
COPY_SCALE = 2  # Copy draws at twice the plot's size
PICTURES = (".png", ".tif", ".tiff")
TITLE_SIZE = "12pt"  # the title drawn above the plot


#: what draws each 2D kind
DRAWN_BY = {**RENDERERS, CONSTELLATION: ConstellationRenderer, TMAP: GraphRenderer}
DRAWN_BY[NETWORK] = GraphRenderer
DRAWN_BY["radar"] = RadarRenderer
DRAWN_BY[GTM] = GtmRenderer
DRAWN_BY[PARALLEL] = ParallelRenderer
DRAWN_BY[DOSE] = DoseRenderer
DRAWN_BY[HEATMAP] = HeatmapRenderer
DRAWN_BY[OBSPRED] = ObsPredRenderer
#: what finds the data of the kinds that are computed before they draw
FOUND_BY: dict[str, type[Finder]] = {CONSTELLATION: CoreFinder, TMAP: GraphFinder}
FOUND_BY[NETWORK] = GraphFinder
PlotOptions = OptionsPopup  # the plot's options popup


def _typed(spec: PlotSpec) -> bool:
    return any(axis.typed for axis in (spec.x_axis, spec.y_axis, spec.right_axis))


class PlotPanel(ToolPanel):
    renamable = True
    #: a computed kind's data arrived (or cannot be found), and the plot is drawn with it
    found = Signal()

    def __init__(
        self,
        table: Table,
        selection: Selection,
        images: ImageProvider | None = None,
        kind: str = "scatter",
        parent: QWidget | None = None,
        *,
        run: Runner | None = None,
        workers: Callable[[int], Executor | None] | None = None,
        rows: Callable[[], np.ndarray] | None = None,
        current: Callable[[], int | None] | None = None,
        watch_current: Callable[[Callable[[int | None], None]], Callable[[], None]] | None = None,
    ) -> None:
        super().__init__(parent)
        self.table = table
        #: the rows to draw (None: the rows the table shows), for a plot inside another panel
        self._rows = rows
        #: the table's current row, which the Dose-Response kind draws when nothing is selected
        self._current = current
        self.selection = selection
        self._images = images
        self._origin = f"plot:{id(self)}"
        self._last_axes: tuple | None = None
        self._run, self._workers = run, workers
        #: what computes each computed kind's data (in the background with *run*), made on use
        self.finders: dict[type[Finder], Finder] = {}

        #: Settings button on the dock title bar opens this (``PanelDock`` looks for ``options``)
        self.options = PlotOptions(self)
        self.controls = PlotControls(table, self.options.form, kind, self)
        controls = self.controls
        self.kind, self.x, self.y, self.z = controls.kind, controls.x, controls.y, controls.z
        self.color, self.size, self.bins = controls.color, controls.size, controls.bins
        self.fit, self.curve = controls.fit, controls.curve
        if reason := graphics.problem():
            self._disable_3d(reason)
        #: what was drawn: point counts, rows left out, fitted curves and their parameters.
        #: Not shown in the options (no explanatory text there); the fit and curve controls
        #: carry it as their tooltip.
        self.summary = QLabel(" ")
        self.card_options = CardOptions()
        self.card_controls = CardControls(self.options.form, lambda: self.table.column_names, self)
        self.card_controls.changed.connect(self.set_card_options)

        # A slim toolbar joined to the top of the plot: icon buttons, the mode ones exclusive.
        self.toolbar = QToolBar()
        self.toolbar.setIconSize(QSize(15, 15))
        self.toolbar.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonIconOnly)
        self.toolbar.setMovable(False)
        self.mode_buttons: dict[str, QAction] = {}
        self._glyphs: dict[QAction, str] = {}
        modes = QActionGroup(self)
        for mode, icon, text, tip in (
            (ZOOM, *MOVE_MODE[False]),
            (BOX, "box", "Box Select", "Drag a rectangle to select (Shift adds, ⌘/Ctrl toggles)"),
            (LASSO, "lasso", "Lasso Select",
             "Draw around points to select (Shift adds, ⌘/Ctrl toggles)"),
        ):  # fmt: skip
            action = self.toolbar.addAction(text)
            action.setToolTip(f"{text}: {tip}")
            action.setCheckable(True)
            modes.addAction(action)
            action.toggled.connect(lambda on, m=mode: on and self.set_mode(m))
            self.mode_buttons[mode] = action
            self._glyphs[action] = icon
        self.toolbar.addSeparator()
        reset = self.toolbar.addAction("Reset View", self.reset_view)
        reset.setToolTip("Reset View: fit the plot to the data")
        export = self.toolbar.addAction("Export…", self.export_dialog)
        export.setToolTip("Export: save the plot as a picture, SVG or PDF")
        copy = self.toolbar.addAction("Copy", self.copy)
        copy.setToolTip("Copy: put the plot on the clipboard as a picture")
        self._glyphs[reset] = "fit"
        self._glyphs[export] = "export"
        self._glyphs[copy] = "copy"

        self.view_box = SelectViewBox()
        axes = {"bottom": PlotAxis("bottom"), "left": PlotAxis("left"), "right": RightAxis()}
        self.plot_widget = LivePlotWidget(viewBox=self.view_box, axisItems=axes)
        self.plot = self.plot_widget.getPlotItem()
        self.plot.hideAxis("right")  # until a column is drawn on it
        self.plot.showGrid(x=True, y=True, alpha=0.15)
        self.plot.setMenuEnabled(False)
        # breathing room between the axis titles and the pane's edges
        self.plot.layout.setContentsMargins(*AXIS_MARGINS)
        self._apply_palette()
        self.card = HoverCard(self)
        self.plot_widget.setFrameShape(QFrame.Shape.NoFrame)
        #: the 2D plot, and the GPU view once a 3D kind is first shown (made lazily)
        self.stack = QStackedWidget()
        self.stack.addWidget(self.plot_widget)
        self.view3d = None
        self.scene3d = None
        #: the panes of a split plot, made when one is first drawn
        self.trellis: Trellis | None = None
        self.matrix: ScatterMatrix | None = None  # and the scatter matrix
        self._camera: dict | None = None  # a saved camera, applied when the view is made
        self.pinned = PinnedCards(self.stack, self._data_to_widget)
        self._following = True  # the view fits the data until the user pans or zooms
        self.view_box.sigRangeChangedManually.connect(self._stop_following)
        self.view_box.sigRangeChanged.connect(lambda *_: self.pinned.place())
        self.plot_widget.installEventFilter(self)

        frame = QFrame()  # one bordered box round the toolbar and the plot
        frame.setObjectName("PlotFrame")
        inside = QVBoxLayout(frame)
        inside.setContentsMargins(1, 1, 1, 1)
        inside.setSpacing(0)
        inside.addWidget(self.toolbar)
        inside.addWidget(self.stack, 1)
        self._frame = frame
        self._header_attached = False
        #: a title the user typed (None: the automatic "pIC50 vs MW")
        self.custom_title: str | None = None
        self._style_toolbar()

        self._layout = QVBoxLayout(self)
        self._layout.setContentsMargins(0, 0, 0, 0)
        self._layout.addWidget(frame, 1)

        self.renderer = None
        self.references = ReferenceLines(self.plot)
        self.labels = PointLabels(self.plot, self)
        self._rebuild_timer = QTimer(self)
        self._rebuild_timer.setSingleShot(True)
        self._rebuild_timer.setInterval(REBUILD_DELAY_MS)
        self._rebuild_timer.timeout.connect(self.rebuild)
        controls.changed.connect(self.rebuild)
        self.view_box.clicked.connect(self._on_click)
        self.view_box.boxSelected.connect(
            lambda x0, y0, x1, y1, mods: self._select(self.renderer.hit_box(x0, y0, x1, y1), mods)
        )
        self.view_box.lassoSelected.connect(
            lambda polygon, mods: self._select(self.renderer.hit_lasso(polygon), mods)
        )
        self._hover_proxy = pg.SignalProxy(
            self.plot_widget.scene().sigMouseMoved, rateLimit=30, slot=self._on_mouse_moved
        )
        self._unsubscribe_table = table.subscribe(self._on_table_event)
        self._unsubscribe_selection = selection.subscribe(self._on_selection)
        self._unwatch_current = watch_current(self._on_current) if watch_current else None
        self.mode_buttons[ZOOM].setChecked(True)
        self.rebuild()

    # -- controls -------------------------------------------------------------------------------
    def spec(self) -> PlotSpec:
        return self.controls.spec()

    def oids(self) -> np.ndarray:
        """The rows drawn: those the table shows, unless the panel was given its own."""
        return self._rows() if self._rows is not None else shown_oids(self.table)

    def is_3d(self) -> bool:
        return self.kind.currentData() in KINDS_3D

    def is_split(self) -> bool:
        """Whether a pane per value of a column is drawn, not one plot."""
        return self.trellis is not None and self.grid() is self.trellis

    def grid(self) -> PaneGrid | None:
        """The page of several plots that is shown, if one is: a split plot or a matrix."""
        page = self.stack.currentWidget()
        return page if isinstance(page, PaneGrid) else None

    def set_spec(self, **values) -> None:
        """Set controls by name (:data:`STATE_KEYS`, and ``camera``); redraw now."""
        camera = values.pop("camera", None)
        self.controls.set_values(values)
        self.rebuild()
        if isinstance(camera, dict):
            self.set_camera(camera)

    def state(self) -> dict:
        """The plot's settings, for saving with the document (JSON-friendly)."""
        return {
            **self.controls.state(),
            "camera": self.camera(),
            "title": self.custom_title,
            "cards": self.card_options.state(),
        }

    def set_state(self, state: dict) -> None:
        """Apply saved settings; names of columns that no longer exist are ignored."""
        title = state.get("title")
        self.custom_title = title.strip() or None if isinstance(title, str) else None
        if "cards" in state:
            self.set_card_options(CardOptions.from_state(state["cards"]))
        values = {key: state[key] for key in (*STATE_KEYS, "camera") if key in state}
        if values.get("kind") not in KINDS:
            values.pop("kind", None)
        self.set_spec(**values)

    def set_mode(self, mode: str) -> None:
        self.view_box.set_mode(mode)
        for page in (self.trellis, self.matrix):
            if page is not None:
                page.set_mode(mode)
        if self.view3d is not None:
            self.view3d.mode = mode
        if not self.mode_buttons[mode].isChecked():
            self.mode_buttons[mode].setChecked(True)

    # -- drawing --------------------------------------------------------------------------------
    def rebuild(self) -> None:
        self._rebuild_timer.stop()
        self._apply_palette()
        spec = self.spec()
        three = spec.kind in KINDS_3D and self._ensure_3d()
        self._show_page(self.view3d if three else self._ensure_grid(spec))
        grid = self.grid()
        for page in (self.trellis, self.matrix):
            if page is not None and page is not grid:
                page.clear()
        if grid is not None or three:
            self.labels.clear()
        if grid is not None:
            if self.renderer is not None:
                self.renderer.clear()
                self.renderer = None
            colors = plot_ink(self, spec.background)
            draw = DRAWN_BY.get(spec.kind)
            self.summary.setText(grid.build(self.table, spec, self.oids(), draw, colors))
        elif three:
            if self.renderer is not None:  # leave nothing of a 2D kind behind
                self.renderer.clear()
                self.renderer = None
            self.summary.setText(self.scene3d.build(self.table, spec, self.oids()))
            if self.view3d is not None:
                self.view3d.set_title(spec.plot_title)
        else:
            self._draw_one(spec)
        for control in (self.fit, self.curve):
            control.setToolTip(self.summary.text())
        if isinstance(self.renderer, DoseRenderer):
            self.renderer.current = self._current() if self._current else None
        self._show_selected(self.selection.oids)
        self.update_pinned()
        axes = self._fit_key(spec)
        if axes != self._last_axes:
            # a new 2D layout fits the view to it; turning a 3D plot's columns keeps the camera
            moved_in_3d = three and self._last_axes is not None and self._last_axes[0] in KINDS_3D
            self._last_axes = axes
            if not moved_in_3d:
                self.reset_view()
        elif self._following and not three and grid is None and _typed(spec):
            fit_view(self.plot, spec, self.renderer)  # an end that follows the data moved
        self.titleChanged.emit(self.title())

    def _draw_one(self, spec: PlotSpec) -> None:
        """Draw *spec* as one 2D plot."""
        renderer_type = DRAWN_BY.get(spec.kind, RENDERERS["scatter"])
        if type(self.renderer) is not renderer_type:  # a line plot's is a scatter's too
            if self.renderer is not None:
                self.renderer.clear()
            self.renderer = renderer_type(self.plot)
            if isinstance(self.renderer, BoxRenderer):
                self.renderer.moved = self.update_pinned
            if isinstance(self.renderer, ParallelRenderer):
                self.renderer.brushed = self._on_brushed
                self.renderer.reordered = self._on_reordered
        oids = self.oids()
        if isinstance(self.renderer, ConstellationRenderer | GraphRenderer):
            finder = self.finder(spec.kind)
            self.renderer.data = finder.result(spec, oids)
            self.renderer.waiting = finder.message
        self.summary.setText(self.renderer.build(self.table, spec, oids))
        if isinstance(self.renderer, ParallelRenderer) and self.renderer.new_brushes:
            self.selection.set(self.renderer.within().tolist(), self._origin)
        # the renderer drew log10 values; the axes only label them (never PlotItem's own
        # log mode, which would transform its lines a second time)
        self.plot.getAxis("bottom").setLogMode(spec.log_x)
        self.plot.getAxis("left").setLogMode(spec.log_y)
        dress_axes(self.plot, spec)
        self.references.draw(spec, self.renderer)
        self.labels.follow(self.table, spec, self.renderer)
        color = QColor(*ink().text)
        self.plot.setTitle(spec.plot_title or None, color=color, size=TITLE_SIZE)
        for side, label in (("bottom", spec.x_label), ("left", spec.y_label)):
            if label:  # the renderer named the axis after its column
                self.plot.setLabel(side, label)

    def _fit_key(self, spec: PlotSpec) -> tuple:
        """What decides where things are drawn: when it changes, the view fits them again."""
        axes = (spec.kind, spec.x, spec.y, spec.bins, spec.aggregate, spec.columns)
        axes += (spec.more_y, spec.right_y)
        axes += (spec.x_axis.ends(False), spec.y_axis.ends(False), spec.right_axis.ends(False))
        axes += (spec.log_x, spec.log_y)  # a log axis puts the points somewhere else
        if spec.kind == HEATMAP:
            axes += (spec.heat_cluster,)  # the trees grow beside the cells
        axes += (spec.split, spec.split and spec.split_panes, spec.free_y)
        if isinstance(self.renderer, ConstellationRenderer | GraphRenderer):
            axes += (id(self.renderer.data),)  # a new map fits the view to it
        if isinstance(self.renderer, GtmRenderer):
            axes += (id(self.renderer.map),)
        return axes

    def finder(self, kind: str) -> Finder:
        """What finds *kind*'s data (one per finder type, made on first use)."""
        kind_type = FOUND_BY[kind]
        finder = self.finders.get(kind_type)
        if finder is None:
            finder = self.finders[kind_type] = kind_type(self.table, self._run, self._workers, self)
            finder.ready.connect(self.rebuild)
            finder.ready.connect(self.found)  # after the rebuild: the plot is drawn by then
        return finder

    def waiting(self) -> bool:
        """True while the plot's data is still being calculated in the background (a
        network, TMAP or constellation plot before its first drawing)."""
        kind = self.spec().kind
        if self.is_3d() or kind not in FOUND_BY:
            return False
        finder = self.finders.get(FOUND_BY[kind])
        return finder is not None and finder.message == finder.waiting

    def _active(self):
        """What draws the current kind: a 2D renderer or the 3D scene."""
        if (grid := self.grid()) is not None:
            return grid
        return self.scene3d if self.is_3d() and self.scene3d is not None else self.renderer

    def _ensure_grid(self, spec: PlotSpec) -> PaneGrid | None:
        """The page *spec* is drawn on, made the first time one is; None for one plot."""
        if spec.kind == MATRIX:
            if self.matrix is None:
                self.matrix = ScatterMatrix()
                self._add_page(self.matrix)
            return self.matrix
        if spec.split is None:
            return None
        if self.trellis is None:
            self.trellis = Trellis()
            self._add_page(self.trellis)
        return self.trellis

    def _add_page(self, page: PaneGrid) -> None:
        page.setFrameShape(QFrame.Shape.NoFrame)
        page.set_mode(self.view_box.mode)
        self.stack.addWidget(page)
        page.chosen.connect(self._select)
        page.hovered.connect(self._on_hover_split)
        page.moved.connect(self.update_pinned)

    def _ensure_3d(self) -> bool:
        """Make the GPU view the first time a 3D kind is shown; False when 3D cannot draw."""
        if self.view3d is not None:
            return True
        if graphics.problem():
            return False
        from .scene3d import Scene3D
        from .view3d import View3D

        self.view3d = View3D()
        self.view3d.failed.connect(self._3d_failed)
        self.view3d.mode = self.view_box.mode
        self.scene3d = Scene3D(self.view3d)
        self.stack.addWidget(self.view3d)
        self.view3d.clicked.connect(
            lambda pos, mods: self._select(self.scene3d.hit_point(pos), mods)
        )
        self.view3d.boxed.connect(lambda rect, mods: self._select(self.scene3d.hit_box(rect), mods))
        self.view3d.lassoed.connect(
            lambda polygon, mods: self._select(self.scene3d.hit_lasso(polygon), mods)
        )
        self.view3d.hovered.connect(self._on_hover_3d)
        self.view3d.turning.connect(self.pinned.clear)
        self.view3d.moved.connect(self.update_pinned)
        self.view3d.installEventFilter(self)
        if self._camera is not None:
            self.view3d.set_camera(self._camera)
            self._camera = None
        else:
            self.view3d.reset_camera()
        return True

    def _disable_3d(self, reason: str) -> None:
        for key in KINDS_3D:
            item = self.kind.model().item(self.kind.findData(key))
            item.setEnabled(False)
            item.setToolTip(f"⚠ {reason}")

    def _3d_failed(self) -> None:
        """The graphics cannot draw 3D after all: say why on the 3D kinds, and draw flat."""
        graphics.set_problem(graphics.NO_GPU)
        self._disable_3d(graphics.NO_GPU)
        if self.is_3d():
            self.set_spec(kind="scatter")

    def _show_page(self, other: QWidget | None) -> None:
        """The 3D view or the split plot (None: the one 2D plot), and the toolbar's first button
        to match."""
        page = self.plot_widget if other is None else other
        if self.stack.currentWidget() is not page:
            self.card.hide()
            self.pinned.clear()
            self.stack.setCurrentWidget(page)
        icon, text, tip = MOVE_MODE[other is not None and other is self.view3d]
        move = self.mode_buttons[ZOOM]
        move.setText(text)
        move.setToolTip(f"{text}: {tip}")
        self._glyphs[move] = icon
        move.setIcon(glyph(icon, self.palette().text().color()))

    def camera(self) -> dict | None:
        """Where a 3D plot is looked at from (None before a 3D kind was shown)."""
        if self.view3d is not None:
            return self.view3d.camera_state()
        return dict(self._camera) if self._camera else None

    def set_camera(self, camera: object) -> None:
        if not isinstance(camera, dict):
            return
        if self.view3d is not None:
            self.view3d.set_camera(camera)
        else:
            self._camera = dict(camera)

    def set_custom_title(self, text: str | None) -> None:
        """Name the plot; empty or None goes back to the automatic title."""
        self.custom_title = (text or "").strip() or None
        self.titleChanged.emit(self.title())

    def attach_header(self, attached: bool) -> None:
        """The dock's header now holds the toolbar and meets the top of the plot (one card)."""
        self._header_attached = attached
        self._layout.setContentsMargins(0, 0, 0, 0)
        self._style_toolbar()

    def title(self) -> str:
        return self.custom_title or self.automatic_title()

    def automatic_title(self) -> str:
        """The title from the plotted columns: "pIC50 vs MW", "Histogram: MW"."""
        spec = self.spec()
        if spec.kind in GUIDES:
            return GUIDES[spec.kind].title
        if spec.kind == "scatter" and spec.x and spec.y:
            return f"{', '.join(spec.ys)} vs {spec.x}"
        if spec.kind == "scatter3d" and spec.x and spec.y and spec.z:
            return f"3D: {spec.x}, {spec.y}, {spec.z}"
        if spec.kind == "landscape" and spec.x and spec.y and spec.z:
            return f"Landscape: {spec.z} over {spec.x}, {spec.y}"
        if spec.kind == "box" and spec.y:
            return f"{spec.y} by {spec.x}" if spec.x else f"Box Plot: {spec.y}"
        if spec.kind == "histogram" and spec.x:
            return f"Histogram: {spec.x}"
        if spec.kind == "line" and spec.x and spec.y:
            return f"{', '.join(spec.ys)} by {spec.x}"
        if spec.kind == "density" and spec.x and spec.y:
            return f"Density: {spec.y} vs {spec.x}"
        if spec.kind == "bar" and spec.x:
            if spec.y:
                return f"{AGGREGATES[spec.aggregate]} {spec.y} by {spec.x}"
            return f"Rows by {spec.x}"
        if spec.kind in GRAPH_KINDS and spec.structure:
            what = "TMAP" if spec.kind == TMAP else "Network"
            return f"{what}: {spec.color}" if spec.color else f"{what}: {spec.structure}"
        if spec.kind == GTM:
            return f"GTM: {spec.gtm_value}" if spec.gtm_value else "GTM: Density"
        if spec.kind == CONSTELLATION and spec.structure:
            if spec.color:
                return f"Constellation: {SUMMARIES[spec.summary]} {spec.color}"
            return f"Constellation: {spec.structure}"
        return KINDS[spec.kind]

    def reset_view(self) -> None:
        """Fit the plot to the data (3D: look from the start position). A 2D view keeps fitting
        as the pane is resized until you pan or zoom, so a plot drawn while its pane was still
        tiny never stays tiny."""
        if self.is_3d() and self.view3d is not None:
            self.view3d.reset_camera()
            return
        if (grid := self.grid()) is not None:
            grid.reset_view()
            return
        self._following = True
        fit_view(self.plot, self.spec(), self.renderer)

    def _stop_following(self, *_args) -> None:
        self._following = False

    def changeEvent(self, event: QEvent) -> None:
        super().changeEvent(event)
        if event.type() == QEvent.Type.PaletteChange and hasattr(self, "plot"):
            self._style_toolbar()
            self._rebuild_timer.start()  # the plot and its cards follow the theme

    def _style_toolbar(self) -> None:
        """Toolbar and frame colors from the palette (called again when the theme changes)."""
        palette = self.palette()
        ink = palette.text().color()
        for action, name in self._glyphs.items():
            action.setIcon(glyph(name, ink))
        base = palette.base().color().name()
        line = palette.mid().color().name()
        checked = QColor(palette.highlight().color())
        checked.setAlphaF(0.28)
        hover = QColor(ink)
        hover.setAlphaF(0.08)
        rgba = "rgba({}, {}, {}, {:.2f})".format
        if self._header_attached:  # the toolbar sits in the pane's title bar
            bar = "background: transparent; border: none; padding: 0px; spacing: 2px;"
        else:
            bar = f"background: {base}; border: none; border-bottom: 1px solid {line};"
            bar += " padding: 2px 4px; spacing: 2px;"
        # Flush with the window: no box of its own, the dock divider and title bar frame it.
        self._frame.setStyleSheet(f"QFrame#PlotFrame {{ border: none; background: {base}; }}")
        self.toolbar.setStyleSheet(
            f"QToolBar {{ {bar} }}"
            " QToolButton { border: none; border-radius: 4px; padding: 2px; }"
            f" QToolButton:hover {{ background: {rgba(*hover.getRgb()[:3], hover.alphaF())}; }}"
            " QToolButton:checked {"
            f" background: {rgba(*checked.getRgb()[:3], checked.alphaF())}; }}"
        )

    def _apply_palette(self) -> None:
        """The plot area's colors: the chosen background's, the theme's, or a saved figure's."""
        axes = [self.plot.getAxis(side) for side in ("left", "bottom", "right")]
        paint_axes(self.plot_widget, axes, plot_ink(self, self.controls.background.value()))

    # -- following the table and the selection --------------------------------------------------
    def _on_table_event(self, event: object) -> None:
        if not isinstance(event, Changed):
            return
        if event.structural:
            self.controls.fill_columns()
        self._rebuild_timer.start()

    def _on_selection(self, oids: frozenset[int], origin: str) -> None:
        active = self._active()
        if origin != self._origin and active is not None:
            self._show_selected(oids)
        self.update_pinned()

    def _on_current(self, oid: int | None) -> None:
        """The Dose-Response kind draws the current row while nothing is selected."""
        if isinstance(self.renderer, DoseRenderer) and not self.is_3d():
            self.renderer.current = oid
            if not len(self.selection):
                self._show_selected(self.selection.oids)

    def _show_selected(self, oids: frozenset[int]) -> None:
        """Mark *oids* in this plot's own ink: another, on another background, may have been
        drawn since."""
        plot_ink(self, self.controls.background.value())
        self._active().show_selection(oids)
        self.labels.select(oids)

    # -- selecting ------------------------------------------------------------------------------
    def _select(self, oids: np.ndarray, modifiers) -> None:
        mods = modifiers
        if mods & Qt.KeyboardModifier.ShiftModifier:
            self.selection.add(oids.tolist(), self._origin)
        elif mods & Qt.KeyboardModifier.ControlModifier:
            current = self.selection.oids
            hit = {int(o) for o in oids}
            self.selection.set(current ^ hit, self._origin)
        else:
            self.selection.set(oids.tolist(), self._origin)
        self._show_selected(self.selection.oids)
        self.update_pinned()

    def _on_click(self, x: float, y: float, modifiers) -> None:
        sx, sy = self.view_box.viewPixelSize()
        self._select(self.renderer.hit_point(x, y, sx, sy), modifiers)

    def _on_brushed(self, oids: np.ndarray | None) -> None:
        """Parallel coordinates were brushed (None: their brushes went, as others were selected)."""
        self.controls.set_brushes(self.renderer.brush_setting())
        if oids is not None:
            self._select(oids, Qt.KeyboardModifier.NoModifier)

    def _on_reordered(self, columns: list[str]) -> None:
        picker = self.controls.axes_button
        picker.set_names([*columns, *(n for n in picker.names if n not in columns)])
        self.rebuild()

    # -- hovering -------------------------------------------------------------------------------
    def _on_mouse_moved(self, args) -> None:
        pos = args[0]
        if (
            self.renderer is None
            or not self.card_options.hovering
            or not self.view_box.sceneBoundingRect().contains(pos)
        ):
            self.card.hide()
            return
        point = self.view_box.mapSceneToView(pos)
        sx, sy = self.view_box.viewPixelSize()
        hover = self.renderer.hover(self.table, point.x(), point.y(), sx, sy)
        if hover is None:
            self.card.hide()
            return
        self.show_hover(hover)

    def _on_hover_split(self, hover: Hover | None) -> None:
        if hover is None or not self.card_options.hovering:
            self.card.hide()
            return
        self.show_hover(hover)

    def _on_hover_3d(self, pos: QPoint) -> None:
        i = self.scene3d.hit_index(pos) if self.card_options.hovering else None
        if i is None:
            self.card.hide()
            return
        content = self.card_content(int(self.scene3d.oids[i]))
        if content.empty():
            self.card.hide()
            return
        self.card.show_at(self.view3d.mapToGlobal(pos), content)

    def show_hover(self, hover: Hover) -> None:
        if hover.oid is None:  # a group of rows (a histogram bar, a box)
            content = CardContent(hover.title, list(hover.lines))
            if hover.smiles and self.card_options.structure:
                size = SIZES[self.card_options.size][1]
                dark = self.palette().base().color().lightness() < 128
                ratio = self.devicePixelRatioF()
                content.image = core_image(hover.smiles, size.width(), size.height(), ratio, dark)
        else:
            content = self.card_content(hover.oid)
        if content.empty():
            self.card.hide()
            return
        self.card.show_at(QCursor.pos(), content)

    # -- point cards ----------------------------------------------------------------------------
    def set_card_options(self, options: CardOptions) -> None:
        """When cards show and what they hold; redraws the pinned cards."""
        self.card_options = options
        self.card_controls.show(options)
        if not options.hovering:
            self.card.hide()
        self.update_pinned()

    def card_content(self, oid: int, size: QSize | None | bool = True) -> CardContent:
        """The card for one row, as the card options say. *size* is the largest drawing (True:
        the options' size; None: no drawing)."""
        options = self.card_options
        table = self.table
        content = CardContent()
        if options.label:
            label = next((n for n in table.column_names if table.kind(n) == TEXT), None)
            if label:
                content.title = table.cell(label, oid)
        shown: list[str] = []
        if options.values:
            spec = self.spec()
            plotted = (
                spec.x,
                *spec.ys,
                spec.error_column,
                spec.z,
                spec.color,
                spec.size,
                spec.shape,
                spec.label_column,
            )
            shown = [n for n in plotted if n and n in table]
        for name in options.columns:
            if name in table and name not in shown and table.kind(name) != STRUCTURE:
                shown.append(name)
        content.lines = [f"{name}: {table.cell(name, oid)}" for name in dict.fromkeys(shown)]
        if size is True:
            size = SIZES[options.size][1]
        if options.structure and self._images is not None and size is not None:
            content.image = self._images(oid, size)
        return content

    def _data_to_widget(self, x: float, y: float) -> QPointF:
        if (
            self.is_3d() or self.grid() is not None
        ):  # these cards are placed at their points' screen pixels already
            return QPointF(x, y)
        scene = self.view_box.mapViewToScene(QPointF(x, y))
        return QPointF(self.plot_widget.mapFromScene(scene))

    def update_pinned(self) -> None:
        """Cards beside the selected points (when the options ask for them)."""
        renderer = self._active() if hasattr(self, "stack") else None
        three = renderer is not None and renderer is self.scene3d
        if (
            not hasattr(self, "pinned")
            or renderer is None
            or not self.card_options.pinning
            or not (three or isinstance(renderer, PaneGrid) or hasattr(renderer, "x"))
            or not len(self.selection)
        ):
            if hasattr(self, "pinned"):
                self.pinned.clear()
            return
        if isinstance(renderer, PaneGrid):
            self._pin(renderer.points_of(self.selection.as_array()))
            return
        mask = np.isin(renderer.oids, self.selection.as_array())
        if three:  # where the points are on screen; behind the camera: no card
            xy, front = renderer.screen_points()
            mask &= front
            xs, ys = xy[:, 0], xy[:, 1]
        else:
            xs, ys = renderer.x, renderer.y
        points = [
            (int(o), float(x), float(y))
            for o, x, y in zip(renderer.oids[mask], xs[mask], ys[mask], strict=True)
        ]
        self._pin(points)

    def _pin(self, points: list[tuple[int, float, float]]) -> None:
        first: dict[int, tuple[int, float, float]] = {}
        for point in points:  # a row has a point for each of several Y columns, and one card
            first.setdefault(point[0], point)
        points = list(first.values())
        chosen = SIZES[self.card_options.size][1]
        size = pinned_size(chosen, len(points), self.stack.size())
        self.pinned.show(points, lambda oid: self.card_content(oid, size))

    def eventFilter(self, watched, event) -> bool:
        if watched is self.plot_widget and event.type() == QEvent.Type.Resize:
            self.update_pinned()  # a smaller plot may need smaller cards
        if watched is self.view3d and event.type() == QEvent.Type.Leave:
            self.card.hide()
        return super().eventFilter(watched, event)

    def leaveEvent(self, event) -> None:
        self.card.hide()
        super().leaveEvent(event)

    # -- export and closing ---------------------------------------------------------------------
    def export_dialog(self) -> None:
        dialog = PlotExportDialog(
            self.window(),
            self._drawn_size(),
            self.export,
            name=self.title(),
            three=self.is_3d(),
        )
        dialog.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        dialog.open()

    def _drawn_size(self) -> tuple[int, int]:
        """The plot's width and height on screen."""
        if self.is_3d() and self.view3d is not None:
            return self.view3d.width(), self.view3d.height()
        source = self._figure()[0].sceneBoundingRect()
        return round(source.width()), round(source.height())

    def _figure(self) -> tuple[pg.GraphicsWidget, pg.GraphicsView]:
        """The 2D drawing, one plot or split, and the view it is in."""
        if (grid := self.grid()) is not None:
            return grid.canvas, grid
        return self.plot, self.plot_widget

    def export(self, path: Path, output: Output | None = None) -> bool:
        """Save the plot with the cards shown on it, as large as *output* says (None: as on
        screen); False when it cannot."""
        saved: list[bool] = []
        self._as_saved(lambda: saved.append(self._save(path, output or Output())))
        return bool(saved) and saved[0]

    def copy(self) -> None:
        """Put the plot on the clipboard as a picture, with the cards shown on it."""
        width, height = (COPY_SCALE * side for side in self._drawn_size())

        def put() -> None:
            image = self._picture(Output(width, height))
            if not image.isNull():
                QGuiApplication.clipboard().setImage(image)

        self._as_saved(put)

    def _as_saved(self, draw: Callable[[], None]) -> None:
        """*draw* the figure on its own background, or on white in every theme when it has none."""
        if self.controls.background.value() is not None:
            draw()
        else:
            saved_on_paper(self, self.rebuild, draw)

    def _picture(self, output: Output) -> QImage:
        cards = self.shown_cards()
        if self.is_3d() and self.view3d is not None:
            return self.view3d.picture(output.width, output.height, output.transparent, cards)
        self._place_labels()
        return picture(*self._figure(), cards, output)

    def _save(self, path: Path, output: Output) -> bool:
        if self.is_3d() and self.view3d is not None:
            image = self._picture(output)
            path = path if path.suffix.lower() in PICTURES else path.with_suffix(".png")
            return not image.isNull() and save_image(image, str(path), output.dpi)
        cards = self.shown_cards()
        self._place_labels()
        return export_plot(*self._figure(), path, cards, output)

    def _place_labels(self) -> None:
        """Place the points' labels now: they wait for a moment of quiet otherwise."""
        grid = self.grid()
        panes = grid.panes if grid is not None else ()
        for labels in [pane.labels for pane in panes] or [self.labels]:
            labels.place()

    def shown_cards(self) -> list[tuple[QWidget, QPoint]]:
        """The pinned cards (with their leader lines) and the hover card, if shown, with
        their top-left corners in the plot's pixels, bottom to top."""
        cards = [(w, w.pos()) for w in self.pinned.shown()]  # the plot fills the stack
        if self.card.isVisible():
            cards.append((self.card, self.stack.mapFromGlobal(self.card.pos())))
        return cards

    def close_panel(self) -> None:
        self.controls.close_dialogs()
        for finder in self.finders.values():
            finder.close()
        self._unsubscribe_table()
        self._unsubscribe_selection()
        if self._unwatch_current is not None:
            self._unwatch_current()
        self._rebuild_timer.stop()
        self.card.hide()
        self.pinned.clear()
        self.options.hide()
