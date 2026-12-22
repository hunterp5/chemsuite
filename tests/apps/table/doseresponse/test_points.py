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
"""Points: the text codec, long and wide input, headers, and fitting a set."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest

from chemsuite.apps.table.doseresponse.batch import CHUNK, Settings, fit_curve, fit_set
from chemsuite.apps.table.doseresponse.model import predict
from chemsuite.apps.table.doseresponse.points import (
    Points,
    decode,
    encode,
    from_wide,
    group_long,
    header_concentration,
)
from chemsuite.core.jobs import Cancelled, CancelToken


def test_points_round_trip_and_left_out_marks() -> None:
    points = Points.of([0.01, 0.1, 1.0], [5.25, 48, 97.123456789], [False, True, False])
    text = encode(points)
    assert text == "0.01: 5.25; 0.1: 48 ×; 1: 97.1235"
    back = decode(text)
    assert back.excluded.tolist() == [False, True, False]
    assert back.conc.tolist() == [0.01, 0.1, 1.0]


def test_hand_edits_are_read() -> None:
    back = decode(" 0.01 :5 ;0.1: 1,048 x;; 1:97 X ")
    assert back.resp.tolist() == [5.0, 1048.0, 97.0]
    assert back.excluded.tolist() == [False, True, True]
    for bad in ("0.01 5", "0: 5", "-1: 5", "a: b"):
        with pytest.raises(ValueError, match="point|positive"):
            decode(bad)


def test_toggle_and_used_points() -> None:
    points = Points.of([1.0, 10.0, 100.0], [1, 2, 3]).toggled(1)
    x, y = points.used()
    assert x.tolist() == [0.0, 2.0] and y.tolist() == [1, 3]
    assert not points.toggled(1).excluded.any()


def test_long_and_wide_give_the_same_points() -> None:
    concs = [0.1, 1.0, 10.0]
    wide = from_wide(["A", "B", "A"], np.array([[1, 2, 3], [4, 5, 6], [7, 8, np.nan]]), concs)
    long = group_long(
        ["A", "A", "A", "B", "B", "B", "A", "A", "A"],
        np.array(concs * 3),
        np.array([1, 2, 3, 4, 5, 6, 7, 8, np.nan]),
    )
    assert wide.ids == long.ids == ["A", "B"]
    assert wide.skipped == long.skipped == 1
    for a, b in zip(wide.points, long.points, strict=True):
        assert a.conc.tolist() == b.conc.tolist() and a.resp.tolist() == b.resp.tolist()


def test_long_rows_without_an_id_or_a_positive_concentration_are_skipped() -> None:
    grouped = group_long(["A", "", "A", "A"], np.array([1, 1, 0, -1.0]), np.ones(4))
    assert grouped.ids == ["A"] and grouped.skipped == 3


def test_wide_headers_name_their_concentration() -> None:
    assert header_concentration("% inh 10 uM", "µM") == pytest.approx(10.0)
    assert header_concentration("Inhibition @ 300 nM", "µM") == pytest.approx(0.3)
    assert header_concentration("IC 0.3µM (rep 2)", "nM") == pytest.approx(300.0)
    assert header_concentration("% inhibition", "µM") is None
    with pytest.raises(ValueError):
        header_concentration("1 uM", "mg/mL")


LOGS = 2.0 - 0.5 * np.arange(10)[::-1]


def compound(log_ic50: float) -> Points:
    return Points.of(10.0**LOGS, predict(LOGS, 0, 100, log_ic50, 1.0))


def test_a_compound_fixed_parameter_overrides_the_set() -> None:
    settings = Settings(fixed={"top": 100.0})
    assert fit_curve(compound(0.0), settings).fit.top == 100.0
    assert fit_curve(compound(0.0), settings, {"top": 90.0}).fit.top == 90.0


def test_a_set_fits_in_order_on_a_pool_and_cancels() -> None:
    points = [compound(-2 + 3 * i / (CHUNK + 9)) for i in range(CHUNK + 10)]
    with ThreadPoolExecutor(2) as pool:
        seen = []
        curves = fit_set(points, Settings(), executor=pool, progress=lambda d, t: seen.append(d))
    logs = [c.fit.log_ic50 for c in curves]
    assert logs == pytest.approx([-2 + 3 * i / (CHUNK + 9) for i in range(CHUNK + 10)], abs=1e-4)
    assert seen[-1] == len(points)
    token = CancelToken()
    token.cancel()
    with pytest.raises(Cancelled):
        fit_set(points[:3], Settings(), cancel=token)


def test_inactive_curves_are_not_drawn() -> None:
    flat = Points.of(10.0**LOGS, np.full(len(LOGS), 2.0) + np.arange(len(LOGS)) * 0.1)
    assert not fit_curve(flat, Settings()).drawn
    assert fit_curve(compound(0.0), Settings()).drawn
