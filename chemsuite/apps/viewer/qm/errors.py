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

"""What this package raises, in a module of its own so that every other one can import it.

One exception, as :class:`~chemsuite.apps.viewer.dock.gnina.GninaError` is one: xtb could not be
run, or would not run this molecule, or ran and would not say an energy. Its message is written
to be shown to a chemist, so it names the molecule's problem where there is one and says what
xtb reported where there is not.
"""

from __future__ import annotations


class QmError(Exception):
    """xtb could not be run, or would not run this molecule."""


class NotInstalled(QmError):
    """No xtb is configured or downloaded, so nothing can be run yet.

    Its own class because it is the one failure with an answer the chemist can act on — fetch it,
    or set its path in Settings ▸ External — and the caller offers that rather than only saying
    what went wrong.
    """
