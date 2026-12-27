#
# This file is part of pycombina.
#
# Copyright 2017-2018 Adrian Bürger, Clemens Zeile, Sebastian Sager, Moritz Diehl
#
# pycombina is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# pycombina is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with pycombina. If not, see <http://www.gnu.org/licenses/>.

import unittest

import numpy as np

from pycombina import BinApprox

try:
    from pycombina import CombinaMILP
except ImportError:
    CombinaMILP = None


@unittest.skipIf(CombinaMILP is None, "CombinaMILP not available")
class ValidControlTransitionsTest(unittest.TestCase):
    def solve(self, b_i, b_valid_upcoming):
        b_rel = np.array([[1.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 1.0]])

        binapprox = BinApprox(np.arange(5.0), b_rel)
        binapprox.set_valid_control_transitions(b_i, b_valid_upcoming)
        CombinaMILP(binapprox).solve(gurobi_opts={"OutputFlag": 0})

        return binapprox

    def test_transition_in_other_direction_is_allowed(self):
        # The solution switches from control 0 to control 1, but never back
        binapprox = self.solve(1, [0, 1])

        np.testing.assert_array_equal(binapprox.b_bin, [[1, 1, 0, 0], [0, 0, 1, 1]])
        self.assertAlmostEqual(binapprox.eta, 0.0)

    def test_transition_is_forbidden(self):
        binapprox = self.solve(0, [1, 0])
        schedule = binapprox.b_bin.argmax(axis=0)

        self.assertFalse(np.any((schedule[:-1] == 0) & (schedule[1:] == 1)))
        self.assertAlmostEqual(binapprox.eta, 1.0)
