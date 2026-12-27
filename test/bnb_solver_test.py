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

from pycombina import BinApprox, CombinaBnB


class PreviouslyActiveControlTest(unittest.TestCase):
    def solve(self, b_bin_pre):

        b_rel = np.array([[0.0, 1.0, 1.0, 1.0], [1.0, 0.0, 0.0, 0.0]])

        binapprox = BinApprox(np.arange(5.0), b_rel)
        binapprox.set_min_down_times([2.0, 0.0])
        binapprox.set_b_bin_pre(b_bin_pre)
        CombinaBnB(binapprox).solve(verbosity=0)

        return binapprox

    def test_previously_active_control_must_stay_inactive(self):
        # Control 0 can only be deactivated for at least two intervals
        self.assertAlmostEqual(self.solve([1, 0]).eta, 1.0)

    def test_previously_inactive_control(self):
        binapprox = self.solve([0, 1])

        np.testing.assert_array_equal(binapprox.b_bin[0], [0, 1, 1, 1])
        self.assertAlmostEqual(binapprox.eta, 0.0)

    def test_no_previously_active_control(self):
        self.assertAlmostEqual(self.solve([0, 0]).eta, 0.0)
