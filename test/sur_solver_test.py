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
import warnings

import numpy as np

from pycombina import BinApprox, CombinaSUR

from .common_solver_tests import approximation_error, best_error_by_enumeration


class SumUpRoundingTest(unittest.TestCase):
    def solve(self, t, b_rel_0):
        b_rel_0 = np.array(b_rel_0)

        binapprox = BinApprox(t, np.array([b_rel_0, 1.0 - b_rel_0]))
        CombinaSUR(binapprox).solve()

        return binapprox

    def test_uniform_grid(self):
        binapprox = self.solve(np.arange(6.0), [0.6] * 5)

        np.testing.assert_array_equal(binapprox.b_bin[0], [1, 0, 1, 0, 1])
        self.assertAlmostEqual(binapprox.eta, 0.4)

    def test_solution_is_not_always_optimal(self):
        # The optimal solution is [0, 1] with eta = 0.6
        binapprox = self.solve([0.0, 1.0, 3.0], [0.6, 0.6])

        np.testing.assert_array_equal(binapprox.b_bin[0], [1, 0])
        self.assertAlmostEqual(binapprox.eta, 0.8)

    def test_random_problems(self):
        rng = np.random.default_rng(0)

        for k in range(300):
            n_c = rng.integers(2, 4)
            dt = np.ones(6) if k % 2 == 0 else rng.choice([0.5, 1.0, 2.0], 6)
            b_rel = rng.random((n_c, 6))
            b_rel /= b_rel.sum(axis=0)

            t = np.append(0.0, np.cumsum(dt))
            binapprox = BinApprox(t, b_rel, binary_threshold=0.0)

            for cia_norm in ["max_norm", "column_sum_norm", "row_sum_norm"]:
                binapprox.set_cia_norm(cia_norm)
                CombinaSUR(binapprox).solve()

                error = approximation_error(dt, b_rel, binapprox.b_bin, cia_norm)
                best_error = best_error_by_enumeration(dt, b_rel, cia_norm)

                with self.subTest(problem=k, cia_norm=cia_norm):
                    self.assertTrue(np.all(binapprox.b_bin.sum(axis=0) == 1))
                    self.assertAlmostEqual(binapprox.eta, error)
                    self.assertGreaterEqual(binapprox.eta, best_error - 1e-9)

                    # Upper bound for Sum-Up-Rounding with two controls
                    if n_c == 2 and cia_norm == "max_norm":
                        self.assertLessEqual(binapprox.eta, 0.5 * dt.max() + 1e-9)


class SolveTest(unittest.TestCase):
    def setUp(self):
        b_rel = np.repeat([[0.2], [0.3], [0.5]], 4, axis=1)

        self.binapprox = BinApprox(np.arange(5.0), b_rel)
        self.combina = CombinaSUR(self.binapprox)

    def test_status(self):
        self.assertEqual(self.combina.status, "Initialized")
        self.combina.solve()
        self.assertEqual(self.combina.status, "Solution found")

    def test_unknown_option(self):
        with self.assertRaisesRegex(TypeError, "max_iter"):
            self.combina.solve(max_iter=10)

    def test_norm_changed_after_first_call(self):
        self.combina.solve()

        # Controls 2, 1, 0 and 2 are activated one after the other
        np.testing.assert_array_equal(self.binapprox.b_bin.argmax(axis=0), [2, 1, 0, 2])
        self.assertAlmostEqual(self.binapprox.eta, 0.5)

        for cia_norm, eta in [("column_sum_norm", 1.0), ("row_sum_norm", 1.2)]:
            self.binapprox.set_cia_norm(cia_norm)
            self.combina.solve()

            with self.subTest(cia_norm=cia_norm):
                self.assertAlmostEqual(self.binapprox.eta, eta)


class IgnoredConstraintsTest(unittest.TestCase):
    def setUp(self):
        self.binapprox = BinApprox(np.arange(5.0), np.full((2, 4), 0.5))
        self.combina = CombinaSUR(self.binapprox)

    def assert_no_warning(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            self.combina.solve()

    def test_no_constraints(self):
        self.assert_no_warning()

    def test_constraints_without_effect(self):
        self.binapprox.set_n_max_switches([4, 4])
        self.binapprox.set_min_up_times([0, 0])
        self.binapprox.set_min_down_times([0, 0])
        self.binapprox.set_max_up_times([4, 4])
        self.binapprox.set_total_max_up_times([4, 4])
        self.binapprox.set_valid_controls_for_interval((0.0, 4.0), [1, 1])
        self.binapprox.set_valid_control_transitions(0, [1, 1])
        self.binapprox.set_b_bin_pre([1, 0])

        self.assert_no_warning()

    def test_ignored_constraints(self):
        for name, args in [
            ("n_max_switches", ([1, 4],)),
            ("min_up_times", ([2, 0],)),
            ("min_down_times", ([2, 0],)),
            ("max_up_times", ([2, 4],)),
            ("total_max_up_times", ([2, 4],)),
            ("valid_controls_for_interval", ((0.0, 1.0), [0, 1])),
            ("valid_control_transitions", (0, [1, 0])),
        ]:
            self.setUp()
            getattr(self.binapprox, "set_" + name)(*args)

            with self.subTest(name=name):
                with self.assertWarnsRegex(UserWarning, f": {name}$") as context:
                    self.combina.solve()

                # The warning refers to the call of solve()
                self.assertEqual(context.filename, __file__)

    def test_several_ignored_constraints(self):
        self.binapprox.set_n_max_switches([1, 1])
        self.binapprox.set_min_up_times([2, 2])

        with self.assertWarnsRegex(UserWarning, "n_max_switches, min_up_times"):
            self.combina.solve()
