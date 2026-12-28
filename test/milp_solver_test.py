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


@unittest.skipIf(CombinaMILP is None, "CombinaMILP not available")
class PreviouslyActiveControlTest(unittest.TestCase):
    def solve(self, b_rel_0, b_bin_pre, **constraints):
        b_rel_0 = np.array(b_rel_0)

        binapprox = BinApprox(
            np.arange(b_rel_0.size + 1.0), np.array([b_rel_0, 1.0 - b_rel_0])
        )
        binapprox.set_b_bin_pre(b_bin_pre)

        for name, value in constraints.items():
            getattr(binapprox, "set_" + name)(value)

        CombinaMILP(binapprox).solve(gurobi_opts={"OutputFlag": 0})

        return binapprox

    def test_min_up_time_is_already_fulfilled(self):
        binapprox = self.solve([1, 0, 0, 0, 0], [1, 0], min_up_times=[3, 0])

        np.testing.assert_array_equal(binapprox.b_bin[0], [1, 0, 0, 0, 0])

    def test_min_up_time_of_newly_activated_control(self):
        for b_bin_pre in [[0, 1], [0, 0]]:
            binapprox = self.solve([1, 0, 0, 0, 0], b_bin_pre, min_up_times=[3, 0])

            with self.subTest(b_bin_pre=b_bin_pre):
                self.assertAlmostEqual(binapprox.eta, 1.0)

    def test_min_down_time_starts_at_first_time_point(self):
        binapprox = self.solve([0, 1, 1, 1], [1, 0], min_down_times=[2, 0])

        self.assertAlmostEqual(binapprox.eta, 1.0)

    def test_min_down_time_of_previously_inactive_control(self):
        for b_bin_pre in [[0, 1], [0, 0]]:
            binapprox = self.solve([0, 1, 1, 1], b_bin_pre, min_down_times=[2, 0])

            with self.subTest(b_bin_pre=b_bin_pre):
                self.assertAlmostEqual(binapprox.eta, 0.0)

    def test_transition_into_first_interval(self):
        binapprox = BinApprox(np.arange(4.0), np.array([[0.1] * 3, [0.9] * 3]))
        binapprox.set_valid_control_transitions(0, [1, 0])

        for b_bin_pre, b_bin_0 in [([1, 0], [1, 1, 1]), ([0, 1], [0, 0, 0])]:
            binapprox.set_b_bin_pre(b_bin_pre)
            CombinaMILP(binapprox).solve(gurobi_opts={"OutputFlag": 0})

            with self.subTest(b_bin_pre=b_bin_pre):
                np.testing.assert_array_equal(binapprox.b_bin[0], b_bin_0)


@unittest.skipIf(CombinaMILP is None, "CombinaMILP not available")
class MaxUpTimesTest(unittest.TestCase):
    def solve(self, t, b_rel_0, **constraints):
        b_rel_0 = np.array(b_rel_0)
        binapprox = BinApprox(t, np.array([b_rel_0, 1.0 - b_rel_0]))

        for name, value in constraints.items():
            getattr(binapprox, "set_" + name)(value)

        CombinaMILP(binapprox).solve(gurobi_opts={"OutputFlag": 0})

        return binapprox

    def test_max_up_time_starts_again_with_each_activation(self):
        b_rel_0 = [1, 1, 0, 1, 1, 0]

        for b_bin_pre in [[0, 0], [1, 0]]:
            binapprox = self.solve(
                np.arange(7.0), b_rel_0, max_up_times=[2, 1], b_bin_pre=b_bin_pre
            )

            with self.subTest(b_bin_pre=b_bin_pre):
                np.testing.assert_array_equal(binapprox.b_bin[0], b_rel_0)

    def test_max_up_time_on_non_uniform_grid(self):
        t = [0.0, 1.0, 2.0, 5.0, 6.0]
        binapprox = self.solve(t, [1, 1, 1, 1], max_up_times=[3, 6])

        # The third interval already takes the maximum up time
        np.testing.assert_array_equal(binapprox.b_bin[0], [1, 0, 1, 0])
        self.assertAlmostEqual(binapprox.eta, 2.0)

    def test_total_max_up_time(self):
        t = np.arange(6.0)
        binapprox = self.solve(t, [1, 1, 0, 1, 1], total_max_up_times=[3, 5])

        self.assertEqual(binapprox.b_bin[0].sum(), 3)
        self.assertAlmostEqual(binapprox.eta, 1.0)


@unittest.skipIf(CombinaMILP is None, "CombinaMILP not available")
class SolveTest(unittest.TestCase):
    def setUp(self):
        self.binapprox = BinApprox(np.arange(7.0), np.full((2, 6), 0.5))
        self.combina = CombinaMILP(self.binapprox)

    def solve(self, **gurobi_opts):
        self.combina.solve(gurobi_opts={"OutputFlag": 0, **gurobi_opts})

    def assert_no_solution(self, status, **gurobi_opts):
        with self.assertRaisesRegex(RuntimeError, status):
            self.solve(**gurobi_opts)

        self.assertEqual(self.combina.status, status)
        self.assertFalse(hasattr(self.binapprox, "b_bin"))
        self.assertFalse(hasattr(self.binapprox, "eta"))

    def test_status(self):
        self.assertEqual(self.combina.status, "Initialized")
        self.solve()
        self.assertEqual(self.combina.status, "Optimal solution found")

    def test_all_gurobi_statuses_are_known(self):
        from gurobipy import GRB

        # Only possible for nonlinear problems
        not_possible = {"LOCALLY_OPTIMAL", "LOCALLY_INFEASIBLE"}

        for name in set(filter(str.isupper, dir(GRB.Status))) - not_possible:
            with self.subTest(name=name):
                self.assertIn(getattr(GRB.Status, name), CombinaMILP._solver_status)

    def test_infeasible(self):
        self.binapprox.set_valid_controls_for_interval((2.0, 3.0), [0, 0])
        self.assert_no_solution("Infeasible")

    def test_time_limit_reached_before_first_solution(self):
        self.assert_no_solution("Maximum CPU time exceeded", TimeLimit=0)

    def test_options_of_previous_call_are_not_kept(self):
        self.assert_no_solution("Maximum CPU time exceeded", TimeLimit=0)
        self.solve()

        self.assertAlmostEqual(self.binapprox.eta, 0.5)

    def test_constraints_changed_after_first_call(self):
        self.solve()
        self.binapprox.set_n_max_switches([0, 0])
        self.solve()

        self.assertAlmostEqual(self.binapprox.eta, 3.0)
