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

from .common_solver_tests import CompareWithEnumeration, SmallProblems

try:
    from pycombina import CombinaMILP
except ImportError:
    CombinaMILP = None


class MILPSolver:
    # Gurobi accepts binary variables that deviate from 0 and 1 by up to 1e-5
    places = 4

    def create_solver(self, binapprox):
        return CombinaMILP(binapprox)

    def solve(self, combina):
        combina.solve(gurobi_opts={"OutputFlag": 0, "Threads": 1, "MIPGap": 0})


@unittest.skipIf(CombinaMILP is None, "CombinaMILP not available")
class CompareWithEnumerationTest(MILPSolver, CompareWithEnumeration, unittest.TestCase):
    def compare_norm(self, cia_norm):
        for names in [[], ["n_max_switches", "min_up_times", "b_valid"]]:
            for uniform_grid in [True, False]:
                self.compare(names, uniform_grid=uniform_grid, cia_norm=cia_norm)

    def test_column_sum_norm(self):
        self.compare_norm("column_sum_norm")

    def test_row_sum_norm(self):
        self.compare_norm("row_sum_norm")


@unittest.skipIf(CombinaMILP is None, "CombinaMILP not available")
class SmallProblemsTest(MILPSolver, SmallProblems, unittest.TestCase):
    def test_eta_for_all_norms(self):
        b_rel = np.repeat([[0.2], [0.3], [0.5]], 4, axis=1)
        binapprox = BinApprox(np.arange(5.0), b_rel)

        # Control 2 is always active, so that the deviations increase by b_rel or
        # by 1 - b_rel in every interval, up to 0.8, 1.2 and 2.0
        binapprox.set_n_max_switches([0, 0, 0])
        binapprox.set_b_bin_pre([0, 0, 1])

        for cia_norm, eta in [
            ("max_norm", 2.0),
            ("column_sum_norm", 0.8 + 1.2 + 2.0),
            ("row_sum_norm", 0.5 + 1.0 + 1.5 + 2.0),
        ]:
            binapprox.set_cia_norm(cia_norm)

            with self.subTest(cia_norm=cia_norm):
                self.assert_eta(binapprox, eta)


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

    def test_all_gurobi_statuses_are_known(self):
        from gurobipy import GRB

        # Only possible for nonlinear problems
        not_possible = {"LOCALLY_OPTIMAL", "LOCALLY_INFEASIBLE"}

        for name in set(filter(str.isupper, dir(GRB.Status))) - not_possible:
            with self.subTest(name=name):
                self.assertIn(getattr(GRB.Status, name), CombinaMILP._solver_status)

    def test_time_limit_reached_before_first_solution(self):
        self.assert_no_solution("Maximum CPU time exceeded", TimeLimit=0)

    def test_options_of_previous_call_are_not_kept(self):
        self.assert_no_solution("Maximum CPU time exceeded", TimeLimit=0)
        self.solve()

        self.assertAlmostEqual(self.binapprox.eta, 0.5)
