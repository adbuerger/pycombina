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
    pass


@unittest.skipIf(CombinaMILP is None, "CombinaMILP not available")
class SmallProblemsTest(MILPSolver, SmallProblems, unittest.TestCase):
    pass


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
