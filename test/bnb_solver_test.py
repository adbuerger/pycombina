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

import signal
import threading
import time
import unittest

import numpy as np

from pycombina import BinApprox, CombinaBnB

from .common_solver_tests import CompareWithEnumeration, SmallProblems


class BnBSolver:
    places = 7

    def create_solver(self, binapprox):
        return CombinaBnB(binapprox)

    def solve(self, combina):
        combina.solve(verbosity=0)


class CompareWithEnumerationTest(BnBSolver, CompareWithEnumeration, unittest.TestCase):
    pass


class SmallProblemsTest(BnBSolver, SmallProblems, unittest.TestCase):
    pass


class NoSolutionTest(unittest.TestCase):
    def setUp(self):
        self.binapprox = BinApprox(np.arange(7.0), np.full((2, 6), 0.5))

    def assert_no_solution(self, status, **options):
        combina = CombinaBnB(self.binapprox)

        with self.assertRaisesRegex(RuntimeError, status):
            combina.solve(verbosity=0, **options)

        self.assertEqual(combina.status, status)

        self.assertFalse(hasattr(self.binapprox, "b_bin"))
        self.assertFalse(hasattr(self.binapprox, "eta"))

    def test_max_iter_reached_before_first_solution(self):
        self.assert_no_solution("Maximum number of iterations exceeded", max_iter=1)

    def test_max_cpu_time_reached_before_first_solution(self):
        self.assert_no_solution("Maximum CPU time exceeded", max_cpu_time=0.0)

    def test_max_iter_reached_after_first_solution(self):
        combina = CombinaBnB(self.binapprox)
        combina.solve(verbosity=0, max_iter=10)

        self.assertEqual(combina.status, "Maximum number of iterations exceeded")
        np.testing.assert_array_equal(self.binapprox.b_bin.sum(axis=0), np.ones(6))


class SolverOptionsTest(unittest.TestCase):
    def setUp(self):
        self.binapprox = BinApprox(np.arange(7.0), np.full((2, 6), 0.5))

    def test_unknown_option(self):
        with self.assertRaisesRegex(TypeError, "max_itr"):
            CombinaBnB(self.binapprox).solve(verbosity=0, max_itr=10)

    def test_strategies(self):
        for strategy in ["bfs", "btd", "dfs", "dbt"]:
            CombinaBnB(self.binapprox).solve(verbosity=0, strategy=strategy)

            with self.subTest(strategy=strategy):
                self.assertAlmostEqual(self.binapprox.eta, 0.5)

    def test_unknown_strategy(self):
        with self.assertRaisesRegex(ValueError, "xyz"):
            CombinaBnB(self.binapprox).solve(verbosity=0, strategy="xyz")

    def test_max_iter_in_scientific_notation(self):
        CombinaBnB(self.binapprox).solve(verbosity=0, max_iter=1e6)

        self.assertAlmostEqual(self.binapprox.eta, 0.5)

    def test_unsupported_norm(self):
        combina = CombinaBnB(self.binapprox)

        for cia_norm in ["column_sum_norm", "row_sum_norm"]:
            self.binapprox.set_cia_norm(cia_norm)

            with self.subTest(cia_norm=cia_norm):
                with self.assertRaisesRegex(NotImplementedError, cia_norm):
                    CombinaBnB(self.binapprox)

                with self.assertRaisesRegex(NotImplementedError, cia_norm):
                    combina.solve(verbosity=0)

        self.binapprox.set_cia_norm("max_norm")
        combina.solve(verbosity=0)


class UserInterruptTest(unittest.TestCase):
    n_t = 200

    def setUp(self):
        b_rel = np.random.default_rng(0).random((3, self.n_t))
        b_rel /= b_rel.sum(axis=0)

        self.binapprox = BinApprox(np.arange(self.n_t + 1.0), b_rel)

        # SIGINT is ignored if the tests run in the background of a shell script
        handler = signal.signal(signal.SIGINT, self.handle_interrupt)
        self.addCleanup(signal.signal, signal.SIGINT, handler)
        self.is_solving = False

    def handle_interrupt(self, signum, frame):
        # On slow machines, the signal might arrive after the solver has finished
        if self.is_solving:
            raise KeyboardInterrupt

    def solve_and_interrupt(self, delay=0.3, max_cpu_time=5.0):
        combina = CombinaBnB(self.binapprox)
        timer = threading.Timer(delay, signal.raise_signal, [signal.SIGINT])
        timer.start()
        start = time.monotonic()
        self.is_solving = True

        try:
            combina.solve(verbosity=0, max_iter=10**9, max_cpu_time=max_cpu_time)
        finally:
            self.is_solving = False
            runtime = time.monotonic() - start
            timer.join()
            self.assertLess(runtime, 3.0)

        return combina.status

    def test_best_solution_is_returned(self):
        self.binapprox.set_n_max_switches([40, 40, 40])
        self.assertEqual(self.solve_and_interrupt(), "User interrupt")

        np.testing.assert_array_equal(
            self.binapprox.b_bin.sum(axis=0), np.ones(self.n_t)
        )

    def test_interrupt_shortly_before_the_end(self):
        self.binapprox.set_n_max_switches([40, 40, 40])

        # The signal must arrive in time at least once
        statuses = [
            self.solve_and_interrupt(delay=0.03, max_cpu_time=0.09) for _ in range(10)
        ]
        self.assertIn("User interrupt", statuses)

        np.testing.assert_array_equal(
            self.binapprox.b_bin.sum(axis=0), np.ones(self.n_t)
        )

    def test_no_solution_found(self):
        # Only the last interval is infeasible, which takes very long to detect
        self.binapprox.set_valid_controls_for_interval(
            (self.n_t - 1.0, self.n_t), [0, 0, 0]
        )

        with self.assertRaisesRegex(RuntimeError, "User interrupt"):
            self.solve_and_interrupt()

        self.assertFalse(hasattr(self.binapprox, "b_bin"))


class SolveAgainTest(unittest.TestCase):
    def setUp(self):
        b_rel = np.random.default_rng(0).random((3, 12))
        b_rel /= b_rel.sum(axis=0)

        self.binapprox = BinApprox(np.arange(13.0), b_rel)
        self.binapprox.set_n_max_switches([3, 3, 3])
        CombinaBnB(self.binapprox).solve(verbosity=0)

        self.b_bin = self.binapprox.b_bin
        self.eta = self.binapprox.eta
        self.combina = CombinaBnB(self.binapprox)

    def solve_again(self, **options):
        self.combina.solve(verbosity=0, **options)

        self.assertEqual(self.combina.status, "Optimal solution found")
        np.testing.assert_array_equal(self.binapprox.b_bin, self.b_bin)
        self.assertAlmostEqual(self.binapprox.eta, self.eta)

    def test_after_max_iter_reached(self):
        self.combina.solve(verbosity=0, max_iter=15)
        self.assertGreater(self.binapprox.eta, self.eta)

        self.solve_again(max_iter=1000000)

    def test_options_of_previous_call_are_not_kept(self):
        self.combina.solve(verbosity=0, max_iter=15)
        self.solve_again()

    def test_after_no_solution_found(self):
        with self.assertRaises(RuntimeError):
            self.combina.solve(verbosity=0, max_iter=1)

        self.solve_again()
