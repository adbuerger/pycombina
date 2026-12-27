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

import itertools
import signal
import threading
import time
import unittest

import numpy as np

from pycombina import BinApprox, CombinaBnB


def approximation_error(dt, b_rel, b_bin):
    return np.abs(np.cumsum((b_rel - b_bin) * dt, axis=-1)).max(axis=(-2, -1))


def active_periods(schedule):
    switches = np.flatnonzero(np.diff(schedule)) + 1
    limits = [0, *switches, len(schedule)]

    return [(schedule[i], i, j) for i, j in zip(limits[:-1], limits[1:])]


def is_feasible(
    schedule,
    dt,
    n_max_switches=None,
    min_up_times=None,
    min_down_times=None,
    max_up_times=None,
    total_max_up_times=None,
    b_valid=None,
    b_adjacencies=None,
    b_bin_pre=None,
):
    n_t = len(schedule)

    if b_valid is not None and not np.all(b_valid[schedule, np.arange(n_t)]):
        return False

    if total_max_up_times is not None:
        for c, total_max_up_time in enumerate(total_max_up_times):
            if dt[schedule == c].sum() > total_max_up_time + 1e-9:
                return False

    periods = active_periods(schedule)
    c_pre = None if b_bin_pre is None else int(np.argmax(b_bin_pre))

    if c_pre is not None and schedule[0] != c_pre:
        # The previously active control is deactivated at the first time point
        periods.insert(0, (c_pre, 0, 0))

    for p, (c, i, j) in enumerate(periods):
        # Controls active before the horizon have already fulfilled their minimum up time
        continued = i == 0 and c == c_pre

        if (
            (min_up_times is not None and j < n_t)
            and not continued
            and (dt[i:j].sum() < min_up_times[c] - 1e-9)
        ):
            return False

        # Only the active time within the horizon counts
        if max_up_times is not None and dt[i:j].sum() > max_up_times[c] + 1e-9:
            return False

        if min_down_times is not None:
            next_start = next((k for d, k, _ in periods[p + 1 :] if d == c), None)
            if (
                next_start is not None
                and dt[j:next_start].sum() < min_down_times[c] - 1e-9
            ):
                return False

    if c_pre is not None:
        schedule = np.append(c_pre, schedule)

    if (b_adjacencies is not None) and (
        not np.all(b_adjacencies[schedule[1:], schedule[:-1]])
    ):
        return False

    if n_max_switches is not None:
        # Every change is a switch for the deactivated and the activated control
        for c, n_max in enumerate(n_max_switches):
            active = np.asarray(schedule) == c
            if np.count_nonzero(active[1:] != active[:-1]) > n_max:
                return False

    return True


def best_error_by_enumeration(dt, b_rel, **constraints):
    n_c, n_t = b_rel.shape

    # Dimensions of b_bin: schedule, control, time interval
    schedules = np.array(list(itertools.product(range(n_c), repeat=n_t)))
    b_bin = np.eye(n_c)[schedules].transpose(0, 2, 1)
    errors = approximation_error(dt, b_rel, b_bin)

    for k in np.argsort(errors):
        if is_feasible(schedules[k], dt, **constraints):
            return errors[k]

    return np.inf


class CompareWithEnumerationTest(unittest.TestCase):
    n_problems = 300
    n_t = 6

    def compare(self, constraint_names, uniform_grid):
        rng = np.random.default_rng(0)

        for k in range(self.n_problems):
            n_c = rng.integers(2, 4)
            dt = (
                np.ones(self.n_t)
                if uniform_grid
                else rng.choice([0.5, 1.0, 2.0], self.n_t)
            )
            b_rel = rng.random((n_c, self.n_t))

            if k % 3 == 0:
                b_rel[rng.integers(n_c)] = 0.0

            b_rel /= b_rel.sum(axis=0)

            constraints = {
                "n_max_switches": rng.integers(0, 5, n_c),
                "min_up_times": rng.integers(1, 4, n_c).astype(float),
                "min_down_times": rng.integers(1, 4, n_c).astype(float),
                "max_up_times": rng.integers(2, 5, n_c).astype(float),
                "total_max_up_times": rng.integers(2, 6, n_c).astype(float),
                "b_valid": rng.random((n_c, self.n_t)) < 0.7,
                "b_adjacencies": rng.random((n_c, n_c)) < 0.7,
            }
            constraints = {name: constraints[name] for name in constraint_names}

            if k % 2 == 1:
                constraints["b_bin_pre"] = np.eye(n_c, dtype=int)[rng.integers(n_c)]

            # Do not clamp small values, so that b_rel is the same for the comparison
            binapprox = BinApprox(
                np.append(0.0, np.cumsum(dt)), b_rel.copy(), binary_threshold=0.0
            )

            for name, value in constraints.items():
                if name == "b_valid":
                    for t, t_next, valid in zip(binapprox.t, binapprox.t[1:], value.T):
                        binapprox.set_valid_controls_for_interval((t, t_next), valid)
                elif name == "b_adjacencies":
                    for c in range(n_c):
                        binapprox.set_valid_control_transitions(c, value[:, c])
                else:
                    getattr(binapprox, "set_" + name)(value)

            best_error = best_error_by_enumeration(dt, b_rel, **constraints)

            combina = CombinaBnB(binapprox)

            with self.subTest(problem=k, constraints=constraints, dt=dt):
                if np.isinf(best_error):
                    with self.assertRaises(RuntimeError):
                        combina.solve(verbosity=0)

                    self.assertEqual(combina.status, "Infeasible")
                    continue

                combina.solve(verbosity=0)

                self.assertEqual(combina.status, "Optimal solution found")
                self.assertTrue(np.all(binapprox.b_bin.sum(axis=0) == 1))

                schedule = binapprox.b_bin.argmax(axis=0)

                self.assertTrue(is_feasible(schedule, dt, **constraints), schedule)
                self.assertAlmostEqual(
                    binapprox.eta, approximation_error(dt, b_rel, binapprox.b_bin)
                )
                self.assertAlmostEqual(binapprox.eta, best_error)

    def test_no_constraints(self):
        for uniform_grid in [True, False]:
            self.compare([], uniform_grid=uniform_grid)

    def test_n_max_switches(self):
        for uniform_grid in [True, False]:
            self.compare(["n_max_switches"], uniform_grid=uniform_grid)

    def test_min_up_times(self):
        for uniform_grid in [True, False]:
            self.compare(["min_up_times"], uniform_grid=uniform_grid)

    def test_min_down_times(self):
        for uniform_grid in [True, False]:
            self.compare(["min_down_times"], uniform_grid=uniform_grid)

    def test_min_up_and_min_down_times(self):
        for uniform_grid in [True, False]:
            self.compare(["min_up_times", "min_down_times"], uniform_grid=uniform_grid)

    def test_n_max_switches_and_min_up_and_min_down_times(self):
        names = ["n_max_switches", "min_up_times", "min_down_times"]
        for uniform_grid in [True, False]:
            self.compare(names, uniform_grid=uniform_grid)

    def test_valid_controls(self):
        for uniform_grid in [True, False]:
            self.compare(["b_valid"], uniform_grid=uniform_grid)

    def test_min_up_times_and_valid_controls(self):
        for uniform_grid in [True, False]:
            self.compare(["min_up_times", "b_valid"], uniform_grid=uniform_grid)

    def test_min_down_times_and_valid_controls(self):
        for uniform_grid in [True, False]:
            self.compare(["min_down_times", "b_valid"], uniform_grid=uniform_grid)

    def test_min_up_and_min_down_times_and_valid_controls(self):
        names = ["min_up_times", "min_down_times", "b_valid"]
        for uniform_grid in [True, False]:
            self.compare(names, uniform_grid=uniform_grid)

    def test_max_up_times(self):
        names = ["max_up_times"]
        for uniform_grid in [True, False]:
            self.compare(names, uniform_grid=uniform_grid)

    def test_max_up_times_and_total_max_up_times(self):
        names = ["max_up_times", "total_max_up_times"]
        for uniform_grid in [True, False]:
            self.compare(names, uniform_grid=uniform_grid)

    def test_min_up_and_max_up_times(self):
        names = ["min_up_times", "max_up_times"]
        for uniform_grid in [True, False]:
            self.compare(names, uniform_grid=uniform_grid)

    def test_min_down_and_max_up_times(self):
        names = ["min_down_times", "max_up_times"]
        for uniform_grid in [True, False]:
            self.compare(names, uniform_grid=uniform_grid)

    def test_n_max_switches_and_max_up_times(self):
        names = ["n_max_switches", "max_up_times"]
        for uniform_grid in [True, False]:
            self.compare(names, uniform_grid=uniform_grid)

    def test_max_up_times_and_valid_controls(self):
        names = ["max_up_times", "b_valid"]
        for uniform_grid in [True, False]:
            self.compare(names, uniform_grid=uniform_grid)

    def test_max_up_times_and_valid_control_transitions(self):
        names = ["max_up_times", "b_adjacencies"]
        for uniform_grid in [True, False]:
            self.compare(names, uniform_grid=uniform_grid)

    def test_total_max_up_times(self):
        names = ["total_max_up_times"]
        for uniform_grid in [True, False]:
            self.compare(names, uniform_grid=uniform_grid)

    def test_valid_control_transitions(self):
        names = ["b_adjacencies"]
        for uniform_grid in [True, False]:
            self.compare(names, uniform_grid=uniform_grid)

    def test_min_up_times_and_valid_control_transitions(self):
        names = ["min_up_times", "b_adjacencies"]
        for uniform_grid in [True, False]:
            self.compare(names, uniform_grid=uniform_grid)

    def test_n_max_switches_and_total_max_up_times(self):
        names = ["n_max_switches", "total_max_up_times"]
        for uniform_grid in [True, False]:
            self.compare(names, uniform_grid=uniform_grid)

    def test_n_max_switches_and_valid_controls(self):
        names = ["n_max_switches", "b_valid"]
        for uniform_grid in [True, False]:
            self.compare(names, uniform_grid=uniform_grid)

    def test_n_max_switches_and_valid_control_transitions(self):
        names = ["n_max_switches", "b_adjacencies"]
        for uniform_grid in [True, False]:
            self.compare(names, uniform_grid=uniform_grid)


class MaxUpTimeTest(unittest.TestCase):
    def solve(self, b_bin_pre):
        b_rel = np.array([[1, 1, 0, 1, 1, 0], [0, 0, 1, 0, 0, 1]], dtype=float)

        binapprox = BinApprox(np.arange(7.0), b_rel.copy())
        binapprox.set_max_up_times([2.0, 1.0])
        binapprox.set_b_bin_pre(b_bin_pre)
        CombinaBnB(binapprox).solve(verbosity=0)

        np.testing.assert_array_equal(binapprox.b_bin, b_rel)
        self.assertAlmostEqual(binapprox.eta, 0.0)

    def test_max_up_time_starts_again_with_each_activation(self):
        self.solve([0, 0])

    def test_active_time_before_horizon_does_not_count(self):
        self.solve([1, 0])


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

    def test_infeasible(self):
        self.binapprox.set_valid_controls_for_interval((2.0, 3.0), [0, 0])
        self.assert_no_solution("Infeasible")

    def test_infeasible_in_first_interval(self):
        self.binapprox.set_valid_controls_for_interval((0.0, 1.0), [0, 0])
        self.assert_no_solution("Infeasible")

    def test_max_iter_reached_before_first_solution(self):
        self.assert_no_solution("Maximum number of iterations exceeded", max_iter=1)

    def test_max_cpu_time_reached_before_first_solution(self):
        self.assert_no_solution("Maximum CPU time exceeded", max_cpu_time=0.0)

    def test_max_iter_reached_after_first_solution(self):
        combina = CombinaBnB(self.binapprox)
        combina.solve(verbosity=0, max_iter=10)

        self.assertEqual(combina.status, "Maximum number of iterations exceeded")
        np.testing.assert_array_equal(self.binapprox.b_bin.sum(axis=0), np.ones(6))

    def test_error_as_large_as_horizon_is_feasible(self):
        b_rel = np.array([np.ones(3), np.full(3, 1e-20)])

        binapprox = BinApprox(np.arange(4.0), b_rel, binary_threshold=0.0)
        binapprox.set_valid_controls_for_interval((0.0, 3.0), [0, 1])
        CombinaBnB(binapprox).solve(verbosity=0)

        np.testing.assert_array_equal(binapprox.b_bin[1], np.ones(3))
        self.assertAlmostEqual(binapprox.eta, 3.0)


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
        handler = signal.signal(signal.SIGINT, signal.default_int_handler)
        self.addCleanup(signal.signal, signal.SIGINT, handler)

    def solve_and_interrupt(self, delay=0.3, max_cpu_time=5.0):
        combina = CombinaBnB(self.binapprox)
        timer = threading.Timer(delay, signal.raise_signal, [signal.SIGINT])
        timer.start()
        start = time.monotonic()

        try:
            combina.solve(verbosity=0, max_iter=10**9, max_cpu_time=max_cpu_time)
        finally:
            runtime = time.monotonic() - start
            timer.join()
            self.assertEqual(combina.status, "User interrupt")
            self.assertLess(runtime, 3.0)

    def test_best_solution_is_returned(self):
        self.binapprox.set_n_max_switches([40, 40, 40])
        self.solve_and_interrupt()

        np.testing.assert_array_equal(
            self.binapprox.b_bin.sum(axis=0), np.ones(self.n_t)
        )

    def test_interrupt_shortly_before_the_end(self):
        self.binapprox.set_n_max_switches([40, 40, 40])
        self.solve_and_interrupt(delay=0.03, max_cpu_time=0.09)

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

    def test_after_optimal_solution(self):
        self.solve_again()
        self.solve_again()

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

    def test_constraints_changed_after_first_call(self):
        self.combina.solve(verbosity=0)
        self.binapprox.set_n_max_switches([0, 0, 0])
        self.binapprox.set_valid_controls_for_interval((5.0, 6.0), [0, 0, 1])
        self.combina.solve(verbosity=0)

        np.testing.assert_array_equal(self.binapprox.b_bin[2], np.ones(12))


class ZeroRelaxedControlTest(unittest.TestCase):
    def setUp(self):
        self.binapprox = BinApprox(np.arange(5.0), np.array([np.ones(4), np.zeros(4)]))

    def test_only_valid_control(self):
        self.binapprox.set_valid_controls_for_interval((1.0, 2.0), [0, 1])
        CombinaBnB(self.binapprox).solve(verbosity=0)

        np.testing.assert_array_equal(
            self.binapprox.b_bin, [[1, 0, 1, 1], [0, 1, 0, 0]]
        )
        self.assertAlmostEqual(self.binapprox.eta, 1.0)

    def test_previously_active_control(self):
        self.binapprox.set_n_max_switches([4, 0])
        self.binapprox.set_b_bin_pre([0, 1])
        CombinaBnB(self.binapprox).solve(verbosity=0)

        np.testing.assert_array_equal(self.binapprox.b_bin, [[0] * 4, [1] * 4])
        self.assertAlmostEqual(self.binapprox.eta, 4.0)


class NoSwitchesAllowedTest(unittest.TestCase):
    def solve(self, b_rel, n_max_switches, b_bin_pre):
        b_rel = np.repeat(np.array(b_rel)[:, np.newaxis], 4, axis=1)

        binapprox = BinApprox(np.arange(5.0), b_rel)
        binapprox.set_n_max_switches(n_max_switches)
        binapprox.set_b_bin_pre(b_bin_pre)
        CombinaBnB(binapprox).solve(verbosity=0)

        return binapprox

    def test_one_control_active_over_whole_horizon(self):
        binapprox = self.solve([0.6, 0.4], [0, 0], [0, 0])

        np.testing.assert_array_equal(binapprox.b_bin, [[1] * 4, [0] * 4])
        self.assertAlmostEqual(binapprox.eta, 1.6)

    def test_previously_active_control_stays_active(self):
        binapprox = self.solve([0.4, 0.6], [0, 4], [1, 0])

        np.testing.assert_array_equal(binapprox.b_bin, [[1] * 4, [0] * 4])
        self.assertAlmostEqual(binapprox.eta, 2.4)

    def test_deviation_of_inactive_control(self):
        # Control 0 is never active, so that its deviation is 4 * 0.3
        binapprox = self.solve([0.3, 0.4, 0.3], [0, 2, 2], [0, 1, 0])

        np.testing.assert_array_equal(binapprox.b_bin[0], np.zeros(4))
        self.assertAlmostEqual(binapprox.eta, 1.2)


class LastSwitchWithOtherConstraintsTest(unittest.TestCase):
    def setUp(self):
        self.binapprox = BinApprox(np.arange(7.0), np.full((2, 6), 0.5))
        self.binapprox.set_n_max_switches([1, 1])

    def test_control_invalid_after_last_switch(self):
        self.binapprox.set_valid_controls_for_interval((0.0, 1.0), [1, 0])
        self.binapprox.set_valid_controls_for_interval((5.0, 6.0), [1, 0])
        CombinaBnB(self.binapprox).solve(verbosity=0)

        np.testing.assert_array_equal(self.binapprox.b_bin[0], np.ones(6))

    def test_max_up_time_after_last_switch(self):
        self.binapprox.set_max_up_times([6.0, 2.0])
        self.binapprox.set_valid_controls_for_interval((0.0, 1.0), [1, 0])
        CombinaBnB(self.binapprox).solve(verbosity=0)

        np.testing.assert_array_equal(self.binapprox.b_bin[0], [1, 1, 1, 1, 0, 0])

    def test_total_max_up_time_after_last_switch(self):
        self.binapprox.set_total_max_up_times([6.0, 2.0])
        self.binapprox.set_valid_controls_for_interval((0.0, 1.0), [1, 0])
        CombinaBnB(self.binapprox).solve(verbosity=0)

        np.testing.assert_array_equal(self.binapprox.b_bin[0], [1, 1, 1, 1, 0, 0])


class MinUpTimeWithValidControlsTest(unittest.TestCase):
    def create_problem(self, b_rel_0, min_up_time, valid_until, b_bin_pre):
        b_rel = np.array([b_rel_0, 1.0 - np.array(b_rel_0)])

        binapprox = BinApprox(np.arange(7.0), b_rel)
        binapprox.set_min_up_times([min_up_time, 1.0])
        binapprox.set_b_bin_pre(b_bin_pre)
        binapprox.set_valid_controls_for_interval((valid_until, 6.0), [0, 1])

        return binapprox

    def test_control_stays_active_until_it_becomes_invalid(self):
        binapprox = self.create_problem([1, 1, 1, 1, 0, 0], 3.0, 4.0, [0, 0])
        CombinaBnB(binapprox).solve(verbosity=0)

        np.testing.assert_array_equal(binapprox.b_bin[0], [1, 1, 1, 1, 0, 0])

    def test_remaining_min_up_time_of_previously_active_control(self):
        binapprox = self.create_problem([1, 1, 1, 0, 0, 0], 4.0, 3.0, [1, 0])
        binapprox.set_valid_controls_for_interval((0.0, 2.0), [1, 0])
        CombinaBnB(binapprox).solve(verbosity=0)

        np.testing.assert_array_equal(binapprox.b_bin[0], [1, 1, 1, 0, 0, 0])


class MinDownTimeOnNonUniformGridTest(unittest.TestCase):
    def solve(self, t):
        b_rel = np.array([[1.0, 0.0, 1.0, 1.0], [0.0, 1.0, 0.0, 0.0]])

        binapprox = BinApprox(t, b_rel)
        binapprox.set_min_down_times([3.0, 0.0])
        CombinaBnB(binapprox).solve(verbosity=0)

        return binapprox

    def test_reactivation_too_early(self):
        # Switching off control 0 in the second interval only lasts for 1.0
        binapprox = self.solve([0.0, 1.0, 2.0, 5.0, 6.0])

        np.testing.assert_array_equal(binapprox.b_bin[0], [1, 1, 1, 1])
        self.assertAlmostEqual(binapprox.eta, 1.0)

    def test_reactivation_not_delayed(self):
        # Switching off control 0 in the second interval lasts for 3.0
        binapprox = self.solve([0.0, 3.0, 6.0, 7.0, 8.0])

        np.testing.assert_array_equal(binapprox.b_bin[0], [1, 0, 1, 1])
        self.assertAlmostEqual(binapprox.eta, 0.0)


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


class LastSwitchInLastIntervalTest(unittest.TestCase):
    # Out-of-bounds reads are only detected reliably with -D_GLIBCXX_ASSERTIONS
    def test_last_switch_in_last_interval(self):
        for n_t in (2, 6, 7, 50):
            b_rel = np.zeros((2, n_t))
            b_rel[0, :-1] = 1.0
            b_rel[1, -1] = 1.0

            binapprox = BinApprox(np.arange(n_t + 1.0), b_rel.copy())
            binapprox.set_n_max_switches([1, 1])
            CombinaBnB(binapprox).solve(verbosity=0)

            with self.subTest(n_t=n_t):
                np.testing.assert_array_equal(binapprox.b_bin, b_rel)
                self.assertAlmostEqual(binapprox.eta, 0.0)
