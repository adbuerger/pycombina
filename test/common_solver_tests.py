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

import numpy as np

from pycombina import BinApprox


def approximation_error(dt, b_rel, b_bin, cia_norm="max_norm"):
    # Last two dimensions of deviations: control, time point
    deviations = np.abs(np.cumsum((b_rel - b_bin) * dt, axis=-1))

    if cia_norm == "column_sum_norm":
        return deviations.sum(axis=-2).max(axis=-1)

    if cia_norm == "row_sum_norm":
        return deviations.sum(axis=-1).max(axis=-1)

    return deviations.max(axis=(-2, -1))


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


def best_error_by_enumeration(dt, b_rel, cia_norm, **constraints):
    n_c, n_t = b_rel.shape

    # Dimensions of b_bin: schedule, control, time interval
    schedules = np.array(list(itertools.product(range(n_c), repeat=n_t)))
    b_bin = np.eye(n_c)[schedules].transpose(0, 2, 1)
    errors = approximation_error(dt, b_rel, b_bin, cia_norm)

    for k in np.argsort(errors):
        if is_feasible(schedules[k], dt, **constraints):
            return errors[k]

    return np.inf


# The test cases that use the following classes must also provide create_solver(),
# solve() and places, the number of decimal places of eta to compare


class CompareWithEnumeration:
    n_problems = 300
    n_t = 6

    def compare(self, constraint_names, uniform_grid, cia_norm="max_norm"):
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
            binapprox.set_cia_norm(cia_norm)

            for name, value in constraints.items():
                if name == "b_valid":
                    for t, t_next, valid in zip(binapprox.t, binapprox.t[1:], value.T):
                        binapprox.set_valid_controls_for_interval((t, t_next), valid)
                elif name == "b_adjacencies":
                    for c in range(n_c):
                        binapprox.set_valid_control_transitions(c, value[:, c])
                else:
                    getattr(binapprox, "set_" + name)(value)

            best_error = best_error_by_enumeration(dt, b_rel, cia_norm, **constraints)

            combina = self.create_solver(binapprox)

            with self.subTest(problem=k, constraints=constraints, dt=dt):
                if np.isinf(best_error):
                    with self.assertRaises(RuntimeError):
                        self.solve(combina)

                    self.assertEqual(combina.status, "Infeasible")
                    continue

                self.solve(combina)

                self.assertEqual(combina.status, "Optimal solution found")
                self.assertTrue(np.all(binapprox.b_bin.sum(axis=0) == 1))

                schedule = binapprox.b_bin.argmax(axis=0)

                self.assertTrue(is_feasible(schedule, dt, **constraints), schedule)
                self.assertAlmostEqual(
                    binapprox.eta,
                    approximation_error(dt, b_rel, binapprox.b_bin, cia_norm),
                    places=self.places,
                )
                self.assertAlmostEqual(binapprox.eta, best_error, places=self.places)

    def test_long_horizon(self):
        n_t = 100
        b_rel_0 = np.random.default_rng(0).random(n_t)
        b_rel = np.array([b_rel_0, 1.0 - b_rel_0])

        # With two switches, one control is active in a single period from i to j
        k = np.arange(n_t)
        b_bin_0 = np.array([(i <= k) & (k < j) for i in k for j in range(i, n_t + 1)])
        b_bin_0 = np.concatenate([b_bin_0, ~b_bin_0]).astype(float)
        b_bin = np.stack([b_bin_0, 1.0 - b_bin_0], axis=1)
        best_error = approximation_error(np.ones(n_t), b_rel, b_bin).min()

        binapprox = BinApprox(np.arange(n_t + 1.0), b_rel)
        binapprox.set_n_max_switches([2, 2])
        combina = self.create_solver(binapprox)
        self.solve(combina)

        self.assertEqual(combina.status, "Optimal solution found")
        self.assertLessEqual(np.count_nonzero(np.diff(binapprox.b_bin[0])), 2)
        self.assertAlmostEqual(binapprox.eta, best_error, places=self.places)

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


class SmallProblems:
    def create_problem(self, b_rel_0, t=None, **constraints):
        b_rel_0 = np.array(b_rel_0, dtype=float)

        if t is None:
            t = np.arange(b_rel_0.size + 1.0)

        binapprox = BinApprox(t, np.array([b_rel_0, 1.0 - b_rel_0]))

        for name, value in constraints.items():
            getattr(binapprox, "set_" + name)(value)

        return binapprox

    def assert_solution(self, binapprox, b_bin_0, eta):
        self.solve(self.create_solver(binapprox))

        np.testing.assert_array_equal(binapprox.b_bin[0], b_bin_0)
        self.assertAlmostEqual(binapprox.eta, eta, places=self.places)

    def assert_eta(self, binapprox, eta):
        self.solve(self.create_solver(binapprox))

        self.assertAlmostEqual(binapprox.eta, eta, places=self.places)

    def assert_infeasible(self, binapprox):
        combina = self.create_solver(binapprox)

        with self.assertRaisesRegex(RuntimeError, "Infeasible"):
            self.solve(combina)

        self.assertEqual(combina.status, "Infeasible")
        self.assertFalse(hasattr(binapprox, "b_bin"))
        self.assertFalse(hasattr(binapprox, "eta"))

    # Status, infeasible problems and repeated calls of solve()

    def test_status(self):
        combina = self.create_solver(self.create_problem([0.5] * 6))
        self.assertEqual(combina.status, "Initialized")

        self.solve(combina)
        self.assertEqual(combina.status, "Optimal solution found")

    def test_infeasible(self):
        for interval in [(0.0, 1.0), (2.0, 3.0)]:
            binapprox = self.create_problem([0.5] * 6)
            binapprox.set_valid_controls_for_interval(interval, [0, 0])

            with self.subTest(interval=interval):
                self.assert_infeasible(binapprox)

    def test_error_as_large_as_horizon_is_feasible(self):
        b_rel = np.array([np.ones(3), np.full(3, 1e-20)])

        binapprox = BinApprox(np.arange(4.0), b_rel, binary_threshold=0.0)
        binapprox.set_valid_controls_for_interval((0.0, 3.0), [0, 1])

        self.assert_solution(binapprox, [0, 0, 0], 3.0)

    def test_solve_again(self):
        binapprox = self.create_problem([0.6] * 4, n_max_switches=[0, 0])
        combina = self.create_solver(binapprox)

        for _ in range(3):
            self.solve(combina)

            self.assertEqual(combina.status, "Optimal solution found")
            np.testing.assert_array_equal(binapprox.b_bin[0], [1, 1, 1, 1])
            self.assertAlmostEqual(binapprox.eta, 1.6, places=self.places)

    def test_constraints_changed_after_first_call(self):
        binapprox = self.create_problem([0.6] * 4)
        combina = self.create_solver(binapprox)
        self.solve(combina)

        binapprox.set_n_max_switches([0, 0])
        binapprox.set_valid_controls_for_interval((2.0, 3.0), [0, 1])
        self.solve(combina)

        np.testing.assert_array_equal(binapprox.b_bin[0], [0, 0, 0, 0])
        self.assertAlmostEqual(binapprox.eta, 2.4, places=self.places)

    # Controls that are zero in the relaxed solution

    def test_zero_relaxed_control_is_only_valid_control(self):
        binapprox = self.create_problem([1, 1, 1, 1])
        binapprox.set_valid_controls_for_interval((1.0, 2.0), [0, 1])

        self.assert_solution(binapprox, [1, 0, 1, 1], 1.0)

    def test_zero_relaxed_control_is_previously_active(self):
        binapprox = self.create_problem(
            [1, 1, 1, 1], n_max_switches=[4, 0], b_bin_pre=[0, 1]
        )

        self.assert_solution(binapprox, [0, 0, 0, 0], 4.0)

    # Maximum number of switches

    def test_no_switches_allowed(self):
        binapprox = self.create_problem([0.6] * 4, n_max_switches=[0, 0])

        self.assert_solution(binapprox, [1, 1, 1, 1], 1.6)

    def test_no_switches_allowed_for_previously_active_control(self):
        binapprox = self.create_problem(
            [0.4] * 4, n_max_switches=[0, 4], b_bin_pre=[1, 0]
        )

        self.assert_solution(binapprox, [1, 1, 1, 1], 2.4)

    def test_deviation_of_inactive_control_without_switches(self):
        b_rel = np.repeat([[0.3], [0.4], [0.3]], 4, axis=1)

        binapprox = BinApprox(np.arange(5.0), b_rel)
        binapprox.set_n_max_switches([0, 2, 2])
        binapprox.set_b_bin_pre([0, 1, 0])

        # Control 0 is never active, so that its deviation is 4 * 0.3
        self.assert_solution(binapprox, [0, 0, 0, 0], 1.2)

    def test_control_invalid_after_last_switch(self):
        binapprox = self.create_problem([0.5] * 6, n_max_switches=[1, 1])
        binapprox.set_valid_controls_for_interval((0.0, 1.0), [1, 0])
        binapprox.set_valid_controls_for_interval((5.0, 6.0), [1, 0])

        self.assert_solution(binapprox, [1, 1, 1, 1, 1, 1], 3.0)

    def test_max_up_times_after_last_switch(self):
        for name in ["max_up_times", "total_max_up_times"]:
            binapprox = self.create_problem(
                [0.5] * 6, n_max_switches=[1, 1], **{name: [6.0, 2.0]}
            )
            binapprox.set_valid_controls_for_interval((0.0, 1.0), [1, 0])

            with self.subTest(name=name):
                self.assert_solution(binapprox, [1, 1, 1, 1, 0, 0], 2.0)

    # Out-of-bounds reads are only detected reliably with -D_GLIBCXX_ASSERTIONS
    def test_last_switch_in_last_interval(self):
        for n_t in (2, 6, 7, 50):
            b_rel_0 = np.append(np.ones(n_t - 1), 0.0)
            binapprox = self.create_problem(b_rel_0, n_max_switches=[1, 1])

            with self.subTest(n_t=n_t):
                self.assert_solution(binapprox, b_rel_0, 0.0)

    # Minimum up times

    def test_min_up_time_of_previously_active_control(self):
        binapprox = self.create_problem(
            [1, 0, 0, 0, 0], min_up_times=[3, 0], b_bin_pre=[1, 0]
        )

        self.assert_solution(binapprox, [1, 0, 0, 0, 0], 0.0)

    def test_min_up_time_of_newly_activated_control(self):
        for b_bin_pre in [[0, 1], [0, 0]]:
            binapprox = self.create_problem(
                [1, 0, 0, 0, 0], min_up_times=[3, 0], b_bin_pre=b_bin_pre
            )

            with self.subTest(b_bin_pre=b_bin_pre):
                self.assert_eta(binapprox, 1.0)

    def test_control_becomes_invalid_after_min_up_time(self):
        binapprox = self.create_problem([1, 1, 1, 1, 0, 0], min_up_times=[3, 1])
        binapprox.set_valid_controls_for_interval((4.0, 6.0), [0, 1])

        self.assert_solution(binapprox, [1, 1, 1, 1, 0, 0], 0.0)

    def test_previously_active_control_becomes_invalid(self):
        binapprox = self.create_problem(
            [1, 1, 1, 0, 0, 0], min_up_times=[4, 1], b_bin_pre=[1, 0]
        )
        binapprox.set_valid_controls_for_interval((0.0, 2.0), [1, 0])
        binapprox.set_valid_controls_for_interval((3.0, 6.0), [0, 1])

        self.assert_solution(binapprox, [1, 1, 1, 0, 0, 0], 0.0)

    # Minimum down times

    def test_reactivation_before_min_down_time(self):
        # Switching off control 0 in the second interval only lasts for 1.0
        t = np.array([0.0, 1.0, 2.0, 5.0, 6.0])
        binapprox = self.create_problem([1, 0, 1, 1], t, min_down_times=[3, 0])
        self.assert_eta(binapprox, 1.0)

        # There is more than one optimal solution
        schedule = binapprox.b_bin.argmax(axis=0)
        self.assertTrue(is_feasible(schedule, np.diff(t), min_down_times=[3, 0]))

    def test_reactivation_after_min_down_time(self):
        # Switching off control 0 in the second interval lasts for 3.0
        t = np.array([0.0, 3.0, 6.0, 7.0, 8.0])
        binapprox = self.create_problem([1, 0, 1, 1], t, min_down_times=[3, 0])

        self.assert_solution(binapprox, [1, 0, 1, 1], 0.0)

    def test_min_down_time_of_previously_active_control(self):
        # Control 0 can only be deactivated for at least two intervals
        binapprox = self.create_problem(
            [0, 1, 1, 1], min_down_times=[2, 0], b_bin_pre=[1, 0]
        )

        self.assert_eta(binapprox, 1.0)

    def test_min_down_time_of_previously_inactive_control(self):
        for b_bin_pre in [[0, 1], [0, 0]]:
            binapprox = self.create_problem(
                [0, 1, 1, 1], min_down_times=[2, 0], b_bin_pre=b_bin_pre
            )

            with self.subTest(b_bin_pre=b_bin_pre):
                self.assert_solution(binapprox, [0, 1, 1, 1], 0.0)

    # Maximum up times

    def test_max_up_time_starts_again_with_each_activation(self):
        # The active time before the horizon does not count
        for b_bin_pre in [[0, 0], [1, 0]]:
            binapprox = self.create_problem(
                [1, 1, 0, 1, 1, 0], max_up_times=[2, 1], b_bin_pre=b_bin_pre
            )

            with self.subTest(b_bin_pre=b_bin_pre):
                self.assert_solution(binapprox, [1, 1, 0, 1, 1, 0], 0.0)

    def test_max_up_time_on_non_uniform_grid(self):
        t = np.array([0.0, 1.0, 2.0, 5.0, 6.0])
        binapprox = self.create_problem([1, 1, 1, 1], t, max_up_times=[3, 6])

        # The third interval already takes the maximum up time
        self.assert_solution(binapprox, [1, 0, 1, 0], 2.0)

    def test_total_max_up_time(self):
        binapprox = self.create_problem([1, 1, 0, 1, 1], total_max_up_times=[3, 5])
        self.assert_eta(binapprox, 1.0)

        self.assertEqual(binapprox.b_bin[0].sum(), 3)

    # Valid control transitions

    def test_transition_in_other_direction_is_allowed(self):
        # The solution switches from control 0 to control 1, but never back
        binapprox = self.create_problem([1, 1, 0, 0])
        binapprox.set_valid_control_transitions(1, [0, 1])

        self.assert_solution(binapprox, [1, 1, 0, 0], 0.0)

    def test_transition_is_forbidden(self):
        binapprox = self.create_problem([1, 1, 0, 0])
        binapprox.set_valid_control_transitions(0, [1, 0])
        self.assert_eta(binapprox, 1.0)

        schedule = binapprox.b_bin.argmax(axis=0)
        self.assertFalse(np.any((schedule[:-1] == 0) & (schedule[1:] == 1)))

    def test_transition_into_first_interval(self):
        for b_bin_pre, b_bin_0, eta in [
            ([1, 0], [1, 1, 1], 2.7),
            ([0, 1], [0, 0, 0], 0.3),
        ]:
            binapprox = self.create_problem([0.1] * 3, b_bin_pre=b_bin_pre)
            binapprox.set_valid_control_transitions(0, [1, 0])

            with self.subTest(b_bin_pre=b_bin_pre):
                self.assert_solution(binapprox, b_bin_0, eta)
