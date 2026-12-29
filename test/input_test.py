# -*- coding: utf-8 -*-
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

from pycombina._binary_approximation import BinApprox

class InputTest(unittest.TestCase):

    def test_single_control_sos1_violated(self):

        with warnings.catch_warnings(record=True) as w:
            T = np.array([0, 1, 2, 3])
            b_rel = np.array([0.1, 0.3, 0.2])
            BinApprox(T, b_rel)

            self.assertEqual(len(w), 1)
            self.assertIs(w[0].category, UserWarning)


    def test_manual_extend_sos1_fulfilled(self):
        for run_idx in range(50):
            num_ctrl = np.random.randint(1, 100)
            num_time = np.random.randint(10, 1000)

            T = np.sort(np.random.rand(num_time))
            b_rel = np.empty((num_ctrl, num_time - 1))
            for i in range(b_rel.shape[0]):
                b_rel[i, :] = (1.0 - b_rel[:i, :].sum(0)) * np.random.rand(num_time - 1)

            with warnings.catch_warnings(record=True) as w:
                BinApprox(T, np.vstack([b_rel, 1.0 - b_rel.sum(0)]))
                self.assertEqual(len(w), 0)


    def test_manual_scale_sos1_fulfilled(self):
        for run_idx in range(50):
            num_ctrl = np.random.randint(2, 100)
            num_time = np.random.randint(10, 1000)

            T = np.sort(np.random.rand(num_time))
            b_rel = np.random.rand(num_ctrl, num_time - 1) / num_ctrl
            b_rel = np.true_divide(b_rel, b_rel.sum(0))

            with warnings.catch_warnings(record=True) as w:
                BinApprox(T, b_rel)
                self.assertEqual(len(w), 0)

    def test_single_control_invalid_dimensions(self):

        T = np.array([0, 1, 2, 3])
        b_rel = np.array([0.1, 0.3, 0.2, 0.5])

        self.assertRaises(ValueError, BinApprox, T, b_rel)

        
    def test_single_control_T_not_increasing(self):

        T = np.array([0, 2, 1, 3])
        b_rel = np.array([0.1, 0.3, 0.2])

        self.assertRaises(ValueError, BinApprox, T, b_rel)


    def test_single_control_b_rel_not_relaxed_binary_solution(self):

        T = np.array([0, 2, 1, 3])
        b_rel = np.array([0.1, 0.3, 1.2])

        self.assertRaises(ValueError, BinApprox, T, b_rel)


    def test_multiple_controls_sos1_fulfilled_manual(self):

        T = np.array([0, 2, 1, 3])
        b_rel = np.array([[0.1, 0.3, 0.3], [0.9, 0.7, 0.7]])

        self.assertRaises(ValueError, BinApprox, T, b_rel)


    def test_multiple_controls_sos1_violated(self):

        T = np.array([0, 2, 1, 3])
        b_rel = np.array([[0.1, 0.3, 0.3], [0.3, 0.4, 0.5]])

        self.assertRaises(ValueError, BinApprox, T, b_rel)


class InputArraysTest(unittest.TestCase):
    def setUp(self):
        self.t = np.arange(4.0)
        self.b_rel = np.array([[1e-5, 0.5, 0.5], [1.0 - 1e-5, 0.5, 0.5]])

    def test_input_is_not_modified(self):
        for transpose in [False, True]:
            b_rel = self.b_rel.T.copy() if transpose else self.b_rel.copy()
            b_rel_before = b_rel.copy()
            binapprox = BinApprox(self.t, b_rel)

            with self.subTest(transpose=transpose):
                np.testing.assert_array_equal(b_rel, b_rel_before)
                np.testing.assert_array_equal(binapprox.b_rel[:, 0], [0.0, 1.0])

    def test_later_changes_of_t_and_b_rel_have_no_effect(self):
        binapprox = BinApprox(self.t, self.b_rel)
        self.t[-1] = 10.0
        self.b_rel[:, 1] = [1.0, 0.0]

        np.testing.assert_array_equal(binapprox.t, np.arange(4.0))
        np.testing.assert_array_equal(binapprox.b_rel[:, 1], [0.5, 0.5])

    def test_later_changes_of_options_have_no_effect(self):
        for name in [
            "n_max_switches",
            "min_up_times",
            "min_down_times",
            "max_up_times",
            "total_max_up_times",
            "b_bin_pre",
        ]:
            binapprox = BinApprox(self.t, self.b_rel)
            value = np.array([1, 0])
            getattr(binapprox, "set_" + name)(value)
            before = getattr(binapprox, name).copy()
            value[:] = [0, 1]

            with self.subTest(name=name):
                np.testing.assert_array_equal(getattr(binapprox, name), before)

    def test_later_changes_of_b_bin_have_no_effect(self):
        binapprox = BinApprox(self.t, self.b_rel)
        b_bin = np.array([[1.0, 0.0, 1.0], [0.0, 1.0, 0.0]])
        binapprox.set_b_bin(b_bin)
        b_bin[:] = 0.0

        np.testing.assert_array_equal(binapprox.b_bin, [[1, 0, 1], [0, 1, 0]])

    def test_integer_input(self):
        b_rel = [[1, 0, 1], [0, 1, 0]]

        for b_rel_input in [b_rel, np.array(b_rel)]:
            binapprox = BinApprox([0, 1, 2, 3], b_rel_input)
            np.testing.assert_array_equal(binapprox.b_rel, b_rel)

    def test_read_only_input(self):
        self.b_rel.flags.writeable = False
        BinApprox(self.t, self.b_rel)


class ProblemSizeReductionTest(unittest.TestCase):
    def create_problem(self, **options):
        return BinApprox([0.0, 1.0, 2.0], [[0.5, 0.5], [0.5, 0.5]], **options)

    def test_warning_if_enabled(self):
        with self.assertWarnsRegex(UserWarning, "has no effect anymore") as context:
            self.create_problem(reduce_problem_size_before_solve=True)

        # The warning refers to the line in which the problem is created
        self.assertEqual(context.filename, __file__)

    def test_no_warning_if_disabled(self):
        for options in [{}, {"reduce_problem_size_before_solve": False}]:
            with self.subTest(options=options):
                with warnings.catch_warnings():
                    warnings.simplefilter("error")
                    self.create_problem(**options)


if __name__ == '__main__':

    unittest.main()

