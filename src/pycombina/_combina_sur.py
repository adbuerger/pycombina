#!/usr/bin/python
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

import numpy as np
import time
import warnings

from ._binary_approximation import BinApprox, BinApproxPreprocessed

class CombinaSUR():

    '''
    Compute a binary solution of a binary approximation problem using
    Sum-Up-Rounding. This heuristic is very fast, but the solution is in general
    not optimal. For an optimal solution, use :class:`pycombina.CombinaBnB` or
    :class:`pycombina.CombinaMILP`.

    Sum-Up-Rounding activates the control with the largest accumulated deviation
    from the relaxed solution in each time interval. It ignores all constraints
    set in :class:`pycombina.BinApprox`, so that the solution might violate them.
    A warning names the ignored constraints. The norm set in
    :class:`pycombina.BinApprox` only affects the value of **eta**, not the
    binary solution.

    :param BinApprox: Binary approximation problem

    '''

    _solver_status = {

        1: "Initialized",
        2: "Solution found",
    }


    @property
    def status(self):

        try:
            return self._solver_status[self._sur_status]

        except KeyError:
            raise RuntimeError("Solver status undefined, this should not happen.\n"
                + "Please contact the developers.")


    def _apply_preprocessing(self, binapprox: BinApprox) -> None:

        self._binapprox = binapprox
        self._binapprox_p = BinApproxPreprocessed(binapprox)


    def _set_sur_status(self, sur_status):

        self._sur_status = sur_status


    def _setup_sur(self, binapprox: BinApprox) -> None:

        self._apply_preprocessing(binapprox)
        self._set_sur_status(sur_status = 1)


    def __init__(self, binapprox: BinApprox) -> None:

        self._setup_sur(binapprox)

 
    def _warn_about_ignored_constraints(self) -> None:

        binapprox = self._binapprox
        horizon = binapprox.t[-1] - binapprox.t[0]

        is_restricted = {

            "n_max_switches": np.any(binapprox.n_max_switches < binapprox.n_t),
            "min_up_times": np.any(binapprox.min_up_times > 0),
            "min_down_times": np.any(binapprox.min_down_times > 0),
            "max_up_times": np.any(binapprox.max_up_times < horizon),
            "total_max_up_times": np.any(binapprox.total_max_up_times < horizon),
            "valid_controls_for_interval": np.any(binapprox.b_valid == 0),
            "valid_control_transitions": np.any(binapprox.b_adjacencies == 0)
        }

        ignored_constraints = [name for name in is_restricted if is_restricted[name]]

        if ignored_constraints:

            # Refer to the line in which the user calls solve()
            warnings.warn("CombinaSUR ignores the following constraints: " + \
                ", ".join(ignored_constraints), stacklevel = 3)


    def solve(self) -> None:

        '''
        Compute a binary solution using Sum-Up-Rounding. A warning is given if
        constraints are set in the binary approximation problem, as these are
        ignored.
        '''

        self._warn_about_ignored_constraints()

        self._setup_sur(self._binapprox)
        self._run_sur()
        self._set_solution()
        self._set_sur_status(sur_status = 2)


    def _run_sur(self):

        print("Running Sum-up-rounding ... ", end = "", flush = True)

        start_time = time.time()

        b_bin = np.zeros((self._binapprox_p.n_c, self._binapprox_p.n_t))
        eta_i = np.zeros(self._binapprox_p.n_c)
        deviations = np.zeros((self._binapprox_p.n_c, self._binapprox_p.n_t))

        for i in range(self._binapprox_p.n_t):

            b_active = 0

            for j in range(self._binapprox_p.n_c):

                eta_i[j] = eta_i[j] + self._binapprox_p.b_rel[j][i] * self._binapprox_p.dt[i] 

                if (eta_i[j] > eta_i[b_active]):

                    b_active = j

            b_bin[b_active][i] = 1

            eta_i[b_active] =  eta_i[b_active] - 1 * self._binapprox_p.dt[i] 
            deviations[:,i] = np.abs(eta_i)

        if self._binapprox_p.cia_norm == "max_norm":

            eta = deviations.max()

        elif self._binapprox_p.cia_norm == "column_sum_norm":

            eta = deviations.sum(axis = 0).max()

        elif self._binapprox_p.cia_norm == "row_sum_norm":

            eta = deviations.sum(axis = 1).max()

        self._binapprox_p._b_bin = b_bin
        self._binapprox_p._eta = eta

        print("done")

        print("\n    Best solution: {:.6e}".format(eta))
        print("    Total runtime: {:.6e} s".format(time.time() - start_time))
        print("\n")


    def _set_solution(self):

        self._binapprox.set_b_bin(self._binapprox_p.b_bin)
        self._binapprox.set_eta(self._binapprox_p.eta)

