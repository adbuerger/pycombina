# Changelog

## 0.4.0 (2026-12-29)

This release improves how the solvers handle constraints, especially if several of them
are combined. In some of the cases listed below, earlier versions may have found no
solution, a suboptimal one or one that did not meet all constraints, so that results can
differ.

### Changed behavior

- Python 3.10 or newer is required, and gurobipy 10.0 or newer for `CombinaMILP`.
- `CombinaBnB` and `CombinaMILP` raise a `RuntimeError` if they find no solution.
  Infeasible problems now have the status "Infeasible". Before, `CombinaBnB` returned
  a solution of only zeros, for infeasible problems even with the status "Optimal
  solution found", and `CombinaMILP` raised an `AttributeError`.
- `CombinaBnB.solve()` and `CombinaSUR.solve()` raise a `TypeError` for unknown
  options, which were ignored before.
- `CombinaBnB.solve()` raises a `ValueError` for unknown search strategies. Before, it
  raised an `IndexError`.
- `CombinaBnB` raises a `NotImplementedError` for norms other than `max_norm`, which
  were ignored before. `CombinaMILP` supports all norms.
- `CombinaSUR` reports the status "Solution found" instead of "Optimal solution
  found", as Sum-Up-Rounding is a heuristic. It now warns if constraints are set,
  as it ignores them, and calculates `eta` with the selected norm.
- Options passed to `solve()` only apply to this call. Every call starts from the
  beginning and uses the current settings of the `BinApprox` object.
- `BinApprox` copies its input arrays. It no longer modifies the array passed as
  `b_rel`, and changing an array afterwards no longer changes the problem.
- Solving with `CombinaBnB` can take longer for problems with switch limits and
  controls that are zero in the relaxed solution, as these controls now stay in the
  problem (see below). Minimum up times can reduce the solution time considerably.
- `reduce_problem_size_before_solve` has no effect. A warning is given if it is
  enabled.

### Fixed

`CombinaBnB`:

- Minimum down times are considered correctly on non-uniform time grids and together
  with minimum up times.
- `max_up_times` limits the time per activation. Before, it limited the total up time
  ([#27](https://github.com/adbuerger/pycombina/issues/27)).
- Minimum up times can be combined with valid controls. Before, a control could be
  deactivated earlier than necessary, or no solution was found.
- Valid controls, total maximum up times and valid control transitions are also
  considered after the last allowed switch of a control. Transitions that forbid a
  control to stay active are also considered during its minimum up time.
- Solutions in which a control uses its last allowed switch in the last time interval
  are evaluated correctly.
- Controls with `n_max_switches = 0` can be active if this requires no switch.
- Controls that are zero in the relaxed solution stay in the problem, as other
  constraints might require them.
- `b_bin_pre` can be used with recent versions of NumPy.
- `solve()` can be called several times for the same solver object.
- Solutions whose `eta` equals the length of the time horizon are found.

`CombinaMILP`:

- Valid control transitions are applied in the documented direction.
- Maximum up times and total maximum up times are considered.
- Controls that are zero in the relaxed solution stay in the problem, as other
  constraints might require them.
- For a control that is active before the time horizon (`b_bin_pre`), the minimum up
  time counts as fulfilled. Its minimum down time and valid transitions are considered
  from the first time point on.
- Changed constraints are considered in further calls of `solve()`.
- The status is available for all results, for example for infeasible problems.

`BinApprox`:

- Integer and read-only arrays are accepted for `b_rel`.

### Improved

- pycombina can be installed with `pip install pycombina`. Ready-to-use packages are
  available for Linux, Windows and macOS, so that no C++ compiler is required.
- Ctrl-C stops `CombinaBnB`, which then returns the best solution found so far with
  the status "User interrupt".
- `max_iter` of `CombinaBnB` accepts values like `1e6`.

### Other

- The online documentation contains the API reference again.
- The source distribution contains the C++ header files, which are required to build
  the solver extension.
- The solutions of `CombinaBnB` and `CombinaMILP` are tested against the best solution
  found by enumeration for thousands of small random problems.
- The license in the package metadata is LGPL-3.0-or-later, as stated in the source
  files.
