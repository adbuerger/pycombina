.. This file is part of pycombina.
..
.. Copyright 2017-2018 Adrian Bürger, Clemens Zeile, Sebastian Sager, Moritz Diehl
..
.. pycombina is free software: you can redistribute it and/or modify
.. it under the terms of the GNU Lesser General Public License as published by
.. the Free Software Foundation, either version 3 of the License, or
.. (at your option) any later version.
..
.. pycombina is distributed in the hope that it will be useful,
.. but WITHOUT ANY WARRANTY; without even the implied warranty of
.. MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
.. GNU Lesser General Public License for more details.
..
.. You should have received a copy of the GNU Lesser General Public License
.. along with pycombina. If not, see <http://www.gnu.org/licenses/>.


How to install
==============

pycombina requires Python 3.10 or newer. Install it from PyPI by running:

.. code:: Bash

    pip install pycombina

This installs a ready-to-use package on Linux, Windows (64 bit) and macOS. On other systems, pip builds pycombina from source, which requires a C++ compiler (see `Install from source`_).

Consider installing pycombina in a `virtual environment <https://packaging.python.org/en/latest/guides/installing-using-pip-and-virtual-environments/>`__.


Use CombinaMILP
---------------

The solver :class:`pycombina.CombinaMILP` uses Gurobi [#f1]_ and requires its Python interface gurobipy in version 10.0 or newer. To install it together with pycombina, run:

.. code:: Bash

    pip install "pycombina[milp]"

Gurobi is commercial software. Without a license of your own, gurobipy can only solve small problems and is subject to usage restrictions. All other solvers of pycombina work without Gurobi.


Install from source
-------------------

Installing from source is only necessary if you want to change pycombina, use a version that has not been released yet, or if there is no ready-to-use package for your system.

First, install git and a C++ compiler:

- On Ubuntu and Debian, run ``sudo apt install python3-venv python3-dev g++ git``.
- On macOS, run ``xcode-select --install``.
- On Windows, install git [#f2]_ and the Build Tools for Visual Studio [#f3]_. Select the workload **Desktop development with C++** in the installer, as the compiler is not installed otherwise.

Then, download the source code and install pycombina by running:

.. code:: Bash

    git clone https://github.com/adbuerger/pycombina.git
    cd pycombina
    pip install .


Run the tests
-------------

To run the tests, install pycombina including its development dependencies from within the cloned directory:

.. code:: Bash

    pip install ".[dev]"
    pytest

The tests of :class:`pycombina.CombinaMILP` are skipped if gurobipy is not installed.

With GCC on Linux, the BnB solver extension can be built so that it aborts on out-of-bounds memory access, which might otherwise remain undetected. This is not needed for regular use:

.. code:: Bash

    CPPFLAGS=-D_GLIBCXX_ASSERTIONS pip install ".[dev]"


.. rubric:: References

.. [#f1] `Gurobi website <https://www.gurobi.com/>`__

.. [#f2] `Git website <https://git-scm.com/>`__

.. [#f3] `Visual Studio website <https://visualstudio.microsoft.com/downloads/>`__, section "Tools for Visual Studio"
