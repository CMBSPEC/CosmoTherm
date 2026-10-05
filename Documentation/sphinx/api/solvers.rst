Solver functions
================

.. currentmodule:: cosmotherm

``save_to`` names the Python NPZ file. Setting ``overwrite=True`` or choosing
``spectra`` other than ``"all"`` requires ``save_to``; otherwise the solver
raises ``ValueError``.
The parameter object's ``path`` controls C++ output files separately.

.. autofunction:: cosmotherm.solve_thermalization_problem

.. autofunction:: cosmotherm.solve_frequency_hierarchy

.. autofunction:: cosmotherm.solve_frequency_hierarchy_power_spectrum
