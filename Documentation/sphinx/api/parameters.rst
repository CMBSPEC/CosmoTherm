Parameter objects
=================

Set attributes when creating an object, or change them afterwards::

   import cosmotherm as ct
   solver = ct.SolverParameters(zs=5e5)
   solver.ze = 1e3

The defaults below apply when you create a parameter object without arguments.
A runfile or solver initialization may override them.

.. autoclass:: cosmotherm.SolverParameters
   :members:

.. autoclass:: cosmotherm.CosmologyParameters
   :members:

.. autoclass:: cosmotherm.HeatingParameters
   :members:

.. autoclass:: cosmotherm.FHParameters
   :members:
