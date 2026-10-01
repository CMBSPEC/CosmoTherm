Result objects
==============

.. autoclass:: cosmotherm.CTSolution
   :members:

.. autoclass:: cosmotherm.FHSolution
   :members:

.. autoclass:: cosmotherm.FHPowerSpectrumSolution
   :members:

For a power-spectrum calculation::

   result = ct.solve_frequency_hierarchy_power_spectrum(
       fh_parameters, cosmology_parameters, save_to="power_spectrum.npz")
   ell = result.get_ell()
   names = result.get_names()
   spectrum = result.get_power_spectrum(names[0])

``ct.load_results("power_spectrum.npz")`` returns an
``FHPowerSpectrumSolution``.
