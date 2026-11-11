Result objects
==============

.. autoclass:: cosmotherm.CTSolution
   :members:

.. autoclass:: cosmotherm.FHSolution
   :members:

For unequal hierarchy cutoffs, use ``get_names(ell=...)`` to find the available
computation-basis coefficients. For example, with ``ell_max_theta=4`` and
``ell_max_FH=8``, ``result.get_coefficients("mu", ell=8)`` returns the evolved
history, while requesting ``theta`` at that multipole raises ``ValueError``.
Coefficients that were not evolved are not filled with zeros. Converted bases
retain their stored coverage and require a complete block including ``theta``.
The same behavior applies after loading an NPZ archive, including older archives
whose full state contains coefficients missing from the per-basis tables.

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
