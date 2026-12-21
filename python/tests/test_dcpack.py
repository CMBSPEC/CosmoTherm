"""Thermalization regression for the DCpack pair kernel."""

import unittest

import numpy as np

import cosmotherm as ct


class DCpackTest(unittest.TestCase):
    def final_intensity(self, treatment):
        solver = ct.SolverParameters(
            solver="PDE-non-linear", zs=3e6, ze=1e4, xmin=1e-5, xmax=150, npts=6000, zlate=0.0,
            do_temperature_shift=True, eps_dis=1e-12,
        )
        heat = ct.HeatingParameters(
            heating_mode=3, f_h=1e-5, z_h=2.5e6, variable="redshift",
            include_Hubble=False, emission_mode=5, DCpack_treatment=treatment,
        )
        result = ct.solve_thermalization_problem(
            solver, ct.CosmologyParameters(), heat, verbosity=-1,
        )
        self.assertEqual(result.run_configuration["heating"]["DCpack_treatment"], treatment)
        self.assertAlmostEqual(result.get_z()[-1], solver.ze)
        # Fraction of the input energy left in the distortion for this injection.
        self.assertAlmostEqual(result.Jd, 0.14896, delta=2e-4)
        self.assertTrue(np.all(np.isfinite(result.get_Drho())))
        intensity = result.get_DI_N()
        self.assertTrue(np.all(np.isfinite(intensity)))
        return intensity

    def test_gould_and_compensating_y(self):
        # A smooth injection leaves very similar spectra when photons supply the DC energy.
        # The pair kernel must still be distinguishable from the prescribed Y response.
        gould = self.final_intensity("gould")
        compensated = self.final_intensity("emissivity_Y")
        difference = np.max(np.abs(gould - compensated)) / np.max(np.abs(compensated))
        self.assertGreater(difference, 1e-7)
        self.assertLess(difference, 2e-4)

    def test_thermal_exchange(self):
        # Both settings exchange energy with the electrons. Only the spectrum
        # of the compensating hard photons differs for a given plasma state.
        full = self.final_intensity("full")
        compensated = self.final_intensity("full_Y")
        difference = np.max(np.abs(full - compensated)) / np.max(np.abs(full))
        self.assertGreater(difference, 1e-7)
        self.assertLess(difference, 2e-4)


if __name__ == "__main__":
    unittest.main()
