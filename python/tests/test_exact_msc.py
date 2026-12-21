"""High-redshift checks of the interpolated Compton scattering kernel."""

import unittest

import numpy as np

import cosmotherm as ct


class ExactMscTest(unittest.TestCase):
    def test_temperature_stencil_and_grid_reuse(self):
        # These short runs cross a temperature stencil boundary. The two grids have
        # equal lengths but require different CSpack tables in the same process.
        solver = ct.SolverParameters(
            solver="exact-Msc", zs=3e6, ze=2.98e6, npts=240, xmax=150,
            do_temperature_shift=True, eps_dis=1e-12,
        )
        heat = ct.HeatingParameters(
            heating_mode=3, f_h=1e-5, z_h=2.99e6, variable="redshift", include_Hubble=False,
        )
        # Reference values from independent runs with dense interpolation.
        for xmin, reference in ((1e-5, 0.9779008528), (2e-5, 0.9780323992)):
            solver.xmin = xmin
            result = ct.solve_thermalization_problem(solver, ct.CosmologyParameters(), heat, verbosity=-1)
            self.assertAlmostEqual(result.Jd, reference, delta=1e-6)
            self.assertTrue(np.isfinite(result.get_DI_N()).all())
            np.testing.assert_allclose(result.get_x(), np.geomspace(xmin, 150, 240), rtol=1e-13)

        # Returning to the hotter starting point uses the cached broad rows again.
        heat.smooth_PDE_grid = False
        repeat = ct.solve_thermalization_problem(solver, ct.CosmologyParameters(), heat, verbosity=-1)
        np.testing.assert_array_equal(result.get_DI_N(), repeat.get_DI_N())


if __name__ == "__main__":
    unittest.main()
