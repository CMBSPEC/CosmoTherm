"""Low-redshift model-3 regression; requires an installed build of this checkout.

Run with: python -m unittest discover -s python/tests -p 'test_21cm.py' -v
"""

from pathlib import Path
import tempfile
import unittest

import numpy as np

import cosmotherm as ct


class Global21cmTest(unittest.TestCase):
    def test_complete_reionization_through_z5(self):
        # The old log-cubic XHI interpolation exceeded 43 near z=7.2, driving
        # Xe and Te negative and producing 16 NaN spin/brightness samples.
        with tempfile.TemporaryDirectory() as folder:
            solver = ct.SolverParameters(zs=100, ze=5, npts=2000,
                                         write_outputs=1, path=folder)
            cosmology = ct.CosmologyParameters(reion_model=3, model_21cm=True)
            result = ct.solve_thermalization_problem(
                solver, cosmology, ct.HeatingParameters(heating_mode=0), verbosity=-1,
            )
            z = result.get_z()
            self.assertAlmostEqual(z[-1], solver.ze)
            self.assertTrue(np.all(result.get_Te() > 0))
            for name in ("XHI", "XHII", "Xe"):
                values = getattr(result, "get_" + name)()
                self.assertTrue(np.all(np.isfinite(values)), name)
                self.assertTrue(np.all(values >= -1e-10), name)
            self.assertTrue(np.all(result.get_XHI() <= 1.0))
            self.assertTrue(np.all(result.get_XHII() <= 1.0))

            signal = result.get_21cm()
            self.assertGreater(len(signal["z"]), 1)
            self.assertEqual(signal["z"].shape, signal["dTb"].shape)
            self.assertAlmostEqual(signal["z"][-1], solver.ze)
            self.assertTrue(np.all(np.isfinite(signal["dTb"])))

            # TS is available only in the native diagnostics, not get_21cm().
            path = next(Path(folder).glob("PDE-non-linear/Global_21cm_modelling*.dat"))
            native = np.loadtxt(path)
            self.assertTrue(np.all(np.isfinite(native)))
            self.assertTrue(np.all(native[:, 2:4] > 0), "gas and spin temperatures")


if __name__ == "__main__":
    unittest.main()
