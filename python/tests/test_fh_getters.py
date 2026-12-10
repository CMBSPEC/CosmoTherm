"""Unequal FH cutoffs, native-file agreement and NPZ compatibility.

Run after installing this checkout:
    python -m unittest discover -s python/tests -p 'test_fh_getters.py' -v
"""

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

import cosmotherm as ct


def stored_tables(theta_max=4, fh_max=8):
    """A legacy result with complete raw histories but only full basis blocks."""
    z = np.array([1000.0, 900.0, 800.0])
    a = 1.0 / (1.0 + z)
    full = {"a=1/(1+z)": a, "z": z, "phi": z * 1e-7}
    for ell in [None, *range(max(theta_max, fh_max) + 1)]:
        suffix = "_bg" if ell is None else f"_{ell}"
        if ell is None or ell <= theta_max:
            full["theta" + suffix] = z * 1e-6
        if ell is None or ell <= fh_max:
            full["y_0" + suffix] = z * 1e-8
            full["y_1" + suffix] = z * 2e-9
            full["mu" + suffix] = z * 3e-9
    states = {"full": full}
    for ell in [None, *range(min(theta_max, fh_max) + 1)]:
        suffix = "_bg" if ell is None else f"_{ell}"
        label = "" if ell is None else f"_{ell}"
        states["computation-basis" + label] = {
            "a=1/(1+z)": a, "theta": full["theta" + suffix],
            "y": full["y_0" + suffix], "y1": full["y_1" + suffix],
            "mu": full["mu" + suffix],
        }
    converted = {"a=1/(1+z)": a, "theta": z * 2e-6, "mu": z * 4e-9}
    states["observer-basis_2"] = converted
    return {"state": states, "spectra": {}, "final_z": z[-1],
            "run_configuration": {"fh": {"ell_max_theta": theta_max,
                                         "ell_max_FH": fh_max}}}


class FHGettersTest(unittest.TestCase):
    def test_distortions_beyond_temperature_cutoff(self):
        tables = stored_tables()
        result = ct.FHSolution(tables)
        self.assertEqual(result.get_names(ell=8), ["y", "y1", "mu"])
        for name, raw in (("y", "y_0_8"), ("y1", "y_1_8"), ("mu", "mu_8")):
            np.testing.assert_array_equal(result.get_coefficients(name, ell=8),
                                          tables["state"]["full"][raw])
        self.assertEqual(result.get_coefficients(ell=8).shape, (3, 3))
        self.assertAlmostEqual(result.get_coefficients("mu", ell=8, z=900.0), 900.0 * 3e-9)
        self.assertEqual(result.get_coefficients("mu", ell=8, z=[1000.0, 800.0]).shape, (2,))
        with self.assertRaisesRegex(ValueError, "Unknown computation-basis coefficients"):
            result.get_coefficients("theta", ell=8)
        with self.assertRaisesRegex(ValueError, "get_coefficients"):
            result.get_state("mu_8")
        np.testing.assert_array_equal(result.get_state("phi"), tables["state"]["full"]["phi"])
        self.assertNotIn("computation-basis_8", tables["state"])
        values = result.get_coefficients("mu", ell=8)
        values[:] = 0.0
        self.assertTrue(np.all(result.get_coefficients("mu", ell=8) != 0.0))

    def test_temperature_beyond_distortion_cutoff(self):
        tables = stored_tables(theta_max=8, fh_max=4)
        result = ct.FHSolution(tables)
        self.assertEqual(result.get_names(ell=8), ["theta"])
        np.testing.assert_array_equal(result.get_coefficients("theta", ell=8),
                                      tables["state"]["full"]["theta_8"])
        with self.assertRaisesRegex(ValueError, "Unknown computation-basis coefficients"):
            result.get_coefficients("mu", ell=8)

    def test_existing_blocks_and_converted_coverage(self):
        tables = stored_tables()
        result = ct.FHSolution(tables)
        self.assertEqual(result.get_names(ell=4), ["theta", "y", "y1", "mu"])
        np.testing.assert_array_equal(result.get_coefficients("mu", basis="observer", ell=2),
                                      tables["state"]["observer-basis_2"]["mu"])
        with self.assertRaisesRegex(ValueError, "available ell:.*2"):
            result.get_coefficients("mu", basis="observer", ell=8)
        with self.assertRaisesRegex(ValueError, "available ell:.*8"):
            result.get_coefficients("mu", ell=9)

    def test_new_and_legacy_archives(self):
        result = ct.FHSolution(stored_tables())
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "new.npz"
            ct.save_results(result, path)
            with np.load(path, allow_pickle=False) as archive:
                arrays = {name: archive[name] for name in archive.files}
            metadata = json.loads(arrays["metadata"].item())
            states = metadata["tables"]["state"]
            self.assertEqual(states["full"]["mu_8"], states["computation-basis_8"]["mu"])
            restored = ct.load_results(path)
            np.testing.assert_array_equal(restored.get_coefficients(ell=8),
                                          result.get_coefficients(ell=8))
            # Earlier writers omitted these basis tables but retained the raw state.
            for ell in range(5, 9):
                del states[f"computation-basis_{ell}"]
            arrays["metadata"] = json.dumps(metadata)
            legacy_path = Path(folder) / "legacy.npz"
            np.savez_compressed(legacy_path, **arrays)
            legacy = ct.load_results(legacy_path)
            self.assertEqual(legacy.get_names(ell=8), ["y", "y1", "mu"])
            np.testing.assert_array_equal(legacy.get_coefficients(ell=8),
                                          result.get_coefficients(ell=8))

    def test_native_full_state_agreement(self):
        with tempfile.TemporaryDirectory() as folder:
            parameters = ct.FHParameters(
                ode_def="yn_T_aniso_system", heating_mode="Gaussian_heating",
                Drho_rho=1e-5, z_heat=9.5e4, relative_width_heat=0.01,
                zs=1e5, ze=9e4, zpts=8, ksing=0.001, yn_max=0,
                ell_max_neutrino=4, ell_max_theta=4, ell_max_FH=8,
                path=folder, state_file=True, spectrum_file=False,
            )
            result = ct.solve_frequency_hierarchy(parameters, ct.CosmologyParameters(reion_model=0))
            native = ct.read_run(folder, "FH")["full_state"]
            self.assertEqual(result.get_names(ell=8), ["y", "mu"])
            self.assertNotIn("theta_8", native.columns)
            for name, raw in (("y", "y_0_8"), ("mu", "mu_8")):
                values = result.get_coefficients(name, ell=8)
                self.assertTrue(np.all(np.isfinite(values)))
                np.testing.assert_allclose(values, native[raw].to_numpy(), rtol=5e-6, atol=1e-50)
            archive_path = Path(folder) / "result.npz"
            ct.save_results(result, archive_path)
            restored = ct.load_results(archive_path)
            np.testing.assert_array_equal(restored.get_coefficients(ell=8),
                                          result.get_coefficients(ell=8))


if __name__ == "__main__":
    unittest.main()
