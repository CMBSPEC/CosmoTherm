"""Thermalization emission settings and DCpack pair kernel regressions."""

import pickle
import tempfile
import unittest
from pathlib import Path

import numpy as np

import cosmotherm as ct


class DCpackTest(unittest.TestCase):
    def test_treatments(self):
        heat = ct.HeatingParameters()
        self.assertEqual(heat.emission_mode, 0)
        self.assertEqual(heat.DC_treatment, "G0_rel+H_rel")
        self.assertEqual(heat.BR_treatment, "BR_rel")
        heat.DC_treatment = "G0_rel + H_rel"
        self.assertEqual(heat.DC_treatment, "G0_rel+H_rel")

        for dc in ("G0", "G0_rel", "H_rel", "G0_rel+H_rel", "DCpack:DC-equivalent"):
            for br in ("BR", "BR_rel", "BRpack"):
                heat = ct.HeatingParameters(DC_treatment=dc, BR_treatment=br)
                saved = pickle.loads(pickle.dumps(heat))
                self.assertEqual((saved.DC_treatment, saved.BR_treatment), (dc, br))

    def test_legacy_presets(self):
        for mode, dc, br in (
            (-1, "off", "off"),
            (0, "G0_rel+H_rel", "BR_rel"),
            (1, "G0_rel+H_rel", "off"),
            (2, "off", "BR_rel"),
            (3, "off", "BRpack"),
            (4, "G0_rel+H_rel", "BRpack"),
        ):
            heat = ct.HeatingParameters(emission_mode=mode)
            self.assertEqual((heat.DC_treatment, heat.BR_treatment), (dc, br))
            heat = pickle.loads(pickle.dumps(heat))
            heat.emission_mode = 0
            self.assertEqual((heat.DC_treatment, heat.BR_treatment), ("G0_rel+H_rel", "BR_rel"))

        heat = ct.HeatingParameters(DC_treatment="DCpack:full", emission_mode=-1)
        self.assertEqual((heat.DC_treatment, heat.BR_treatment), ("DCpack:full", "off"))
        heat.BR_treatment = "BRpack"
        heat.emission_mode = 1
        self.assertEqual((heat.DC_treatment, heat.BR_treatment), ("DCpack:full", "BRpack"))
        heat.DC_treatment = "off"
        heat.BR_treatment = ""
        self.assertEqual((heat.DC_treatment, heat.BR_treatment), ("off", "off"))

    def test_runfile_overrides(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "test.ini"

            def read(settings):
                path.write_text("runmode = default\n" + settings)
                heat = ct.read_parameter_file(str(path))["heating_parameters"]
                return heat.emission_mode, heat.DC_treatment, heat.BR_treatment

            legacy = (0, "G0_rel+H_rel", "BR_rel")
            self.assertEqual(read(""), legacy)
            self.assertEqual(read("emission/absorption mode = 0"), legacy)
            self.assertEqual(read("DC treatment = \nBR treatment = "), legacy)
            self.assertEqual(read("DC treatment = DCpack:emissivity_Y"),
                             (0, "DCpack:emissivity_Y", "BR_rel"))
            self.assertEqual(read("loop: pcallid = DC treatment"), legacy)
            self.assertEqual(read("emission/absorption mode = 4\nDC treatment = off"),
                             (4, "off", "BRpack"))
            self.assertEqual(read("BR treatment = off\nemission/absorption mode = 0"),
                             (0, "G0_rel+H_rel", "off"))
            self.assertEqual(read("emission/absorption mode = -2\nDC treatment = G0_rel + H_rel"),
                             (-2, "G0_rel+H_rel", "off"))
            self.assertEqual(read("DC treatment = DCpack:gould\nBR treatment = BR"),
                             (0, "DCpack:gould", "BR"))
            self.assertEqual(read("emission/absorption mode = 1\nBR treatment = BRpack"),
                             (1, "G0_rel+H_rel", "BRpack"))
            self.assertEqual(read("DC treatment = off\nBR treatment = off"), (0, "off", "off"))
            for bad in ("emission/absorption mode = DC", "emission/absorption mode = 5",
                        "DC treatment = G0+bad", "BR treatment = bad"):
                with self.assertRaises(ValueError):
                    read(bad)

    def final_intensity(self, treatment):
        solver = ct.SolverParameters(
            solver="PDE-non-linear", zs=3e6, ze=1e4, xmin=1e-5, xmax=150, npts=6000, zlate=0.0,
            do_temperature_shift=True, eps_dis=1e-12,
        )
        heat = ct.HeatingParameters(
            heating_mode=3, f_h=1e-5, z_h=2.5e6, variable="redshift",
            include_Hubble=False, DC_treatment="DCpack:" + treatment,
        )
        result = ct.solve_thermalization_problem(
            solver, ct.CosmologyParameters(), heat, verbosity=-1,
        )
        settings = result.run_configuration["heating"]
        self.assertEqual(settings["DC_treatment"], "DCpack:" + treatment)
        self.assertEqual(settings["BR_treatment"], "BR_rel")
        self.assertNotIn("DCpack_treatment", settings)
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
