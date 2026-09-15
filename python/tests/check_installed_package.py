"""Run with the installed package's Python interpreter.

This checks installation and native data access, not scientific accuracy.
"""

from importlib.metadata import version
from pathlib import Path
import os
import tempfile

import cosmotherm as ct
import numpy as np
import scipy.interpolate


def main():
    print("cosmotherm", version("cosmotherm"), "from", ct.__file__)
    # A short evolution still initializes cosmology and loads native data tables.
    solver = ct.SolverParameters(zs=1.0e5, ze=9.99e4, npts=2000, write_outputs=0)
    with tempfile.TemporaryDirectory() as workdir:
        previous = Path.cwd()
        try:
            os.chdir(workdir)
            result = ct.solve_thermalization_problem(
                solver, ct.CosmologyParameters(), ct.HeatingParameters(), verbosity=-1
            )
            z, x, dnx = result.get_z(), result.get_x(), result.get_Dnx()
            assert len(z) > 0 and len(x) > 0
            assert dnx.shape == (len(z), len(x))
            assert np.isfinite(dnx).all()
            assert np.isfinite(result.get_Te()).all()
            assert result.solver_mode == solver.solver
            assert result.nu.shape == result.DI.shape == x.shape
            assert np.isfinite(result.nu).all() and np.isfinite(result.DI).all()
            np.testing.assert_allclose(result.Tg_Tz, result.Tg[-1] / result.Tz[-1])
            np.testing.assert_allclose(result.Te_Tg, result.Te[-1] / result.Tg[-1])
            for field in ("Drho_rho_inj", "Drho_rho_d", "f_X", "Jmu", "Jd", "JN", "Jrho", "JrhoN"):
                assert isinstance(getattr(result, field), float)
            assert not list(Path(workdir).iterdir()), "Unexpected solver output files"

            history_columns = {
                "Temperatures": {4: "Tg_rho", 5: "Tg_N", 18: "Te_bg"},
                "ye": {1: "ye", 2: "Dye", 3: "yg"},
                "Heating_rates": dict(enumerate((
                    "drhodlnz_external", "drhodlnz_Hubble", "drhodlnz_CS",
                    "drhodlnz_em", "drhodlnz_Lyc", "drhodlnz_reion",
                    "drhodlnz_low", "drhodlnz_high_heat"), start=1)),
                "Energies": {1: "DG21_G21", 2: "DG31_G31", 3: "DT_Tg_shift_tot",
                             4: "DTg_Tz_rho_in", 5: "DTg_Tz_N_in"},
                "Xi": {3: "Xe_bg", 4: "Te_Tg_bg"},
            }
            extra_fields = ("Drho", "DTg_Tg_N", "DTg_Tg_rho", "Idc",
                            "dXHI1s_dz_phot", "dXHeI1s_dz_phot", "dXHeII1s_dz_phot")
            fields = list(extra_fields) + [
                name for columns in history_columns.values() for name in columns.values()
            ]
            for name in fields:
                values = np.asarray(getattr(result, name))
                assert values.shape == z.shape, name
                assert np.isfinite(values).all(), name

            # Nonzero distortion exercises native moments and effective temperatures.
            solver.write_outputs = 3
            solver.path = str(Path(workdir) / "reference")
            result = ct.solve_thermalization_problem(
                solver, ct.CosmologyParameters(),
                ct.HeatingParameters(heating_mode=6, mu_in=1e-5,
                                     evolve_Xe=True, include_Lyc_absorption=True), verbosity=-1
            )
            spectrum = np.loadtxt(next(Path(solver.path).rglob("Dn_final*")))
            np.testing.assert_allclose(result.nu, spectrum[:, 8], rtol=1e-14, atol=0)
            np.testing.assert_allclose(result.DI, spectrum[:, 11], rtol=1e-14, atol=0)
            for prefix, columns in history_columns.items():
                table = np.loadtxt(next(Path(solver.path).rglob(prefix + ".*")), ndmin=2)
                # Native history files omit the first collected sample (header-only write).
                rows = np.abs(result.get_z()[:, None] - table[:, 0]).argmin(axis=0)
                np.testing.assert_allclose(result.get_z()[rows], table[:, 0], rtol=1e-14)
                for col, name in columns.items():
                    np.testing.assert_allclose(np.asarray(getattr(result, name))[rows],
                                               table[:, col], rtol=1e-13, atol=1e-30,
                                               err_msg=name)
            temperatures = np.loadtxt(next(Path(solver.path).rglob("Temperatures.*")), ndmin=2)
            rows = np.abs(result.get_z()[:, None] - temperatures[:, 0]).argmin(axis=0)
            # Divide columns to cancel the dimensional temperature factor.
            np.testing.assert_allclose(
                temperatures[:, 21] / temperatures[:, 20],
                (np.asarray(result.Tg)[rows] / np.asarray(result.Tz)[rows])**2
                * np.asarray(result.Idc)[rows] / (4 * np.pi**4 / 15), rtol=1e-13)
            atoms = np.loadtxt(next(Path(solver.path).rglob("Xe_Xp_etc.*")),
                               usecols=(0, 13, 14, 15), ndmin=2)
            rows = np.abs(result.get_z()[:, None] - atoms[:, 0]).argmin(axis=0)
            # This native writer uses only six significant digits.
            np.testing.assert_allclose(result.get_z()[rows], atoms[:, 0], rtol=1e-5)
            for col, name in enumerate(extra_fields[-3:], start=1):
                np.testing.assert_allclose(np.asarray(getattr(result, name))[rows],
                                           atoms[:, col], rtol=1e-5, atol=1e-30)
            for shift, moment, power in (("DTg_Tg_N", "DG21_G21", 1/3),
                                         ("DTg_Tg_rho", "DG31_G31", 1/4)):
                np.testing.assert_allclose(getattr(result, shift),
                    np.expm1(power * np.log1p(getattr(result, moment))), rtol=1e-10, atol=1e-25)
            for name in extra_fields:
                assert np.isfinite(getattr(result, name)).all(), name

        finally:
            os.chdir(previous)
    print("Installed package, array access and native data smoke check passed")


if __name__ == "__main__":
    main()
