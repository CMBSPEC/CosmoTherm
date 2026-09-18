"""Run with the installed package's Python interpreter.

This checks installation and native data access, not scientific accuracy.
"""

from importlib.metadata import version
from pathlib import Path
import os
import re
import subprocess
import sys
import tempfile

import cosmotherm as ct
import numpy as np
import scipy.interpolate


def check_frequency_hierarchy():
    # Background FH uses its own output switches and refreshes cosmology per run.
    parameters = ct.FHParameters(ode_def="yn_system", yn_max=5,
        heating_mode="Gaussian_heating", Drho_rho=1e-5, z_heat=1e5,
        relative_width_heat=0.01, zs=1.1e5, ze=9e4, zpts=20,
        state_file=1, spectrum_file=1, custom_outputs=["mu_bg"])
    cosmology = ct.CosmologyParameters()
    with tempfile.TemporaryDirectory() as workdir:
        previous = Path.cwd()
        try:
            os.chdir(workdir)  # FH data must not depend on the working directory.
            first = ct.solve_frequency_hierarchy(parameters, cosmology)
            h100 = cosmology.h100
            cosmology.h100 = 0.72
            changed = ct.solve_frequency_hierarchy(parameters, cosmology)
            cosmology.h100 = h100
            repeated = ct.solve_frequency_hierarchy(parameters, cosmology)
            for name, values in first["state"]["full"].items():
                np.testing.assert_array_equal(values, repeated["state"]["full"][name])
            assert not np.array_equal(first["state"]["full"]["mu_bg"], changed["state"]["full"]["mu_bg"])
            assert np.shares_memory(first["state"]["full"]["mu_bg"], first["state"]["computation-basis"]["mu"])
            for spectrum in first["spectra"].values():
                assert spectrum["x"].shape == spectrum["DI"].shape
                assert np.isfinite(spectrum["DI"]).all()
            parameters.state_file = 0
            parameters.custom_outputs = []
            final = ct.solve_frequency_hierarchy(parameters, cosmology)
            assert "state" not in final and "spectra" in final
            assert not list(Path(workdir).iterdir())
            # FH archives retain the same tables and shared columns as live runs.
            for state_flag, spectrum_flag in ((1, 1), (0, 1), (1, 0), (0, 0)):
                parameters.state_file, parameters.spectrum_file = state_flag, spectrum_flag
                parameters.custom_outputs = ["mu_bg"] if state_flag else []
                live = first if (state_flag, spectrum_flag) == (1, 1) else (
                    final if (state_flag, spectrum_flag) == (0, 1) else
                    ct.solve_frequency_hierarchy(parameters, cosmology))
                saved_path = ct.save_results(live, Path(workdir) / "fh-result")
                loaded = ct.load_results(saved_path)
                assert loaded.keys() == live.keys()
                assert loaded["run_configuration"] == live["run_configuration"]
                assert loaded["final_z"] == live["final_z"]
                for group in ("state", "spectra"):
                    for label, table in live.get(group, {}).items():
                        assert list(loaded[group][label]) == list(table)
                        for name, values in table.items():
                            np.testing.assert_array_equal(values, loaded[group][label][name])
                if state_flag:
                    assert loaded["state"]["full"]["mu_bg"] is loaded["state"]["computation-basis"]["mu"]
                    assert loaded["state"]["full"]["mu_bg"] is loaded["state"]["custom"]["mu_bg"]
                # Loaded FH dictionaries can be saved again directly.
                ct.save_results(loaded, saved_path)
            runfile = Path(workdir) / "fh.ini"
            runfile.write_text("runmode = Freq_hierarchy_sing\nFH: ode_def = yn_system\n"
                               "FH: zstart = 110000\nFH: zend = 90000\nFH: zpts = 20\n")
            parsed = ct.read_parameter_file(str(runfile))
            assert set(parsed) == {"fh_parameters", "cosmology_parameters"}
            assert isinstance(parsed["fh_parameters"], ct.FHParameters)
            assert parsed["fh_parameters"].zs == 110000
            # Additional-system inputs can be prepared before output support is added.
            anisotropy = ct.FHParameters(ode_def="yn_T_aniso_system", ksing=0.01,
                ell_max_FH=8, include_pol=False, pert_mode="CDM-iso",
                delta_e_model="tau_c-sigma_e", tau_r=0.2, sigma_r=0.1)
            anisotropy.perturbed_heating = False
            anisotropy_file = Path(workdir) / "anisotropy.ini"
            anisotropy_file.write_text(runfile.read_text().replace("yn_system", "yn_T_aniso_system") +
                "FH: ksing = 0.01\nFH: ell_max_FH = 8\nFH: include pol = 0\n"
                "FH: pert_mode = CDM-iso\nFH: delta_e_model = tau_c-sigma_e\n"
                "FH: tau_r = 0.2\nFH: sigma_r = 0.1\nFH: perturbed heating = 0\n")
            read_inputs = ct.read_parameter_file(str(anisotropy_file))["fh_parameters"]
            for name in ("ode_def", "ksing", "ell_max_FH", "include_pol", "pert_mode",
                         "delta_e_model", "tau_r", "sigma_r", "perturbed_heating"):
                assert getattr(read_inputs, name) == getattr(anisotropy, name)
            read_inputs.state_file = 0
            read_inputs.custom_outputs = ["theta_0", "mu_2", "y_0_1"]
            disabled = ct.solve_frequency_hierarchy(read_inputs, cosmology)
            assert "state" not in disabled
            read_inputs.spectrum_file = 1
            spectra_only = ct.solve_frequency_hierarchy(read_inputs, cosmology)
            assert "state" not in spectra_only
            expected_spectra = {basis + suffix
                for basis in ("computation-basis", "scattering-basis_rmax6", "observer-basis_rmax6")
                for suffix in ("", "_0", "_1", "_2")}
            assert set(spectra_only["spectra"]) == expected_spectra
            read_inputs.state_file = 1
            selected = ct.solve_frequency_hierarchy(read_inputs, cosmology)
            assert list(selected["state"]["custom"]) == ["z", "theta_0", "mu_2", "y_0_1", "a=1/(1+z)"]
            read_inputs.state_file = 1
            full = ct.solve_frequency_hierarchy(read_inputs, cosmology)
            for name in read_inputs.custom_outputs:
                np.testing.assert_array_equal(selected["state"]["custom"][name], full["state"]["full"][name])
            # Python deliberately retains total theta, unlike native text multipoles.
            np.testing.assert_array_equal(full["state"]["scattering-basis_2"]["theta"], full["state"]["full"]["theta_2"])
            np.testing.assert_array_equal(full["state"]["scattering-basis"]["theta"], full["state"]["full"]["theta_bg"])
            loaded = ct.load_results(ct.save_results(selected, Path(workdir) / "selected"))
            for name, spectrum in spectra_only["spectra"].items():
                assert np.isfinite(spectrum["DI"]).all()
                np.testing.assert_array_equal(spectrum["DI"], selected["spectra"][name]["DI"])
                np.testing.assert_array_equal(spectrum["DI"], loaded["spectra"][name]["DI"])
                np.testing.assert_array_equal(spectrum["x"], loaded["spectra"][name]["x"])
            np.testing.assert_array_equal(loaded["state"]["custom"]["mu_2"], selected["state"]["custom"]["mu_2"])
            requested = ["theta_0", "scattering:mu_2", "observer:r1_0",
                         "scattering:theta_2", "observer:theta_0", "observer:y_bg"]
            read_inputs.state_file = 1
            read_inputs.custom_outputs = requested
            qualified = ct.solve_frequency_hierarchy(read_inputs, cosmology)
            assert "full" in qualified["state"] and "custom" in qualified["state"]
            custom = qualified["state"]["custom"]
            for name, table, column in (
                    ("scattering:mu_2", "scattering-basis_2", "mu"),
                    ("observer:r1_0", "observer-basis_0", "r1"),
                    ("scattering:theta_2", "scattering-basis_2", "theta"),
                    ("observer:theta_0", "observer-basis_0", "theta"),
                    ("observer:y_bg", "observer-basis", "y")):
                np.testing.assert_array_equal(custom[name], full["state"][table][column])
            archived = ct.load_results(ct.save_results(qualified, Path(workdir) / "qualified"))
            assert list(archived["state"]["custom"]) == ["z"] + requested + ["a=1/(1+z)"]
            np.testing.assert_array_equal(archived["state"]["custom"]["observer:r1_0"], custom["observer:r1_0"])
            anisotropy_file.write_text(anisotropy_file.read_text() +
                "FH: requested outputs = " + " ".join(requested) + "\n")
            assert ct.read_parameter_file(str(anisotropy_file))["fh_parameters"].custom_outputs == requested
            for invalid in ("unknown:mu_2", "observer:r999_0", "scattering:mu_999"):
                read_inputs.custom_outputs = [invalid]
                try:
                    ct.solve_frequency_hierarchy(read_inputs, cosmology)
                except ValueError:
                    pass
                else:
                    raise AssertionError("Invalid qualified state output accepted")
            # The native temperature source uses zcon internally, but the public
            # redshift remains z_heat, exactly as in its runfile key.
            runfile.write_text(runfile.read_text() +
                "FH: source_mode = Inject_T_shift\nFH: Drho_rho = 1e-5\n"
                "FH: z_heat = 100000\nFH: relative_width_heat = 0.01\n"
                "FH: T injection model = delta-initial\nFH: initial distortion = 1\n"
                "FH: state_file = 1\n")
            parsed = ct.read_parameter_file(str(runfile))
            source = ct.solve_frequency_hierarchy(**parsed)
            assert parsed["fh_parameters"].z_heat == 100000
            np.testing.assert_allclose(source["state"]["full"]["theta_bg"][0], -1e-5 / 4)
            direct = ct.FHParameters(**source["run_configuration"]["fh"])
            restored = ct.solve_frequency_hierarchy(direct, parsed["cosmology_parameters"])
            for name, values in source["state"]["full"].items():
                np.testing.assert_array_equal(values, restored["state"]["full"][name])
            runfile.write_text(runfile.read_text().replace("Inject_T_shift", "Dp_p_conversion") +
                "photon-conversion: zcon = 100000\nphoton-conversion: gamma_X = 1e-5\n")
            parsed = ct.read_parameter_file(str(runfile))
            dark = ct.solve_frequency_hierarchy(**parsed)
            used = dark["run_configuration"]["fh"]
            assert used["conversion_m_X"] > 0 and used["conversion_eps_X"] > 0
            assert np.isfinite(dark["state"]["full"]["mu_bg"]).all()
            # An epsilon-specified source must report its derived gamma too.
            mixing = parsed["fh_parameters"]
            mixing.conversion_gamma_X = 0
            mixing.conversion_eps_X = used["conversion_eps_X"]
            derived = ct.solve_frequency_hierarchy(mixing, parsed["cosmology_parameters"])
            assert derived["run_configuration"]["fh"]["conversion_gamma_X"] > 0
            assert mixing.conversion_gamma_X == 0  # Only the run's copy is updated.
            parameters.source_mode = "Acoustic_heating"
            try:
                ct.solve_frequency_hierarchy(parameters, cosmology)
            except ValueError:
                pass
            else:
                raise AssertionError("Unsupported FH source accepted")
        finally:
            os.chdir(previous)


def main():
    print("cosmotherm", version("cosmotherm"), "from", ct.__file__)
    # Notebook working directories must not shadow the installed native package.
    root = Path(__file__).resolve().parents[2]
    with tempfile.TemporaryDirectory() as outside:
        for directory in (root, root / "pyhton notebooks", root / "runfiles", Path(outside)):
            subprocess.run([sys.executable, "-c",
                            "import cosmotherm; from cosmotherm import _core"],
                           cwd=directory, check=True)
    cosmology = ct.CosmologyParameters(N_eff=2.95)
    assert cosmology.N_eff == 2.95
    cosmology.N_eff = 3.046
    assert cosmology.N_eff == 3.046
    # Internal native fields without supported runfile keys are not public inputs.
    for name in ("cs_beta", "conversion_zcon", "conversion_sig", "conversion_verbosity"):
        assert not hasattr(ct.HeatingParameters(), name)
        try:
            ct.HeatingParameters(**{name: 1})
        except ValueError:
            pass
        else:
            raise AssertionError(name + " was accepted as a public input")
    # A short evolution still initializes cosmology and loads native data tables.
    solver = ct.SolverParameters(zs=1.0e5, ze=9.99e4, npts=2000, write_outputs=-1)
    with tempfile.TemporaryDirectory() as workdir:
        previous = Path.cwd()
        try:
            os.chdir(workdir)
            result = ct.solve_thermalization_problem(
                solver, ct.CosmologyParameters(), ct.HeatingParameters(), verbosity=-1
            )
            configuration = result.run_configuration
            assert configuration["solver"]["write_outputs"] == -1
            # Snapshots are detached from both caller objects and returned dictionaries.
            solver.zs = 2e5
            configuration["solver"]["zs"] = 3e5
            assert result.run_configuration["solver"]["zs"] == 1e5
            solver.zs = 1e5
            for group, cls in (("solver", ct.SolverParameters),
                               ("cosmology", ct.CosmologyParameters),
                               ("heating", ct.HeatingParameters)):
                settings = result.run_configuration[group]
                expected_fields = {name for name, prop in vars(cls).items() if isinstance(prop, property)}
                assert set(settings) == expected_fields
                restored_parameters = cls(**settings)
                for name, value in settings.items():
                    assert getattr(restored_parameters, name) == value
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
            derived_columns = {"DI_N": 5, "DI_G": 6, "DI_GD": 7, "DI_MY": 12, "DI_GMY": 13}
            for name in derived_columns:
                values = getattr(result, "get_" + name)()
                assert values.shape == dnx.shape and np.isfinite(values).all(), name
            coefficients = result.get_GMY()
            assert set(coefficients) == {"D_T", "mu", "y"}
            for values in coefficients.values():
                assert values.shape == z.shape and np.isfinite(values).all()
            assert not list(Path(workdir).iterdir()), "Unexpected solver output files"

            # NPZ keeps full selected histories but defaults to one raw spectral row.
            for level in (1, 2, 3, 4):
                path = ct.save_results(result, Path(workdir) / f"level{level}", write_outputs=level)
                loaded = ct.load_results(path)
                assert loaded.run_configuration == result.run_configuration
                with np.load(path, allow_pickle=False) as archive:
                    assert archive["Dnx"].shape == (1, len(x))
                    assert ("Te" in archive) == (level >= 2)
                    assert ("DG21_G21" in archive) == (level >= 3)
                np.testing.assert_array_equal(loaded.get_Dnx(), dnx[-1:])
                np.testing.assert_array_equal(loaded.spectrum_z, z[-1:])
                np.testing.assert_array_equal(loaded.get_z(), z)
                np.testing.assert_array_equal(loaded.DI, result.DI)
                np.testing.assert_array_equal(loaded.nu, result.nu)
                for name in derived_columns:
                    np.testing.assert_array_equal(getattr(loaded, "get_" + name)(),
                                                  getattr(result, "get_" + name)()[-1:])
                if level >= 2:
                    np.testing.assert_array_equal(loaded.get_Te(), result.get_Te())
                    np.testing.assert_allclose(loaded.get_Te([z[len(z)//2]]),
                                               result.get_Te([z[len(z)//2]]))
                else:
                    assert not hasattr(loaded, "get_Te")
                assert loaded.get_21cm()["z"].size == 0
                for key, values in loaded.get_GMY().items():
                    np.testing.assert_array_equal(values, result.get_GMY()[key][-1:])
            path = ct.save_results(result, Path(workdir) / "all.npz", spectra="all", write_outputs=3)
            loaded = ct.load_results(path)
            np.testing.assert_array_equal(loaded.get_Dnx(), dnx)
            np.testing.assert_array_equal(loaded.spectrum_z, z)
            np.testing.assert_array_equal(loaded.get_DI_GMY(), result.get_DI_GMY())
            np.testing.assert_allclose(loaded.get_Dnx([z[len(z)//2]]),
                                       result.get_Dnx([z[len(z)//2]]))
            assert result.get_Dnx().shape == dnx.shape  # Saving leaves the live result intact.

            # Direct decay-energy input must follow the native reader's f_X seed.
            assert not Path("temp/test_Hubble.dat").exists()
            decay = ct.HeatingParameters(heating_mode=2, z_X=1e5, Drho_rho=1e-6)
            decay_result = ct.solve_thermalization_problem(
                solver, ct.CosmologyParameters(), decay, verbosity=-1
            )
            assert decay.f_X == 0.0  # Startup changes only the working copy.
            assert decay_result.run_configuration["heating"]["f_X"] == decay.z_X
            assert np.isfinite(decay_result.get_Dnx()).all()
            assert decay_result.f_X > 0.0
            assert not Path("temp/test_Hubble.dat").exists()

            # Level 0 now reaches native code unchanged: report, but no spectra.
            report_solver = ct.SolverParameters(zs=100, ze=99.5, zlate=99.75, npts=2000,
                                               write_outputs=0, path=str(Path(workdir) / "report"))
            report = ct.solve_thermalization_problem(
                report_solver, ct.CosmologyParameters(), ct.HeatingParameters(), verbosity=-1
            )
            assert report.run_configuration["solver"]["write_outputs"] == 0
            # Native report includes both fields: one Python setting must control both.
            info = next((Path(workdir) / "report" / "run_info").glob("parameter_info*")).read_text()
            assert [float(value) for value in re.findall(r"\bzlate\s*=\s*([^\s]+)", info)] == [99.75, 99.75]
            assert report.run_configuration["solver"]["zlate"] == 99.75
            assert "zlate" not in report.run_configuration["heating"]
            assert np.isfinite(report.get_Dnx()).all()
            assert not list((Path(workdir) / "report").rglob("Dn_final*"))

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
            conditional = ct.load_results(ct.save_results(
                result, Path(workdir) / "conditional.npz", write_outputs=1))
            np.testing.assert_array_equal(conditional.get_Xe(), result.get_Xe())
            np.testing.assert_array_equal(conditional.dXHI1s_dz_phot, result.dXHI1s_dz_phot)
            np.testing.assert_array_equal(conditional.get_DI_N(), result.get_DI_N()[-1:])
            spectrum = np.loadtxt(next(Path(solver.path).rglob("Dn_final*")))
            np.testing.assert_allclose(result.nu, spectrum[:, 8], rtol=1e-14, atol=0)
            np.testing.assert_allclose(result.DI, spectrum[:, 11], rtol=1e-14, atol=0)
            for name, col in derived_columns.items():
                values = getattr(result, "get_" + name)()
                assert values.shape == result.get_Dnx().shape, name
                reference = spectrum[:, col]
                np.testing.assert_allclose(values[-1], reference, rtol=1e-12,
                    atol=1e-12 * np.max(np.abs(reference)), err_msg=name)
            spectrum_path = next(Path(solver.path).rglob("Dn_final*"))
            header = next(line for line in spectrum_path.read_text().splitlines()
                          if "decomposition =" in line)
            # Native header says D_T,y,mu but writes D_T,mu,y.
            native_fit = np.fromstring(header.split("=", 1)[1], sep=" ")
            fitted = result.get_GMY()
            np.testing.assert_allclose([fitted[key][-1] for key in ("D_T", "mu", "y")],
                                       native_fit, rtol=1e-12, atol=1e-25)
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
    # An exact mixed G/mu/y spectrum checks coefficient names, signs and all epochs.
    synthetic = ct.CTSolution()
    x = np.geomspace(0.01, 40.0, 300)
    g = x * np.exp(-x) / (-np.expm1(-x))**2
    m = g * (0.4561442592067353 - 1/x)  # Native alpha_mu (Definitions.h).
    yshape = g * (x / np.tanh(x/2) - 4)
    expected = np.array([[2e-5, -3e-6, 4e-7], [-1e-5, 5e-6, -2e-7], [0, 0, 0]])
    synthetic.x = x.tolist()
    synthetic.z = [100.0, 10.0, 0.0]
    synthetic.Tg = [2.7255 * (1 + z) for z in synthetic.z]
    synthetic.Dnx = (expected @ np.array([g, m, yshape])).tolist()
    fitted = synthetic.get_GMY()
    np.testing.assert_allclose(np.column_stack([fitted[key] for key in ("D_T", "mu", "y")]),
                               expected, rtol=1e-10, atol=1e-19)
    np.testing.assert_allclose(synthetic.get_DI_GMY(), synthetic.get_DIx(), rtol=1e-10, atol=1e-9)
    np.testing.assert_allclose(synthetic.get_DI_GD(), synthetic.get_DI_MY(), rtol=1e-10, atol=1e-9)
    # Returned coefficient arrays own their data; edits do not alter subsequent fits.
    fitted["mu"][:] = 0
    np.testing.assert_allclose(synthetic.get_GMY()["mu"], expected[:, 1], rtol=1e-10, atol=1e-19)
    synthetic.Dnx = [[0.0]]
    for name in ("get_GMY", "get_DI_N", "get_DI_G", "get_DI_GD", "get_DI_MY", "get_DI_GMY"):
        try:
            getattr(synthetic, name)()
        except ValueError:
            pass
        else:
            raise AssertionError(name + " accepted mismatched spectrum dimensions")
    # Interpolation must preserve axis/query order and never silently extrapolate.
    sample = ct.CTSolution()
    sample.z = [2.0, 0.0, 1.0]
    sample.x = [3.0, 1.0, 2.0]
    sample.Dnx = [[2*z + 3*x for x in sample.x] for z in sample.z]
    zq, xq = np.array([1.5, 0.0, 1.5]), np.array([2.5, 1.0])
    np.testing.assert_allclose(sample.get_Dnx(zq, xq),
                               2*zq[:, None] + 3*xq[None, :], atol=1e-13)
    for zq, xq in (([-0.1], [2.0]), ([1.0], [4.0]), ([np.nan], [2.0])):
        try:
            sample.get_Dnx(np.array(zq), np.array(xq))
        except ValueError:
            pass
        else:
            raise AssertionError("Spectral interpolation accepted invalid queries")
    sample.z = [2.0, 1.0, 1.0]
    try:
        sample.get_Dnx(np.array([1.5]))
    except ValueError:
        pass
    else:
        raise AssertionError("Spectral interpolation accepted duplicate grid points")
    # 1D histories still use log(z); zero redshift and single-point histories
    # remain available raw but cannot be interpolated with that convention.
    for grid in ([1.0], [2.0, 0.0], [2.0, 2.0]):
        sample.z = grid
        sample.Te = [10.0] * len(grid)
        np.testing.assert_array_equal(sample.get_Te(), sample.Te)
        try:
            sample.get_Te(np.array([1.0]))
        except ValueError:
            pass
        else:
            raise AssertionError("Invalid log-redshift interpolation grid accepted")
    check_frequency_hierarchy()
    print("Installed package, array access and native data smoke check passed")


if __name__ == "__main__":
    main()
