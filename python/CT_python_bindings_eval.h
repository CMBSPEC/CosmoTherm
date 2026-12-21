
//========================================================================================
// Author: Jiten Dhandha, original pyhton interface
// Last edited: August 2022
//========================================================================================
// 2026: Sara Evangelista, further development and extensions
//====================================================================================================================
// INCLUDES
//====================================================================================================================

//STL
#include<iostream>
#include<vector>
#include<string>
#include<sstream>
#include<stdexcept>
#include<cmath>
#include<filesystem>
#include<utility>
using namespace std;

//Pybind11
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/numpy.h>
namespace py = pybind11;

//Custom
#include<global_variables.h>
#include<global_functions.h>
#include<Cosmos.h>
#include<initial_setup.h>
#include<Solve_PDE.h>
#include<parser.h>

//====================================================================================================================
// MAIN SOLVING FUNCTIONS
//====================================================================================================================

// Python deliberately has its own small result type.  The native Results_Data can
// grow diagnostics for C++ files without changing the public Python interface.
struct py_Solution
{
    vector<double> z, x;
    // Redshifts of the Dnx rows. After a solve this equals z; a saved file may
    // keep fewer spectra (e.g. only the final one) while keeping the full z history.
    vector<double> z_spectra;
    // Stored flat, row by row: Dnx[i*x.size()+j] belongs to z_spectra[i] and x[j].
    // One continuous block lets Python view it as a (z, x) array without copying.
    vector<double> Dnx;
    vector<double> Tg, Te, Xe;
    // Also in the original interface: Tz = T0*(1+z); Drho = Te/Tg - 1 (named as in
    // the C++ history, not an energy density); ionization fractions per H or He.
    vector<double> Tz, Drho, XHI, XHII, XHeI, XHeII, XHeIII;
    // Final number-conserving intensity [Jy/sr], relative to the blackbody
    // with the same photon number.
    vector<double> DI_N;
    vector<double> z_21cm, dTb_21cm;
    // JSON freezes parameter values at solve time; caller objects may change later.
    string run_configuration_json="null";
    double Drho_rho_d=0.0, Jd=0.0;
    py_Solution() = default;
    explicit py_Solution(Results_Data&& results)
        : z(std::move(results.history.z)), x(std::move(results.history.x)),
          Tg(std::move(results.history.Tg)),
          Te(std::move(results.history.Te)), Xe(std::move(results.history.Xe)),
          Tz(std::move(results.history.Tz)), Drho(std::move(results.history.Drho)),
          XHI(std::move(results.history.XHI)), XHII(std::move(results.history.XHII)),
          XHeI(std::move(results.history.XHeI)), XHeII(std::move(results.history.XHeII)),
          XHeIII(std::move(results.history.XHeIII)),
          z_21cm(std::move(results.Sol21cm.za)),
          dTb_21cm(std::move(results.Sol21cm.dTba)),
          Drho_rho_d(results.Drho_rho_d), Jd(results.Jd)
    {
        z_spectra=z;
        const auto& rows=results.history.Dnx;
        if(rows.size()!=z.size())
            throw runtime_error("Native Dnx history does not have one row per redshift.");
        Dnx.reserve(z.size()*x.size());
        for(const auto& row : rows)
        {
            if(row.size()!=x.size())
                throw runtime_error("Native Dnx row does not match the frequency grid.");
            Dnx.insert(Dnx.end(), row.begin(), row.end());
        }
        // As the DI_N column of the C++ Dn_final file: the final Dn_x minus the
        // temperature shift to T_N, npl[x/(1+DT_T_N)] - npl[x].
        const auto& shifts=results.history.DTg_Tg_N;
        if(!shifts.empty())
        {
            double T=Tg.back()/(1.0+z.back());
            double fac=2.0*const_h/const_cl/const_cl/pow(const_h_kb/T, 3)*1.0e+23;
            const auto& final_row=rows.back();
            for(size_t i=0; i<x.size(); ++i)
                DI_N.push_back(fac*pow(x[i], 3)*(final_row[i]-temperature_shift_pre(x[i], shifts.back())));
        }
    }
};

// py_parameter_values is defined in CT_python_bindings_input.h.
py::dict py_run_configuration(const inputs_Solve_PDE& solver,
                              const py_CosmologyParameters& cosmology,
                              const initial_def_PDE_vars& heating)
{
    py::dict values;
    values["solver"]=py_parameter_values(py::cast(solver));
    values["cosmology"]=py_parameter_values(py::cast(cosmology));
    values["heating"]=py_parameter_values(py::cast(heating));
    return values;
}

void py_check_parameters(const inputs_Solve_PDE& SolverPars,
                         const py_CosmologyParameters& CosmoPars,
                         const initial_def_PDE_vars& HeatingPars)
{
    if(!std::isfinite(SolverPars.xmin) || !std::isfinite(SolverPars.xmax) ||
       !(0.0 < SolverPars.xmin && SolverPars.xmin < SolverPars.xmax))
        throw invalid_argument("Frequency bounds must be finite and satisfy 0 < xmin < xmax.");
    if(!std::isfinite(SolverPars.zs) || !std::isfinite(SolverPars.ze) ||
       !(0.0 <= SolverPars.ze && SolverPars.ze < SolverPars.zs))
        throw invalid_argument("Redshift bounds must be finite and satisfy 0 <= ze < zs.");
    if(SolverPars.npts < 2)
        throw invalid_argument("npts must be at least 2 (2000 or more is recommended).");

    if(HeatingPars.heating_mode < 0 || HeatingPars.heating_mode > 10)
        throw invalid_argument("Heating mode must be between 0 and 10.");

    const string emission_error=HeatingPars.emission_mode_error();
    if(!emission_error.empty()) throw invalid_argument(emission_error);

    // The native decay initializer exits the process on invalid lifetime/normalization.
    if(HeatingPars.heating_mode==2 &&
       (!std::isfinite(HeatingPars.z_X) || HeatingPars.z_X<=0.0 ||
        (HeatingPars.f_X==0.0 && HeatingPars.Drho_rho==0.0)))
        throw invalid_argument("Decay heating requires positive z_X and nonzero f_X or Drho_rho.");

    if(HeatingPars.include_photon_injection_decay)
    {
        const auto &p = HeatingPars.PIpars;
        if(!(p.Gamma_dec > 0.0 && p.x_dec > 0.0 && p.sig_dec > 0.0) ||
           (p.f_dec == 0.0 && p.DN_N == 0.0 && p.Drho_rho == 0.0))
            throw invalid_argument("Decay photon injection requires positive Gamma_dec, x_dec and sig_dec, and a nonzero normalization.");
    }
    if(HeatingPars.heating_mode == 8)
    {
        const auto &p = HeatingPars.SEpars;
        if(p.model != "decay" && p.model != "power" && p.model != "single")
            throw invalid_argument("soft_model must be decay, power or single.");
        if(p.emission_model != "M1" && p.emission_model != "M2")
            throw invalid_argument("soft_emission_model must be M1 or M2.");
        if(!(p.gamma < 4.0) || (p.emission_model == "M1" && !(p.xinj > 0.0)) ||
           (p.fdm == 0.0 && p.Drho_rho == 0.0) ||
           (p.model == "decay" && !(p.Gamma_inj > 0.0)) ||
           (p.model == "single" && !(p.zinj > 0.0)))
            throw invalid_argument("Soft emission requires a normalization, a valid injection scale and gamma < 4.");
    }
    if(HeatingPars.heating_mode == 9 &&
       !(HeatingPars.CSpars.Gmu > 0.0 && HeatingPars.CSpars.cur > 0.0))
        throw invalid_argument("Cosmic strings require positive cs_Gmu and cs_cur.");
    if(HeatingPars.heating_mode == 10)
    {
        const auto &p = HeatingPars.PCpars;
        if(p.con_case != "dark-photon" && p.con_case != "axion")
            throw invalid_argument("conversion_case must be dark-photon or axion.");
        if(!(p.m_X > 0.0 || p.zcon > 0.0) || !(p.eps_X > 0.0 || p.gamma_X > 0.0))
            throw invalid_argument("Photon conversion requires a positive mass or redshift and a positive mixing parameter.");
    }

     if(! (SolverPars.solver=="PDE" || SolverPars.solver=="PDE-non-linear" ||
         SolverPars.solver=="exact" || SolverPars.solver=="exact-Msc") )
        throw invalid_argument("Invalid solver setup.");

    if(HeatingPars.heating_mode==3)
        if(! (HeatingPars.variable_h=="time" || HeatingPars.variable_h=="redshift") )
            throw invalid_argument("Heating mode #3: Delta variable not allowed.");

     if(CosmoPars.Rec.reion_model<0 || CosmoPars.Rec.reion_model>5)
        throw invalid_argument("Invalid reionization model. Python currently supports models 0 through 5.");
    if(CosmoPars.P21cm.model_21cm && (CosmoPars.Rec.reion_model==1 || CosmoPars.Rec.reion_model==2))
        throw invalid_argument("21cm signal modelling is incompatible with reionization models 1 and 2.");
}

/*
Verbosity levels as follow:
 -1 : Suppresses all output
  0 : Inputs, start/finish
  1 : Inputs, global energetics, start/finish
  2 : Inputs, global energetics, each z, start/finish
  3 : Inputs, global energetics, each z, each step, start/finish
  4 : Inputs, global energetics, each z, each step, more of each step, start/finish
*/

py_Solution py_solve_thermalization_problem(const inputs_Solve_PDE& SolverPars,
                                         const py_CosmologyParameters& CosmoPars,
                                         const initial_def_PDE_vars& HeatingPars,
                                         int verbosity) {

    //Checking for errors here
    py_check_parameters(SolverPars, CosmoPars, HeatingPars);

    // Copy the Python inputs into the same configuration used by the executable.
    // Setup may adjust these copies without changing the original Python objects.
    Parameters_from_initfile parameters;
    parameters.runmode = "default";
    parameters.verbosity = verbosity;
    parameters.cosm_pars = CosmoPars;
    parameters.P21cm = CosmoPars.P21cm;
    // Reproduce native reader setup for every solve, including direct Python inputs.
    parameters.P21cm.reion = (CosmoPars.Rec.reion_model==3 || CosmoPars.Rec.reion_model==4);
    set_21cm_parameters(parameters.P21cm);
    parameters.SPDE_pars = SolverPars;
    parameters.path = SolverPars.path;
    parameters.addname = SolverPars.addname;
    parameters.SPDE_pars.def_PDE_vars = HeatingPars;
    // The native runfile's single zlate sets both integration and scattering switches.
    parameters.SPDE_pars.def_PDE_vars.zlate = SolverPars.zlate;
    const bool output_enabled = parameters.SPDE_pars.write_outputs >= 0;
    if(!output_enabled)
    {
        parameters.SPDE_pars.special_outputs = "none";
    }
    if(output_enabled)
    {
        // Native output filenames are formed by appending to this directory.
        if(parameters.path.empty()) throw invalid_argument("Output path must not be empty.");
        if(parameters.path.back() != '/') parameters.path += '/';
        parameters.SPDE_pars.path = parameters.path;
        // Unlike the native mkdir helper, report failure instead of continuing
        // without output. Also allow a new directory with missing parent folders.
        std::filesystem::create_directories(parameters.path);
    }
    if(verbosity >= 0)
    {
        if(output_enabled) cout << " File output enabled (level " << parameters.SPDE_pars.write_outputs << ")." << endl;
        else cout << " File output disabled: results are kept in memory only."
                  << " The configured output path shown below is inactive." << endl;
    }

    // The native reader applies these heating choices while reading the file.
    // Apply them to direct Python inputs too, before the common startup routine.
    auto &heating = parameters.SPDE_pars.def_PDE_vars;
    // Match the runfile reader: Drho_rho selects normalization by total energy.
    // f_X is a nonzero seed here; the native solver determines its physical value.
    if(heating.heating_mode == 2 && heating.Drho_rho != 0.0)
        heating.f_X=heating.z_X;
    if(heating.heating_mode == 8)
    {
        if(heating.SEpars.model == "single")
        {
            heating.z_h = heating.SEpars.zinj;
            heating.f_h = heating.SEpars.Drho_rho;
        }
        if(heating.SEpars.emission_model == "M2") heating.SEpars.xinj = 1.0;
    }

    // Conversion diagnostics follow the main verbosity, as in the native reader.
    if(heating.heating_mode == 10)
        heating.PCpars.verbosity = heating.PCpars_m.verbosity = verbosity;

    // Use the executable's recombination, cosmology, grid preparation and reporting.
    // set_startup_data calls update_settings after initializing cosmology.
    Cosmos cosm;
    set_startup_data(parameters, cosm);

    if(verbosity>=0) print_message(" Starting thermalization computation");
    parameters.SPDE_pars.RP.Set_verbosity_PDE_Solver(verbosity-1);

    // Capture startup adjustments before evolution. Native solver-internal derived
    // normalizations are separate final-result fields, not input parameters.
    py::dict configuration=py_run_configuration(
        parameters.SPDE_pars, py_CosmologyParameters(parameters.cosm_pars, parameters.P21cm),
        parameters.SPDE_pars.def_PDE_vars);
    configuration["verbosity"]=verbosity;
    configuration["working_directory"]=std::filesystem::current_path().string();
    configuration["scope"]="Exposed settings passed to the solver after startup; not solver caches or a checkpoint. External file contents are not embedded.";
    // These native driver controls are not exposed as parameter-object properties.
    py::dict controls;
    controls["setup"]=parameters.SPDE_pars.setup;
    controls["special_outputs"]=parameters.SPDE_pars.special_outputs;
    controls["solve_g_energetics"]=parameters.SPDE_pars.RP.solve_g_energetics;
    controls["num_jac_PDE"]=parameters.SPDE_pars.RP.num_jac_PDE;
    controls["Saha_recombination"]=parameters.cosm_pars.Saha_recombination;
    configuration["native_controls"]=controls;
    string configuration_json=py::module_::import("json").attr("dumps")(configuration).cast<string>();

    Results_Data results;
    Solve_Thermalization_Problem(parameters.SPDE_pars, cosm, results);

    if(verbosity>=0) print_message(" Thermalization computation complete");

    py_Solution solution(std::move(results));
    solution.run_configuration_json=std::move(configuration_json);
    return solution;
    
}
