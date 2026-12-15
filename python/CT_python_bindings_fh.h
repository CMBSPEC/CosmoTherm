//========================================================================================
// Author: Sara Evangelista
// Last edited: 2026
//========================================================================================
// Single FH solve. Keep FH-specific collection and bindings here;
// use the native solver, heating, basis conversion and spectrum builders.
#pragma once
#include <freq_hierarchy.hpp>
#include <spectral_shapes.hpp>
#include <xc_Imu_Jbb_treatment.hpp>

// These tables follow the native output column names. Each NumPy column owns
// its data, so returned results remain valid after the native solver is deleted.
py::dict py_fh_table(const vector<string>& header, const vector<vector<double>>& rows)
{
    py::dict table;
    for(size_t j=0; j<header.size(); ++j)
    {
        py::array_t<double> column(rows.size());
        auto values=column.mutable_unchecked<1>();
        for(size_t i=0; i<rows.size(); ++i) values(i)=rows[i][j];
        table[py::str(header[j])]=column;
    }
    return table;
}

// Native observers write files in their destructors. This separate observer
// always collects the histories returned to Python, independently of file output.
class py_FH_history : public FH_Observer
{
public:
    FH_solver& solver;
    vector<vector<double>> rows;
    // Raw columns copied directly; custom outputs may need basis conversion.
    vector<size_t> raw_columns;
    FH_requested_outputs custom_outputs;
    py_FH_history(FH_solver& source, const vector<size_t>& raw_column_indices, const vector<string>& output_names)
        : solver(source), raw_columns(raw_column_indices), custom_outputs(source.get_state_header(), output_names)
    { solver.add_observer(this); }
    ~py_FH_history() { solver.remove_observer(this); }
    void update(size_t, const FH_events& event) override
    {
        if(event==solver_start || event==solver_step)
        {
            auto state=solver.get_state();
            vector<double> row;
            for(auto column : raw_columns) row.push_back(state[column]);
            auto values=custom_outputs.evaluate(state, true); // Python retains total theta.
            row.insert(row.end(), values.begin(), values.end());
            rows.push_back(std::move(row));
        }
    }
};

// Python's FHParameters: the native FH settings plus the output folder and file
// ending, which the native code keeps outside FH_info (runfile "path for output"
// and "addition to filename at end"), as SolverParameters has them for thermalization.
struct py_FHParameters : FH_info
{
    string path="./outputs/", addname=".dat";   // native defaults (global_variables.cpp)
    py_FHParameters() = default;
    py_FHParameters(const FH_info& fh, const string& path, const string& addname)
        : FH_info(fh), path(path), addname(addname) {}
};

// Output folder for native files, as for thermalization: never empty, ends with '/'.
string py_fh_path(const py_FHParameters& p)
{
    if(p.path.empty()) throw invalid_argument("Output path must not be empty.");
    return p.path.back()=='/' ? p.path : p.path+"/";
}

void py_check_fh(const FH_info& p)
{
    if(p.ode_def=="yn_aniso_system")
        throw invalid_argument("yn_aniso_system is obsolete; use yn_T_aniso_system.");
    if((p.ode_def!="yn_system" && p.ode_def!="yn_T_aniso_system") || (p.source_mode!="no_source" && p.source_mode!="Inject_T_shift" && p.source_mode!="Dp_p_conversion"))
        throw invalid_argument("FH solving supports yn_system and yn_T_aniso_system with no_source, Inject_T_shift or Dp_p_conversion.");
    if(p.ode_def!="yn_system" && (!std::isfinite(p.ksing) || p.ksing<=0))
        throw invalid_argument("Anisotropy runs require positive finite ksing.");
    if(p.heating_mode!="no_heating" && p.heating_mode!="Gaussian_heating" && p.heating_mode!="Decay_heating")
        throw invalid_argument("FH heating_mode must be no_heating, Gaussian_heating or Decay_heating.");
    if(!std::isfinite(p.zs) || !std::isfinite(p.ze) || p.ze<=0 || p.zs<=p.ze || p.zpts<2)
        throw invalid_argument("FH requires finite 0 < ze < zs and zpts >= 2.");
    if(p.yn_max<0 || p.yn_max>15 || !py_does_file_exist(Komp_data+"Y"+to_string(p.yn_max)+"/MkF.dat"))
        throw invalid_argument("FH yn_max must have an available native matrix (0, 1, 3, 5, 7, 9, 11, 13, 15).");
    const vector<string> treatments={"xc_dc", "xc_dc_rel", "xc_br", "xc_corr", "no_emission"};
    if(!xc_Imu_Jbb_treatment::is_dc_br_treatment(p.xc_treatment) &&
       std::find(treatments.begin(), treatments.end(), p.xc_treatment)==treatments.end())
        throw invalid_argument("Unknown FH xc_treatment.");
    if(p.M_treatment!="analytical" && p.M_treatment!="numerical")
        throw invalid_argument("FH M_treatment must be analytical or numerical.");
    if(!std::isfinite(p.Drho_rho) || !std::isfinite(p.fdm))
        throw invalid_argument("FH heating amplitudes must be finite.");
    if(p.heating_mode=="Gaussian_heating" &&
       (!std::isfinite(p.z_heat) || p.z_heat<=0 || !std::isfinite(p.relative_width_heat) || p.relative_width_heat<=0))
        throw invalid_argument("Gaussian heating requires positive finite z_heat and relative_width_heat.");
    if(p.heating_mode=="Decay_heating" && (!std::isfinite(p.Gamma_X) || p.Gamma_X<=0))
        throw invalid_argument("Decay heating requires positive finite Gamma_X.");
    if(p.source_mode=="Dp_p_conversion")
    {
        if(!std::isfinite(p.m_dp) || !std::isfinite(p.zcon) || (p.m_dp<=0 && p.zcon<=0))
            throw invalid_argument("Dark-photon conversion requires positive conversion_m_X or conversion_zcon.");
        if(!std::isfinite(p.eps_dp) || !std::isfinite(p.gamma_dp) || !std::isfinite(p.Drho_rho_d) ||
           (p.eps_dp<=0 && p.gamma_dp<=0 && p.Drho_rho_d==0))
            throw invalid_argument("Set conversion_eps_X, conversion_gamma_X or conversion_Drho_rho_d.");
        if(!std::isfinite(p.relative_width_heat) || p.relative_width_heat<=0)
            throw invalid_argument("Dark-photon conversion requires positive finite relative_width_heat.");
    }
    if(p.source_mode=="Inject_T_shift")
    {
        if(p.model!="delta" && p.model!="delta-initial" && p.model!="power-law")
            throw invalid_argument("FH T injection model must be delta, delta-initial or power-law.");
        // The native source constructor requires nonzero Drho_rho even for power-law.
        if(p.Drho_rho==0 && !p.normalize_Dlnrho)
            throw invalid_argument("Inject_T_shift requires nonzero Drho_rho.");
        if(!std::isfinite(p.z_heat) || p.z_heat<0 || !std::isfinite(p.relative_width_heat) || p.relative_width_heat<0)
            throw invalid_argument("Temperature injection redshift and width must be finite and nonnegative.");
        if(p.model=="delta" && (p.z_heat==0 || p.relative_width_heat==0))
            throw invalid_argument("Delta temperature injection requires positive z_heat and relative_width_heat.");
        if(p.model=="power-law" && (!std::isfinite(p.beta) || !std::isfinite(p.zstart) || p.zstart<0))
            throw invalid_argument("Power-law temperature injection requires finite beta and nonnegative finite zstart.");
    }
}

py::dict py_solve_frequency_hierarchy(const py_FHParameters& input, const py_CosmologyParameters& cosmology, int verbosity)
{
    py_check_fh(input);
    if(cosmology.Rec.reion_model<0 || cosmology.Rec.reion_model>5 || cosmology.P21cm.model_21cm)
        throw invalid_argument("FH supports reionization models 0-5; global 21cm output is not part of this workflow.");
    Parameters_from_initfile pars;
    pars.runmode="Freq_hierarchy_sing";
    pars.verbosity=verbosity;
    pars.FH=input;
    pars.path=py_fh_path(input);
    pars.addname=input.addname;
    // One public redshift, matching the runfile's FH: z_heat. The native source
    // factory stores this same setting in zcon rather than the heating z_heat.
    if(pars.FH.source_mode=="Inject_T_shift") pars.FH.zcon=pars.FH.z_heat;
    pars.cosm_pars=cosmology;
    pars.P21cm=cosmology.P21cm;
    pars.P21cm.reion=(cosmology.Rec.reion_model==3 || cosmology.Rec.reion_model==4);
    set_21cm_parameters(pars.P21cm);
    // Same normalization default as the FH runfile reader.
    if(pars.FH.normalize_Dlnrho && pars.FH.Drho_rho==0) pars.FH.Drho_rho=1e-5;
    Cosmos cosm;
    set_startup_data(pars, cosm);
    // FH's process-wide cache checks only whether it was initialized, not which
    // cosmology it contains. Refresh for each solve, including a new runfile in
    // the same Python process. A separate executable launch starts a fresh cache.
    spline_cache::get_instance().initialise(cosm);
    FH_solver solver(create_ode_def(&pars, &cosm, pars.FH.ksing));
    solver.set_verbosity(verbosity);
    auto header=solver.get_state_header();
    for(const auto& name : input.custom_outputs)
        if(name.find(':')==string::npos && std::find(header.begin()+1, header.end(), name)==header.end())
            throw invalid_argument("Unknown FH requested output: "+name);
    vector<size_t> raw_columns={0};
    vector<string> saved_header={header[0]};
    for(size_t j=1; j<header.size(); ++j)
    { raw_columns.push_back(j); saved_header.push_back(header[j]); }
    vector<string> output_names;
    for(const auto& name : input.custom_outputs)
        if(name.find(':')!=string::npos)
        { output_names.push_back(name); saved_header.push_back(name); }
    py_FH_history history(solver, raw_columns, output_names);

    // File observers are independent of the Python collector. Their destructors
    // write the requested native tables, as in the command-line single-mode run.
    vector<std::unique_ptr<FH_Observer>> file_observers;
    string path, label;
    if(input.state_file || input.spectrum_file)
    {
        path=create_path(&pars);
        label=set_file_label(&pars);
    }
    if(input.state_file)
    {
        file_observers.push_back(std::make_unique<FH_full_state_observer>(
            &solver, path + "full_state" + pars.addname + label));
        file_observers.push_back(std::make_unique<FH_custom_state_observer>(
            &solver, path, label, pars.addname, pars.FH.custom_outputs));
    }
    if(input.spectrum_file)
        file_observers.push_back(std::make_unique<FH_full_spectrum_observer>(
            &solver, path + "full_spectrum" + pars.addname + label, pars.FH.M_treatment));

    solver.solve_system(pars.FH.zs, pars.FH.ze, pars.FH.zpts);
    // Write requested native files now, while the solver is still alive.
    file_observers.clear();
    py::dict result;
    py::dict configuration;
    configuration["fh"]=py_parameter_values(py::cast(py_FHParameters(pars.FH, pars.path, pars.addname)));
    configuration["cosmology"]=py_parameter_values(py::cast(py_CosmologyParameters(pars.cosm_pars, pars.P21cm)));
    result["run_configuration"]=configuration;
    result["final_z"]=solver.get_state()[0];
    {
        py::dict states;
        auto& rows=history.rows;
        // Keep the exact redshifts; 1/a-1 would add rounding errors.
        py::array_t<double> redshifts(rows.size());
        for(size_t i=0; i<rows.size(); ++i) redshifts.mutable_at(i)=rows[i][0];
        // Match full_state: its first column is scale factor, not redshift.
        for(auto& row : rows) row[0]=1.0/(1.0+row[0]);
        saved_header[0]="a=1/(1+z)";
        py::dict state=py_fh_table(saved_header, rows);
        {
            py::dict full;
            full["a=1/(1+z)"]=state["a=1/(1+z)"];
            full["z"]=redshifts;
            for(size_t j=1; j<header.size(); ++j) full[py::str(header[j])]=state[py::str(header[j])];
            states["full"]=full;
            vector<string> blocks={"_bg"};
            if(input.ode_def!="yn_system")
                for(int ell=0; ell<=max(input.ell_max_FH, 4); ++ell) blocks.push_back("_"+to_string(ell));
            for(const auto& suffix : blocks)
            {
                if(!state.contains(py::str("theta"+suffix)) || !state.contains(py::str("mu"+suffix))) continue;
                string label=(suffix=="_bg" ? "" : suffix);
                // Computation-basis columns are aliases of the full state, not copies.
                py::dict computation;
                computation["a=1/(1+z)"]=state["a=1/(1+z)"];
                computation["theta"]=state[py::str("theta"+suffix)];
                computation["y"]=state[py::str("y_0"+suffix)];
                for(int k=1; k<=input.yn_max; ++k)
                    computation[py::str("y"+to_string(k))]=state[py::str("y_"+to_string(k)+suffix)];
                computation["mu"]=state[py::str("mu"+suffix)];
                states[py::str("computation-basis"+label)]=computation;
                for(auto basis : {scattering_basis, observer_basis})
                {
                    rdistortion_converter converter(basis);
                    vector<vector<double>> converted;
                    vector<size_t> coefficient_columns;
                    vector<string> names={"theta"+suffix};
                    for(int k=0; k<=input.yn_max; ++k) names.push_back("y_"+to_string(k)+suffix);
                    names.push_back("mu"+suffix);
                    for(const auto& name : names)
                        coefficient_columns.push_back(std::find(saved_header.begin(), saved_header.end(), name)-saved_header.begin());
                    for(const auto& row : rows)
                    {
                        vector<double> coefficients;
                        for(auto column : coefficient_columns) coefficients.push_back(row[column]);
                        // Python returns total theta; native text multipoles omit original theta.
                        auto values=converter.convert_w_theta(coefficients);
                        values.insert(values.begin(), row[0]);
                        converted.push_back(std::move(values));
                    }
                    vector<string> columns={"a=1/(1+z)", "theta", "y"};
                    for(size_t j=3; j+1<converted[0].size(); ++j) columns.push_back("r"+to_string(j-2));
                    columns.push_back("mu");
                    states[py::str(string(basis==scattering_basis ? "scattering-basis" : "observer-basis")+label)]=py_fh_table(columns, converted);
                }
            }
        }
        if(!input.custom_outputs.empty())
        {
            py::dict custom;
            custom["z"]=redshifts;
            for(const auto& name : input.custom_outputs) custom[py::str(name)]=state[py::str(name)];
            custom["a=1/(1+z)"]=state["a=1/(1+z)"];
            states["custom"]=custom;
        }
        // yn_system has no native custom_redshift_info columns.
        result["state"]=states;
    }
    {
        vector<double> final_state=solver.get_state();
        unordered_map<string, int> indices=solver.get_index_map();
        yspectrum_builder computation(input.M_treatment);
        rspectrum_builder scattering(scattering_basis, 6), observer(observer_basis, 6);
        py::dict spectra;
        // Match the native spectrum writer: final background and multipoles 0-2.
        // Background keys retain their existing names; multipoles append _0, etc.
        for(const string& suffix : vector<string>{"_bg", "_0", "_1", "_2"})
        {
            if(indices.find("theta"+suffix)==indices.end()) continue;
            vector<double> coefficients=get_y_vec(final_state, indices, suffix, 1);
            string label_suffix;
            if(suffix!="_bg") label_suffix=suffix;
            for(spectrum_builder* builder : vector<spectrum_builder*>{&computation, &scattering, &observer})
            {
                vector<double> x=builder->get_xvals();
                vector<double> intensity=builder->get_distortion(coefficients);
                // Preserve the native output_spec_file Jy/sr convention exactly.
                for(double& value : intensity) value*=2.70216413e8;
                py::dict spectrum;
                spectrum["x"]=py::array_t<double>(x.size(), x.data());
                spectrum["DI"]=py::array_t<double>(intensity.size(), intensity.data());
                spectra[py::str(builder->get_spectrum_label()+label_suffix)]=spectrum;
            }
        }
        result["spectra"]=spectra;
    }
    return result;
}

// Scalar angular power spectra: reuse the native driver and its CLI limits.
py::dict py_solve_frequency_hierarchy_power_spectrum(const py_FHParameters& input,
                                                     const py_CosmologyParameters& cosmology,
                                                     int verbosity)
{
    if(input.ode_def!="yn_T_aniso_system")
        throw invalid_argument("The Python power-spectrum driver currently supports yn_T_aniso_system.");
    if(cosmology.Rec.reion_model<0 || cosmology.Rec.reion_model>5 || cosmology.P21cm.model_21cm)
        throw invalid_argument("FH supports reionization models 0-5 and no global 21cm output.");
    Parameters_from_initfile pars;
    pars.runmode="Freq_hierarchy_power_spectrum";
    pars.verbosity=verbosity;
    pars.FH=input;
    pars.path=py_fh_path(input);
    pars.addname=input.addname;
    // Same overrides as the executable's Freq_hierarchy_power_spectrum branch.
    pars.FH.kmin=1e-5; pars.FH.kmax=0.5;
    pars.FH.zs=1e7; pars.FH.ze=1e-2;
    // ksing is not used by this driver; validate the common evolution settings.
    FH_info checked=pars.FH;
    checked.ksing=pars.FH.kmin;
    py_check_fh(checked);
    if(!std::isfinite(input.A0) || input.A0<0 || !std::isfinite(input.k0) || input.k0<=0 ||
       !std::isfinite(input.nS) || !std::isfinite(input.nrun))
        throw invalid_argument("Power spectra require finite A0 >= 0, k0 > 0, nS and nrun.");
    if(pars.FH.source_mode=="Inject_T_shift") pars.FH.zcon=pars.FH.z_heat;
    if(pars.FH.normalize_Dlnrho && pars.FH.Drho_rho==0) pars.FH.Drho_rho=1e-5;
    pars.cosm_pars=cosmology;
    pars.P21cm=cosmology.P21cm;
    pars.P21cm.reion=(cosmology.Rec.reion_model==3 || cosmology.Rec.reion_model==4);
    set_21cm_parameters(pars.P21cm);
    Cosmos cosm;
    set_startup_data(pars, cosm);
    spline_cache::get_instance().initialise(cosm);
    // Do not redirect threaded native cout through pybind11's Python stream buffer.
    FH_table table=FH_power_spectrum_macro_JC_Codex(&pars, &cosm);
    //FH_table table=FH_power_spectrum_macro_JC(&pars, &cosm);
    py::dict configuration;
    configuration["fh"]=py_parameter_values(py::cast(py_FHParameters(pars.FH, pars.path, pars.addname)));
    configuration["cosmology"]=py_parameter_values(py::cast(py_CosmologyParameters(pars.cosm_pars, pars.P21cm)));
    configuration["runmode"]=pars.runmode;
    configuration["power_spectrum_quantity"]="ell*(ell+1)*C_ell/(2*pi), in microK^2 using native TCMB(0)^2 scaling";
    py::dict result;
    result["run_configuration"]=configuration;
    result["final_z"]=pars.FH.ze;
    result["power_spectra"]=py_fh_table(table.header, table.rows);
    return result;
}

// Convert the already-read contents, suppressing native file output during parsing.
py::dict py_read_fh_parameter_file(file_content& file)
{
    bool found;
    string ode="aniso_system", source="no_source", heating="no_heating";
    parser_read(file, "FH: ode_def", ode, found, 0);
    parser_read(file, "FH: source_mode", source, found, 0);
    parser_read(file, "FH: heating_mode", heating, found, 0);
    // Reading inputs does not imply that Python can collect this system's outputs.
    if(ode=="yn_aniso_system")
        throw invalid_argument("yn_aniso_system is obsolete; use yn_T_aniso_system.");
    const vector<string> systems={"yn_system", "aniso_system", "aniso_system_deltae",
                                  "yn_T_aniso_system", "aniso_system_tensor"};
    if(std::find(systems.begin(), systems.end(), ode)==systems.end())
        throw invalid_argument("Unknown FH ode_def: "+ode);
    if((source!="no_source" && source!="Inject_T_shift" && source!="Dp_p_conversion") ||
       (heating!="no_heating" && heating!="Gaussian_heating" && heating!="Decay_heating"))
        throw invalid_argument("FH input reading supports no_source/Inject_T_shift/Dp_p_conversion and no/Gaussian/Decay heating only.");
    int model=0;
    parser_read(file, "Model 21cm signal", model, found, 0);
    if(model) throw invalid_argument("Global 21cm output is not supported by the FH interface.");
    file.lines.push_back("write output = -1");
    file.lines.push_back("show video = 0");
    file.lines.push_back("verbosity level CosmoTherm = -1");
    Parameters_from_initfile pars;
    pars.verbosity=-1;
    convert_entries(file, pars, false);
    if(pars.FH.source_mode=="Inject_T_shift") pars.FH.z_heat=pars.FH.zcon;
    if(ode=="yn_system") py_check_fh(pars.FH);
    py::dict result;
    result["fh_parameters"]=py_FHParameters(pars.FH, pars.path, pars.addname);
    result["cosmology_parameters"]=py_CosmologyParameters(pars.cosm_pars, pars.P21cm);
    return result;
}

void bind_fh(py::module_& m)
{
    py::class_<py_FHParameters>(m, "FHParameters", R"doc(
Parameters for frequency-hierarchy calculations.

Create with keyword arguments, for example ``FHParameters(ode_def="yn_system")``.
Omitted attributes retain the C++ defaults. Choose ``ode_def`` explicitly:

``solve_frequency_hierarchy`` supports ``yn_system`` for background evolution
and ``yn_T_aniso_system`` for anisotropies at one wavenumber.
``solve_frequency_hierarchy_power_spectrum`` supports only ``yn_T_aniso_system``
for scalar angular power spectra.

Output switches control C++ files independently of the returned Python result.
Heating and source settings apply to the selected mechanism. Anisotropy
settings apply to ``yn_T_aniso_system``; ``A0``, ``k0``, ``nS`` and ``nrun``
are used by the power-spectrum calculation. Anisotropies use adiabatic initial
conditions.
)doc")
        // --- Output files (runfile "path for output" and "addition to filename at end") ---
        .def_readwrite("path", &py_FHParameters::path, "Output directory; native files go to <path>/FH/<ode_def>/ when state_file, spectrum_file or power_spectrum_file is on")
        .def_readwrite("addname", &py_FHParameters::addname, "Suffix for native output filenames")
        .def_readwrite("ode_def", &FH_info::ode_def, "Evolution system: yn_system for the background or yn_T_aniso_system for anisotropies. Choose explicitly for Python runs.")
        .def_readwrite("heating_mode", &FH_info::heating_mode, "Heating model: no_heating, Gaussian_heating or Decay_heating.")
        .def_readwrite("source_mode", &FH_info::source_mode, "Photon source: no_source, Inject_T_shift or Dp_p_conversion.")
        .def_readwrite("yn_max", &FH_info::yn_max, "Highest yn basis order. Requires a bundled matrix for 0, 1, 3, 5, 7, 9, 11, 13 or 15.")
        .def_readwrite("initial_distortion", &FH_info::initial_distortion, "Initialize a distortion at the starting redshift; required for the delta-initial temperature source.")
        .def_readwrite("xc_treatment", &FH_info::xc_treatment, "Critical-frequency treatment: xc_dc, xc_dc_rel, xc_br, xc_dc_br, xc_corr or no_emission.")
        .def_readwrite("M_treatment", &FH_info::M_treatment, "Mu-shape treatment: analytical or numerical.")
        .def_readwrite("normalize_Dlnrho", &FH_info::normalize_Dlnrho, "Enable C++ energy-injection normalization. A zero Drho_rho is replaced by 1e-5 during Python solver setup.")
        .def_readwrite("Drho_rho", &FH_info::Drho_rho, "Fractional injected energy used by Gaussian heating and temperature-injection settings.")
        .def_readwrite("z_heat", &FH_info::z_heat, "Heating or temperature-injection redshift.")
        .def_readwrite("conversion_m_X", &FH_info::m_dp, "Dark-photon mass in eV; used for Dp_p_conversion.")
        .def_readwrite("conversion_eps_X", &FH_info::eps_dp, "Dark-photon mixing parameter; used for Dp_p_conversion.")
        .def_readwrite("conversion_gamma_X", &FH_info::gamma_dp, "Conversion-strength parameter gamma_X; used for Dp_p_conversion.")
        .def_readwrite("conversion_zcon", &FH_info::zcon, "Conversion redshift; an alternative to specifying the dark-photon mass.")
        .def_readwrite("conversion_Drho_rho_d", &FH_info::Drho_rho_d, "Fractional distortion-energy setting for Dp_p_conversion.")
        .def_readwrite("conversion_Xe_evol", &FH_info::Xe_evol, "Include the ionization history in the photon-conversion treatment.")
        .def_readwrite("model", &FH_info::model, "FH: T injection model (delta, delta-initial, power-law)")
        .def_readwrite("beta", &FH_info::beta, "FH: T injection beta")
        .def_readwrite("zstart", &FH_info::zstart, "FH: T injection zstart; distinct from solver start zs")
        .def_readwrite("relative_width_heat", &FH_info::relative_width_heat, "Width relative to the injection redshift for Gaussian heating and localized photon sources.")
        .def_readwrite("fdm", &FH_info::fdm, "Decaying dark-matter fraction for Decay_heating.")
        .def_readwrite("Gamma_X", &FH_info::Gamma_X, "Inverse lifetime in inverse seconds for Decay_heating.")
        .def_readwrite("zs", &FH_info::zs, "Starting redshift. Must be greater than ze; overridden to 1e7 by the power-spectrum driver.")
        .def_readwrite("ze", &FH_info::ze, "Ending redshift, greater than zero; overridden to 1e-2 by the power-spectrum driver.")
        .def_readwrite("zpts", &FH_info::zpts, "Number of requested redshift steps, at least two.")
        .def_readwrite("state_file", &FH_info::state_file, "C++ state-history output switch; Python histories are returned independently.")
        .def_readwrite("spectrum_file", &FH_info::spectrum_file, "C++ final-spectrum output switch; Python spectra are returned independently.")
        .def_readwrite("power_spectrum_file", &FH_info::power_spectrum_file, "C++ angular power-spectrum output switch; the Python table is returned independently.")
        // Perturbation switches (native FH runfile inputs).
        .def_readwrite("perturbed_heating", &FH_info::perturbed_heating, "Include perturbations of the heating source.")
        .def_readwrite("perturbed_therm_em", &FH_info::perturbed_therm_em, "Include perturbed thermal emission.")
        .def_readwrite("correct_gauge_xc", &FH_info::correct_gauge_xc, "Include emission gauge corrections; enabled by default.")
        .def_readwrite("perturbed_therm_sc", &FH_info::perturbed_therm_sc, "Include perturbed thermal scattering.")
        .def_readwrite("Potential_driving", &FH_info::Potential_driving, "Include gravitational-potential driving terms.")
        .def_readwrite("Doppler_driving", &FH_info::Doppler_driving, "Include Doppler driving terms.")
        .def_readwrite("calc_corrs", &FH_info::calc_corrs, "Include the FH correction terms selected by the C++ evolution system.")
        .def_readwrite("kinematic_corrs", &FH_info::kinematic_corrs, "Include kinematic correction terms.")
        .def_readwrite("PS_tight_coupling", &FH_info::PS_tight_coupling, "Use the C++ tight-coupling treatment for power spectra.")
        .def_readwrite("include_pol", &FH_info::include_pol, "Include polarization in anisotropy evolution.")
        // Hierarchy resolution (native FH runfile inputs).
        .def_readwrite("ell_max_neutrino", &FH_info::ell_max_neutrino, "Maximum neutrino multipole; the C++ solver raises values below four to four.")
        .def_readwrite("ell_max_theta", &FH_info::ell_max_theta, "Maximum temperature multipole; the C++ solver raises values below four to four.")
        .def_readwrite("ell_max_FH", &FH_info::ell_max_FH, "Maximum distortion multipole; the C++ solver raises values below four to four.")
        // Single-mode wavenumber.
        .def_readwrite("ksing", &FH_info::ksing, "Single-mode wavenumber in inverse Mpc; must be positive for anisotropy evolution.")
        // Scalar primordial spectrum for the power-spectrum calculation.
        .def_readwrite("A0", &FH_info::A0, "Scalar curvature power amplitude at the pivot k0.")
        .def_readwrite("k0", &FH_info::k0, "Scalar power-spectrum pivot wavenumber in inverse Mpc.")
        .def_readwrite("nS", &FH_info::nS, "Scalar spectral index.")
        .def_readwrite("nrun", &FH_info::nrun, "Running of the scalar spectral index.")
        .def_readwrite("custom_outputs", &FH_info::custom_outputs, "List of extra FH output names using the C++ requested-output syntax; see the parameter guide.")
        .def(py::init([](const py::kwargs& kwargs) {
            // Native defaults remain unchanged; explicitly choose ode_def='yn_system'.
            return py_parameters_from_kwargs(py_FHParameters(), kwargs);
        }))
        .def("__repr__", &py_parameters_repr)
        .def("__str__", &py_parameters_str);
    m.def("solve_frequency_hierarchy_power_spectrum", &py_solve_frequency_hierarchy_power_spectrum,
          py::arg("fh_parameters"), py::arg("cosmology_parameters"), py::arg("verbosity")=-1,
          R"doc(
Compute scalar angular power spectra and return a dictionary of results.

Parameters
----------
fh_parameters : FHParameters
    Evolution, heating and photon-source settings, and primordial power-spectrum
    parameters.
cosmology_parameters : CosmologyParameters
    Cosmology and recombination settings.
verbosity : int, optional
    C++ progress-output level.

Returns
-------
dict
    ``power_spectra`` maps C++ column names to NumPy arrays, including ``ell``.
    Spectra are D_ell = ell*(ell+1)*C_ell/(2*pi), in microK squared using the
    C++ present-day CMB temperature scaling. ``final_z`` gives the ending
    redshift and ``run_configuration`` records settings after the overrides.

Notes
-----
Only ``ode_def="yn_T_aniso_system"`` is supported. As in the C++ executable,
the calculation uses wavenumbers from 1e-5 to 0.5 inverse Mpc and overrides
``zs=1e7`` and ``ze=1e-2``. Reionization models 0--5 are supported, without
global 21cm output.

``power_spectrum_file`` controls the C++ output table independently.
Save the returned dictionary with ``save_results``; this function has no
``save_to`` argument. Its primordial spectrum uses ``A0``, ``k0``, ``nS`` and
``nrun``. The driver constructs its own wavenumber grid within the fixed limits
above.
)doc");
    m.def("solve_frequency_hierarchy", [](const py_FHParameters& fh, const py_CosmologyParameters& cosmology, int verbosity) {
        py::scoped_ostream_redirect stream(cout, py::module_::import("sys").attr("stdout"));
        return py_solve_frequency_hierarchy(fh, cosmology, verbosity);
    },
          py::arg("fh_parameters"), py::arg("cosmology_parameters"), py::arg("verbosity")=-1,
          "Solve a native yn hierarchy and always return state and spectrum tables. FH output switches independently control native files.");
}
