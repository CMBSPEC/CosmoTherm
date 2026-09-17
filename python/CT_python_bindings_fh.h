// Single background FH solve. Keep FH-specific collection and bindings here;
// use the native solver, heating, basis conversion and spectrum builders.
#pragma once
#include <freq_hierarchy.hpp>
#include <spectral_shapes.hpp>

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

// Native observers write files in their destructors. This observer only collects
// the state history requested by state_file; spectrum_file needs the last state.
class py_FH_history : public FH_Observer
{
public:
    FH_solver& solver;
    vector<vector<double>> rows;
    explicit py_FH_history(FH_solver& value) : solver(value) { solver.add_observer(this); }
    ~py_FH_history() { solver.remove_observer(this); }
    void update(size_t, const FH_events& event) override
    {
        if(event==solver_start || event==solver_step) rows.push_back(solver.get_state());
    }
};

void py_check_fh(const FH_info& p)
{
    if(p.ode_def!="yn_system" || (p.source_mode!="no_source" && p.source_mode!="Inject_T_shift" && p.source_mode!="Dp_p_conversion"))
        throw invalid_argument("FH currently supports yn_system with no_source, Inject_T_shift or Dp_p_conversion.");
    if(p.heating_mode!="no_heating" && p.heating_mode!="Gaussian_heating" && p.heating_mode!="Decay_heating")
        throw invalid_argument("FH heating_mode must be no_heating, Gaussian_heating or Decay_heating.");
    if(!std::isfinite(p.zs) || !std::isfinite(p.ze) || p.ze<=0 || p.zs<=p.ze || p.zpts<2)
        throw invalid_argument("FH requires finite 0 < ze < zs and zpts >= 2.");
    if(p.yn_max<0 || p.yn_max>15 || !py_does_file_exist(Komp_data+"Y"+to_string(p.yn_max)+"/MkF.dat"))
        throw invalid_argument("FH yn_max must have an available native matrix (0, 1, 3, 5, 7, 9, 11, 13, 15).");
    const vector<string> treatments={"xc_dc", "xc_dc_rel", "xc_br", "xc_dc+xc_br", "xc_corr", "no_emission"};
    if(std::find(treatments.begin(), treatments.end(), p.xc_treatment)==treatments.end())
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

py::dict py_solve_frequency_hierarchy(const FH_info& input, const py_CosmologyParameters& cosmology, int verbosity)
{
    py_check_fh(input);
    if(cosmology.Rec.reion_model<0 || cosmology.Rec.reion_model>5 || cosmology.P21cm.model_21cm)
        throw invalid_argument("FH supports reionization models 0-5; global 21cm output is not part of this workflow.");
    Parameters_from_initfile pars;
    pars.runmode="Freq_hierarchy_sing";
    pars.verbosity=verbosity;
    pars.FH=input;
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
    FH_solver solver(create_ode_def(&pars, &cosm));
    solver.set_verbosity(verbosity);
    auto header=solver.get_state_header();
    for(const auto& name : input.custom_outputs)
        if(std::find(header.begin()+1, header.end(), name)==header.end())
            throw invalid_argument("Unknown FH requested output: "+name);
    std::unique_ptr<py_FH_history> history;
    if(input.state_file) history=std::make_unique<py_FH_history>(solver);
    solver.solve_system(pars.FH.zs, pars.FH.ze, pars.FH.zpts);
    py::dict result;
    py::dict configuration;
    configuration["fh"]=py_parameter_values(py::cast(pars.FH));
    configuration["cosmology"]=py_parameter_values(py::cast(py_CosmologyParameters(pars.cosm_pars, pars.P21cm)));
    result["run_configuration"]=configuration;
    result["final_z"]=solver.get_state()[0];
    if(history)
    {
        py::dict states;
        auto& rows=history->rows;
        // Match full_state: its first column is scale factor, not redshift.
        for(auto& row : rows) row[0]=1.0/(1.0+row[0]);
        header[0]="a=1/(1+z)";
        py::dict state=py_fh_table(header, rows);
        states["full"]=state;
        // Computation-basis columns are aliases of the full state, not copies.
        py::dict computation;
        computation["a=1/(1+z)"]=state["a=1/(1+z)"];
        computation["theta"]=state["theta_bg"];
        computation["y"]=state["y_0_bg"];
        for(int k=1; k<=input.yn_max; ++k)
            computation[py::str("y"+to_string(k))]=state[py::str("y_"+to_string(k)+"_bg")];
        computation["mu"]=state["mu_bg"];
        states["computation-basis"]=computation;
        for(auto basis : {scattering_basis, observer_basis})
        {
            rdistortion_converter converter(basis);
            vector<vector<double>> converted;
            for(const auto& row : rows)
            {
                auto values=converter.convert_w_theta(vector<double>(row.begin()+1, row.end()));
                values.insert(values.begin(), row[0]);
                converted.push_back(std::move(values));
            }
            vector<string> columns={"a=1/(1+z)", "theta", "y"};
            for(size_t j=3; j+1<converted[0].size(); ++j) columns.push_back("r"+to_string(j-2));
            columns.push_back("mu");
            states[basis==scattering_basis ? "scattering-basis" : "observer-basis"]=py_fh_table(columns, converted);
        }
        if(!input.custom_outputs.empty())
        {
            py::dict custom;
            py::array_t<double> z(rows.size());
            for(size_t i=0; i<rows.size(); ++i) z.mutable_at(i)=1.0/rows[i][0]-1.0;
            custom["z"]=z;
            for(const auto& name : input.custom_outputs) custom[py::str(name)]=state[py::str(name)];
            custom["a=1/(1+z)"]=state["a=1/(1+z)"];
            states["custom"]=custom;
        }
        // yn_system has no native custom_redshift_info columns.
        result["state"]=states;
    }
    if(input.spectrum_file)
    {
        auto final=solver.get_state();
        vector<double> coefficients(final.begin()+1, final.end());
        yspectrum_builder computation(input.M_treatment);
        rspectrum_builder scattering(scattering_basis, 6), observer(observer_basis, 6);
        py::dict spectra;
        for(spectrum_builder* builder : vector<spectrum_builder*>{&computation, &scattering, &observer})
        {
            auto x=builder->get_xvals();
            auto intensity=builder->get_distortion(coefficients);
            // Preserve the native output_spec_file Jy/sr convention exactly.
            for(auto& value : intensity) value*=2.70216413e8;
            py::dict spectrum;
            spectrum["x"]=py::array_t<double>(x.size(), x.data());
            spectrum["DI"]=py::array_t<double>(intensity.size(), intensity.data());
            spectra[py::str(builder->get_spectrum_label())]=spectrum;
        }
        result["spectra"]=spectra;
    }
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
    if(ode!="yn_system" || (source!="no_source" && source!="Inject_T_shift" && source!="Dp_p_conversion") ||
       (heating!="no_heating" && heating!="Gaussian_heating" && heating!="Decay_heating"))
        throw invalid_argument("This FH interface supports yn_system, no_source/Inject_T_shift/Dp_p_conversion, and no/Gaussian/Decay heating only.");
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
    py_check_fh(pars.FH);
    py::dict result;
    result["fh_parameters"]=pars.FH;
    result["cosmology_parameters"]=py_CosmologyParameters(pars.cosm_pars, pars.P21cm);
    return result;
}

void bind_fh(py::module_& m)
{
    py::class_<FH_info>(m, "FHParameters", "Native FH settings for a single yn_system run; output switches select returned tables, not files.")
        .def_readwrite("ode_def", &FH_info::ode_def)
        .def_readwrite("heating_mode", &FH_info::heating_mode)
        .def_readwrite("source_mode", &FH_info::source_mode)
        .def_readwrite("yn_max", &FH_info::yn_max)
        .def_readwrite("initial_distortion", &FH_info::initial_distortion)
        .def_readwrite("xc_treatment", &FH_info::xc_treatment)
        .def_readwrite("M_treatment", &FH_info::M_treatment)
        .def_readwrite("normalize_Dlnrho", &FH_info::normalize_Dlnrho)
        .def_readwrite("Drho_rho", &FH_info::Drho_rho)
        .def_readwrite("z_heat", &FH_info::z_heat)
        .def_readwrite("conversion_m_X", &FH_info::m_dp)
        .def_readwrite("conversion_eps_X", &FH_info::eps_dp)
        .def_readwrite("conversion_gamma_X", &FH_info::gamma_dp)
        .def_readwrite("conversion_zcon", &FH_info::zcon)
        .def_readwrite("conversion_Drho_rho_d", &FH_info::Drho_rho_d)
        .def_readwrite("conversion_Xe_evol", &FH_info::Xe_evol)
        .def_readwrite("model", &FH_info::model, "FH: T injection model (delta, delta-initial, power-law)")
        .def_readwrite("beta", &FH_info::beta, "FH: T injection beta")
        .def_readwrite("zstart", &FH_info::zstart, "FH: T injection zstart; distinct from solver start zs")
        .def_readwrite("relative_width_heat", &FH_info::relative_width_heat)
        .def_readwrite("fdm", &FH_info::fdm)
        .def_readwrite("Gamma_X", &FH_info::Gamma_X)
        .def_readwrite("zs", &FH_info::zs)
        .def_readwrite("ze", &FH_info::ze)
        .def_readwrite("zpts", &FH_info::zpts)
        .def_readwrite("state_file", &FH_info::state_file)
        .def_readwrite("spectrum_file", &FH_info::spectrum_file)
        .def_readwrite("custom_outputs", &FH_info::custom_outputs)
        .def(py::init([](const py::kwargs& kwargs) {
            auto p=std::make_unique<FH_info>();
            // Native defaults remain unchanged; explicitly choose ode_def='yn_system'.
            for(auto item : kwargs)
            {
                string name=item.first.cast<string>();
                if(name=="ode_def") p->ode_def=item.second.cast<string>();
                else if(name=="heating_mode") p->heating_mode=item.second.cast<string>();
                else if(name=="source_mode") p->source_mode=item.second.cast<string>();
                else if(name=="yn_max") p->yn_max=item.second.cast<int>();
                else if(name=="initial_distortion") p->initial_distortion=item.second.cast<bool>();
                else if(name=="xc_treatment") p->xc_treatment=item.second.cast<string>();
                else if(name=="M_treatment") p->M_treatment=item.second.cast<string>();
                else if(name=="normalize_Dlnrho") p->normalize_Dlnrho=item.second.cast<bool>();
                else if(name=="Drho_rho") p->Drho_rho=item.second.cast<double>();
                else if(name=="z_heat") p->z_heat=item.second.cast<double>();
                else if(name=="conversion_m_X") p->m_dp=item.second.cast<double>();
                else if(name=="conversion_eps_X") p->eps_dp=item.second.cast<double>();
                else if(name=="conversion_gamma_X") p->gamma_dp=item.second.cast<double>();
                else if(name=="conversion_zcon") p->zcon=item.second.cast<double>();
                else if(name=="conversion_Drho_rho_d") p->Drho_rho_d=item.second.cast<double>();
                else if(name=="conversion_Xe_evol") p->Xe_evol=item.second.cast<bool>();
                else if(name=="model") p->model=item.second.cast<string>();
                else if(name=="beta") p->beta=item.second.cast<double>();
                else if(name=="zstart") p->zstart=item.second.cast<double>();
                else if(name=="relative_width_heat") p->relative_width_heat=item.second.cast<double>();
                else if(name=="fdm") p->fdm=item.second.cast<double>();
                else if(name=="Gamma_X") p->Gamma_X=item.second.cast<double>();
                else if(name=="zs") p->zs=item.second.cast<double>();
                else if(name=="ze") p->ze=item.second.cast<double>();
                else if(name=="zpts") p->zpts=item.second.cast<int>();
                else if(name=="state_file") p->state_file=item.second.cast<int>();
                else if(name=="spectrum_file") p->spectrum_file=item.second.cast<int>();
                else if(name=="custom_outputs") p->custom_outputs=item.second.cast<vector<string>>();
                else throw invalid_argument("Unknown FH parameter: "+name);
            }
            return p;
        }));
    m.def("solve_frequency_hierarchy", [](const FH_info& fh, const py_CosmologyParameters& cosmology, int verbosity) {
        py::scoped_ostream_redirect stream(cout, py::module_::import("sys").attr("stdout"));
        return py_solve_frequency_hierarchy(fh, cosmology, verbosity);
    },
          py::arg("fh_parameters"), py::arg("cosmology_parameters"), py::arg("verbosity")=-1,
          "Solve native yn_system; return requested FH tables in memory. No files are written.");
}
