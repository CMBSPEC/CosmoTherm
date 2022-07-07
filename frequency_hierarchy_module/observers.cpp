//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#include <tuple>

#include "freq_hierarchy.hpp"
#include "spectral_shapes.hpp"

//============================================================================//
// FH_custom_output class [added JC]
//============================================================================//
FH_custom_output::FH_custom_output(Freq_solver* fs, const string& fname) :
subject{fs}, connected{true}
{
    subject->add_observer(this);

    ofile.open(fname.c_str());
    if(!ofile) throw_error("FH_custom_output::FH_custom_output",
                           "Unable to open output file " + fname, 1);

    ofile.precision(16);

    unordered_map<string, int> index_map=subject->get_index_map();

    selected_vars.push_back(index_map.at("y_0_bg")+1);
    selected_vars.push_back(index_map.at("mu_bg")+1);
    selected_vars.push_back(index_map.at("theta_bg")+1);

    selected_vars.push_back(index_map.at("y_0_0")+1);
    selected_vars.push_back(index_map.at("y_0_1")+1);
    selected_vars.push_back(index_map.at("y_0_2")+1);

    selected_vars.push_back(index_map.at("mu_0")+1);
    selected_vars.push_back(index_map.at("mu_1")+1);
    selected_vars.push_back(index_map.at("mu_2")+1);

    selected_vars.push_back(index_map.at("theta_0")+1);
    selected_vars.push_back(index_map.at("theta_1")+1);
    selected_vars.push_back(index_map.at("theta_2")+1);

    ofile << "# a" << left << setw(14) << setprecision(5) << " ";
    for(int i=0; i<(int)selected_vars.size(); i++)
      ofile << left << setw(14) << setprecision(5) << subject->get_state_header()[selected_vars[i]] << " ";
    ofile << endl;
}

FH_custom_output::~FH_custom_output()
{
    if (connected) subject->remove_observer(this);

    write_file();
    ofile.close();
}

void FH_custom_output::update(size_t, const FH_events& event)
{
    if (event == solver_step || event == solver_start)
    {
        vector<double> selected_outputs;
        vector<double> state_vals=subject->get_state();

        selected_outputs.push_back(1.0/state_vals[0]);

        for(int i=0; i<(int)selected_vars.size(); i++)
            selected_outputs.push_back(state_vals[selected_vars[i]]);

        data.push_back(selected_outputs);
    }

    else if (event == solver_destroyed)
    {
        subject = nullptr;
        connected = false;
    }
}

void FH_custom_output::write_file()
{
    vector<vector<double>>::iterator data_it{ data.begin() };
    for (; data_it<data.end(); ++data_it)
    {
        for (auto& val : *(data_it))
            ofile << left << setw(14) << setprecision(5) << val << " ";
        ofile << endl;
    }
}

//============================================================================//
// FH_screen_update class
//============================================================================//
FH_screen_update::FH_screen_update(Freq_solver* fs):
subject{fs}, connected{true}
{
    subject->add_observer(this);
}

FH_screen_update::~FH_screen_update()
{
    if (connected)
        subject->remove_observer(this);
}

void FH_screen_update::update(size_t, const FH_events& event)
{
    if (event == solver_finished)
        cout << "Solver finished!" << endl;

    else if (event == solver_start)
    {
        cout << "Solver Started!" << endl;
        for (string str : subject->get_state_header())
            cout << left << setw(14) << setprecision(5) << str;
        cout << endl;

        for (auto& val : subject->get_state())
            cout << left << setw(14) << setprecision(5) << val;
        cout << endl;
    }

    else if (event == solver_step)
    {
        for (auto& val : subject->get_state())
            cout << left << setw(14) << setprecision(5) << val;
        cout << endl;
    }

    else if (event == solver_destroyed)
    {
        subject = nullptr;
        connected = false;
    }
}

//============================================================================//
// FH_state_file class
//============================================================================//
FH_state_file::FH_state_file(Freq_solver* fs, const string& fname):
subject{fs}, connected{true}
{
    subject->add_observer(this);

    ofile.open(fname.c_str());
    if(!ofile) throw_error("FH_state_file::FH_state_file", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    ofile << "#";
    for (string str : subject->get_state_header())
        ofile << left << setw(14) << setprecision(5) << str << " ";
    ofile << endl;
}

FH_state_file::~FH_state_file()
{
    if (connected)
        subject->remove_observer(this);

    write_file();
    ofile.close();
}

void FH_state_file::update(size_t, const FH_events& event)
{
    if (event == solver_step || event == solver_start)
    {
        data.push_back(subject->get_state());
    }

    else if (event == solver_destroyed)
    {
        subject = nullptr;
        connected = false;
    }
}

void FH_state_file::write_file()
{
    vector<vector<double>>::iterator data_it{ data.begin() };
    for (; data_it<data.end(); ++data_it)
    {
        for (auto& val : *(data_it))
            ofile << left << setw(14) << setprecision(5) << val << " ";
        ofile << endl;
    }
}

//============================================================================//
// FH_finalstate_file class
//============================================================================//
FH_finalstate_file::FH_finalstate_file(const string& fname):
fname{fname}
{
    ofile.open(fname.c_str());
    if(!ofile) throw_error("FH_finalstate_file::FH_finalstate_file", "Unable to open output file " + fname, 1);
    ofile.precision(16);
}

FH_finalstate_file::~FH_finalstate_file()
{
    for (const auto& ID_subject : subjects)
        (ID_subject.second)->remove_observer(this);

    write_file();

    ofile.close();
}

void FH_finalstate_file::add_subject(Freq_solver* fs, const double& val)
{
    subjects[fs->get_ID()] = fs;
    final_states[fs->get_ID()] = vector<double>{val,};

    if (file_header.empty())
    {
        file_header.push_back("zh");
        for (auto val : fs->get_state_header())
            file_header.push_back(val);
    }

    fs->add_observer(this);
}

void FH_finalstate_file::update(size_t subject_id, const FH_events& event)
{
    // Check if solver is in map
    if (subjects.find(subject_id) == subjects.end())
        return;

    else if (event == solver_destroyed)
    {
        for (auto val : subjects[subject_id]->get_state())
            final_states[subject_id].push_back(val);
        subjects.erase(subject_id);
    }
}

void FH_finalstate_file::write_file()
{
    vector<vector<double>> data{};

    // Extract data
    unordered_map<size_t, vector<double>>::iterator it { final_states.begin() };
    for (; it != final_states.end(); ++it)
        data.push_back(it->second);

    // Sort data
    sort(data.begin(), data.end(), [](vector<double> v1, vector<double> v2){ return v1[0] < v2[0]; });

    ofile << "#";
    for (auto& val : file_header)
        ofile << left << setw(12) << setprecision(6) << val << " ";
    ofile << endl;

    // Write out data
    vector<vector<double>>::iterator data_it{ data.begin() };
    for (; data_it<data.end(); ++data_it)
    {
        for (auto& val : (*data_it))
            ofile << left << setw(12) << setprecision(6) << val << " ";
        ofile << endl;
    }
}

//============================================================================//
// FH_finalstate_spectrum class
//============================================================================//
FH_finalstate_spectrum::FH_finalstate_spectrum(const string& fname):
fname{fname}
{
    ofile.open(fname.c_str());
    if(!ofile) throw_error("FH_finalstate_spectrum::FH_finalstate_spectrum", "Unable to open output file " + fname, 1);
    ofile.precision(16);
}

FH_finalstate_spectrum::~FH_finalstate_spectrum()
{
    for (const auto& ID_subject : subjects)
        (ID_subject.second)->remove_observer(this);

    write_file();

    ofile.close();
}

void FH_finalstate_spectrum::add_subject(Freq_solver* fs, const double& val)
{
    subjects[fs->get_ID()] = fs;
    final_states[fs->get_ID()] = vector<double>{val,};

    fs->add_observer(this);
}

void FH_finalstate_spectrum::update(size_t subject_id, const FH_events& event)
{
    // Check if solver is in map
    if (subjects.find(subject_id) == subjects.end())
        return;

    else if (event == solver_destroyed)
    {
        for (auto val : subjects[subject_id]->get_state())
            final_states[subject_id].push_back(val);
        subjects.erase(subject_id);
    }
}

void FH_finalstate_spectrum::write_file()
{
    vector<vector<double>> data{};

    // Extract data
    unordered_map<size_t, vector<double>>::iterator it { final_states.begin() };
    for (; it != final_states.end(); ++it)
        data.push_back(it->second);

    // Sort data
    sort(data.begin(), data.end(), [](vector<double> v1, vector<double> v2){ return v1[0] > v2[0]; });

    spectrum_builder builder{1.0e-2, 5.0e1, 250};

    ofile << "#";
    for (auto& val : builder.get_xvals())
        ofile << left << setw(12) << setprecision(6) << val << " ";
    ofile << endl;

    ofile << "#";
    vector<vector<double>>::iterator data_it{ data.begin() };
    for (; data_it<data.end(); ++data_it)
        ofile << left << setw(12) << setprecision(6) << (*data_it)[0] << " ";
    ofile << endl;

    // Write out data
    data_it = data.begin();
    for (; data_it<data.end(); ++data_it)
    {
        // z_h, z_f, y0, y1, ...
        vector<double> yvec{};
        for (size_t i{2}; i<data_it->size(); ++i)
            yvec.push_back( (*data_it)[i] );
        builder.add_yvec(yvec);

        for (auto& val : builder.get_spectrum())
            ofile << left << setw(12) << setprecision(6) << val << " ";
        ofile << endl;

        builder.reset_output();
    }
}

//============================================================================//
// FH_state_spectrum_observer class
//============================================================================//
FH_state_spectrum_observer::FH_state_spectrum_observer(Freq_solver* fs, const string& fname_in):
subject{fs}, connected{true}, fname{fname_in}
{
    subject->add_observer(this);
    index_map = subject->get_index_map();
}

FH_state_spectrum_observer::~FH_state_spectrum_observer()
{
    if (connected)
        subject->remove_observer(this);

    write_files();
}

void FH_state_spectrum_observer::update(size_t subject_id, const FH_events& event)
{
    if (event == solver_step || event == solver_start)
    {
        data.push_back(subject->get_state());
    }

    else if (event == solver_destroyed)
    {
        subject = nullptr;
        connected = false;
    }
}

void FH_state_spectrum_observer::write_files()
{
    write_bg_spectrum_file();
    int ell{0};
    while (ell <= 5)
    {
        if (index_map.find("y_0_" + to_string(ell)) != index_map.end())
        {
            write_pert_spectrum_file(ell);
            ++ell;
            continue;
        }
        break;
    }
}

// Function for writing the background y_n_bg
void FH_state_spectrum_observer::write_bg_spectrum_file()
{
    // Find all relevant indices to plot
    vector<int> index_vec;
    constexpr int z_offset{1};

    index_vec.push_back( index_map.at("y_0_bg") + z_offset );
    int n{1};
    while (true)
    {
        if (index_map.find("y_" + to_string(n) + "_bg") != index_map.end())
        {
            index_vec.push_back( index_map.at("y_" + to_string(n) + "_bg") + z_offset );
            ++n;
            continue;
        }
        break;
    }
    index_vec.push_back( index_map.at("mu_bg") + z_offset );
    index_vec.push_back( index_map.at("theta_bg") + z_offset );

    // Iterate through all data plotting
    spectrum_builder builder{1.0e-2, 5.0e1, 250};
    ofile.open( (fname + "_bg.spec").c_str());
    if(!ofile) throw_error("FH_finalstate_spectrum::FH_finalstate_spectrum", "Unable to open output file " + fname + "_bg.spec", 1);
    ofile.precision(16);

    ofile << "#";
    for (auto& val : builder.get_xvals())
        ofile << left << setw(12) << setprecision(6) << val << " ";
    ofile << endl;

    ofile << "#";
    for (const auto& data_it : data)
        ofile << left << setw(12) << setprecision(6) << data_it[0] << " ";
    ofile << endl;

    for (const auto& data_it : data)
    {
        vector<double> yvec{};
        for (const auto& ind : index_vec)
            yvec.push_back( data_it[ind] );
        builder.add_yvec(yvec);

        for (auto& val : builder.get_spectrum())
            ofile << left << setw(12) << setprecision(6) << val << " ";
        ofile << endl;

        builder.reset_output();
    }

    ofile.close();

    return;
}
// Function for writing the perturbed y_n_ell
void FH_state_spectrum_observer::write_pert_spectrum_file(int ell)
{
    // Find all relevant indices to plot
    vector<int> index_vec;
    constexpr int z_offset{1};

    index_vec.push_back( index_map.at("y_0_" + to_string(ell)) + z_offset );
    int n{1};
    while (true)
    {
        if (index_map.find("y_" + to_string(n) + "_" + to_string(ell)) != index_map.end())
        {
            index_vec.push_back( index_map.at("y_" + to_string(n) + "_" + to_string(ell)) + z_offset );
            ++n;
            continue;
        }
        break;
    }
    index_vec.push_back( index_map.at("mu_" + to_string(ell)) + z_offset );

    // Iterate through all data plotting
    spectrum_builder builder{1.0e-2, 5.0e1, 250};
    ofile.open( (fname + "_" + to_string(ell) + ".spec").c_str());
    if(!ofile) throw_error("FH_finalstate_spectrum::FH_finalstate_spectrum", "Unable to open output file " + fname + "_" + to_string(ell) + ".spec", 1);
    ofile.precision(16);

    ofile << "#";
    for (auto& val : builder.get_xvals())
        ofile << left << setw(12) << setprecision(6) << val << " ";
    ofile << endl;

    ofile << "#";
    for (const auto& data_it : data)
        ofile << left << setw(12) << setprecision(6) << data_it[0] << " ";
    ofile << endl;

    for (const auto& data_it : data)
    {
        vector<double> yvec{};
        for (const auto& ind : index_vec)
            yvec.push_back( data_it[ind] );
        builder.add_yvec_no_theta(yvec);

        for (auto& val : builder.get_spectrum())
            ofile << left << setw(12) << setprecision(6) << val << " ";
        ofile << endl;

        builder.reset_output();
    }

    ofile.close();

    return;
}

//============================================================================//
// FH_LOS_observer class
//============================================================================//
FH_LOS_observer::FH_LOS_observer()
{}

FH_LOS_observer::FH_LOS_observer(double zmax_in, double zmin_in):
zmax{zmax_in}, zmin{zmin_in}
{}

FH_LOS_observer::~FH_LOS_observer()
{
    for (const auto& ID_subject : subjects)
        (ID_subject.second)->remove_observer(this);
}

void FH_LOS_observer::build_functions(unordered_map<string, int> index_map)
{
    constexpr int z_offset = 1;
    moment_1 = [=](const vector<double>& state)
    {
        return state[ index_map.at("theta_0") + z_offset ];
    };

    moment_2 = [=](const vector<double>& state)
    {
        return state[ index_map.at("v_b") + z_offset ];
    };

    moment_3 = [=](const vector<double>& state)
    {
        return state[ index_map.at("theta_2")/2.0 + z_offset ];
    };

    moment_4 = [=](const vector<double>& state)
    {
        return 0.0;
    };
}

void FH_LOS_observer::add_subject(Freq_solver* fs, const double& val)
{
    static bool first_solver = true;
    if (first_solver)
    {
        build_functions(fs->get_index_map());
        main_solver = fs->get_ID();
    }
    first_solver = false;

    subjects[fs->get_ID()] = fs;
    k_vals[fs->get_ID()] = val;
    solver_data[fs->get_ID()] = {};

    fs->add_observer(this);
}

void FH_LOS_observer::update(size_t subject_id, const FH_events& event)
{
    // Check if solver is in map
    if (subjects.find(subject_id) == subjects.end())
        return;

    else if (event == solver_step || event == solver_start)
    {
        vector<double> solver_state = subjects[subject_id]->get_state();

        // Check we're in relevant time
        if (solver_state[0] < zmin || solver_state[0] > zmax)
            return;

        bessel_moment temp{moment_1(solver_state), moment_2(solver_state), moment_3(solver_state), moment_4(solver_state)};
        solver_data[subject_id].push_back( temp );
        if (main_solver == subject_id)
            z_vals.push_back(solver_state[0]);
    }

    else if (event == solver_destroyed)
    {
        subjects.erase(subject_id);
    }
}

void FH_LOS_observer::debug()
{
    cout << subjects.size() << endl;
    cout << k_vals.size() << endl;
    cout << z_vals.size() << endl;
    cout << solver_data.size() << endl;

    for (const auto& id_k : k_vals)
    {
        bessel_moment val = solver_data[id_k.first][0];
        cout << id_k.second <<  ", " << get<0>(val) <<  ", " << get<1>(val) <<  ", " << get<2>(val) <<  ", " << get<3>(val) << endl;
    }
}

tuple< vector<double>, vector<double>, vector<vector<tuple<double, double, double, double>>> > FH_LOS_observer::get_k_z_grid()
{
    vector<size_t> solver_order;
    for (const auto& id_k : k_vals)
        solver_order.push_back(id_k.first);
    sort(solver_order.begin(), solver_order.end(), [&](const size_t& a, const size_t& b){ return k_vals[a] < k_vals[b]; });

    vector<double> kvals_out, zvals_out;
    for (const auto& id : solver_order)
        kvals_out.push_back(k_vals[id]);
    for (const auto& z : z_vals)
        zvals_out.push_back(z);

    vector<vector<bessel_moment>> k_z_grid;
    for (const auto& id : solver_order)
        k_z_grid.push_back(solver_data[id]);

    tuple< vector<double>, vector<double>, vector<vector<tuple<double, double, double, double>>> > rval{kvals_out, zvals_out, k_z_grid};
    return rval;
}


//============================================================================//
// FH_LOS_observer class
//============================================================================//
FH_late_time_integrator::FH_late_time_integrator(Cosmos* cosm_in, double kmpc, Freq_solver* fs, double zmax_in, double zmin_in):
cosm{cosm_in}, subject{fs}, connected{true}, k_Mpc{kmpc}, kv{kmpc/const_Mpc}, zmax{zmax_in}, zmin{zmin_in}
{
    subject->add_observer(this);

    etaf = cosm->eta(0.0)/const_Mpc;
    eta_interp.update(zmin_in, zmax_in, 2000, [&](double z){return cosm->eta(z)/const_Mpc;});
    tau_interp.update(zmin_in, zmax_in, 2000, [&](double z){return cosm->tau_C(z);});
    dtau_dz_interp.update(zmin_in, zmax_in, 2000, [&](double z){return cosm->dtau_C_dz(z);});
}

FH_late_time_integrator::~FH_late_time_integrator()
{
    if (connected)
        subject->remove_observer(this);

    data.clear();
}

double FH_late_time_integrator::g_visi(double z)
{
    return -dtau_dz_interp.evaluate(z)*exp(-tau_interp.evaluate(z));
}

double FH_late_time_integrator::moment_1(double z)
{
    return y0_interp.evaluate(z) + (psi_interp.evaluate(z) + (psi_interp.evaluate_deriv(z) + phi_interp.evaluate_deriv(z))/dtau_dz_interp.evaluate(z) )*b0_interp.evaluate(z);
}

double FH_late_time_integrator::moment_2(double z)
{
    return beta_interp.evaluate(z)*b0_interp.evaluate(z);
}

double FH_late_time_integrator::moment_3(double z)
{
    return y2_interp.evaluate(z)/2.0;
}

void FH_late_time_integrator::build_data_extraction(const unordered_map<string, int>& ind_map)
{
    constexpr int z_offset = 1;

    // Check everything is indeed in map. Storing indices this way will make
    // the extraction function more efficient.
    int ind_z = 0;
    int ind_phi = ind_map.at("phi") + z_offset;
    int ind_v_b = ind_map.at("v_b") + z_offset;
    int ind_delta_b = ind_map.at("delta_b") + z_offset;
    int ind_y_0_bg = ind_map.at("y_0_bg") + z_offset;
    int ind_mu_bg = ind_map.at("mu_bg") + z_offset;
    int ind_theta_bg = ind_map.at("theta_bg") + z_offset;

    vector<int> ind_y_n_0;
    while (is_in("y_" + to_string(yn_max+1) + "_bg", ind_map))
    {
        ind_y_n_0.push_back(ind_map.at("y_" + to_string(yn_max+1) + "_bg"));
        ++yn_max;
    }
    int ind_mu_0 = ind_map.at("mu_0") + z_offset;
    int ind_theta_0 = ind_map.at("theta_0") + z_offset;

    int ind_theta_2 = ind_map.at("theta_2") + z_offset;
    int ind_neut_2 = ind_map.at("nu_2") + z_offset;

    double rho_gamma_0 = cosm->rho_gamma(0.0);
    double rho_nu_0 = cosm->rho_Nu(0.0);

    data_extraction = [=]( const vector<double>& vec ) -> vector<double>
        {
            vector<double> rval;
            rval.push_back(vec[ind_z]);
            rval.push_back(vec[ind_y_0_bg]);
            rval.push_back(vec[ind_mu_bg]);
            rval.push_back(vec[ind_theta_bg]);
            rval.push_back(vec[ind_phi]);
            // Calculate psi
            double kappa = FOURPI*const_G*pow(1.0/(1.0+vec[ind_z])/const_cl, 2.0);
            double del_rho_r2 = rho_gamma_0*pow(vec[ind_z], 4.0)*vec[ind_theta_2] + rho_nu_0*pow(vec[ind_z], 4.0)*vec[ind_neut_2];
            rval.push_back(-8.0*kappa/kv/kv*del_rho_r2 - vec[ind_phi]);

            rval.push_back(vec[ind_delta_b]);
            rval.push_back(vec[ind_v_b]);

            for (auto ind : ind_y_n_0)
                rval.push_back(vec[ind]);
            rval.push_back(vec[ind_mu_0]);
            rval.push_back(vec[ind_theta_0]);
            rval.push_back(vec[ind_theta_2]);

            return rval;
        };

    index_map["z"] = 0;
    index_map["y_0_bg"] = 1;
    index_map["mu_bg"] = 2;
    index_map["theta_bg"] = 3;
    index_map["phi"] = 4;
    index_map["psi"] = 5;
    index_map["delta_b"] = 6;
    index_map["v_b"] = 7;
    for (int i=0; i<yn_max; ++i)
        index_map["y_" + to_string(i) + "_0"] = 8+i;
    index_map["mu_0"] = 8+yn_max;
    index_map["theta_0"] = 9+yn_max+1;
    index_map["theta_2"] = 9+yn_max+2;
}

void FH_late_time_integrator::update(size_t, const FH_events& event)
{
    if (event == solver_start)
    {
        build_data_extraction(subject->get_index_map());

        auto state = subject->get_state();
        if (zmax > state[0] && state[0] > zmin)
            data.push_back(data_extraction(state));
    }

    else if (event == solver_step)
    {
        auto state = subject->get_state();
        if (zmax > state[0] && state[0] > zmin)
            data.push_back(data_extraction(state));
    }

    else if (event == solver_finished)
    {
        integrate();
    }

    else if (event == solver_destroyed)
    {
        subject = nullptr;
        connected = false;
    }
}

void FH_late_time_integrator::build_interps()
{
    vector<double> zvals = reverse(get_col(data, index_map.at("z")));

    phi_interp.update(zvals, reverse(get_col(data, index_map.at("phi"))));
    psi_interp.update(zvals, reverse(get_col(data, index_map.at("psi"))));

    beta_interp.update(zvals, reverse(get_col(data, index_map.at("v_b"))));

    vector<double> one_vec(zvals.size());
    for (auto& v : one_vec)
        v = 1.0;
    b0_interp.update(zvals, one_vec);
    y0_interp.update(zvals, reverse(get_col(data, index_map.at("theta_0"))));
    y2_interp.update(zvals, reverse(get_col(data, index_map.at("theta_2"))));
}

void FH_late_time_integrator::integrate()
{
    build_interps();
    double lzmax{ log(data[0][index_map.at("z")]) };
    double lzmin{ log(data[data.size()-1][index_map.at("z")]) };

    ofstream ofile;
    ofile.open( "./outputs/freq_hierarchy/sings/LOS_integrands.dat" );
    if(!ofile) throw_error("FH_late_time_integrator::integrate", "Unable to open output file LOS_integrands.dat", 1);
    ofile.precision(16);

    vector<double> ofile_zvals(1000);
    init_xarr(zmin*1.1, zmax*0.9, &ofile_zvals[0], ofile_zvals.size(), 1, 0);

    for (const string& label : {"#z", "phi", "phi_prime", "phi_prime_v2", "psi", "psi_prime", "psi_prime_v2", "v_b", "theta_0", "theta_2", "moment_1", "moment_2", "moment_3", "g_visi", "g_visi/tauprime"})
        ofile << left << setw(12) << setprecision(6) << label << " ";
    ofile << endl;

    for (const double& z : ofile_zvals)
    {
        ofile << left << setw(12) << setprecision(6) << z << " ";
        ofile << left << setw(12) << setprecision(6) << phi_interp.evaluate(z) << " ";
        ofile << left << setw(12) << setprecision(6) << phi_interp.evaluate_deriv(z) << " ";
        ofile << left << setw(12) << setprecision(6) << (phi_interp.evaluate(z)-phi_interp.evaluate(z*1.05))/(z-z*1.05) << " ";
        ofile << left << setw(12) << setprecision(6) << psi_interp.evaluate(z) << " ";
        ofile << left << setw(12) << setprecision(6) << psi_interp.evaluate_deriv(z) << " ";
        ofile << left << setw(12) << setprecision(6) << (psi_interp.evaluate(z)-psi_interp.evaluate(z*1.05))/(z-z*1.05) << " ";
        ofile << left << setw(12) << setprecision(6) << beta_interp.evaluate(z) << " ";
        ofile << left << setw(12) << setprecision(6) << y0_interp.evaluate(z) << " ";
        ofile << left << setw(12) << setprecision(6) << y2_interp.evaluate(z) << " ";
        ofile << left << setw(12) << setprecision(6) << moment_1(z) << " ";
        ofile << left << setw(12) << setprecision(6) << moment_2(z) << " ";
        ofile << left << setw(12) << setprecision(6) << moment_3(z) << " ";
        ofile << left << setw(12) << setprecision(6) << g_visi(z) << " ";
        ofile << left << setw(12) << setprecision(6) << g_visi(z)/dtau_dz_interp.evaluate(z) << " ";
        ofile << endl;
    }
    ofile.close();


    auto cast_integrand = [](double lx, void* pars){ FH_late_time_integrator *d = (FH_late_time_integrator *)pars; return d->integrand(exp(lx)); };

    for (int ell=1; ell<=2000; ++ell)
    {
        double rval = 0.0;
        integrand = [&](double z) -> double { return -z*g_visi(z)*moment_1(z)*FH_j_ell(ell, k_Mpc*(etaf-eta_interp.evaluate(z))); };
        rval += chebyshev_in_regs(lzmin, lzmax, 10, cast_integrand, this, 1,  1);

        integrand = [&](double z) -> double { return -z*g_visi(z)*moment_2(z)*FH_j_ell_10(ell, k_Mpc*(etaf-eta_interp.evaluate(z))); };
        rval += chebyshev_in_regs(lzmin, lzmax, 10, cast_integrand, this, 1,  1);

        integrand = [&](double z) -> double { return -z*g_visi(z)*moment_3(z)*FH_j_ell_20(ell, k_Mpc*(etaf-eta_interp.evaluate(z))); };
        rval += chebyshev_in_regs(lzmin, lzmax, 10, cast_integrand, this, 1,  1);

        //cout << ell << ": " << rval << endl;
        results[ell] = rval;
    }

}
