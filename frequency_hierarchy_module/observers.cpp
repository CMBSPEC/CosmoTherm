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
FH_late_time_integrator::FH_late_time_integrator(Cosmos* cosm_in, double kmpc, Freq_solver* fs):
cosm{cosm_in}, subject{fs}, connected{true}, k_Mpc{kmpc}, kv{kmpc/const_Mpc}
{
    subject->add_observer(this);

    vector<double> z_vec(400);
    init_xarr(FH_bessel::zmax, FH_bessel::zmin, &z_vec[0], z_vec.size(), 1, 0);
    vector<double> eta_vec, tau_C, dtau_C_deta;
    for (const double& z : z_vec)
    {
        eta_vec.push_back(cosm->eta(z)/const_Mpc);
        tau_C.push_back(cosm->tau_C(z));
        dtau_C_deta.push_back(-cosm->dtau_deta(z)*const_Mpc);
    }

    eta_interp.update(reverse(z_vec), reverse(eta_vec));
    tau_interp.update(eta_vec, tau_C);
    dtau_deta_interp.update(eta_vec, dtau_C_deta);
}

FH_late_time_integrator::~FH_late_time_integrator()
{
    if (connected)
        subject->remove_observer(this);
}

double FH_late_time_integrator::g_visi(const double& eta)
{
    return -dtau_deta_interp.evaluate(eta)*exp(-tau_interp.evaluate(eta));
}

void FH_late_time_integrator::establish_request()
{
    unordered_map<string, int> ind_map = subject->get_index_map();
    if (is_in("theta_0"s, ind_map)) variable_request.push_back(theta);
    if (is_in("mu_0"s, ind_map)) variable_request.push_back(mu);
    if (is_in("y_0_0"s, ind_map)) variable_request.push_back(y_0);
    if (is_in("thetaP_0"s, ind_map)) variable_request.push_back(E);

    //int n = 0;
    //while (is_in("y_" + to_string(n) + "_0", ind_map))
    //    variable_request.push_back("y_" + to_string(n++));

    j00_store.resize(variable_request.size());
    j10_store.resize(variable_request.size());
    j20_store.resize(variable_request.size());
    j22_store.resize(variable_request.size());
}

void FH_late_time_integrator::update(size_t, const FH_events& event)
{
    if (event == solver_start)
    {
        establish_request();
    }

    else if (event == solver_step)
    {
        double z = subject->get_state()[0];
        if (FH_bessel::zmax > z && z > FH_bessel::zmin)
        {
            eta_store.push_back(eta_interp.evaluate(z));
            for (size_t i=0; i<variable_request.size(); ++i)
            {
                j00_store[i].push_back(subject->get_j_00_source(variable_request[i]));
                j10_store[i].push_back(subject->get_j_10_source(variable_request[i]));
                j20_store[i].push_back(subject->get_j_20_source(variable_request[i]));
                j22_store[i].push_back(subject->get_j_22_source(variable_request[i]));
            }
        }
    }

    else if (event == solver_destroyed)
    {
        subject = nullptr;
        connected = false;
    }
}

bool FH_late_time_integrator::has_variable(PS_request req)
{
    for (size_t i=0; i<variable_request.size(); ++i)
        if (variable_request[i] == req) return true;
    return false;
}

void FH_late_time_integrator::build_interps(PS_request req)
{
    for (size_t i=0; i<variable_request.size(); ++i)
    {
        if (variable_request[i] != req) continue;

        j00_interp.update(eta_store, j00_store[i]);
        j10_interp.update(eta_store, j10_store[i]);
        j20_interp.update(eta_store, j20_store[i]);
        j22_interp.update(eta_store, j22_store[i]);
        return;
    }

    throw_error("FH_late_time_integrator::build_interps", "Could not find variable: " + PS_request_to_string(req));
}
