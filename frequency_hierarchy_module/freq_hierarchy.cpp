//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#include <iomanip>
#include <algorithm>

#include "freq_hierarchy.hpp"
#include "spectral_shapes.hpp"
#include "routines.h"
#include "Integration_routines.h"

//============================================================================//
// Freq_solver class
//============================================================================//
Freq_solver::Freq_solver(Cosmos* cosmos):
Freq_solver{cosmos, new No_heating{}}
{}

Freq_solver::Freq_solver(Cosmos* cosmos, Heating_function* heater):
FH_Subject{}, cosm{cosmos}, heating{heater}
{
    state.neq = number_eqs;
    tolerance.neq = number_eqs;

    state.y.resize(number_eqs, 0.0);
    state.dy.resize(number_eqs, 0.0);

    tolerance.rel.resize(number_eqs, 1.0e-10);
    tolerance.abs.resize(number_eqs, 1.0e-30);
}

// Heating function //
void Freq_solver::set_heating_function(Heating_function* new_heating)
{
    delete heating;
    heating = new_heating;
}

// Physics function  //
double Freq_solver::get_x_crit(const double& z)
{
    double x_dc_0 = 8.6e-3*pow((1.0+z)/2.0e+6, 0.5);
    double x_dc = x_dc_0*pow((1.0+0.5*x_dc_0)/(1.0+14.16*4.55e-10*(1.0+z)), 0.5);
    double x_br = 1.23e-3*pow((1.0+z)/2.0e+6, -0.672);

    return pow(pow(x_dc, 2.0)+pow(x_br, 2.0), 0.5);
}

double Freq_solver::tau_c(const double& z, const double& zs)
{
    auto integrand = [](double logz, void *pars)
        {
            double z{ exp(logz) };
            return ((Cosmos*) pars)->dtau_C_dz(z-1.0)*(-z);
        };

    return Integrate_using_Patterson_adaptive(log(1.0+z), log(1.0+zs), 1.0e-5, 1.0e-20, integrand, cosm);
}

// ODE definition //
void Freq_solver::def_ODE(int neq, double z, double* state, double *f, int col) const
{
    double y{ state[0] };
    double mu{ state[1] };
    double theta{ state[2] };
    double xc{ get_x_crit(z) };
    double theta_cmb{ cosm->ThetaCMB(z) };
    double jacobian{ cosm->dtau_C_dz(z) };

    for (int i{0}; i<neq; i++)
        f[i] = 0.0;



    //if (col<0)
    //{
    //    f[0] = heating->eval(z)/4.0/(-jacobian) - 4.0*theta_cmb*y;
    //    f[1] = gamma_rho*16.0*theta_cmb*y - gamma_N*xc*theta_cmb*mu;
    //    f[2] = gamma_N/gamma_rho/4.0*xc*theta_cmb*mu;
    //}
    //else if (col==0)
    //{
    //    f[0] = -4.0*theta_cmb;
    //    f[1] = gamma_rho*16.0*theta_cmb;
    //}
    //else if (col==1)
    //{
    //    f[1] = -gamma_N*xc*theta_cmb;
    //    f[2] = gamma_N/gamma_rho/4.0*xc*theta_cmb;
    //}

    for (int i{0}; i<neq; i++)
        f[i] *= jacobian;

    return;
}

// Run solver //
void Freq_solver::solve_system(const double& z_start, const double& z_end, const int& zpts)
{
    //========================================================================//
    // Solver memory
    //========================================================================//
    ODE_solver::ODE_Solver_data ODE_Solver_info;
    ODE_Solver_info.p = this;

    //========================================================================//
    // Loop variables
    //========================================================================//
    double dz_min_fac{ 1.0e-4 };
    double dz_max_fac{ 0.1 };
    int maxorder{ 6 };

    state.z = z_start;

    double* z_vals = new double[zpts];
    init_xarr(z_start, z_end, z_vals, zpts, 1, 0);

    //========================================================================//
    // Initialise perturbation
    //========================================================================//
    ODE_Solver_info.reset_Solver_Info();
    ODE_Solver_set_up_solution_and_memory(state, tolerance,
                                          ODE_Solver_info,
                                          [](int* neq, double* z, double* y, double* f, int col, void* p)
                                            { ((Freq_solver*) p)->def_ODE(*neq, *z, y, f, col); },
                                          1);  // Temporarily numerical jacobian


    //========================================================================//
    // Main loop
    //========================================================================//
    notify(solver_start);
    for (int i{1}; i<zpts; ++i){
        ODE_Solver_Solve_history_PDE_ODE_OAE(z_vals[i-1], z_vals[i],
                                             dz_min_fac*fabs(z_vals[i-1] - z_vals[i]),
                                             dz_max_fac*fabs(z_vals[i-1] - z_vals[i]),
                                             state, ODE_Solver_info,
                                             number_eqs, 0, maxorder);
        notify(solver_step);
    }
    notify(solver_finished);

    // Clear memory and free structures
    ODE_Solver_info.clear();
    delete[] z_vals;

    return;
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
        cout << "Solver Started!" << endl;

    else if (event == solver_step)
    {
        for (auto& val : subject->get_state())
            cout << left << setw(12) << setprecision(6) << val << "\t";
        cout << endl;
    }

    else if (event == solver_destroyed)
    {
        subject = nullptr;
        connected = false;
    }
}

//============================================================================//
// FH_file_recorder class
//============================================================================//
FH_file_recorder::FH_file_recorder(Freq_solver* fs, const string& fname):
subject{fs}, connected{true}
{
    subject->add_observer(this);

    ofile.open(fname.c_str());
    if(!ofile) throw_error("FH_file_recorder::FH_file_recorder", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    ofile << "#z\t" << "y\t" << "mu\t" << "theta" << endl;
}

FH_file_recorder::~FH_file_recorder()
{
    if (connected)
        subject->remove_observer(this);

    ofile.close();
}

void FH_file_recorder::update(size_t, const FH_events& event)
{
    if (event == solver_step || event == solver_start)
    {
        for (auto& val : subject->get_state())
            ofile << left << setw(12) << setprecision(6) << val << "\t";
        ofile << endl;
    }

    else if (event == solver_destroyed)
    {
        subject = nullptr;
        connected = false;
    }
}

//============================================================================//
// FH_finalstate_recorder class
//============================================================================//
FH_finalstate_recorder::FH_finalstate_recorder(const string& fname):
fname{fname}
{
    ofile.open(fname.c_str());
    if(!ofile) throw_error("FH_finalstate_recorder::FH_finalstate_recorder", "Unable to open output file " + fname, 1);
    ofile.precision(16);
}

FH_finalstate_recorder::~FH_finalstate_recorder()
{
    for (const auto& ID_subject : subjects)
        (ID_subject.second)->remove_observer(this);

    write_file();

    ofile.close();
}

void FH_finalstate_recorder::add_subject(Freq_solver* fs, const double& val)
{
    subjects[fs->get_ID()] = fs;
    final_states[fs->get_ID()] = vector<double>{val,};

    fs->add_observer(this);
}

void FH_finalstate_recorder::update(size_t subject_id, const FH_events& event)
{
    // Check if solver is in map
    if (subjects.find(subject_id) == subjects.end())
        return;

    if (event == solver_finished)
    {
        for (auto& val : subjects[subject_id]->get_state())
            final_states[subject_id].push_back(val);
    }

    else if (event == solver_destroyed)
    {
        subjects.erase(subject_id);
    }
}

void FH_finalstate_recorder::write_file()
{
    vector<vector<double>> data{};

    // Extract data
    unordered_map<size_t, vector<double>>::iterator it { final_states.begin() };
    for (; it != final_states.end(); ++it)
        data.push_back(it->second);

    // Sort data
    sort(data.begin(), data.end(), [](vector<double> v1, vector<double> v2){ return v1[0] < v2[0]; });

    for (auto& val : {"#z_h", "z_f", "y", "mu", "theta"})
        ofile << left << setw(12) << setprecision(6) << val << "\t";
    ofile << endl;

    // Write out data
    vector<vector<double>>::iterator data_it{ data.begin() };
    for (; data_it<data.end(); ++data_it)
    {
        for (auto& val : (*data_it))
            ofile << left << setw(12) << setprecision(6) << val << "\t";
        ofile << endl;
    }
}
