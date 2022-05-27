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


// x_crit function
double get_x_crit(double z, double theta_cmb)
{
    double x_dc_0 = 8.6e-3*pow((1.0+z)/2.0e+6, 0.5);
    double x_dc = x_dc_0*pow((1.0+0.5*x_dc_0)/(1.0+14.16*theta_cmb), 0.5);
    double x_br = 1.23e-3*pow((1.0+z)/2.0e+6, -0.672);

    return pow(pow(x_dc, 2.0)+pow(x_br, 2.0), 0.5);
}

// kD functions
double kD_Mpc_from_z(double z)
{
    return 4.0e-6*pow(1.0+z, 3.0/2.0);
}

double z_from_kD_Mpc(double kD_Mpc)
{
    return pow(kD_Mpc/4.0e-6, 2.0/3.0);
}

tuple<double, double> full_aniso_z_range(double k_Mpc, Cosmos* cosm_ptr)
{
    double H0_Mpc = cosm_ptr->Get_H0()*const_Mpc/const_cl;
    double Om_m = cosm_ptr->Get_O_m();
    double Om_rel = cosm_ptr->Get_O_rel();

    //init_xarr(params->SPDE_pars.zs, params->SPDE_pars.ze, &zvec[0], params->zpts, 1, 0);
    double eta_s = 0.05/k_Mpc;
    double zs = 1.0 / (0.25*pow(eta_s*H0_Mpc, 2.0)*Om_m + eta_s*H0_Mpc*pow(Om_rel, 0.5)) - 1.0;
    double ze = z_from_kD_Mpc(k_Mpc/10.0);
    if (k_Mpc < 0.1) ze = 0.01;
    return make_tuple(zs, ze);
}

//============================================================================//
// Freq_solver class
//============================================================================//
Freq_solver::Freq_solver(FH_ODE_def* ode_ptr): ode_def{ode_ptr}
{}

// ODE definition //
void Freq_solver::set_ode_def(FH_ODE_def* new_ode_def)
{
    delete ode_def;
    ode_def = new_ode_def;
}

// Run solver //
void Freq_solver::solve_system(const double& z_start, const double& z_end, const int& zpts)
{
    //========================================================================//
    // Solver memory
    //========================================================================//
    ODE_solver::ODE_Solver_data ODE_Solver_info;
    ODE_Solver_info.p = ode_def;

    //========================================================================//
    // Loop variables
    //========================================================================//
    double dz_min_fac{ 1.0e-4 };
    double dz_max_fac{ 1.0 };
    int maxorder{ 6 };

    ode_def->_state.z = z_start;

    double* z_vals = new double[zpts];
    init_xarr(z_start, z_end, z_vals, zpts, 1, 0);

    //========================================================================//
    // Initialise perturbation
    //========================================================================//
    ODE_Solver_info.reset_Solver_Info();
    ODE_Solver_set_up_solution_and_memory(ode_def->_state, ode_def->tolerance,
                                          ODE_Solver_info,
                                          [](int* neq, double* z, double* y, double* f, int col, void* p)
                                            { ((FH_ODE_def*) p)->def_ODE(*neq, *z, y, f, col); },
                                          ode_def->num_jac);  // 1 == numerical jacobian


    //ODE_Solver_info.check_Jacobian(z_start, 1.0e-4);
    // TKITE CHECKING JACOBIAN

    //========================================================================//
    // Main loop
    //========================================================================//
    notify(solver_start);
    for (int i{1}; i<zpts; ++i){
        ODE_Solver_Solve_history_PDE_ODE_OAE(z_vals[i-1], z_vals[i],
                                             dz_min_fac*fabs(z_vals[i-1] - z_vals[i]),
                                             dz_max_fac*fabs(z_vals[i-1] - z_vals[i]),
                                             ode_def->_state, ODE_Solver_info,
                                             ode_def->number_eqs, 0, maxorder);

        //ODE_Solver_info.Jacobian_ptr->show_whole_matrix();
        notify(solver_step);
    }
    notify(solver_finished);

    // Clear memory and free structures
    ODE_Solver_info.clear();
    delete[] z_vals;

    return;
}
