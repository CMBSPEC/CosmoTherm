//==============================================================================
// Author: Tom Kite (Sept 2021)
// Last modification: Sept 2021
// University of Manchester
// All rights reserved.
//==============================================================================

#ifndef T2_EVOL_H
#define T2_EVOL_H

#include <vector>
#include "Cosmos.h"
#include "Anisotropies.h"

using namespace std;

struct integration_variables
{
    double WT_k1 = 100.0;
    double WT_k2 = 100.0;

    double k1 = 100.0;
    double k2 = 100.0;
    double k3 = 100.0;

    double z = 1.0;
    double zmax = 1.0;

    integration_variables(){}
    ~integration_variables(){}
};

class T2_approx
{
public:
    int mem_index_eta = -1;
    int mem_index_kD = -1;
    int mem_index_rs = -1;

    Anisotropies* aniso_solver;

    bool nu_kD = true;
    size_t n_z_regs = 5000;

    integration_variables int_var;

    power_spectrum P_zeta;
    Cosmos *cosm_ptr;
    Parameters_from_initfile *params;

    T2_approx();
    T2_approx(Parameters_from_initfile *params, Cosmos *cosm_ptr_in);
    ~T2_approx();
    void init(Parameters_from_initfile *params, Cosmos *cosm_ptr_in);
    void init_splines(bool force_gen=false);
    void allocate_splines();

    // Spline accessors
    double eta_spl(double z);
    double kD_spl(double z);
    double rs_spl(double z);

    // Approximate base quantities
    double J_bb(double z);
    double G_T(double z);
    double theta_2(double k, double z);
    double theta2_2_approx(double k1, double k2, double z);

    // Approximate integrated quantities
    double window_T_approx(double k1, double k2, double z, double zmax=1.0e8);
    double k2_integral();
    double P_T_approx(double k, double z, double zmax=1.0e8);

    // Full integrated quantities
    vector<double> window_T_full(double k1, double k2, vector<double> zs, double zmax=1.0e8);

    vector<vector<double>> window_T_full_parallel(vector<double> kvec1, vector<double> kvec2,
                                                  vector<double> zs, double zmax=1.0e8);

    // Useful overloads
    double window_T_full(double k1, double k2, double z, double zmax)
    {return window_T_full(k1, k2, vector<double>{z}, zmax)[0];}

    double window_T_full(double k, double z, double zmax)
    {return window_T_full(k, k, vector<double>{z}, zmax)[0];}

    vector<double> window_T_full_parallel(vector<double> kvec1, vector<double> kvec2, double z, double zmax)
    {return get_col(window_T_full_parallel(kvec1, kvec2, vector<double>{z}, zmax), 0);}

    vector<vector<double>> window_T_full_parallel(vector<double> kvec, vector<double> zs, double zmax)
    {return window_T_full_parallel(kvec, kvec, zs, zmax);}

    vector<double> window_T_full_parallel(vector<double> kvec, double z, double zmax)
    {return get_col(window_T_full_parallel(kvec, kvec, vector<double>{z}, zmax), 0);}


    // Output functions
    void debug_output(string name="");
    void window_samek_approx_output(string name="");
    void window_samek_full_output(string name="");
    void window_mixk_approx_output(string name="");
    void window_mixk_full_output(string name="");
    void window_grid_output(string name="");
    void window_dk_grid_output(string name="");
    void k2_integral_output(string name="");
    void k2_grid_output(string name="");
    void PT_output(string name="");
};

#endif
