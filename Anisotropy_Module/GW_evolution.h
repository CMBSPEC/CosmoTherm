//==================================================================================================
// Author: Tom Kite (Jan 2021)
// Last modification: Jan 2021
// University of Manchester
// All rights reserved.
//==================================================================================================

#ifndef GW_EVOL_H
#define GW_EVOL_H

#include <vector>
#include "Cosmos.h"

using namespace std;

class GW_evol
{
public:
    double H, Om_m, Om_rel, Om_L, H0, kv, z_start, eta_nu, z_eq, eta_eq;
    int verbosity, mem_index_nu_damping;
    vector<double> eta_vals, a_vals, h_vals, hprime_vals, prev_hprime_vals;
    Cosmos cosmos;

    GW_evol(Cosmos &cosmos_in, vector<double> etavec_in,
            double k_in, double z_start_in);

    ~GW_evol();

    void set_damping_term(vector<double> damp_in);

    double nu_damp_spl(double eta);

    void algebraic_update(double z);

    void define_initial_conditions(double *y);

    void def_GW_ODE(double eta, double *y, double *f, int col);

    void solve_transfer();

    void solve_transfer_N_times(int iterations, string path="None", string add="None");

    double convergence_test();

    void write_output(string name);

    static double approx_h(double k, double eta, double eta_eq);

    static double approx_hprime(double k, double eta, double eta_eq);

    static double damping_kernal(double k, double eta, double eta_dummy);

    vector<double> get_damping_vec();
};

#endif
