//==================================================================================================
// Author: Tom Kite (Jan 2021)
// Last modification: Feb 2021
// University of Manchester
// All rights reserved.
//==================================================================================================

#ifndef GW_EVOL_H
#define GW_EVOL_H

#include <vector>
#include <tuple>
#include "Cosmos.h"

using namespace std;

class GW_evol
{
public:
    double H, Om_m, Om_rel, Om_L, H0, kv;
    double a_start, eta_nu, z_eq, eta_eq, eta_lambda, eta_0;
    int verbosity, mem_index_nu_damping;
    bool converged;
    vector<double> eta_vals, a_vals, h_vals, hprime_vals;
    vector<double> prev_hprime_vals, free_h_vals, free_hprime_vals;
    Cosmos cosmos;

    GW_evol(Cosmos &cosmos_in, int zpts_in, double k_in);

    ~GW_evol();

    void set_damping_term(vector<double> damp_in);

    double nu_damp_spl(double eta);

    void algebraic_update(double z);

    void define_initial_conditions(double *y);

    void def_GW_ODE(double eta, double *y, double *f, int col);

    void solve_transfer();

    void solve_transfer_N_times(int iterations);

    void solve_till_convergence(double converg_lim=5.0e-5, int iteration_lim=50);

    double convergence_test();

    static double approx_h(double k, double eta, double eta_eq);

    static double approx_hprime(double k, double eta, double eta_eq);

    static double damping_kernal(double k, double eta, double eta_dummy);

    vector<double> get_damping_vec();

    tuple<vector<double>, vector<double>> get_envelope_points(vector<double> h_vals, vector<double> valsprime);

    vector<double> get_envelope_interp(vector<double> vals, vector<double> valsprime);

    void write_output(string name);

    void write_run_details(string name);
};

#endif
