//==================================================================================================
// Author: Tom Kite (Jan 2021)
// Last modification: March 2021
// University of Manchester
// All rights reserved.
//==================================================================================================

#ifndef GW_EVOL_H
#define GW_EVOL_H

#include <vector>
//#include <tuple>
#include "Cosmos.h"

using namespace std;

class GW_evol
{
public:
    double Om_m, Om_rel, Om_L, H0, kv;
    double a_start, eta_nu, z_eq, eta_eq, eta_star, eta_lambda, eta_0, f_nu_0;
    int verbosity, mem_index_nu_damping, mem_index_envelope, mem_index_hprime;
    bool converged;
    vector<double> eta_vals, log_eta_vals, a_vals, h_vals, hprime_vals;
    vector<double> prev_hprime_vals, free_h_vals, free_hprime_vals;
    double integration_var_eta_f;

    GW_evol();

    ~GW_evol();

    void init(Cosmos &cosmos, int zpts_in, double k_in, double eta_start, double eta_end);

    void init(Cosmos &cosmos, int zpts_in, double k_in, bool force_eta_0);

    void init(Cosmos &cosmos, int zpts_in, double k_in);

    double get_H(double a);

    void define_initial_conditions(double *y);

    void def_GW_ODE(double eta, double *y, double *f, int col);

    void solve_transfer();

    void solve_transfer_N_times(int iterations);

    void solve_till_convergence(double converg_lim=5.0e-5, int iteration_lim=50);

    double convergence_test();

    static double approx_h(double k, double eta, double eta_star);

    static double approx_hprime(double k, double eta, double eta_star);

    static double damping_kernal(double k, double eta, double eta_dummy);

    void set_damping_spl();

    double get_damp_spl(double eta);

    //tuple<vector<double>, vector<double>> get_envelope_points(vector<double> h_vals, vector<double> valsprime);

    vector<double> get_envelope_interp(vector<double> vals, vector<double> valsprime);

    void write_output(string name, int ind_skip=1);

    void write_reduced_output(string name, int ind_skip=1);

    void write_run_json(string name);
};

// GW window functions
double branching_ratio_mu(double z);
double Th_Theta_2_a(double xi);
double Th_Theta_c(double xi);
double Th_Theta(double xi);
double Th_func_heat_nu(double eta, double k);
double GW_window_integrand(double lnz, void *p);
double GW_window(double k, double z_min, double z_max);
void generate_GW_window();

#endif
