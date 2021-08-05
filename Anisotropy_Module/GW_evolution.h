//==================================================================================================
// Author: Tom Kite (Jan 2021)
// Last modification: July 2021
// University of Manchester
// All rights reserved.
//==================================================================================================

#ifndef GW_EVOL_H
#define GW_EVOL_H

#include <vector>
#include "Cosmos.h"
#include "global_variables.h"

using namespace std;

class GW_evol
{
public:
    // ====================================================================== //
    // ============================= Variables ============================== //
    // ====================================================================== //
    double Om_m, Om_rel, Om_gam, Om_L, H0, kv, T0;
    double a_start, eta_nu, z_eq, eta_eq, eta_star, a_lambda, eta_0, f_nu_0;
    int verbosity, mem_index_nu_damping, mem_index_envelope, mem_index_hprime;
    int memindex_gstar_s, memindex_gstar_rho;
    int memindex_a_of_eta, memindex_T_of_a;
    bool converged, include_gstar;
    vector<double> eta_vals, log_eta_vals, a_vals, h_vals, hprime_vals;
    vector<double> prev_hprime_vals, free_h_vals, free_hprime_vals;
    double integration_var_eta_f;

    double gstar_s_lowlim;
    double gstar_s_highlim;
    double gstar_rho_lowlim;
    double gstar_rho_highlim;


    // ====================================================================== //
    // ======================== Tuned run parameters ======================== //
    // ====================================================================== //
    int damping_precision;
    double smooth_damping_width;
    int integrand_points;
    double convergence_limit;
    int iteration_limit;

    void set_default_tuned_params(bool apply=true);

    void set_precision_damping_params(bool apply=true);


    // ====================================================================== //
    // =================== Constructors and Initialisers ==================== //
    // ====================================================================== //
    GW_evol();

    ~GW_evol();

    void init(Cosmos &cosmos, int zpts_in, double k_in, double eta_start, double eta_end);

    void init(Cosmos &cosmos, int zpts_in, double k_in, bool force_eta_0);

    void init(Cosmos &cosmos, int zpts_in, double k_in);


    // ====================================================================== //
    // ======================== Cosmology Fucntions ========================= //
    // ====================================================================== //
    double get_H(double a);

    double get_T(double a);

    double get_eta(double a);

    double get_a_from_T(double temp);

    double get_gstar_s_T(double temp);

    double get_gstar_rho_T(double temp);

    double get_gstar_s_a(double a);

    double get_gstar_rho_a(double a);


    // ====================================================================== //
    // ========================== Solver Functions ========================== //
    // ====================================================================== //
    void define_initial_conditions(double *y);

    void def_GW_ODE(double eta, double *y, double *f, int col);

    void solve_transfer();

    void set_free_sol();

    void solve_transfer_N_times(int iterations);

    void solve_till_convergence();

    double convergence_test();


    // ====================================================================== //
    // =========================== Approximations =========================== //
    // ====================================================================== //
    static double approx_h(double k, double eta, double eta_star);

    static double approx_hprime(double k, double eta, double eta_star);

    double envelope_estimate(double k);


    // ====================================================================== //
    // ============================== Analysis ============================== //
    // ====================================================================== //
    void set_envelope_spline(vector<double> vals);

    tuple<vector<double>, vector<double>> get_envelope_points(vector<double> h_vals, vector<double> valsprime);

    vector<double> get_envelope_interp(vector<double> vals, vector<double> valsprime);

    double get_damping_factor();


    // ====================================================================== //
    // ============================== Damping =============================== //
    // ====================================================================== //
    static double damping_kernal(double k, double eta, double eta_dummy);

    double damp_smoothing(double eta);

    double IF2_int(double y);

    void set_damping_spl();

    double get_damp_spl(double eta);


    // ====================================================================== //
    // ============================== Outputs =============================== //
    // ====================================================================== //
    void write_output(string name, int ind_skip=1);

    void write_reduced_output(string name, int ind_skip=1);

    void write_run_json(string name);

    void write_debug_file(string name);
};


// ========================================================================== //
// =============================== GW Macros ================================ //
// ========================================================================== //

struct GW_macro_args
{
    double kval, kmin, kmax;
    int zpts, kpts;
    bool gstar, today, precision_damping;
    string path, addname;
    Cosmos *cosm;

    GW_macro_args();

    GW_macro_args(Parameters_from_initfile params, Cosmos *cosmos);

    void set_args(Parameters_from_initfile params);

    void set_cosmology(Cosmos *cosmos);

    void show();
};

void GW_sing_macro(GW_macro_args args);

void GW_today_macro(GW_macro_args args);

void GW_today_env_macro(GW_macro_args args);

void GW_grid_macro(GW_macro_args args);

void GW_gstar_macro(GW_macro_args args);

void GW_damping_width_macro(GW_macro_args args);

void GW_fnu0_macro(GW_macro_args args);

// ========================================================================== //
// ============================ Window Functions ============================ //
// ========================================================================== //
//double branching_ratio_mu(double z);
//double Th_Theta_2_a(double xi);
//double Th_Theta_c(double xi);
//double Th_Theta(double xi);
//double Th_func_heat_nu(double eta, double k);
//double GW_window_integrand(double lnz, void *p);
//double GW_window(double k, double z_min, double z_max);
//void generate_GW_window();

#endif
