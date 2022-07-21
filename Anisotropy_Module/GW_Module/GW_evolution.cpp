//==============================================================================
// Author: Tom Kite (Jan 2021)
// Last modification: July 2021
// University of Manchester
// All rights reserved.
//==============================================================================

#include <vector>
#include <string>
#include <tuple>
#include <iostream>
#include <fstream>
#include <cmath>
#include <gsl/gsl_sf_bessel.h>
#ifdef OPENMP_ACTIVATED
#include <omp.h>
#endif

#include "global_variables.h"
#include "ODE_solver.h"
#include "GW_evolution.h"
#include "parser.h"
#include "routines.h"
#include "Integration_routines.h"
#include "Cosmos.h"
#include "physical_consts.h"
#include "saikawa_shirai_gstar.h"

void print_message(string str);

using namespace std;
using namespace ODE_solver;

// ========================================================================== //
// ========================== Tuned run parameters ========================== //
// ========================================================================== //
void GW_evol::set_default_tuned_params(bool apply)
{
    if (!apply) return;

    damping_precision = 6;
    smooth_damping_width = 0.2;
    integrand_points = 10000;
    convergence_limit = 1e-5;
    iteration_limit = 25;
}

void GW_evol::set_precision_damping_params(bool apply)
{
    if (!apply) return;

    damping_precision = 7;
    smooth_damping_width = 0.2;
    integrand_points = 25000;
    convergence_limit = 1e-6;
    iteration_limit = 50;
}

// ========================================================================== //
// ===================== Constructors and Initialisers ====================== //
// ========================================================================== //
GW_evol::GW_evol()
{
    set_default_tuned_params();
    include_gstar = false;

    mem_index_nu_damping = set_trivial_spline("GW_evol::nu_damp");
    mem_index_hprime = set_trivial_spline("GW_evol::h_prime");
    mem_index_envelope = set_trivial_spline("GW_evol::env_interp");
    memindex_a_of_eta = set_trivial_spline("GW_evol::a_of_eta");
    memindex_T_of_a = set_trivial_spline("GW_evol::T_of_a");
    memindex_gstar_s = set_trivial_spline("GW_evol::gstar_s");
    memindex_gstar_rho = set_trivial_spline("GW_evol::gstar_rho");

    // Build full gstar interps
    vector<double> T_arr(5000);
    vector<double> gstar_s_arr(5000);
    vector<double> gstar_rho_arr(5000);
    SS_gstar* gstar_obj = new SS_gstar("eV");

    init_xarr(1.0e-10, 1.0e+20, &T_arr[0], T_arr.size(), 1, 0);
    for (int i=0; i<(int)T_arr.size(); i++)
    {
        gstar_s_arr[i] = log(gstar_obj->get_gstar_s(T_arr[i]));
        gstar_rho_arr[i] = log(gstar_obj->get_gstar_rho(T_arr[i]));
        T_arr[i] = log(T_arr[i]);
    }
    update_spline_coeffies_JC(memindex_gstar_s, T_arr.size(), &T_arr[0], &gstar_s_arr[0], "GW_evol::gstar_s");
    update_spline_coeffies_JC(memindex_gstar_rho, T_arr.size(), &T_arr[0], &gstar_rho_arr[0], "GW_evol::gstar_rho");
    gstar_s_lowlim = gstar_obj->get_gstar_s(1.0e-10);
    gstar_s_highlim = gstar_obj->get_gstar_s(1.0e+20);
    gstar_rho_lowlim = gstar_obj->get_gstar_rho(1.0e-10);
    gstar_rho_highlim = gstar_obj->get_gstar_rho(1.0e+20);

    T_arr.clear();
    gstar_s_arr.clear();
    gstar_rho_arr.clear();
    delete gstar_obj;
}

GW_evol::~GW_evol()
{
    free_spline_JC(mem_index_nu_damping);
    free_spline_JC(mem_index_envelope);
    free_spline_JC(mem_index_hprime);
    free_spline_JC(memindex_a_of_eta);
    free_spline_JC(memindex_T_of_a);
    free_spline_JC(memindex_gstar_s);
    free_spline_JC(memindex_gstar_rho);

    eta_vals.clear();
    log_eta_vals.clear();
    a_vals.clear();
    h_vals.clear();
    hprime_vals.clear();
    prev_hprime_vals.clear();
    free_h_vals.clear();
    free_hprime_vals.clear();
}

void GW_evol::init(Cosmos &cosmos, int zpts_in, double k_in, double eta_start, double eta_end)
{
    eta_vals.clear();
    log_eta_vals.clear();
    a_vals.clear();
    h_vals.clear();
    hprime_vals.clear();
    prev_hprime_vals.clear();
    free_h_vals.clear();
    free_hprime_vals.clear();

    kv = k_in;

    H0 = cosmos.Get_H0()*const_Mpc/const_cl;                           // Mpc^-1
    Om_m = cosmos.Get_O_m();
    Om_rel = cosmos.Get_O_rel();
    Om_gam = cosmos.Get_O_g();
    Om_L = cosmos.Get_O_L();
    T0 = cosmos.Get_T_CMB0()*const_kB/const_e;

    eta_vals.resize(zpts_in, 0.0);
    //init_xarr(eta_start, 2.0/kv, &eta_vals[0], zpts_in/10, 1, 0);
    //init_xarr(2.0/kv, eta_end, &eta_vals[zpts_in/10-1], zpts_in-(zpts_in/10-1), 0, 0);
    init_xarr(eta_start, eta_end, &eta_vals[0], zpts_in, 1, 0);

    eta_vals[zpts_in-1] = eta_end;

    log_eta_vals.resize(zpts_in, 0.0);
    for (int i=0; i<(int)eta_vals.size(); i++)
    {
        log_eta_vals[i] = log(eta_vals[i]);
    }


    // Create an a interp
    vector<double> T_arr(8000);
    vector<double> a_arr(8000);
    vector<double> eta_arr(8000);
    init_xarr(1.0e+30, 1.0e-10, &T_arr[0], T_arr.size(), 1, 0);
    for (int i=0; i<(int)T_arr.size(); i++)
    {
        a_arr[i] = log(get_a_from_T(T_arr[i]));
        T_arr[i] = log(T_arr[i]);
    }
    update_spline_coeffies_JC(memindex_T_of_a, a_arr.size(), &a_arr[0], &T_arr[0], "GW_evol::T_of_a");


    init_xarr(1.0e-25, 2.0, &a_arr[0], a_arr.size(), 1, 0);
    for (int i=0; i<(int)T_arr.size(); i++)
    {
        eta_arr[i] = log(get_eta(a_arr[i]));
        a_arr[i] = log(a_arr[i]);
    }
    update_spline_coeffies_JC(memindex_a_of_eta, eta_arr.size(), &eta_arr[0], &a_arr[0], "GW_evol::a_of_eta");

    T_arr.clear();
    a_arr.clear();
    eta_arr.clear();

    a_start = exp(calc_spline_JC(log(eta_start), memindex_a_of_eta));
    //a_start = eta_start*H0*pow(Om_rel, 0.5) + pow(eta_start*H0/2.0, 2.0)*Om_m;

    //eta_eq = cosmos.get_eta_eq()/const_Mpc;
    //eta_nu = cosmos.eta(2.0e+6/cosmos.Get_T_CMB0_eV())/const_Mpc;
    //eta_lambda = cosmos.get_eta_lambda()/const_Mpc;
    //eta_0 = cosmos.eta(0.0)/const_Mpc;
    z_eq = cosmos.get_z_eq();
    f_nu_0 = (cosmos.Get_O_rel()-cosmos.Get_O_g())/cosmos.Get_O_rel();
    eta_eq = get_eta(1.0/(1.0 + z_eq));
    eta_nu = get_eta(get_a_from_T(2.0e+6));
    a_lambda = pow(Om_m/Om_L, 1.0/3.0);
    eta_0 = get_eta(1.0);
    eta_star = 4.0/H0*pow(Om_rel,0.5)/Om_m;

    h_vals.resize(zpts_in, 0.0);
    hprime_vals.resize(zpts_in, 0.0);
    prev_hprime_vals.resize(zpts_in, 0.0);
    a_vals.resize(zpts_in, 0.0);
    free_h_vals.resize(zpts_in, 0.0);
    free_hprime_vals.resize(zpts_in, 0.0);

    converged = false;
    verbosity = 0;

    vector<double> damping_vals(zpts_in, 0.0);
    update_spline_coeffies_JC(mem_index_nu_damping, log_eta_vals.size(), &log_eta_vals[0], &damping_vals[0], "GW_evol::nu_damp");
    damping_vals.clear();

    return;
}

void GW_evol::init(Cosmos &cosmos, int zpts_in, double k_in, bool force_eta_0)
{
    if (force_eta_0)
        init(cosmos, zpts_in, k_in, 0.001/k_in, cosmos.eta(0.0)/const_Mpc);
    else
        init(cosmos, zpts_in, k_in);
    return;
}

void GW_evol::init(Cosmos &cosmos, int zpts_in, double k_in)
{
    //init(cosmos, zpts_in, k_in, 0.001/k_in, 500.0/k_in);
    init(cosmos, zpts_in, k_in, 0.001/k_in, 5000.0/k_in);
    //init(cosmos, zpts_in, k_in,
    //     0.05/k_in,
    //     min(pow(5.0e+7, 0.5)/k_in, cosmos.eta(0.0)/const_Mpc));
    return;
}


// ========================================================================== //
// ========================== Cosmology Fucntions =========================== //
// ========================================================================== //
double GW_evol::get_H(double a)
{
    if (!include_gstar)  return H0*pow((Om_m + Om_rel/a)/(a*a*a) + Om_L, 0.5);

    double temp = get_T(a);
    double gstar_s = get_gstar_s_T(temp);
    double gstar_s_0 = get_gstar_s_T(T0);
    double gstar_rho = get_gstar_rho_T(temp);
    double gstar_rho_0 = get_gstar_rho_T(T0);
    double prefac = gstar_rho/gstar_rho_0 * pow(gstar_s_0/gstar_s, 4.0/3.0);

    return H0*pow((Om_m + prefac*Om_rel/a)/(a*a*a) + Om_L, 0.5);
}

double GW_evol::get_T(double a)
{
    if (!include_gstar)
      return T0/a;

    return exp(calc_spline_JC(log(a), memindex_T_of_a));
}

double GW_evol::get_eta(double a)
{
    return Integrate_gk_GSL(6, log(1.0e-30), log(a), 1.0e-8, 0.0,
                            [](double loga, void *pars) -> double
                            {
                                GW_evol *gw_obj =(GW_evol *) pars;
                                double a = exp(loga);
                                return 1.0/gw_obj->get_H(a)/a;
                            },
                            this);
}

double GW_evol::get_a_from_T(double temp)
{
    if (!include_gstar)
        return T0/temp;

    return T0/temp * pow(get_gstar_s_a(1.0)/get_gstar_s_T(temp), 1.0/3.0);
}

double GW_evol::get_gstar_s_T(double temp)
{
    if (temp <= 1.0e-10) return gstar_s_lowlim;
    if (temp >= 1.0e+20) return gstar_s_highlim;
    return exp(calc_spline_JC(log(temp), memindex_gstar_s));
}

double GW_evol::get_gstar_rho_T(double temp)
{
    if (temp <= 1.0e-10) return gstar_rho_lowlim;
    if (temp >= 1.0e+20) return gstar_rho_highlim;
    return exp(calc_spline_JC(log(temp), memindex_gstar_rho));
}

double GW_evol::get_gstar_s_a(double a)
{
    return get_gstar_s_T(get_T(a));
}

double GW_evol::get_gstar_rho_a(double a)
{
    return get_gstar_rho_T(get_T(a));
}


// ========================================================================== //
// ============================ Solver Functions ============================ //
// ========================================================================== //
void GW_evol::define_initial_conditions(double *y)
{
    y[0] = 1.0;
    y[1] = 0.0;
    y[2] = a_start;
    return;
}

void GW_evol::def_GW_ODE(double eta, double *y, double *f, int col)
{
    //double h = y[0];
    //double h_prime = y[1];
    //double a = y[2];

    if (col<0)
    {
        double H = get_H(y[2]);
        f[0] = y[1];
        f[1] = -kv*kv*y[0] - 2.0*y[2]*H*y[1] + get_damp_spl(eta);
        f[2] = y[2]*y[2]*H;
    }
    else if (col==0)
    {
        f[0] = 0.0;
        f[1] = -kv*kv;
        f[2] = 0.0;
    }
    else if (col==1)
    {
        double H = get_H(y[2]);
        f[0] = 1.0;
        f[1] = -2.0*y[2]*H;
        f[2] = 0.0;
    }
    else
    {
        double H = get_H(y[2]);
        f[0] = 0.0;
        f[1] = -2.0*H*y[1];
        f[2] = 2.0*y[2]*H;
    }



    return;
}

void glob_ODEdef_GW(int *neq, double *z, double *y, double *f, int col, void *p)
{
    GW_evol *d = (GW_evol *)p;
    d->def_GW_ODE(*z, y, f, col);
    return;
}

void GW_evol::solve_transfer()
{
    if (verbosity > 1)
        cout << " Computing solution for k= " << kv << " Mpc^-1" << endl;

    //==============================================================================================
    // allocate memory
    //==============================================================================================
    int neq = 3;
    ODE_solver_Solution Sz;
    ODE_solver_accuracies tols;
    ODE_Solver_data ODE_Solver_info;

    Sz.neq = neq;
    tols.neq = neq;

    // Initialize solutions and derivatives
    Sz.y.resize(neq, 0.0);
    Sz.dy.resize(neq, 0.0);

    // Initialize standard tolerance
    tols.rel.resize(neq, 1.0e-8);
    tols.abs.resize(neq, 1.0e-15);

    ODE_Solver_info.p = this;

    //==============================================================================================
    // redshift loop variables
    //==============================================================================================
    double dzmax_fac = 1.0, dzmin_fac = 1.0e-4;
    double etain = eta_vals[0];
    int maxorder = 6;

    //==============================================================================================
    // Initialise perturbation
    //==============================================================================================
    Sz.z=etain;
    define_initial_conditions(&(Sz.y[0]));

    h_vals[0] = Sz.y[0];
    hprime_vals[0] =  Sz.y[1];
    a_vals[0] =  Sz.y[2];


    ODE_Solver_info.reset_Solver_Info();
    ODE_Solver_set_up_solution_and_memory(Sz, tols,
                                          ODE_Solver_info,
                                          glob_ODEdef_GW,
                                          0);


    //==============================================================================================
    // Start main loop
    //==============================================================================================
    for (int eta_counter=1; eta_counter<(int)eta_vals.size(); eta_counter++){
        double etaout = eta_vals[eta_counter];
        if (verbosity > 2) cout << "Starting loop with eta=" << etaout << " Mpc^-1." << endl;

        ODE_Solver_Solve_history_PDE_ODE_OAE(etain, etaout,
                                             //etaout + PI/2.0/kv,
                                             dzmin_fac*fabs(etaout-etain),
                                             dzmax_fac*fabs(etaout-etain),
                                             Sz, ODE_Solver_info,
                                             neq, 0, maxorder);

         h_vals[eta_counter] = Sz.y[0];
         hprime_vals[eta_counter] =  Sz.y[1];
         a_vals[eta_counter] =  Sz.y[2];
         etain = etaout;

         if(verbosity > 2)
         {
             cout << " h=" << Sz.y[0]
                  << " hprime=" << Sz.y[1]
                  << " a= " << Sz.y[2]
                  << " H=" << 3.0e5*get_H(Sz.y[2]) << " km/s/Mpc"
                  << " k=" << kv << " Mpc^-1"
                  << " damping= " << get_damp_spl(etain)
                  << endl;
         }
    }
    // Clear memory and free structures
    Sz.clear();
    tols.clear();
    ODE_Solver_info.clear();

    if (verbosity > 1)
    cout << "Done!" << endl << endl;
    return;
}

void GW_evol::set_free_sol()
{
    for (int j=0; j<(int)eta_vals.size(); j++)
    {
        free_h_vals[j] = h_vals[j];
        free_hprime_vals[j] = hprime_vals[j];
    }
}

void GW_evol::solve_transfer_N_times(int iterations)
{
    for (int i=0; i<iterations; i++)
    {
        solve_transfer();
        set_damping_spl();
        if (i != 0)
            cout << convergence_test() << endl;
        for (int j=0; j<(int)eta_vals.size(); j++)
            prev_hprime_vals[j] = hprime_vals[j];

        if (i!=0) continue;

        set_free_sol();
    }
}

void GW_evol::solve_till_convergence()
{
    double converge;
    for (int i=0; i<iteration_limit; i++)
    {
        solve_transfer();
        set_damping_spl();

        if (i==0)
        {
            set_free_sol();
            for (int j=0; j<(int)eta_vals.size(); j++)
                prev_hprime_vals[j] = hprime_vals[j];
            continue;
        }

        converge = convergence_test();
        if (verbosity > 1)
            cout << converge << endl;

        if (converge < convergence_limit)
        {
            converged = true;
            break;
        }

        for (int j=0; j<(int)eta_vals.size(); j++)
            prev_hprime_vals[j] = hprime_vals[j];
    }
}

double GW_evol::convergence_test()
{
    double rval = 0.0;
    for (int i=0; i<(int)eta_vals.size(); i++)
    {
        double x = hprime_vals[i];
        double y = prev_hprime_vals[i];
        if (x > 1.0e-5/eta_vals[i])
            rval += abs((x-y)/x);
    }
    return rval/eta_vals.size();
}


// ========================================================================== //
// ============================= Approximations ============================= //
// ========================================================================== //
double GW_evol::approx_h(double k, double eta, double eta_star)
{
    if (k<1.0/eta_star)
        return 3.0*gsl_sf_bessel_j1(k*eta)/(k*eta);
    if (eta <= eta_star)
        return gsl_sf_bessel_j0(k*eta);
    double A_fac = 3.0/(2.0*k*eta_star) - cos(2.0*k*eta_star)/(2.0*k*eta_star) +  sin(2.0*k*eta_star)/(k*eta_star*k*eta_star);
    double B_fac = -1.0 + 1.0/(k*eta_star*k*eta_star) - cos(2.0*k*eta_star)/(k*eta_star*k*eta_star) -  sin(2.0*k*eta_star)/(2.0*k*eta_star);
    return eta_star/eta*(A_fac*gsl_sf_bessel_j1(k*eta) + B_fac*gsl_sf_bessel_y1(k*eta));
}

double GW_evol::approx_hprime(double k, double eta, double eta_star)
{
    if (k<1.0/eta_star)
        return -k*3.0*gsl_sf_bessel_j2(k*eta)/(k*eta);
    if (eta <= eta_star)
        return -k*gsl_sf_bessel_j1(k*eta);
    double A_fac = 3.0/(2.0*k*eta_star) - cos(2.0*k*eta_star)/(2.0*k*eta_star) +  sin(2.0*k*eta_star)/(k*eta_star*k*eta_star);
    double B_fac = -1.0 + 1.0/(k*eta_star*k*eta_star) - cos(2.0*k*eta_star)/(k*eta_star*k*eta_star) -  sin(2.0*k*eta_star)/(2.0*k*eta_star);
    return -k*eta_star/eta*(A_fac*gsl_sf_bessel_j2(k*eta) + B_fac*gsl_sf_bessel_y2(k*eta));
}

double GW_evol::envelope_estimate(double k)
{
    double kappa = k*eta_star;
    double alpha1 = 2.87;
    double alpha2 = -1.05;
    double alpha3 = 9.21;
    return Om_rel/12.0*(1.0
                        + alpha1/pow(kappa, 1.0)
                        + alpha2/pow(kappa, 3.0/2.0)
                        + alpha3/pow(kappa, 2.0)
                    );
}


// ========================================================================== //
// ================================ Analysis ================================ //
// ========================================================================== //
void GW_evol::set_envelope_spline(vector<double> vals)
{
    auto env_points = find_local_extrema(eta_vals, vals);
    vector<double> leta_vals = log_arr(get<0>(env_points));
    vector<double> ly_vals = log_abs_arr(get<1>(env_points));

    update_spline_coeffies_JC(mem_index_envelope, leta_vals.size(), &leta_vals[0], &ly_vals[0], "GW_evol::env_interp");
}

tuple<vector<double>, vector<double>> GW_evol::get_envelope_points(vector<double> vals, vector<double> valsprime)
{
    vector<double> etas;
    vector<double> env_vals;

    double prev_eta = eta_vals[0];

    for (int i=1; i<(int)eta_vals.size()-1; i++)
    {
        if (valsprime[i]*valsprime[i+1] > 0)
            continue;
        double x1 = eta_vals[i];
        double x2 = eta_vals[i+1];
        double y1 = vals[i];
        double y2 = vals[i+1];
        double dy1 = valsprime[i];
        double dy2 = valsprime[i+1];
        double eta_temp = (x1-dy1*(x2-x1)/(dy2-dy1));
        double val_temp = y1+(y2-y1)*(eta_temp-x1)/(x2-x1);
        etas.push_back(eta_temp);
        env_vals.push_back(val_temp);
        if (eta_temp - prev_eta <= 10.0*(eta_vals[i+1]-eta_vals[i]))
            break;
        prev_eta = eta_temp;
    }

    return make_tuple(etas, env_vals);
}

vector<double> GW_evol::get_envelope_interp(vector<double> vals, vector<double> valsprime)
{

    //auto env_data = get_envelope_points(vals, valsprime);
    auto env_data = find_local_extrema(eta_vals, vals);

    vector<double> temp_etas = get<0>(env_data);
    vector<double> temp_env = get<1>(env_data);
    vector<double> rval;
    rval.resize(eta_vals.size(), 1.0);

    if (temp_etas.size() < 4)
    {
        temp_etas.clear();
        temp_env.clear();
        return rval;
    }

    temp_etas = log_arr(temp_etas);
    temp_env = log_abs_arr(temp_env);

    update_spline_coeffies_JC(mem_index_envelope, temp_etas.size(), &temp_etas[0], &temp_env[0], "GW_evol::env_interp");

    double log_gradient;
    int first_ind = -1;
    int last_ind = -1;

    for (int i=0; i<(int)eta_vals.size(); i++)
    {
        if (log_eta_vals[i] < temp_etas[0])
            first_ind = i+1;
        else if (log_eta_vals[i] < temp_etas[temp_etas.size()-1])
        {
            rval[i] = exp(calc_spline_JC(log_eta_vals[i], mem_index_envelope));
            last_ind = i;
        }
        else
            break;
    }

    for (int i=first_ind-1; i>=0; i--)
    {
        if (eta_vals[i] < eta_star)
            log_gradient = -1.0;
        else
            log_gradient = -2.0;
        double to_push = rval[i+1]*exp(log_gradient*log(eta_vals[i]/eta_vals[i+1]));
        if (to_push > 1.0)
            to_push = 1.0;
        rval[i] = to_push;
    }
    for (int i=last_ind+1; i<(int)eta_vals.size(); i++)
    {
        if (eta_vals[i] < eta_star)
            log_gradient = -1.0;
        else
            log_gradient = -2.0;
        rval[i] = rval[i-1]*exp(log_gradient*log(eta_vals[i]/eta_vals[i-1]));
    }

    temp_etas.clear();
    temp_env.clear();
    return rval;
}

double GW_evol::get_damping_factor()
{
    vector<double> free_eta = get<0>(find_local_extrema(eta_vals, free_h_vals));
    vector<double> damp_eta = get<0>(find_local_extrema(eta_vals, h_vals));

    //vector<double> free_eta = get<0>(get_envelope_points(free_h_vals, free_hprime_vals));
    //vector<double> damp_eta = get<0>(get_envelope_points(h_vals, hprime_vals));
    double final_eta = min(free_eta[free_eta.size()-1], damp_eta[damp_eta.size()-1]);
    free_eta.clear();
    damp_eta.clear();

    int neval = 10000;
    double rval = 0.0;
    vector<double> eta_evals(neval);
    vector<double> D_vals(neval);
    init_xarr(0.85*final_eta, 0.95*final_eta, &eta_evals[0], neval, 0, 0);

    get_envelope_interp(h_vals, hprime_vals);
    for (int i=0; i<neval; i++)
    {
        double damp_val = exp(calc_spline_JC(log(eta_evals[i]), mem_index_envelope));
        D_vals[i] = pow(damp_val, 2.0);
    }

    get_envelope_interp(free_h_vals, free_hprime_vals);
    for (int i=0; i<neval; i++)
    {
        double free_val = exp(calc_spline_JC(log(eta_evals[i]), mem_index_envelope));
        D_vals[i] /= pow(free_val, 2.0);
    }

    for (int i=0; i<neval; i++)
      rval += D_vals[i]/neval;

    eta_evals.clear();
    D_vals.clear();
    return rval;
}


// ========================================================================== //
// ================================ Damping ================================= //
// ========================================================================== //
double GW_evol::damping_kernal(double k, double eta, double eta_dummy)
{
    double delta_eta = eta - eta_dummy;
    return gsl_sf_bessel_j2(k*delta_eta)*pow(k*delta_eta, -2.0);
}

double GW_evol::damp_smoothing(double eta)
{
    if (smooth_damping_width > 0)
        return 1.0 - tanh_switch(eta, eta_nu, smooth_damping_width*eta_nu);

    if (eta > eta_nu)
        return 1.0;

    return 0.0;
}

double GW_evol::IF2_int(double y)
{
    //if (y<1e-3)
    //    return 7.0*pow(PI/y, 4.0)/30.0/y;
    //if (y>1e3)
    //    return 0.0;

    double rval = 0.0;
    int dump;

    Integrate_using_Chebyshev(1e-20, log(600.0/y), -8, 1.0, 1.0,
                              [](double lx, void *pars) -> double
                              {
                                  double *d = (double *)pars;
                                  double x = exp(lx);
                                  return exp((*d)*x)*pow(x*x - 1.0, 3.0/2.0)*x*x/pow(exp((*d)*x) + 1.0, 2.0);
                              },
                              &y,
                              &dump, &rval);

    return rval;
}

void GW_evol::set_damping_spl()
{
    int ind_skip = eta_vals.size() / integrand_points;
    if (ind_skip < 1)
        ind_skip = 1;
    double a_eq = 1.0/(1.0+z_eq);
    vector<double> damping_vals, leta_vals;
    update_spline_coeffies_JC(mem_index_hprime, log_eta_vals.size(), &log_eta_vals[0], &hprime_vals[0], "GW_evol::h_prime");

    damping_vals.push_back(0.0);
    leta_vals.push_back(log_eta_vals[0]);

    int dump = 0;

    for (int i=1; i<(int)log_eta_vals.size()-1; i+=ind_skip)
    {
        integration_var_eta_f = eta_vals[i];
        double a_f = a_vals[i];
        double H = get_H(a_f);
        double prefac = -24.0*f_nu_0*pow(a_f*H, 2.0)/(1.0+a_f/a_eq);

        // saikawa damping...
        //double prefac = -24.0*pow(a_f*H, 2.0);
        //double ar1 = 1.0 + (get_gstar_rho_a(1.0) - 2.0*(1.0+21.0/8.0*pow(4.0/11.0, 4.0/3.0)))/(2.0*(1.0-pow(4.0/11.0, 4.0/3.0)));
        //double ar2 = 1.0 - 4.0/21.0*(get_gstar_rho_a(1.0) - 2.0*(1.0+21.0/8.0*pow(4.0/11.0, 4.0/3.0)))/(1.0-pow(4.0/11.0, 4.0/3.0));
        //double y_val = 511.0e3/get_T(a_f);
        //double s_fac_4_3 = pow(1.0 + 15.0/2.0*y_val*pow(y_val/PI, 4.0)*IF2_int(y_val), 4.0/3.0);
        //double gstar_nu = 2*(ar1 - 1.0) + 21.0/4.0*pow(4.0/11.0, 4.0/3.0)*ar2*s_fac_4_3;
        //prefac *= gstar_nu/2.0*pow(get_gstar_s_a(1.0)/get_gstar_s_a(a_f), 4.0/3.0)*Om_gam;
        //prefac /= (Om_m*a_f + get_gstar_rho_a(a_f)/2.0*pow(get_gstar_s_a(1.0)/get_gstar_s_a(a_f), 4.0/3.0)*Om_gam);

        double rval = 0.0;
        // Integarate using a lambda function, which passes in this object as optional void *pars
        Integrate_using_Chebyshev(log_eta_vals[0], log_eta_vals[i], -abs(damping_precision), 1.0, 1.0,
                                  [](double eta_search, void *pars) -> double
                                  {
                                      GW_evol *d = (GW_evol *)pars;
                                      double integrand = d->damping_kernal(d->kv, d->integration_var_eta_f, exp(eta_search));
                                      integrand *= calc_spline_JC(eta_search, d->mem_index_hprime);
                                      integrand *= d->damp_smoothing(exp(eta_search));
                                      return exp(eta_search)*integrand;
                                  },
                                  this,
                                  &dump, &rval);
        damping_vals.push_back(prefac*rval);
        leta_vals.push_back(log_eta_vals[i]);
    }

    damping_vals.push_back(damping_vals[damping_vals.size()-1]);
    leta_vals.push_back(log_eta_vals[log_eta_vals.size()-1]);

    update_spline_coeffies_JC(mem_index_nu_damping, leta_vals.size(), &leta_vals[0], &damping_vals[0], "GW_evol::nu_damp");

    damping_vals.clear();
    leta_vals.clear();
}

double GW_evol::get_damp_spl(double eta)
{
    if (eta <= eta_vals[0] || eta >= eta_vals[eta_vals.size()-1])
        return 0.0;

    return calc_spline_JC(log(eta), mem_index_nu_damping);
}


// ========================================================================== //
// ================================ Outputs ================================= //
// ========================================================================== //
void GW_evol::write_output(string name, int ind_skip)
{
    ofstream ofile;
    string fname = name + ".dat";
    ofile.open(fname.c_str());
    if(!ofile) throw_error("GW_evol::write_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    vector<double> free_env = get_envelope_interp(free_h_vals, free_hprime_vals);
    vector<double> damp_env = get_envelope_interp(h_vals, hprime_vals);

    /*
    ofile << "# \\eta\\,[\\rm\\,Mpc] a H"
          << " h_{\\rm\\,free} h'_{\\rm\\,free}"
          << " h^{\\rm\\,envelope}_{\\rm\\,free}"
          << " h_{\\rm\\,damp} h'_{\\rm\\,damp}"
          << " h^{\\rm\\,envelope}_{\\rm\\,damp}"
          << " h_{\\rm\\,approx} h'_{\\rm\\,approx}"
          << " \\mathcal{S}_{\\nu}"
          << endl;
    */
    ofile << "# eta a H"
          << " h_free hprime_free henvelope_free"
          << " h_damp hprime_damp henvelope_damp"
          << " h_approx hprime_approx"
          << " S_nu"
          << endl;
    for (int i=(int)eta_vals.size()-1; i>=0; i-=ind_skip)
    {
        double eta = eta_vals[i];
        double H = get_H(a_vals[i]);
        ofile << eta_vals[i]
              << " " << a_vals[i]
              << " " << H
              << " " << free_h_vals[i]
              << " " << free_hprime_vals[i]
              << " " << free_env[i]
              << " " << h_vals[i]
              << " " << hprime_vals[i]
              << " " << damp_env[i]
              << " " << approx_h(kv, eta, eta_star)
              << " " << approx_hprime(kv, eta, eta_star)
              << " " << get_damp_spl(eta)
              << endl;
    }
    ofile.close();
    free_env.clear();
    damp_env.clear();
}

void GW_evol::write_reduced_output(string name, int ind_skip)
{
    ofstream ofile;
    string fname = name + ".dat";
    ofile.open(fname.c_str());
    if(!ofile) throw_error("GW_evol::write_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    /*
    ofile << "# \\eta\\,[\\rm\\,Mpc]"
          << " h_{\\rm\\,free} h'_{\\rm\\,free}"
          << " h_{\\rm\\,damp} h'_{\\rm\\,damp}"
          << endl;
    */
    ofile << "# eta"
          << " h_free hprime_free"
          << " h_damp hprime_damp"
          << endl;
    for (int i=(int)eta_vals.size()-1; i>=0; i-=ind_skip)
    {
        ofile << eta_vals[i]
              << " " << free_h_vals[i]
              << " " << free_hprime_vals[i]
              << " " << h_vals[i]
              << " " << hprime_vals[i]
              << endl;
    }
    ofile.close();
}

void GW_evol::write_run_json(string name)
{
    ofstream ofile;
    string fname = name + ".json";
    ofile.open(fname.c_str());
    if(!ofile) throw_error("GW_evol::write_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    // Write basic info
    ofile << "{\"kv\": " << kv;
    ofile << ",\n\"eta_start\": " << eta_vals[0];
    ofile << ",\n\"eta_end\": " << eta_vals[eta_vals.size()-1];
    ofile << ",\n\"eta_eq\": " << eta_eq;
    ofile << ",\n\"z_eq\": " << z_eq;
    ofile << ",\n\"eta_nu\": " << eta_nu;
    ofile << ",\n\"a_lambda\": " << a_lambda;
    ofile << ",\n\"eta_star\": " << eta_star;
    ofile << ",\n\"eta_0\": " << eta_0;
    ofile << ",\n\"Om_m\": " << Om_m;
    ofile << ",\n\"Om_rel\": " << Om_rel;
    ofile << ",\n\"Om_L\": " << Om_L;
    ofile << ",\n\"H0\": " << H0;
    ofile << ",\n\"converged\":"  << converged;
    ofile << ",\n\"f_nu_0\": " << f_nu_0;


    vector<double> temp_etas;
    vector<double> temp_env;
    //auto env_data = get_envelope_points(free_h_vals, free_hprime_vals);
    auto env_data = find_local_extrema(eta_vals, free_h_vals);
    temp_etas = get<0>(env_data);
    temp_env = get<1>(env_data);

    // Write out envelope points
    ofile << ",\n\"free_envelope_x\": [";
    for (int i=0; i<(int)temp_etas.size(); i++)
            ofile << temp_etas[i] << ", ";
    ofile << "]";

    ofile << ",\n\"free_envelope_y\": [";
    for (int i=0; i<(int)temp_etas.size(); i++)
            ofile << temp_env[i] << ", ";
    ofile << "]";

    temp_etas.clear();
    temp_env.clear();

    //env_data = get_envelope_points(h_vals, hprime_vals);
    env_data = find_local_extrema(eta_vals, h_vals);
    temp_etas = get<0>(env_data);
    temp_env = get<1>(env_data);

    // Write out envelope points
    ofile << ",\n\"damp_envelope_x\": [";
    for (int i=0; i<(int)temp_etas.size(); i++)
            ofile << temp_etas[i] << ", ";
    ofile << "]";

    ofile << ",\n\"damp_envelope_y\": [";
    for (int i=0; i<(int)temp_etas.size(); i++)
            ofile << temp_env[i] << ", ";
    ofile << "]";

    temp_etas.clear();
    temp_env.clear();

    ofile << "}";
    ofile.close();
}


// ========================================================================== //
// =============================== GW Macros ================================ //
// ========================================================================== //

GW_macro_args::GW_macro_args()
{
    kval = 10.0;
    kmin = 0.1;
    kmax = 100.0;
    zpts = 20000;
    kpts = 128;
    gstar = false;
    today = false;
    precision_damping = false;
    path = "outputs/GW/";
    addname = "GW.";
}

GW_macro_args::GW_macro_args(Parameters_from_initfile params, Cosmos *cosmos)
{
    kval = params.kmin;
    kmin = params.kmin;
    kmax = params.kmax;
    zpts = params.zpts;
    kpts = params.kpts;
    path =  params.path;
    addname =  "GW." + params.addname;
    gstar = false;
    today = false;
    precision_damping = false;
    cosm = cosmos;
}

void GW_macro_args::set_args(Parameters_from_initfile params)
{
    kval = params.kmin;
    kmin = params.kmin;
    kmax = params.kmax;
    zpts = params.zpts;
    kpts = params.kpts;
    path =  params.path;
    addname =  "GW." + params.addname;
}

void GW_macro_args::set_cosmology(Cosmos *cosmos)
{
    cosm = cosmos;
}

void GW_macro_args::show()
{
    cout << "kval: " << kval << "\n"
         << "kmin: " << kmin << "\n"
         << "kmax: " << kmax << "\n"
         << "zpts: " << zpts << "\n"
         << "kpts: " << kpts << "\n"
         << "gstar: " << gstar << "\n"
         << "today: " << today << "\n"
         << "precision_damping: " << precision_damping << "\n"
         << "path: " << path << "\n"
         << "addname: " << addname << endl;
}

void GW_sing_macro(GW_macro_args args)
{
    print_message(" Starting GW transfer computation");

    GW_evol *GW_obj = new GW_evol();
    GW_obj->verbosity = 2;
    GW_obj->include_gstar = args.gstar;
    GW_obj->set_precision_damping_params(args.precision_damping);

    args.show();

    GW_obj->init(*args.cosm, args.zpts, args.kval, args.today);

    GW_obj->solve_till_convergence();
    GW_obj->write_output(args.path + args.addname);
    GW_obj->write_run_json(args.path + args.addname);

    delete GW_obj;
}

void GW_today_macro(GW_macro_args args)
{
    print_message(" Starting GW transfer computation");

    // Even spacing in logk space
    vector<double> kvec(args.kpts);
    init_xarr(args.kmin, args.kmax, &kvec[0], args.kpts, 1, 0);

    vector<double> h_vec(args.kpts);
    vector<double> hprime_vec(args.kpts);
    vector<double> h_damp_vec(args.kpts);
    vector<double> hprime_damp_vec(args.kpts);

    int nthreads=1, thread_num=0;
#ifdef OPENMP_ACTIVATED
    nthreads=omp_get_max_threads();
#endif
    vector<GW_evol> GW_solvers(nthreads);

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), \
    shared(cout, kvec, h_vec, hprime_vec, h_damp_vec, hprime_damp_vec, GW_solvers, args, thread_num)
#endif
    for (int i=0; i<(int)kvec.size(); i++)
    {
        if ((i+1)%100 == 0)
            cout << i+1 << "/" << kvec.size() << endl;

#ifdef OPENMP_ACTIVATED
        thread_num=omp_get_thread_num();
#endif
        GW_evol* GW_obj = &GW_solvers[thread_num];

        GW_obj->include_gstar = args.gstar;
        GW_obj->set_precision_damping_params(args.precision_damping);

        GW_obj->init(*args.cosm, args.zpts, kvec[i], true);
        GW_obj->solve_till_convergence();

        h_vec[i] = GW_obj->free_h_vals[args.zpts-1];
        hprime_vec[i] = GW_obj->free_hprime_vals[args.zpts-1];
        h_damp_vec[i] = GW_obj->h_vals[args.zpts-1];
        hprime_damp_vec[i] = GW_obj->hprime_vals[args.zpts-1];
    }

    GW_solvers.clear();

    ofstream ofile;
    string fname = args.path + args.addname + ".dat";
    ofile.open(fname.c_str());
    if(!ofile) throw_error("GW_evol::write_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    /*
    ofile << "# k\\,[\\rm\\,Mpc^{-1}]"
          << " h_{\\rm\\,free}"
          << " h'_{\\rm\\,free}"
          << " h_{\\rm\\,damp}"
          << " h'_{\\rm\\,damp}"
          << endl;
    */
    ofile << "# k"
          << " h_free hprime_free"
          << " h_damp hprime_damp"
          << endl;
    for (int i=0; i<(int)kvec.size(); i++)
    {
        ofile << kvec[i]
              << " " << h_vec[i]
              << " " << hprime_vec[i]
              << " " << h_damp_vec[i]
              << " " << hprime_damp_vec[i]
              << endl;
    }
    ofile.close();
    kvec.clear();
    h_vec.clear();
    hprime_vec.clear();
    h_damp_vec.clear();
    hprime_damp_vec.clear();
}

void GW_today_env_macro(GW_macro_args args)
{
    print_message(" Starting GW transfer computation");

    // Even spacing in logk space
    vector<double> kvec(args.kpts);
    init_xarr(args.kmin, args.kmax, &kvec[0], args.kpts, 1, 0);

    vector<double> h_vec(args.kpts);
    vector<double> hprime_vec(args.kpts);
    vector<double> h_damp_vec(args.kpts);
    vector<double> hprime_damp_vec(args.kpts);

    int nthreads=1, thread_num=0;
#ifdef OPENMP_ACTIVATED
    nthreads=omp_get_max_threads();
#endif
    vector<GW_evol> GW_solvers(nthreads);

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), \
    shared(cout, kvec, h_vec, hprime_vec, h_damp_vec, hprime_damp_vec, GW_solvers, args, thread_num)
#endif
    for (int i=0; i<(int)kvec.size(); i++)
    {
        if ((i+1)%100 == 0)
            cout << i+1 << "/" << kvec.size() << endl;

#ifdef OPENMP_ACTIVATED
        thread_num=omp_get_thread_num();
#endif
        GW_evol* GW_obj = &GW_solvers[thread_num];

        GW_obj->init(*args.cosm, args.zpts, kvec[i], 0.001/kvec[i], min(args.cosm->eta(0.0)/const_Mpc + 24.0*PI/kvec[i], 18000));
        GW_obj->solve_till_convergence();

        GW_obj->set_envelope_spline(GW_obj->free_h_vals);
        h_vec[i] = exp(calc_spline_JC(log(GW_obj->get_eta(1.0)), GW_obj->mem_index_envelope));

        GW_obj->set_envelope_spline(GW_obj->free_hprime_vals);
        hprime_vec[i] = exp(calc_spline_JC(log(GW_obj->get_eta(1.0)), GW_obj->mem_index_envelope));

        GW_obj->set_envelope_spline(GW_obj->h_vals);
        h_damp_vec[i] = exp(calc_spline_JC(log(GW_obj->get_eta(1.0)), GW_obj->mem_index_envelope));

        GW_obj->set_envelope_spline(GW_obj->hprime_vals);
        hprime_damp_vec[i] = exp(calc_spline_JC(log(GW_obj->get_eta(1.0)), GW_obj->mem_index_envelope));
    }

    GW_solvers.clear();

    ofstream ofile;
    string fname = args.path + args.addname + ".dat";
    ofile.open(fname.c_str());
    if(!ofile) throw_error("GW_evol::write_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    /*
    ofile << "# k\\,[\\rm\\,Mpc^{-1}]"
          << " h^{\\rm\\,envelope}_{\\rm\\,free}"
          << " h'^{\\rm\\,envelope}_{\\rm\\,free}"
          << " h^{\\rm\\,envelope}_{\\rm\\,damp}"
          << " h'^{\\rm\\,envelope}_{\\rm\\,damp}"
          << endl;
    */
    ofile << "# k"
          << " henvelope_free"
          << " hprime_envelope_free"
          << " henvelope_damp"
          << " hprime_envelope_damp"
          << endl;
    for (int i=0; i<(int)kvec.size(); i++)
    {
        ofile << kvec[i]
              << " " << h_vec[i]
              << " " << hprime_vec[i]
              << " " << h_damp_vec[i]
              << " " << hprime_damp_vec[i]
              << endl;
    }
    ofile.close();
    kvec.clear();
    h_vec.clear();
    hprime_vec.clear();
    h_damp_vec.clear();
    hprime_damp_vec.clear();
}

void GW_grid_macro(GW_macro_args args)
{
    print_message(" Starting GW transfer computation");

    // Even spacing in logk space
    vector<double> kvec(args.kpts);
    init_xarr(args.kmin, args.kmax, &kvec[0], args.kpts, 1, 0);

    int nthreads=1, thread_num=0;
#ifdef OPENMP_ACTIVATED
    nthreads=omp_get_max_threads();
#endif
    vector<GW_evol> GW_solvers(nthreads);

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), shared(cout, args, kvec, GW_solvers, thread_num)
#endif
    for (int i=0; i<(int)kvec.size(); i++)
    {
        if ((i+1)%100 == 0)
            cout << i+1 << "/" << kvec.size() << endl;

#ifdef OPENMP_ACTIVATED
        thread_num=omp_get_thread_num();
#endif
        GW_evol* GW_obj = &GW_solvers[thread_num];

        GW_obj->include_gstar = args.gstar;
        GW_obj->set_precision_damping_params(args.precision_damping);

        GW_obj->init(*args.cosm, args.zpts, kvec[i], args.today);
        GW_obj->solve_till_convergence();
        GW_obj->write_reduced_output(args.path + "k" + int_to_string(i) + "." + args.addname);
        GW_obj->write_run_json(args.path + "k" + int_to_string(i) + "." + args.addname);
    }

    GW_solvers.clear();
    kvec.clear();
}

void GW_gstar_macro(GW_macro_args args)
{
    print_message(" Starting GW transfer computation");

    // Even spacing in logk space
    vector<double> kvec(args.kpts);
    init_xarr(args.kmin, args.kmax, &kvec[0], args.kpts, 1, 0);

    vector<double> gstar_off_free(args.kpts);
    vector<double> gstar_off_damped(args.kpts);
    vector<double> gstar_on_free(args.kpts);
    vector<double> gstar_on_damped(args.kpts);

    int nthreads=1, thread_num=0;
#ifdef OPENMP_ACTIVATED
    nthreads=omp_get_max_threads();
#endif
    vector<GW_evol> GW_solvers(2*nthreads);

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), \
    shared(cout, args, kvec, gstar_off_free, gstar_off_damped, gstar_on_free, gstar_on_damped, GW_solvers, thread_num)
#endif
    for (int i=0; i<(int)kvec.size(); i++)
    {
        if ((i+1)%100 == 0)
            cout << i+1 << "/" << kvec.size() << endl;

#ifdef OPENMP_ACTIVATED
        thread_num=omp_get_thread_num();
#endif
        GW_evol* GW_obj_on = &GW_solvers[2*thread_num];

        GW_obj_on->include_gstar = true;
        GW_obj_on->set_precision_damping_params(args.precision_damping);
        GW_obj_on->init(*args.cosm, args.zpts, kvec[i], 0.001/kvec[i], 107.0/kvec[i]);

        GW_evol* GW_obj_off = &GW_solvers[2*thread_num+1];

        GW_obj_off->include_gstar = false;
        GW_obj_off->set_precision_damping_params(args.precision_damping);
        GW_obj_off->init(*args.cosm, args.zpts, kvec[i], 0.001/kvec[i], 107.0/kvec[i]);

        if (kvec[i] > 1.0e+6)
        {
            GW_obj_on->solve_transfer();
            GW_obj_on->set_free_sol();
            GW_obj_off->solve_transfer();
            GW_obj_off->set_free_sol();
        }
        else
        {
            GW_obj_on->solve_till_convergence();
            GW_obj_off->solve_till_convergence();
        }

        double a_to_eval = exp(calc_spline_JC(log(100.0/kvec[i]), GW_obj_on->memindex_a_of_eta));
        a_to_eval = min(a_to_eval, exp(calc_spline_JC(log(100.0/kvec[i]), GW_obj_off->memindex_a_of_eta)));

        GW_obj_off->set_envelope_spline(GW_obj_off->free_h_vals);
        gstar_off_free[i] = exp(calc_spline_JC(log(GW_obj_off->get_eta(a_to_eval)), GW_obj_off->mem_index_envelope));

        GW_obj_off->set_envelope_spline(GW_obj_off->h_vals);
        gstar_off_damped[i] = exp(calc_spline_JC(log(GW_obj_off->get_eta(a_to_eval)), GW_obj_off->mem_index_envelope));

        GW_obj_on->set_envelope_spline(GW_obj_on->free_h_vals);
        gstar_on_free[i] = exp(calc_spline_JC(log(GW_obj_on->get_eta(a_to_eval)), GW_obj_on->mem_index_envelope));

        GW_obj_on->set_envelope_spline(GW_obj_on->h_vals);
        gstar_on_damped[i] = exp(calc_spline_JC(log(GW_obj_on->get_eta(a_to_eval)), GW_obj_on->mem_index_envelope));
    }

    GW_solvers.clear();

    ofstream ofile;
    string fname = args.path + args.addname + ".dat";
    ofile.open(fname.c_str());
    if(!ofile) throw_error("GW_evol::write_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    /*
    ofile << "# k\\,[\\rm\\,Mpc^{-1}]"
          << " {g_*{\\rm\\,on,\\,\\,free}}"
          << " {g_*{\\rm\\,on,\\,\\,Damped}}"
          << " {g_*{\\rm\\,off,\\,\\,free}}"
          << " {g_*{\\rm\\,off,\\,\\,Damped}}"
          << endl;
    */
    ofile << "# k"
          << " gstar_on_free"
          << " gstar_on_Damped"
          << " gstar_off_free"
          << " gstar_off_Damped"
          << endl;

    for (int i=0; i<args.kpts; i++)
    {
        ofile << kvec[i]
              << " " << gstar_on_free[i]
              << " " << gstar_on_damped[i]
              << " " << gstar_off_free[i]
              << " " << gstar_off_damped[i]
              << endl;
    }
    ofile.close();
    kvec.clear();
    gstar_off_free.clear();
    gstar_off_damped.clear();
    gstar_on_free.clear();
    gstar_on_damped.clear();
}

void GW_damping_width_macro(GW_macro_args args)
{
  print_message(" Starting GW transfer computation");

  args.path+="GW.";

  // Even spacing in logk space
  vector<double> kvec(args.kpts);
  init_xarr(args.kmin, args.kmax, &kvec[0], args.kpts, 1, 0);

  for (int j=0; j<11; j++)
  {
  cout << "Starting width " << 1.0*j/10.0 << endl;
  vector<double> D_vals(args.kpts);

      int nthreads=1, thread_num=0;
#ifdef OPENMP_ACTIVATED
      nthreads=omp_get_max_threads();
#endif
      vector<GW_evol> GW_solvers(nthreads);

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), \
    shared(cout, args, kvec, D_vals, GW_solvers, j, thread_num)
#endif
  for (int i=0; i<(int)kvec.size(); i++)
  {
      if ((i+1)%100 == 0) cout << i+1 << "/" << kvec.size() << endl;

#ifdef OPENMP_ACTIVATED
      thread_num=omp_get_thread_num();
#endif
      GW_evol* GW_obj = &GW_solvers[thread_num];

      GW_obj->include_gstar = args.gstar;
      GW_obj->set_precision_damping_params(args.precision_damping);

      GW_obj->smooth_damping_width = 1.0*j/10.0;
      GW_obj->init(*args.cosm, args.zpts, kvec[i], 0.001/kvec[i], 250.0/kvec[i]);
      GW_obj->solve_till_convergence();
      D_vals[i] = GW_obj->get_damping_factor();
  }

  GW_solvers.clear();

  ofstream ofile;
  string fname = args.path + args.addname + int_to_string(j, 2) + ".dat";
  ofile.open(fname.c_str());
  if(!ofile) throw_error("GW_evol::write_output", "Unable to open output file " + fname, 1);
  ofile.precision(16);

  ofile << "# k\\,[\\rm\\,Mpc^{-1}] \\mathcal{D}" << endl;
  for (int i=0; i<args.kpts; i++)
      ofile << kvec[i] << " " << D_vals[i] << endl;
  ofile.close();
  D_vals.clear();
  }
  kvec.clear();
}

void GW_fnu0_macro(GW_macro_args args)
{
    print_message(" Starting GW transfer computation");

    // Use kpts as the number of fnu0 points
    vector<double> fnu0_vec(args.kpts);
    init_xarr(0.0, 1.0, &fnu0_vec[0], args.kpts, 0, 0);

    vector<double> D_vec(args.kpts);

    int nthreads=1, thread_num=0;
#ifdef OPENMP_ACTIVATED
    nthreads=omp_get_max_threads();
#endif
    vector<GW_evol> GW_solvers(nthreads);

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), \
    shared(cout, fnu0_vec, D_vec, GW_solvers, args, thread_num)
#endif
    for (int i=0; i<(int)fnu0_vec.size(); i++)
    {
        if ((i+1)%100 == 0)
            cout << i+1 << "/" << fnu0_vec.size() << endl;

#ifdef OPENMP_ACTIVATED
        thread_num=omp_get_thread_num();
#endif
        GW_evol* GW_obj = &GW_solvers[thread_num];

        GW_obj->include_gstar = args.gstar;
        GW_obj->set_precision_damping_params(args.precision_damping);

        GW_obj->init(*args.cosm, args.zpts, 300.0, args.today);
        GW_obj->f_nu_0 = fnu0_vec[i];
        GW_obj->solve_till_convergence();

        fnu0_vec[i] = GW_obj->f_nu_0;
        D_vec[i] = GW_obj->get_damping_factor();
    }

    GW_solvers.clear();

    ofstream ofile;
    string fname = args.path + args.addname + ".dat";
    ofile.open(fname.c_str());
    if(!ofile) throw_error("GW_evol::write_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    //ofile << "# f_{\\nu,0} \\mathcal{D}" << endl;
    ofile << "# fnu_0 D_coeff" << endl;
    for (int i=0; i<(int)fnu0_vec.size(); i++)
        ofile << fnu0_vec[i] << " " << D_vec[i] << endl;

    ofile.close();
    fnu0_vec.clear();
    D_vec.clear();
}
