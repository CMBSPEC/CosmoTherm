//==================================================================================================
// Author: Tom Kite (Jan 2021)
// Last modification: March 2021
// University of Manchester
// All rights reserved.
//==================================================================================================

#include <vector>
#include <string>
#include <tuple>
#include <iostream>
#include <fstream>
#include <cmath>
#include <gsl/gsl_sf_bessel.h>

#include "ODE_solver.h"
#include "GW_evolution.h"
#include "routines.h"
#include "Integration_routines.h"
#include "Cosmos.h"
#include "physical_consts.h"

using namespace std;
using namespace ODE_solver;

void glob_ODEdef_GW(int *neq, double *z, double *y, double *f, int col, void *p)
{
    GW_evol *d = (GW_evol *)p;
    d->def_GW_ODE(*z, y, f, col);
    return;
}

GW_evol::GW_evol()
{
    vector<double> temp_x(3);
    vector<double> temp_y(3);
    temp_x[0] = 0.0;
    temp_x[1] = 1.0;
    temp_x[2] = 2.0;
    mem_index_nu_damping = calc_spline_coeffies_JC(temp_x.size(), &temp_x[0], &temp_y[0], "GW_evol::nu_damp");
    mem_index_hprime = calc_spline_coeffies_JC(temp_x.size(), &temp_x[0], &temp_y[0], "GW_evol::h_prime");
    mem_index_envelope = calc_spline_coeffies_JC(temp_x.size(), &temp_x[0], &temp_y[0], "GW_evol::env_interp");

    temp_x.clear();
    temp_y.clear();
}

GW_evol::~GW_evol()
{
    free_spline_JC(mem_index_nu_damping);
    free_spline_JC(mem_index_envelope);
    eta_vals.clear();
    log_eta_vals.clear();
    a_vals.clear();
    h_vals.clear();
    hprime_vals.clear();
    prev_hprime_vals.clear();
    free_h_vals.clear();
    free_hprime_vals.clear();
}

/*
void GW_evol::init(Cosmos &cosmos, int zpts_in, double k_in, bool force_eta_0)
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

    H0 = cosmos.Get_H0()*const_Mpc/const_cl;
    Om_m = cosmos.Get_O_m();
    Om_rel = cosmos.Get_O_rel();
    Om_L = cosmos.Get_O_L();

    z_eq = cosmos.get_z_eq();
    eta_eq = cosmos.get_eta_eq()/const_Mpc;
    eta_nu = cosmos.eta(2.0e+6/cosmos.Get_T_CMB0_eV())/const_Mpc;
    eta_lambda = cosmos.get_eta_lambda()/const_Mpc;
    eta_0 = cosmos.eta(0.0)/const_Mpc;
    f_nu_0 = (cosmos.Get_O_rel()-cosmos.Get_O_g())/cosmos.Get_O_rel();
    eta_star = 4.0/H0*pow(Om_rel,0.5)/Om_m;

    double eta_start = 0.1/kv;
    double eta_end = min(pow(5.0e+7, 0.5)/kv, eta_0);
    if (force_eta_0)
        eta_end = eta_0;

    eta_vals.resize(zpts_in, 0.0);
    init_xarr(eta_start, eta_end, &eta_vals[0], zpts_in, 1, 0);

    log_eta_vals.resize(zpts_in, 0.0);
    for (int i=0; i<(int)eta_vals.size(); i++)
        log_eta_vals[i] = log(eta_vals[i]);

    a_start = eta_start*H0*pow(Om_rel, 0.5) + pow(eta_start*H0/2.0, 2.0)*Om_m;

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
*/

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

    H0 = cosmos.Get_H0()*const_Mpc/const_cl;
    Om_m = cosmos.Get_O_m();
    Om_rel = cosmos.Get_O_rel();
    Om_L = cosmos.Get_O_L();

    z_eq = cosmos.get_z_eq();
    eta_eq = cosmos.get_eta_eq()/const_Mpc;
    eta_nu = cosmos.eta(2.0e+6/cosmos.Get_T_CMB0_eV())/const_Mpc;
    eta_lambda = cosmos.get_eta_lambda()/const_Mpc;
    eta_0 = cosmos.eta(0.0)/const_Mpc;
    f_nu_0 = (cosmos.Get_O_rel()-cosmos.Get_O_g())/cosmos.Get_O_rel();
    eta_star = 4.0/H0*pow(Om_rel,0.5)/Om_m;

    eta_vals.resize(zpts_in, 0.0);
    init_xarr(eta_start, eta_end, &eta_vals[0], zpts_in, 1, 0);
    eta_vals[zpts_in-1] = eta_end;

    log_eta_vals.resize(zpts_in, 0.0);
    for (int i=0; i<(int)eta_vals.size(); i++)
        log_eta_vals[i] = log(eta_vals[i]);

    a_start = eta_start*H0*pow(Om_rel, 0.5) + pow(eta_start*H0/2.0, 2.0)*Om_m;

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
        init(cosmos, zpts_in, k_in, 0.1/k_in, cosmos.eta(0.0)/const_Mpc);
    else
        init(cosmos, zpts_in, k_in);
    return;
}

void GW_evol::init(Cosmos &cosmos, int zpts_in, double k_in)
{
    init(cosmos, zpts_in, k_in,
         0.1/k_in,
         min(pow(5.0e+7, 0.5)/k_in, cosmos.eta(0.0)/const_Mpc));
    return;
}

double GW_evol::get_H(double a)
{
    return H0*pow((Om_m + Om_rel/a)/(a*a*a) + Om_L, 0.5);
}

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

    // Initialize solutions and derivatives
    Sz.y.resize(neq, 0.0);
    Sz.dy.resize(neq, 0.0);

    // Initialize standard tolerance
    tols.rel.resize(neq, 1.0e-6);
    tols.abs.resize(neq, 1.0e-15);

    ODE_Solver_info.p = this;

    //==============================================================================================
    // redshift loop variables
    //==============================================================================================
    double dzmax_fac = 0.5, dzmin_fac = 1.0e-4;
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
                                             etaout + PI/2.0/kv,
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

        for (int j=0; j<(int)eta_vals.size(); j++)
        {
            free_h_vals[j] = h_vals[j];
            free_hprime_vals[j] = hprime_vals[j];
        }
    }
}

void GW_evol::solve_till_convergence(double converg_lim, int iteration_lim)
{
    double converge;
    for (int i=0; i<iteration_lim; i++)
    {
        solve_transfer();
        set_damping_spl();

        if (i==0)
        {
            for (int j=0; j<(int)eta_vals.size(); j++)
            {
                free_h_vals[j] = h_vals[j];
                free_hprime_vals[j] = hprime_vals[j];
                prev_hprime_vals[j] = hprime_vals[j];
            }
            continue;
        }

        converge = convergence_test();
        if (verbosity > 1)
            cout << converge << endl;

        if (converge < converg_lim)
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

double GW_evol::damping_kernal(double k, double eta, double eta_dummy)
{
    double delta_eta = eta - eta_dummy;
    return gsl_sf_bessel_j2(k*delta_eta)*pow(k*delta_eta, -2.0);
}

/*
void GW_evol::set_damping_spl()
{
    double a_eq = 1.0/(1.0+z_eq);
    vector<double> damping_vals, leta_vals;

    for (int i=0; i<(int)eta_vals.size()-1; i+=10)
    {
        double eta_f = eta_vals[i];
        double a_f = a_vals[i];
        double H = get_H(a_f);
        double prefac = -24.0*f_nu_0*pow(a_f*H, 2.0)/(1.0+a_f/a_eq);
        double rval = 0.0;
        for (int j=0; j<i-10; j+=10)
        {
            // TODO: Make general parameter
            if (eta_vals[j] < eta_nu)
                continue;
            rval += (eta_vals[j+10]-eta_vals[j])*(
                damping_kernal(kv, eta_f, eta_vals[j])*hprime_vals[j]
                +4*damping_kernal(kv, eta_f, (eta_vals[j]+eta_vals[j+10])/2.0)*(hprime_vals[j]+hprime_vals[j+10])/2.0
                +damping_kernal(kv, eta_f, eta_vals[j+10])*hprime_vals[j+10]
            )/6.0;
        }
        damping_vals.push_back(prefac*rval);
        leta_vals.push_back(log_eta_vals[i]);
    }

    damping_vals.push_back(damping_vals[damping_vals.size()-1]);
    leta_vals.push_back(log_eta_vals[log_eta_vals.size()-1]);

    update_spline_coeffies_JC(mem_index_nu_damping, leta_vals.size(), &leta_vals[0], &damping_vals[0], "GW_evol::nu_damp");

    damping_vals.clear();
    leta_vals.clear();
}
*/

void GW_evol::set_damping_spl()
{
    int ind_skip = eta_vals.size() / 2000;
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
        double rval = 0.0;
        if (eta_vals[i] > eta_nu)
        {
            // Integarate using a lambda function, which passes in this object as optional void *pars
            Integrate_using_Chebyshev(log_eta_vals[0], log_eta_vals[i], -5, 1.0, 1.0,
                                      [](double eta_search, void *pars) -> double
                                      {
                                          GW_evol *d = (GW_evol *)pars;
                                          double integrand = d->damping_kernal(d->kv, d->integration_var_eta_f, exp(eta_search));
                                          integrand *= calc_spline_JC(eta_search, d->mem_index_hprime);
                                          return exp(eta_search)*integrand;
                                      },
                                      this,
                                      &dump, &rval);
        }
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

    auto env_data = get_envelope_points(vals, valsprime);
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

    for (int i=0; i<(int)temp_etas.size(); i++)
    {
        temp_etas[i] = log(temp_etas[i]);
        temp_env[i] = abs(temp_env[i]);
    }

    update_spline_coeffies_JC(mem_index_envelope, temp_etas.size(), &temp_etas[0], &temp_env[0], "GW_evol::temp_spline");

    double log_gradient;
    int first_ind = -1;
    int last_ind = -1;

    for (int i=0; i<(int)eta_vals.size(); i++)
    {
        if (log_eta_vals[i] < temp_etas[0])
            first_ind = i+1;
        else if (log_eta_vals[i] < temp_etas[temp_etas.size()-1])
        {
            rval[i] = calc_spline_JC(log_eta_vals[i], mem_index_envelope);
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

void GW_evol::write_output(string name, int ind_skip)
{
    ofstream ofile;
    string fname = name + ".dat";
    ofile.open(fname.c_str());
    if(!ofile) throw_error("GW_evol::write_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    vector<double> free_env = get_envelope_interp(free_h_vals, free_hprime_vals);
    vector<double> damp_env = get_envelope_interp(h_vals, hprime_vals);

    ofile << "# \\eta\\,[\\rm\\,Mpc] a H"
          << " h_{\\rm\\,free} h'_{\\rm\\,free}"
          << " h^{\\rm\\,envelope}_{\\rm\\,free}"
          << " h_{\\rm\\,damp} h'_{\\rm\\,damp}"
          << " h^{\\rm\\,envelope}_{\\rm\\,damp}"
          << " h_{\\rm\\,approx} h'_{\\rm\\,approx}"
          << " \\mathcal{S}_{\\nu}"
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

    ofile << "# \\eta\\,[\\rm\\,Mpc]"
          << " h_{\\rm\\,free} h'_{\\rm\\,free}"
          << " h_{\\rm\\,damp} h'_{\\rm\\,damp}"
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
    ofile << ",\n\"eta_lambda\": " << eta_lambda;
    ofile << ",\n\"eta_star\": " << eta_star;
    ofile << ",\n\"eta_0\": " << eta_0;
    ofile << ",\n\"Om_m\": " << Om_m;
    ofile << ",\n\"Om_rel\": " << Om_rel;
    ofile << ",\n\"Om_L\": " << Om_L;
    ofile << ",\n\"H0\": " << H0;
    ofile << ",\n\"converged\": \"" << converged <<"\"";


    vector<double> temp_etas;
    vector<double> temp_env;
    auto env_data = get_envelope_points(free_h_vals, free_hprime_vals);
    temp_etas = get<0>(env_data);
    temp_env = get<1>(env_data);

    // Write out envelope points
    ofile << ",\n\"free_envelope\": \"";
    for (int i=0; i<(int)temp_etas.size(); i++)
    {
            if (i != 0) ofile << ", ";
            ofile << "(" << temp_etas[i]
                  << ", " << temp_env[i] << ")";
    }
    ofile << "\"";
    temp_etas.clear();
    temp_env.clear();

    env_data = get_envelope_points(h_vals, hprime_vals);
    temp_etas = get<0>(env_data);
    temp_env = get<1>(env_data);

    // Write out envelope points
    ofile << ",\n\"damp_envelope\": \"";
    for (int i=0; i<(int)temp_etas.size(); i++)
    {
            if (i != 0) ofile << ", ";
            ofile << "(" << temp_etas[i]
                  << ", " << temp_env[i] << ")";
    }
    ofile << "\"";
    temp_etas.clear();
    temp_env.clear();

    ofile << "}";
    ofile.close();
}
