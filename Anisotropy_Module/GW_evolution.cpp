//==================================================================================================
// Author: Tom Kite (Jan 2021)
// Last modification: Jan 2021
// University of Manchester
// All rights reserved.
//==================================================================================================

#include <vector>
#include <string>
#include <iostream>
#include <fstream>
#include <cmath>
#include <gsl/gsl_sf_bessel.h>

#include "ODE_solver.h"
#include "GW_evolution.h"
#include "routines.h"
#include "Cosmos.h"
#include "physical_consts.h"

using namespace std;
using namespace ODE_solver;

GW_evol::GW_evol(Cosmos &cosmos_in, int zpts_in, double k_in)
{
    cosmos = cosmos_in;
    kv = k_in;

    H0 = cosmos.Get_H0()*const_Mpc*1.0e-5/3.0e+5;
    Om_m = cosmos.Get_O_m();
    Om_rel = cosmos.Get_O_rel();
    Om_L = cosmos.Get_O_L();

    z_eq = cosmos.get_z_eq();
    eta_eq = cosmos.get_eta_eq();
    eta_nu = cosmos.eta(1.0e+6/cosmos.Get_T_CMB0_eV())/const_Mpc;

    double eta_start = 0.001/kv;
    double eta_end = min(pow(3.0e+11, 0.5)/kv, cosmos.eta(0.0)/const_Mpc);
    eta_vals.resize(zpts_in, 0.0);
    init_xarr(eta_start, eta_end, &eta_vals[0], zpts_in, 1);

    a_start = eta_start*H0*pow(Om_rel, 0.5);

    h_vals.resize(zpts_in, 0.0);
    hprime_vals.resize(zpts_in, 0.0);
    prev_hprime_vals.resize(zpts_in, 0.0);
    a_vals.resize(zpts_in, 0.0);
    free_h_vals.resize(zpts_in, 0.0);
    free_hprime_vals.resize(zpts_in, 0.0);

    mem_index_nu_damping = -1;

    verbosity = 0;
    return;
}

GW_evol::~GW_evol()
{
    eta_vals.clear();
    a_vals.clear();
    h_vals.clear();
    hprime_vals.clear();
}

void GW_evol::set_damping_term(vector<double> damp_in)
{
    vector<double> log_eta(eta_vals.size());
    for (int i=0; i<(int)eta_vals.size(); i++)
        log_eta[i] = log(eta_vals[i]);
    mem_index_nu_damping = calc_spline_coeffies_JC(eta_vals.size(), &log_eta[0], &damp_in[0], "GW_evol::nu_damp");
    log_eta.clear();
}

void GW_evol::algebraic_update(double a)
{
    H = H0*pow(Om_m/pow(a, 3.0) + Om_rel/pow(a, 4.0) + Om_L, 0.5);
    return;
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
    double h = y[0];
    double h_prime = y[1];
    double a = y[2];

    algebraic_update(a);

    f[0] = h_prime;
    f[1] = -kv*kv*h - 2*a*H*h_prime + nu_damp_spl(eta);
    f[2] = a*a*H;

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
    tols.rel.resize(neq, 1.0e-5);
    tols.abs.resize(neq, 1.0e-20);

    ODE_Solver_info.p = this;

    //==============================================================================================
    // redshift loop variables
    //==============================================================================================
    double dzmax_fac = 1.0, dzmin_fac = 1.0e-5;
    double etain = eta_vals[0];
    int maxorder = 6;

    //==============================================================================================
    // Initialise perturbation
    //==============================================================================================
    Sz.z=etain;
    define_initial_conditions(&(Sz.y[0]));
    algebraic_update(etain);

    h_vals[0] = Sz.y[0];
    hprime_vals[0] =  Sz.y[1];
    a_vals[0] =  Sz.y[2];

    ODE_Solver_info.reset_Solver_Info();
    ODE_Solver_set_up_solution_and_memory(Sz, tols,
                                          ODE_Solver_info,
                                          [](int *neq, double *z, double *y, double *f, int col, void *p)
                                          {
                                              GW_evol *d = (GW_evol *)p;
                                              d->def_GW_ODE(*z, y, f, col);
                                          },
                                          1);

    //==============================================================================================
    // Start main loop
    //==============================================================================================
    for (int eta_counter=1; eta_counter<(int)eta_vals.size(); eta_counter++){
        double etaout = eta_vals[eta_counter];
        if (verbosity > 2) cout << "Starting loop with eta=" << etaout << " Mpc^-1." << endl;

        ODE_Solver_Solve_history_PDE_ODE_OAE(etain, etaout,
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
                  //<< " a= " << Sz.y[2]
                  << " H=" << 3.0e5*H << " km/s/Mpc"
                  << " k=" << kv << " Mpc^-1"
                  << " damping= " << nu_damp_spl(etain)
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
        if (i != 0)
            cout << convergence_test() << endl;
        set_damping_term(get_damping_vec());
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

void GW_evol::solve_till_convergence(double converg_lim)
{
    while (true)
    {
        solve_transfer();
        double current_converge = convergence_test();

        if (verbosity > 0)
        cout << current_converge << endl;

        if (current_converge < converg_lim)
            break;

        set_damping_term(get_damping_vec());
        for (int j=0; j<(int)eta_vals.size(); j++)
            prev_hprime_vals[j] = hprime_vals[j];
    }
}

double GW_evol::convergence_test()
{
    double rval = 0.0;
    for (int i=0; i<(int)eta_vals.size(); i++)
    {
        double x = abs(hprime_vals[i]);
        double y = abs(prev_hprime_vals[i]);
        if (x != 0 || y != 0)
            rval += pow((x-y)/(x+y), 2.0);
    }
    return rval/eta_vals.size();
}

double GW_evol::approx_h(double k, double eta, double eta_eq)
{
    if (eta <= eta_eq)
        return gsl_sf_bessel_j0(k*eta);
    double norm = gsl_sf_bessel_j0(k*eta_eq)/(3.0*gsl_sf_bessel_j1(k*eta_eq)/(k*eta_eq));
    return 3.0*norm*gsl_sf_bessel_j1(k*eta)/(k*eta);
}

double GW_evol::approx_hprime(double k, double eta, double eta_eq)
{
    if (eta <= eta_eq)
        return -k*gsl_sf_bessel_j0(k*eta);
    double norm = gsl_sf_bessel_j0(k*eta_eq)/(3.0*gsl_sf_bessel_j1(k*eta_eq)/(k*eta_eq));
    return -k*3.0*norm*gsl_sf_bessel_j1(k*eta)/(k*eta);
}

double GW_evol::damping_kernal(double k, double eta, double eta_dummy)
{
    double delta_eta = eta - eta_dummy;
    return gsl_sf_bessel_j2(k*delta_eta)*pow(k*delta_eta, -2.0);
}

vector<double> GW_evol::get_damping_vec()
{
    double O_g = cosmos.Get_O_g();
    double O_rel = cosmos.Get_O_rel();
    double f_nu_0 = (O_rel - O_g)/O_rel;
    double a_eq = 1/(1+z_eq);
    vector<double> damping_vals(eta_vals.size());

    for (int i=0; i<(int)eta_vals.size(); i++)
    {
        double eta_f = eta_vals[i];
        double a_f = a_vals[i];
        algebraic_update(a_f);
        double prefac = -24.0*f_nu_0*pow(a_f*H, 2.0)/(1.0+a_f/a_eq);
        double rval = 0.0;
        for (int j=0; j<i-1; j++)
        {
            // Make general parameter
            if (eta_vals[j] < eta_nu)
                continue;
            rval += (eta_vals[j+1]-eta_vals[j])*(
                damping_kernal(kv, eta_f, eta_vals[j])*hprime_vals[j]
                +4*damping_kernal(kv, eta_f, (eta_vals[j]+eta_vals[j+1])/2.0)*(hprime_vals[j]+hprime_vals[j+1])/2.0
                +damping_kernal(kv, eta_f, eta_vals[j+1])*hprime_vals[j+1]
            )/6.0;
        }
        damping_vals[i] = prefac*rval;
    }

    return damping_vals;
}

double GW_evol::nu_damp_spl(double eta)
{
    if (mem_index_nu_damping == -1)
        return 0.0;
    return calc_spline_JC(log(eta), mem_index_nu_damping);
}

void GW_evol::write_output(string name)
{
    ofstream ofile;
    string fname = name + ".dat";
    ofile.open(fname.c_str());
    if(!ofile) throw_error("GW_evol::write_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    vector<double> damping_vec = get_damping_vec();

    ofile << "# \\eta a H h_{\\rm\\,free} h'_{\\rm\\,free} h_{\\rm\\,damp} h'_{\\rm\\,damp} h_{\\rm\\,approx} h'_{\\rm\\,approx} \\mathcal{S}_{\\nu}" << endl;
    for (int i=0; i<(int)eta_vals.size(); i++)
    {
        double eta = eta_vals[i];
        algebraic_update(a_vals[i]);
        ofile << eta_vals[i]
              << " " << a_vals[i]
              << " " << H
              << " " << free_h_vals[i]
              << " " << free_hprime_vals[i]
              << " " << h_vals[i]
              << " " << hprime_vals[i]
              << " " << approx_h(kv, eta, eta_eq)
              << " " << approx_hprime(kv, eta, eta_eq)
              << " " << damping_vec[i]
              << endl;
    }
    ofile.close();
}

void GW_evol::write_run_details(string name)
{
    ofstream ofile;
    string fname = name + ".json";
    ofile.open(fname.c_str());
    if(!ofile) throw_error("GW_evol::write_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);
    ofile << "{";

    // Write basic info
    ofile << "\"kv\": \"" << kv <<"\"";

    // Write out envelope points
    ofile << ",\n\"free_envelope\": \"";
    int counter = 0;
    for (int i=1; i<(int)eta_vals.size()-1; i++)
    {
        if (free_hprime_vals[i]*free_hprime_vals[i+1] <= 0)
        {
            if (counter != 0) ofile << ", ";
            ofile << "(" << (eta_vals[i]+eta_vals[i+1])/2.0
                  << ", " << (free_h_vals[i]+free_h_vals[i+1])/2.0 << ")";
            counter++;
        }
        if (counter == -1)
            break;
    }
    ofile << "\"";

    // Write out envelope points
    ofile << ",\n\"damp_envelope\": \"";
    counter = 0;
    for (int i=1; i<(int)eta_vals.size()-1; i++)
    {
        if (hprime_vals[i]*hprime_vals[i+1] <= 0)
        {
            if (counter != 0) ofile << ", ";
            ofile << "(" << (eta_vals[i]+eta_vals[i+1])/2.0
                  << ", " << (h_vals[i]+h_vals[i+1])/2.0 << ")";
            counter++;
        }
        if (counter == -1)
            break;
    }
    ofile << "\"";

    ofile << "}";
    ofile.close();
}
