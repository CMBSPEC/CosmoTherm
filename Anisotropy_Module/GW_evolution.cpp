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

GW_evol::GW_evol(Cosmos &cosmos_in, vector<double> etavec_in,
                 double k_in, double z_start_in)
{
    for (int i=0; i<(int)etavec_in.size(); i++)
        eta_vals.push_back(etavec_in[i]);
    int length = eta_vals.size();
    h_vals.resize(length, 0.0);
    hprime_vals.resize(length, 0.0);
    a_vals.resize(length, 0.0);
    kv = k_in;
    cosmos = cosmos_in;
    z_start = z_start_in;

    // TODO: Get these from cosmos
    H0 = cosmos.Get_H0()*const_Mpc*1.0e-5/3.0e+5;
    Om_m = cosmos.Get_O_m();
    Om_rel = cosmos.Get_O_rel();
    Om_L = cosmos.Get_O_L();

    verbosity = 2;
    return;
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
    y[2] = 1.0/(1.0+z_start);
    return;
}

void GW_evol::def_GW_ODE(double eta, double *y, double *f, int col)
{
    double h = y[0];
    double h_prime = y[1];
    double a = y[2];

    algebraic_update(a);

    f[0] = h_prime;
    f[1] = -kv*kv*h - 2*a*H*h_prime;
    f[2] = a*a*H;

    return;
}

void GW_evol::solve_transfer()
{
    if (verbosity > 0)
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
    tols.rel.resize(neq, 1.0e-4);
    tols.abs.resize(neq, 1.0e-30);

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
        if (verbosity > 1) cout << "Starting loop with eta=" << etaout << " Mpc^-1." << endl;

        ODE_Solver_Solve_history_PDE_ODE_OAE(etain, etaout,
                                             dzmin_fac*fabs(etaout-etain),
                                             dzmax_fac*fabs(etaout-etain),
                                             Sz, ODE_Solver_info,
                                             neq, 0, maxorder);

         h_vals[eta_counter] = Sz.y[0];
         hprime_vals[eta_counter] =  Sz.y[1];
         a_vals[eta_counter] =  Sz.y[2];
         etain = etaout;

         if(verbosity > 1)
         {
             cout << " h=" << Sz.y[0]
                  << " hprime=" << Sz.y[1]
                  //<< " a= " << Sz.y[2]
                  << " H=" << 3.0e5*H << " km/s/Mpc"
                  << " k=" << kv << " Mpc^-1"
                  << endl;
         }
    }
    // Clear memory and free structures
    Sz.clear();
    tols.clear();
    ODE_Solver_info.clear();

    if (verbosity > 0)
    cout << "Done!" << endl << endl;
    return;
}

void GW_evol::write_output(string name)
{
    ofstream ofile;
    string fname = name + ".dat";
    ofile.open(fname.c_str());
    if(!ofile) throw_error("GW_evol::write_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    ofile << "# \\eta a H h h' h_{approx\\rm} h'_{approx\\rm}" << endl;
    for (int eta_ind=0; eta_ind<(int)eta_vals.size(); eta_ind++)
    {
        double eta = eta_vals[eta_ind];
        algebraic_update(a_vals[eta_ind]);
        ofile << eta_vals[eta_ind]
              << " " << a_vals[eta_ind]
              << " " << H
              << " " << h_vals[eta_ind]
              << " " << hprime_vals[eta_ind]
              << " " << approx_h(kv, eta)
              << " " << approx_hprime(kv, eta)
              << endl;
    }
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
