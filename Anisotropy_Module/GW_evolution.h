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
    double H, Om_m, Om_rel, Om_L, H0, kv, z_start;
    int verbosity;
    vector<double> eta_vals;
    vector<double> a_vals;
    vector<double> h_vals;
    vector<double> hprime_vals;
    Cosmos cosmos;

    GW_evol(Cosmos &cosmos_in, vector<double> etavec_in,
            double k_in, double z_start_in);

    void algebraic_update(double z);

    void define_initial_conditions(double *y);

    void def_GW_ODE(double eta, double *y, double *f, int col);

    void solve_transfer();

    void write_output(string name);

    static double approx_h(double k, double eta, double eta_eq=500.0);

    static double approx_hprime(double k, double eta, double eta_eq=500.0);
};

#endif
