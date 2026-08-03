//============================================================================//
// Author: Tom Kite and Jens Chluba (April 2022)
// Last modification: August 2022
// University of Manchester
// All rights reserved.
//============================================================================//
#ifndef ANISO_DELTAE_H
#define ANISO_DELTAE_H

#include "Cosmos.h"
#include "freq_hierarchy.hpp"
#include "ODE_defs_aniso.hpp"

//============================================================================//
// standard anisotropy definition with electron fluctuations
//============================================================================//
struct aniso_system_deltae_pars : aniso_system_pars
{
    int pmax;
    string moment_model;   // "X"
                           // "deltaX"

    aniso_system_deltae_pars()
    {
        pmax=2;
        moment_model="X";
        aniso_system_pars();
    }
};

//============================================================================//
class aniso_system_deltae: public FH_ODE_def
{
private:
    Cosmos* cosm;
    double k_Mpc, kv;
    bg_quantities bg;
    pert_vars pv;
    aniso_system_deltae_pars pars;

    int shift, neq_single;
    int n_neutrino, n_theta, n_p;
    
    vector<int> index_phi;
    vector<int> index_delta_dm, index_v_dm;
    vector<int> index_delta_b, index_v_b;
    vector<int> index_theta, index_theta_P, index_neutrino;

    vector<double> Lambda;
    
    spline_cache* splines;
    recombination_splines rec_splines;
    recombination_sig2b rec_sig2b;

    int set_indices();

    double get_j_00_source(PS_request);
    double get_j_10_source(PS_request);
    double get_j_20_source(PS_request);
    double get_j_22_source(PS_request);

    void background_update(double);
    void algebraic_update(int, double, double*, int);

    void add_Psi_terms(int, double Psi, double *f);
    void add_Phidot_terms(int, double Phidot, double *f);
    
    void def_eval_A(int p, double z, double* state, double *f);
    void def_eval_A_jac(int p, double z, double* state, double *f, int col);
    void def_eval_B(int pi, int po, double z, double* state, double *f, double fac=1.0);
    void def_eval_B_jac(int pi, int po, double z, double* state, double *f, int col, double fac=1.0);

    void def_ODE_full(int, double, double*, double*);
    void def_ODE_jac_simp(int, double, double*, double*, int);
    void def_ODE_jac(int, double, double*, double*, int);

public:
    
    aniso_system_deltae(Cosmos *cosm, double k_in, aniso_system_deltae_pars pars);
    ~aniso_system_deltae() {}

    void set_initial_conditions(double, string sel="adiabatic");

    vector<string> get_redshift_info_header();
    vector<double> get_redshift_info();
    double get_eta(double z){ return splines->eta(z); };
    double get_k_Mpc(){ return k_Mpc; }
    double get_v_b(){ return _state.y[index_v_b[0]]; }
    double get_psi(){ return pv.psi; }

    void def_ODE(int, double, double*, double*, int);
};

#endif
//============================================================================//
//============================================================================//



