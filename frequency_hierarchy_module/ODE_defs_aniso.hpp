//============================================================================//
// Author: Tom Kite and Jens Chluba (April 2022)
// Last modification: August 2022
// University of Manchester
// All rights reserved.
//============================================================================//
#ifndef ANISO_H
#define ANISO_H

#include "Cosmos.h"
#include "freq_hierarchy.hpp"

//============================================================================//
// standard anisotropy definition
//============================================================================//
struct aniso_system_pars
{
    int ell_max_nu;         // ellmax for neutrino hierarchy
    int ell_max_T;          // ellmax for theta hierarchy
    bool include_pol;       // add polarization terms
    
    string delta_e_model;   // "none"   : normal modeling
                            // "tau_c-sigma_e"  : given tau_c & sigma_e
                            // "zeta_e-Deta_c"  : given zeta_e & Deta_c
                            // "zeta_e-tau_c"   : given zeta_e & tau_c
                            // "zeta_e-sigma_e" : given zeta_e & sigma_e
    string stat_model;      // "Gaussian"
                            // "log-normal"
    
    double zcrit;           // no fluctuations before this redshift
    double zeta_r, Deta_r;  // parameter values are recombination
    double tau_r, sigma_r;
    double Deta_r_rs;       // for fixing Deta_r / r_s
    double gamma;

    bool include_DXe;

    aniso_system_pars()
    {
        ell_max_nu=ell_max_T=5; include_pol=1;
        delta_e_model="none";
        stat_model="Gaussian";
        zcrit=1.0e+15;
        zeta_r=Deta_r=0.0;
        tau_r=sigma_r=0.0;
        Deta_r_rs=1.0;
        gamma=0.0;
        include_DXe=0;
    }
};

//============================================================================//
class aniso_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    double k_Mpc, kv;
    bg_quantities bg;
    pert_vars pv;
    aniso_system_pars pars;
    
    int n_neutrino, n_theta;
    int index_phi{-1};
    int index_delta_dm{-1}, index_v_dm{-1};
    int index_delta_b{-1}, index_v_b{-1};
    int index_theta{-1}, index_theta_P{-1}, index_neutrino{-1};

    spline_cache* splines;
    recombination_splines rec_splines;
    recombination_sig2b rec_sig2b;

    using bspline = boost::math::interpolators::cardinal_cubic_b_spline<double>;
    unordered_map<string, bspline> splines_e;

    void construct_visibility_function(int nz);
    double lzmin_e, lzmax_e;
    double DNe_Ne(const double& z);
    double dtau_deta_e(const double& z);
    double tauz_e(const double& z);
    double f_visi_e(const double& z){ return exp(-tauz_e(z))*const_Mpc; }
    double g_visi_e(const double& z){ return dtau_deta_e(z)*exp(-tauz_e(z))*const_Mpc; }

    int set_indices();

    double get_j_00_source(PS_request);
    double get_j_10_source(PS_request);
    double get_j_20_source(PS_request);
    double get_j_22_source(PS_request);

    void background_update(double);
    void algebraic_update(double, double*, int);
    void set_tight_coupling(double* state);
    void reset_tight_coupling(double* state, double* f, int col);

    void add_Psi_terms(double Psi, double *f);
    void add_Phidot_terms(double Phidot, double *f);
    void def_ODE_full(int, double, double*, double*);
    void def_ODE_jac(int, double, double*, double*, int);

public:
    aniso_system(Cosmos*, double, aniso_system_pars pars);
    ~aniso_system() {}

    // type of perturbation: "adiabatic", "baryon-iso", "CDM-iso", "nu-iso", "nuv-iso"
    void set_initial_conditions(double, string sel="adiabatic");

    vector<string> get_redshift_info_header();
    vector<double> get_redshift_info();
    double get_eta(double z){ return splines->eta(z); };
    double get_k_Mpc(){ return k_Mpc; }
    double get_v_b(){ return _state.y[index_v_b]; }
    double get_psi(){ return pv.psi; }

    bool check_stop();                        // check if ODE_def_signals stop
    double check_Dz(double z);                // check what Dz ODE_def signals

    double dtau_dz_e(const double& z){ return dtau_deta_e(z)*cosm->deta_dz(z); }

    void def_ODE(int, double, double*, double*, int);
};

//============================================================================//
// standard anisotropy definition for pure tensor modes
//============================================================================//
struct aniso_system_tensor_pars
{
    int ell_max;             // ellmax for tensor hierarchy
    
    aniso_system_tensor_pars()
    {
        ell_max=5;
    }
};

//============================================================================//
class aniso_system_tensor: public FH_ODE_def
{
private:
    Cosmos* cosm;
    double k_Mpc, kv;
    bg_quantities bg;
    aniso_system_tensor_pars pars;
    
    int n_TEB;
    int index_h{-1};
    int index_theta_T{-1}, index_theta_E{-1}, index_theta_B{-1};

    spline_cache* splines;

    int set_indices();

    double get_j_22_source(PS_request);
    double get_e_2_source (PS_request);
    double get_b_2_source (PS_request);

    void background_update(double);

    void def_ODE_full(int, double, double*, double*);
    void def_ODE_jac(int, double, double*, double*, int);

public:
    aniso_system_tensor(Cosmos*, double, aniso_system_tensor_pars pars);
    ~aniso_system_tensor() {}

    // initial conditions
    void set_initial_conditions(double, string sel="adiabatic");

    vector<string> get_redshift_info_header();
    vector<double> get_redshift_info();
    double get_eta(double z){ return splines->eta(z); };
    double get_k_Mpc(){ return k_Mpc; }

    bool check_stop();                        // check if ODE_def_signals stop

    void def_ODE(int, double, double*, double*, int);
};

#endif
//============================================================================//
//============================================================================//



