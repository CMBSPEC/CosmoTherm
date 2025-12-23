//============================================================================//
// Author: Tom Kite and Jens Chluba (April 2022)
// Last modification: August 2022
// University of Manchester
// All rights reserved.
//============================================================================//
#ifndef YNANISO_H
#define YNANISO_H

#include "Cosmos.h"
#include "Source_functions.hpp"
#include "freq_hierarchy.hpp"
#include "ODE_defs_aniso.hpp"
#include "ODE_defs_yn.hpp"
#include "xc_Imu_Jbb_treatment.hpp"

//============================================================================//
// extended Boltzmann hierarchy definition
//============================================================================//
struct yn_aniso_system_pars : yn_system_pars, aniso_system_pars
{
    int ell_max_FH;         // ellmax for frequency hierarchy

    // physics settings
    bool perturbed_heating;
    bool perturbed_therm_em;
    bool perturbed_therm_sc;
    bool Potential_driving;
    bool Doppler_driving;
    bool corr_Theta;

    yn_aniso_system_pars()
    {
        ell_max_FH=5;
        
        perturbed_heating=1;
        perturbed_therm_em=perturbed_therm_sc=1;
        Potential_driving=Doppler_driving=1;
        corr_Theta=0;
        
        yn_system_pars();
        aniso_system_pars();
    }
};

//============================================================================//
class yn_aniso_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    double k_Mpc, kv;
    bg_quantities bg;
    yn_aniso_system_pars pars;

    Heating_function* heater;
    Source_function* source;
    
    rdistortion_converter r_converter{scattering_basis};
    
    spline_cache* splines;
    xc_Imu_Jbb_treatment xc_functions;

    // ell indices
    int n_neutrino, n_theta, n_FH;
    int index_phi{-1};
    int index_delta_dm{-1}, index_v_dm{-1};
    int index_delta_b{-1}, index_v_b{-1};
    int index_theta{-1}, index_theta_P{-1}, index_neutrino{-1}, index_mu{-1}, index_y{-1};
    int index_theta_bg{-1}, index_y_bg{-1}, index_mu_bg{-1};

    double SD_update_z{-1.0};
    int SD_update_col{-10};
    double j_update_z{-1.0};

    vector<double> y_bg_monopole, y_pert_monopole;  // These include theta
    vector<double> Mk_y00_th, Mk_y10_th, MD_y00_th; // These include theta
    vector<double> D_vec_bg, D_vec;                 // These include theta
    vector<double> Q_vec_bg, Q_vec;                 // These include theta
    vector<double> S, dS;                           // for perturbed scattering
    
    // driving terms: Db terms do not include 'usual' Theta terms
    vector<double> Db_vec_p, Db_vec_v;              // These include theta
    vector<double> b_vec_p, b_vec_v;                // These include theta

    // for jacobian evaluations
    vector<double> dD_vec_bg, dD_vec;               // These include theta
    vector<double> dQ_vec;                          // These include theta
    vector<double> dDb_vec_p, dDb_vec_v;            // These include theta
    
    vector<double> j00_source_vec, j10_source_vec, j20_source_vec; // In the r basis

    vector<vector<double>> Kompaneets_matrix, Boost_matrix, Doppler_matrix;
    vector<vector<double>> Thermalization_matrix;   // models MK + DC&BR terms

    void clear_all_vectors();
    
    int set_indices();

    void background_update(double);
    void algebraic_update(double, double*, int);
    void SD_vector_update(double, double*, int);
    void j_source_update();

    void add_Psi_terms_T(double Psi, double *f);
    void add_Psi_terms_SD(double Psi, const vector<double> &Db, double *f);
    void add_Psi_terms(double Psi, const vector<double> &Db, double *f);
    void add_Phidot_terms_T(double Phidot, double *f);
    void add_Phidot_terms_SD(double Phidot, const vector<double> &Db, double *f);
    void add_Phidot_terms(double Phidot, const vector<double> &Db, double *f);
    void def_ODE_full(int, double, double*, double*);
    void def_ODE_jac(int, double, double*, double*, int);

    double get_j_00_source(PS_request);
    double get_j_10_source(PS_request);
    double get_j_20_source(PS_request);
    double get_j_22_source(PS_request);

public:
    yn_aniso_system(Cosmos* cosm_ptr, double k_in, yn_aniso_system_pars pars);
    ~yn_aniso_system() { delete heater; delete source; clear_all_vectors(); }

    void set_adiabatic(double z);
    void set_heating(Heating_function* heat_in) { delete heater; heater = heat_in; }
    void set_source(Source_function* source_in) { delete source; source = source_in; }

    vector<string> get_redshift_info_header();
    vector<double> get_redshift_info();
    double get_eta(double z){ return splines->eta(z); };
    double get_k_Mpc(){ return k_Mpc; }

    void def_ODE(int, double, double*, double*, int);
};

#endif
//============================================================================//
//============================================================================//



