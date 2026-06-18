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
    pert_vars pv;
    yn_aniso_system_pars pars;

    Heating_function* heater;
    Source_function* source;
    
    // this is only for the power spectrum conversions and hence the natural basis
    rdistortion_converter r_converter{observer_basis};
    // this basis changes the power spectra but is observationally not as meaningful [one cannot put a photon # constraint...]
    //rdistortion_converter r_converter{scattering_basis};

    spline_cache* splines;
    xc_Imu_Jbb_treatment xc_functions;

    // ell indices
    int n_neutrino, n_theta, n_FH;
    int index_phi{-1};
    int index_delta_dm{-1}, index_v_dm{-1};
    int index_delta_b{-1}, index_v_b{-1};
    int index_theta{-1}, index_theta_P{-1}, index_neutrino{-1}, index_mu{-1}, index_y{-1};
    int index_theta_bg{-1}, index_y_bg{-1}, index_mu_bg{-1};

    double j_update_z{-1.0};

    vector<double> y00, y10;                        // y^(0)_0 and y^(1)_0
    vector<double> MT_y00, MT_y10;                  // MT y^(0)_0 and MT y^(1)_0
    vector<double> MB_y00, MK_y00;                  // MB y^(0)_0 and MK y^(0)_0
    vector<double> D0, dD0;                         // for perturbed emission
    vector<double> MDS_y00;                         // MDS y^(0)_0

    // potential and Doppler driving terms
    vector<double> b_vec_p, db_vec_p;               // These include theta
    vector<double> b_vec_v, db_vec_v;               // These include theta

    // sourcing terms [both heating and photon injection]
    vector<double> Q0_vec;
    vector<double> Q1_vec, dQ1_vec;                  // These include theta
    bool use_fac4_Q0{true};                          // expert setting
    
    vector<double> j00_source_y, j10_source_y, j20_source_y; // In the y basis
    vector<double> j00_source_r, j10_source_r, j20_source_r; // In the r basis

    vector<vector<double>> Kompaneets_matrix, Boost_matrix, DopplerS_matrix;
    vector<vector<double>> Thermalization_matrix;   // models MK + DC&BR terms
    
    double dQ_dz;
    vector<double> dS_dz, dS1_dz;

    void clear_all_vectors();
    
    int set_indices();
    void set_solver_acc();

    void background_update(double);
    void algebraic_update(double, double*, int);
    void Get_y0_0(double* state, vector<double> &y);
    void Get_y1_ell(double* state, int ell, vector<double> &y);
    double Get_delta_g_0(double z, const vector<double> &y00, int col);
    double Get_theta_eq(double z, const vector<double> &y00, int col);
    void SD_vector_update(double, double*, int);
    void j_source_update();

    void add_potential_terms_SD(double val, int ell, const vector<double> &b, double *f);
    void add_Psi_terms(double Psi, const vector<double> &b, double *f);
    void add_Phidot_terms(double Phidot, const vector<double> &b, double *f);
    void def_ODE_full(int, double, double*, double*);
    void def_ODE_jac(int, double, double*, double*, int);

    double get_j_00_source(PS_request);
    double get_j_10_source(PS_request);
    double get_j_20_source(PS_request);
    double get_j_22_source(PS_request);

    void set_initial_spectrum(double z);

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
    double get_v_b(){ return _state.y[index_v_b]; }
    double get_psi(){ return pv.psi; }

    double check_Dz(double z);                  // check what Dz ODE_def signals

    void def_ODE(int, double, double*, double*, int);
};

#endif
//============================================================================//
//============================================================================//



