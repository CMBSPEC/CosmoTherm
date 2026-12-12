//============================================================================//
// Author: Jens Chluba (Feb 2026)
// Last modification: Dec 2026
// University of Manchester
// All rights reserved.
//============================================================================//
//
// This system more consistently captures the evolution towards equilibrium.
// It also allow accounting for temperature corrections induced by distortions
// in the presence of partial thermalization. It is based on 'yn_aniso_system'
//
//============================================================================//
// Added gauge correction to DC/BR term https://arxiv.org/abs/2611.38173 [WH+JC]

#ifndef YNTANISO_H
#define YNTANISO_H

#include "Cosmos.h"
#include "Source_functions.hpp"
#include "freq_hierarchy.hpp"
#include "ODE_defs_aniso.hpp"
#include "ODE_defs_yn.hpp"
#include "xc_Imu_Jbb_treatment.hpp"

//============================================================================//
// extended Boltzmann hierarchy definition
//============================================================================//
struct yn_T_aniso_system_pars : yn_system_pars, aniso_system_pars
{
    int ell_max_FH;         // ellmax for frequency hierarchy

    // physics settings
    bool perturbed_heating;
    bool perturbed_therm_em;
    bool correct_gauge_xc;
    bool perturbed_therm_sc;
    bool Potential_driving;
    bool Doppler_driving;
    bool calc_corrs, kinematic_corrs;

    yn_T_aniso_system_pars()
    {
        ell_max_FH=5;
        
        correct_gauge_xc=true;
        perturbed_heating=1;
        perturbed_therm_em=perturbed_therm_sc=1;
        Potential_driving=Doppler_driving=1;
        calc_corrs=kinematic_corrs=1;
        
        yn_system_pars();
        aniso_system_pars();
    }
};

//============================================================================//
class yn_T_aniso_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    double k_Mpc, kv;
    bg_quantities bg;
    pert_vars pv, del_pv;
    yn_T_aniso_system_pars pars;

    Heating_function* heater;
    Source_function* source;
    
    // this is only for the power spectrum conversions and hence the natural basis
    rdistortion_converter r_converter_obs{observer_basis};
    // this basis changes the power spectra but is observationally not as meaningful [one cannot put a photon # constraint...]
    rdistortion_converter r_converter_sc{scattering_basis};

    spline_cache* splines;
    xc_Imu_Jbb_treatment xc_functions;

    // ell indices
    int n_neutrino, n_theta, n_FH, n_FH_shared;
    int index_phi{-1};
    int index_delta_dm{-1}, index_v_dm{-1};
    int index_delta_b{-1}, index_v_b{-1};
    int index_theta{-1}, index_theta_P{-1}, index_neutrino{-1};
    int shift_corr{-1}; int index_mu{-1}, index_y{-1};
    int index_theta_bg{-1}, index_y_bg{-1}, index_mu_bg{-1};

    double j_update_z{-1.0};

    void update_psi(double z, double kv, int shift, pert_vars &p, double* state, int col);
    void update_phi(double z, double kv, int shift, pert_vars &p, double* state, int col);

    double theta_bar{0.0};
    vector<double> y00, y10, y11, y12;              // y^(0)_0 and y^(1)_ell
    vector<double> MT_y00, MT_y10;                  // MT y^(0)_0 and MT y^(1)_0
    vector<double> MB_y00, MBK_y00;                 // MB y^(0)_0 and MBK y^(0)_0
    vector<double> Memsc_y00;                       // to switch perturbed scattering & emission terms
    vector<double> emission_temperature_y00;       // temperature response beyond the Compton clock
    xc_Imu_Jbb_treatment::local_response xc_response{};
    vector<double> C0;                              // for perturbed heating

    // potential and Doppler driving terms
    vector<double> b_vec_p, db_vec_p;               // These include theta
    vector<double> b_vec_v, db_vec_v;               // These include theta

    // sourcing terms [both heating and photon injection]
    vector<double> Q0_vec;
    vector<double> Q1_vec, dQ1_vec;                  // These include theta
    vector<double> S0_vec;                           // Treat sources separated
    vector<vector<double>> S1_vec, dS1_vec;          // These include theta
    double epsilon_QS{0};                            // energy density injection from sources

    // These include kinematic corrections
    vector<double> kin_MT_y00, kin_Q0, kin_S0;
    
    double j00_source_T, j10_source_T, j20_source_T;      // standard temperature sources
    vector<double> j00_source_y, j10_source_y, j20_source_y; // In the y basis
    vector<double> j00_source_r, j10_source_r, j20_source_r; // In the r basis

    vector<vector<double>> Kompaneets_matrix, Boost_matrix;
    vector<vector<double>> BK_matrix;               // MBK = MB MK - MK MB
    vector<vector<double>> emission_commutator;    // [MB, D/x_c]
    vector<vector<double>> Thermalization_matrix;   // models MK + DC&BR terms
    vector<vector<double>> KD_matrix;               // to switch perturbed scattering & emission terms
    vector<vector<double>> kinBoost_matrix;         // 1-MB

    double dQ_dz;
    vector<double> dS_dz, dS1_dz;

    void clear_all_vectors();
    
    int set_indices();
    int set_indices_standard_part(int counter, string label="");
    void set_solver_acc();
    void set_solver_acc_standard_part(double fac, int shift=0);

    void background_update(double);
    double emission_rate_coefficient(int) const;
    double emission_temperature_term(int, const double*) const;
    double emission_ion_term(int, double) const;
    void algebraic_update(double, double*, int);
    void algebraic_update_pert(double, double*, int);

    void Get_y0_0(double* state, vector<double> &y);
    void Get_y1_ell(double* state, int ell, vector<double> &y);
    double Get_FH_epsilon_S(int iy);
    double Get_epsilon(const vector<double> &yell);
    void SD_vector_update(double, double*, int);

    double Get_psi_prime(int shift, const pert_vars &p);
    void j_source_update_T(int shift, const pert_vars &p,
                           double &j00_T, double &j10_T, double &j20_T);
    void j_source_update_full();
    void j_source_update_approx();
    void j_source_update();

    void add_potential_terms_SD(double val, int ell, const vector<double> &b, double *f);
    void add_Psi_terms(double Psi, double *f);
    void add_Phidot_terms(double Phidot, double *f);
    
    void def_ODE_standard(int neq, double z, const pert_vars &p, double* state, double *f);
    void def_ODE_full(int, double, double*, double*);

    void def_ODE_standard_jac(int neq, double z, const pert_vars &p,
                              double* state, double *f, int col);
    void def_ODE_jac(int, double, double*, double*, int);

    double get_j_00_source(PS_request);
    double get_j_10_source(PS_request);
    double get_j_20_source(PS_request);
    double get_j_22_source(PS_request);

    void set_initial_spectrum(double z);

public:
    yn_T_aniso_system(Cosmos* cosm_ptr, double k_in, yn_T_aniso_system_pars pars);
    ~yn_T_aniso_system() { delete heater; delete source; clear_all_vectors(); }

    void set_adiabatic(double z);
    void set_heating(Heating_function* heat_in) { delete heater; heater = heat_in; }
    void set_source(Source_function* source_in) { delete source; source = source_in; }

    vector<string> get_redshift_info_header();
    vector<double> get_redshift_info();
    void change_basis_D(const basis_request &basis);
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



