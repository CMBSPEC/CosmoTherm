#ifndef GLOBAL_VARIABLES_H
#define GLOBAL_VARIABLES_H

#include "Solve_PDE.h"
#include "Cosmos.h"
#include "parameters_21cm_modelling.h" //JDMOD: Added 21cm modelling
#include "Heater_mixing_terms.hpp"

//==================================================================================================
// Info for batch and loop modes
//==================================================================================================
struct batch_info
{
    string pcallid, pname;
    bool logscaling;
    
    double pmin, pmax;         // lower and upper parameter
    int np;                    // number points
    vector<double> pvals;      // given parameter values
    int chunk;
    int NUM_threads;

    string fixed_pname;        // these are used internally only...
    double fixed_pval;
    
    batch_info(){ pcallid=pname=fixed_pname=""; logscaling=1; np=0; pmin=pmax=0; chunk=1; NUM_threads=1; }
    
    void check();

    void show() const;
};

//==================================================================================================
// Info for 'Greens' and 'visibility' runmodes
//==================================================================================================
struct Greens_info
{
    int nz;                      // number of intermediate heating redshifts
    double zlow, zup;            // lower and upper heating redshift
    double zend;                 // ending redshift for run of Cosmotherm
    double Drho_rho;             // total energy injection

    Greens_info();

    void show() const;
};

//==================================================================================================
struct Visibility_info : Greens_info
{
    string scenario;             // 'decay'   == decaying particle case
                                 // 'delta-t' == quasi-instantaneous at t = tcos(z_h)
                                 // 'delta-z' == quasi-instantaneous in z = z_h

    Visibility_info();

    void show() const;
};

//==================================================================================================
struct FH_info
{
    string ode_def, heating_mode, source_mode;
    int yn_max;
    bool initial_distortion;
    
    string model;
    double beta, zstart;

    bool normalize_Dlnrho;
    bool perturbed_heating;
    bool perturbed_therm_em, perturbed_therm_sc;
    bool Potential_driving, Doppler_driving;
    bool calc_corrs, kinematic_corrs;
    bool include_pol;
    string xc_treatment, M_treatment;

    double m_dp, eps_dp, gamma_dp, Drho_rho_d, zcon, zcon_crit; //variables for p-dp conversion
    bool Xe_evol;

    double Drho_rho, z_heat, relative_width_heat;
    double fdm, Gamma_X;

    int ell_max_neutrino, ell_max_theta, ell_max_FH;

    //==============================================================================================
    // modeling of electron fluctuations in anisotropy treatments
    //==============================================================================================
    string delta_e_model;   // "none"           : normal modeling
                            // "tau_c-sigma_e"  : given tau_c & sigma_e
                            // "zeta_e-Deta_c"  : given zeta_e & Deta_c
                            // "zeta_e-tau_c"   : given zeta_e & tau_c
                            // "zeta_e-sigma_e" : given zeta_e & sigma_e
    string stat_model;      // "Gaussian"
                            // "log-normal"
    
    double zeta_r, Deta_r;  // parameter values are recombination
    double tau_r, sigma_r;
    double Deta_r_rs;
    double gamma;

    int p_max_moments;
    string moment_model;    // "X" using kappa variables
                            // "deltaX" using mu variables
    
    bool include_DXe;

    //==============================================================================================
    // mode info
    //==============================================================================================
    double ksing, kmin, kmax;
    double zs, ze, zc;
    int kpts, zpts;
    bool PS_tight_coupling;
    string pert_mode;       // "adiabatic", "baryon-iso", "CDM-iso", "nu-iso", "nuv-iso"
    double r, nT;

    //==============================================================================================
    // power spectrum modeling
    //==============================================================================================
    Gaussian_curvature_PS *PSM;
    string PS_model;
    double k0, A0, nS, nrun; // LCDM model with running
    double kp, Ap, np, kc;   // power-law with exponential cutoff at k>kc
    double fNL;
    void init_PS();

    //==============================================================================================
    // acoustic heating
    //==============================================================================================
    int damping_lmax;
    bool use_TC_approx;
    string TDB_tag;
    string dissipation_mode;
    Heater_mixing *HH;
    
    //==============================================================================================
    // output parameters
    //==============================================================================================
    int screen_print, state_file, spectrum_file, power_spectrum_file;
    vector<string> custom_outputs;

    FH_info();

    void show() const;
};

//==================================================================================================
// for passing on the data about cosmology and input parameters
//==================================================================================================
struct Parameters_from_initfile {

    //==============================================================================================
    // CosmoTherm run variables
    //==============================================================================================
    string runmode;
    string path, addname;            // output path and extension at end of name
    string parameter_file;           // parameter filename
    int verbosity;                   // level of messages printed while running

    int pertmode;                    // for anisotropy computations
    int lmax, kpts, zpts;            // names give it away...
    double k, kmin, kmax;            // in Mpc^-1

    // driver info for energy injection Greens function setup [see https://arxiv.org/pdf/1304.6120]
    Greens_info Greens;

    // visibility function setups
    Visibility_info Vis;

    // Frequency hierarchy setups
    FH_info FH;
    
    // JDMOD: Added 21cm modelling
    Pars21cm P21cm;

    // for batch and loop runmodes
    batch_info batch;
    batch_info loop;

    //==============================================================================================
    // cosmological parameter structure as defined in Cosmos.h --> Class Cosmos
    //==============================================================================================
    Cosmos_parameters cosm_pars;    // defaults initially according to Cosmos-object settings

    //==============================================================================================
    // These are defined in Solve_PDE.h and provide the interface to the PDE problem setup.
    //==============================================================================================
    inputs_Solve_PDE SPDE_pars;

    //==============================================================================================
    // defaults
    //==============================================================================================
    Parameters_from_initfile();

    void show() const;
};

#endif

//==================================================================================================
//==================================================================================================
