//==================================================================================================
// Author: Jens ; (Oct 2011)
// Last modification: Oct 2011
// CITA, University of Toronto
// All rights reserved.
//==================================================================================================
// variables relative to Ma and Bertschinger:
//
// psi --> psi
// phi --> - phi
// Theta_l = F_l/4
// Theta_0 = delta/4
// Theta_1 = theta/3/k
// Theta_2 = sigma/2
//
//==================================================================================================

#ifndef ANISOTROPIES_ANCILLARY_H
#define ANISOTROPIES_ANCILLARY_H


using namespace std;
using namespace ODE_solver;

// Energy branching ratios as defined in Arxiv:1603.02496
double SD_branching_ratio_y(double z);
double SD_branching_ratio_mu(double z);
double SD_branching_ratio_T(double z);

//==================================================================================================
double eta_loc(double z);

double kD_loc(double z);

//==================================================================================================
// effective heating rate dQ/dtau (per 4 rho_gamma)
//==================================================================================================
double heat_approx(double z, double nS, Cosmos *cosm_ptr);
double Snew_approx(double z, double nS, Cosmos *cosm_ptr);

//==================================================================================================
// effective source function for E
//==================================================================================================
double source_E_approx(double z, double nS, double kcut, Cosmos *cosm_ptr);

//==================================================================================================
// effective source function for H
//==================================================================================================
double source_H_approx(double z, double nS, double kcut, Cosmos *cosm_ptr);

//==================================================================================================
// effective source function for H
//==================================================================================================
double y_av_approx_sub(double z, double nS, Cosmos *cosm_ptr);

double y_av_approx_sup(double z, double nS, double kcut, Cosmos *cosm_ptr);

//==================================================================================================
// power spectrum
//==================================================================================================
double P_zeta(double k); // [ARAVE] useless wrapper
double P_zeta(double k, double nS, double nrun);

//==================================================================================================

double interpolate_power_betac2(double logkv, void *);

double interpolate_power_betacTheta_1(double logkv, void *);

double interpolate_power_betac3Theta_1(double logkv, void *);

double interpolate_power_betacTheta_g_1(double logkv, void *);

double interpolate_power_Theta2_0(double logkv, void *);

double interpolate_power_Theta2_1(double logkv, void *);

double interpolate_power_Theta2_2(double logkv, void *);

double interpolate_power_Theta2_3(double logkv, void *);

double interpolate_power_Theta2_high(double logkv, void *);

double interpolate_power_Sac(double logkv, void *);

double interpolate_power_yg1(double logkv, void *);

double interpolate_power_polarization(double logkv, void *);

//==================================================================================================
// approximation for partial heating rate taking the integral explicitly
//==================================================================================================
double int_partial_heating_rate(double logkv, void *);

double compute_partial_heating_rate(double z, double lgkmin, double lgkmax);

//==================================================================================================
double int_heating_rate_higher_order(double logkv, void *);

double compute_heating_rate_higher_order(double z, double kmin_inv_Mpc=1.0e-6);

//==================================================================================================
// (rho_g)^-1 dQ/dz
//==================================================================================================
double dcompute_integrated_rate_dz(double logz);

double compute_integrated_rate(double ze, double zs, double nS, double nrun, double Ax);

double dcompute_integrated_rate_dz_full(double logz);

double compute_integrated_rate_full(double ze, double zs, double nS, double nrun, double Ax);

//==================================================================================================
double func_for_brent(double *n_run, void *p);

void compute_integrated_balanced_rate(string path, string end,
                                      double ze, double zs,
                                      double nS_l, double nS_u, double Ax);

//==================================================================================================
void compute_mu_y_parts(string path, string end, double zmuy, double nS_l, double nS_u, double Ax);

//==================================================================================================
void output_photon_solution(ofstream &of, int index_g, int n_gamma, ODE_solver_Solution &Sz);

//==================================================================================================
// approximate description of mu/y distortion
//==================================================================================================
void load_source_func(string sources);

double source_Sac_spline(double z);

//==================================================================================================
// (rho_g)^-1 dQ/dz
//==================================================================================================
double dcompute_integrated_rate_dz_spline(double logz);

double compute_integrated_rate_num(double ze, double zs, double Ax);

//==================================================================================================
double dcompute_integrated_rate_dz_spline_full(double logz);

double compute_integrated_rate_num_full(double ze, double zs, double Ax);


//==================================================================================================
//==================================================================================================

#endif
