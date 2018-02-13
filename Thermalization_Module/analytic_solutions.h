//==================================================================================================
//
// Purpose: compute analytic solutions to Kompaneets equation etc
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2011
// last modification   : Oct  2013
//
//==================================================================================================
// 14.10.2013: modified effective temperature and mu expressions to make them numerically stable
// xx.10.2013: added analytic solutions for mu-parameters

#ifndef ANALYTIC_SOLUTIONS_H
#define ANALYTIC_SOLUTIONS_H

#include "Cosmos.h"

//==================================================================================================
//
// simple conversion functions
//
//==================================================================================================
double compute_mu(double x, double Dnx, double Tg, double Te);
double compute_Tg_x(double x, double Dn, double Tg);
double compute_DTg_x(double x, double Dn, double Tg);

//==================================================================================================
//
// superposition of black bodies according to Burigana et al. 1991
//
//==================================================================================================
double superposition_of_bb(double x, double phi_0, double ye);


//==================================================================================================
//
// analytic solutions for mu(x) using Chluba 2013
//
//==================================================================================================

//==================================================================================================
// critical frequency
//==================================================================================================
double compute_xc_nr(double Tg, double Np, double NHeII, double NHeIII, double fac=1.0);
double compute_xc(double Tg, double Np, double NHeII, double NHeIII, double fac=1.0);
double compute_dlnxc_nr_dy(double z, Cosmos &cosm, double fac=1.0);
double compute_dlnxc_dy(double z, Cosmos &cosm, double fac=1.0);

//==================================================================================================
// I_mu integral
//==================================================================================================
double Imu_integral_O0(double z, Cosmos &cosm, double fac=1.0);
double Imu_integral_O1(double z, Cosmos &cosm, double fac=1.0);
double Imu_integral_O1_log_only(double z, Cosmos &cosm, double fac=1.0);
double Imu_integral_Khatri(double z, Cosmos &cosm, double fac=1.0);

double DImu_integral_O0_no_norm(double z, Cosmos &cosm, double fac=1.0);
double DImu_integral_O0(double z, Cosmos &cosm, double fac=1.0);
double DImu_integral_O1(double z, Cosmos &cosm, double fac=1.0);
double DImu_integral_O1_log_only(double z, Cosmos &cosm, double fac=1.0);
double DImu_integral_Khatri(double z, Cosmos &cosm, double fac=1.0);

//==================================================================================================
double kappa_integral(double xc);
double kappa_integral_O1(double z, Cosmos &cosm, double fac=1.0);
double kappa_integral_O1_log_only(double z, Cosmos &cosm, double fac=1.0);

//==================================================================================================
// normalization constants
//==================================================================================================
double A_standard(double z, Cosmos &cosm, double fac=1.0);
double A_standard_approx(double z, Cosmos &cosm, double fac=1.0);
double A_standard_plus_log(double z, Cosmos &cosm, double fac=1.0);
double A_standard_plus_log_approx(double z, Cosmos &cosm, double fac=1.0);
double A_all(double z, Cosmos &cosm, double fac=1.0);
double A_all_approx(double z, Cosmos &cosm, double fac=1.0);

//==================================================================================================
// optical depth corrections
//==================================================================================================
double Get_gamma_N(Cosmos &cosm);
double Get_xc_DC0(Cosmos &cosm);
double Get_zmu_DC(Cosmos &cosm);

double tau_mu_Int_DC(double z, Cosmos &cosm, double fac=1.0);
double Dtau_mu_Int_DC(double z, Cosmos &cosm, double fac=1.0);
double tau_mu_Int_O0(double z, Cosmos &cosm, double fac=1.0);
double tau_mu_Int_O1(double z, Cosmos &cosm, double fac=1.0);
double tau_mu_Int_O1_log_only(double z, Cosmos &cosm, double fac=1.0);
double tau_mu_Int_Khatri(double z, Cosmos &cosm, double fac=1.0);

//==================================================================================================
// correction term D_mu and D_em
//==================================================================================================
double D_mu_func(double x, double xc);
double D_em_func(double x, double xc, double Tg, double Np, double NHeII, double NHeIII);
double D_T_func(double x, double xc);
double D_K_func(double x, double xc, double Tg, double Np, double NHeII, double NHeIII);

//==================================================================================================
// solutions at different orders in perturbation
//==================================================================================================
double mu_sol_O0(double mu0, double x, double z, Cosmos &cosm, double fac=1.0);
double mu_sol_O1(double mu0, double x, double z, Cosmos &cosm, double fac=1.0);
double mu_sol_O1_log_only(double mu0, double x, double z, Cosmos &cosm, double fac=1.0);
double mu_sol_Khatri(double mu0, double x, double z, Cosmos &cosm);


//==================================================================================================
// energy integrals
//==================================================================================================
double Int_Energy_mu0(double xc);
double Int_Energy_mu1_log(double xc);
double Int_Energy_mu1_Dmu(double xc);
double Int_Energy_mu1_Dem(double z, Cosmos &cosm, double fac=1.0);

#endif

//==================================================================================================
//==================================================================================================
