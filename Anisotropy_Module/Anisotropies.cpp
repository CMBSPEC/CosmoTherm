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

#include <iostream>
#include <iomanip>
#include <string>
#include <fstream>
#include <cmath>
#include <algorithm>

#include "Anisotropies.hpp"
#include "Cosmos.h"
#include "evalode_perturbed_Rec.h"
#include "Definitions.h"
#include "physical_consts.h"
#include "routines.h"
#include "Integration_routines.h"
#include "ODE_solver.h"
#ifdef OPENMP_ACTIVATED
#include <omp.h>
#endif

using namespace std;
using namespace ODE_solver;

//============================================================================//
//============================= Simple Functions =============================//
//============================================================================//
double func_kval(double logkv, void *pars)
{
    Integral_data_k *d=(Integral_data_k *)pars;
    d->kvals.push_back(exp(logkv));

    return 1.0;
}

double kD_Mpc_from_z(double z, Parameters_from_initfile *params)
{
    return 4.0e-6*pow(1.0+z, 3.0/2.0);
}

double z_from_kD_Mpc(double kD_Mpc, Parameters_from_initfile *params)
{
    return pow(kD_Mpc/4.0e-6, 2.0/3.0);
}

tuple<double, double> full_aniso_z_range(double k, Cosmos* cosm_ptr, Parameters_from_initfile* params)
{
    double H0_Mpc = cosm_ptr->Get_H0()*const_Mpc/const_cl;
    double Om_m = cosm_ptr->Get_O_m();
    double Om_rel = cosm_ptr->Get_O_rel();

    //init_xarr(params->SPDE_pars.zs, params->SPDE_pars.ze, &zvec[0], params->zpts, 1, 0);
    double eta_s = 0.05/k;
    double zs = 1.0 / (0.25*pow(eta_s*H0_Mpc, 2.0)*Om_m + eta_s*H0_Mpc*pow(Om_rel, 0.5)) - 1.0;
    double ze = z_from_kD_Mpc(k/10.0, params);
    if (k < 0.1) ze = 0.01;
    return make_tuple(zs, ze);
}

//==================================================================================================
// Energy branching ratios as defined in Arxiv:1603.02496
double SD_branching_ratio_y(double z)
{
    //if (z < 1000) return 0;
    //if (z > 5.0e+4) return 0.0;
    if (z < 1.1e+3) return 0.0;

    return 1.0/(1.0 + pow((1.0+z)/(6.0e4), 2.58));
    //return 1.0;
}

double SD_branching_ratio_mu(double z)
{
    if (z < 5.0e+4) return 0.0;
    //if (z > 2.0e+6) return 0.0;
    //return 1.0;

    double Jbb = exp(-pow(z/2.0e6, 2.5));
    return Jbb*(1.0-exp(-pow((1.0+z)/(5.8e4), 1.88)));
    //return Jbb;
}

double SD_branching_ratio_T(double z)
{
    if (z < 1.1e+3) return 0.0;

    return 1.0 - SD_branching_ratio_y(z) - SD_branching_ratio_mu(z);
}


//============================================================================//
//=========================== k integration object ===========================//
//============================================================================//
Integral_data_k::Integral_data_k()
{
    pmax=neval=0;
    lgkmin=lgkmax=0.0;
}

void Integral_data_k::build(Parameters_from_initfile *params)
{
    pmax=(int)(log(1.0*params->kpts)/log(2.0));
    lgkmin=log(params->kmin/const_Mpc);
    lgkmax=log(params->kmax/const_Mpc);

    double res=0.0;
    Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0,
                              func_kval, this, &neval, &res);
}

//============================================================================//
//========================== Power spectrum object ===========================//
//============================================================================//
power_spectrum::power_spectrum()
{
    //nS = 0.96; n_run = 0.0; k0_Mpc = 0.05; A_zeta = 2.1e-9;
    nS = 1.0; n_run = 0.0; k0_Mpc = 0.05; A_zeta = 1.0;
}

power_spectrum::power_spectrum(double nS_in, double n_run_in, double k0_Mpc_in, double A_zeta_in)
{
    nS = nS_in;
    n_run = n_run_in;
    k0_Mpc = k0_Mpc_in;
    A_zeta = A_zeta_in;
}

power_spectrum::~power_spectrum()
{
    return;
}

void power_spectrum::set_power_spectrum(double nS_in, double n_run_in, double k0_Mpc_in, double A_zeta_in)
{
    nS = nS_in;
    n_run = n_run_in;
    k0_Mpc = k0_Mpc_in;
    A_zeta = A_zeta_in;
}

void power_spectrum::set_power_spectrum(Parameters_from_initfile *params)
{
    A_zeta = params->SPDE_pars.def_PDE_vars.A0;
    nS = params->SPDE_pars.def_PDE_vars.nS;
    n_run = params->SPDE_pars.def_PDE_vars.nrun;
    k0_Mpc = params->SPDE_pars.def_PDE_vars.k0;
}

double power_spectrum::eval(double k)
{
    //if(k<=1.0/const_Mpc) return 2.0*PI2*1.0e-20*pow(k/k0, nS-1.0+n_run*0.5*log(k/k0))/k/k/k;
    return 2.0*PI2*A_zeta*pow(k/k0_Mpc*const_Mpc, nS-1.0+n_run*0.5*log(k/k0_Mpc*const_Mpc))/k/k/k;
}

double power_spectrum::integration_measure(double k)
{
    return FOURPI*eval(k)*pow(k/TWOPI, 3.0);
}

void power_spectrum::show()
{
    cout << "nS: " << nS << ", n_run: " << n_run
         << ", k0_Mpc: " << k0_Mpc << ", A_zeta: " << A_zeta << endl;
}


//============================================================================//
//=========================== Approximations Class ===========================//
//============================================================================//
Anisotropies_approx::Anisotropies_approx(Parameters_from_initfile *params_in, Cosmos *cosm_ptr_in)
{
    cosm_ptr = cosm_ptr_in;
    params = params_in;
    set_perturbation_mode(params->pertmode);
    P_zeta.set_power_spectrum(params);
    init_splines();
}

void Anisotropies_approx::init_splines()
{
    allocate_splines();

    // setup splines for eta and kD
    int n_spline = 1000;
    vector<double> loga(n_spline);
    vector<double> eta(n_spline);
    vector<double> kD(n_spline);

    init_xarr(log(1.0e-15), log(1.0), &loga[0], n_spline, 0, 0);

    for(int i=0; i<n_spline; i++)
    {
        double z=1.0/exp(loga[i])-1.0;
        kD[i]=log(cosm_ptr->k_D(z));
        eta[i]=log(cosm_ptr->eta(z));
    }

    update_spline_coeffies_JC(mem_index_kD, n_spline, &loga[0], &kD[0], "Anisotropies_approx::kD");
    update_spline_coeffies_JC(mem_index_eta, n_spline, &loga[0], &eta[0], "Anisotropies_approx::eta");

    loga.clear();
    eta.clear();
    kD.clear();
}

void Anisotropies_approx::allocate_splines()
{
    if (mem_index_kD == -1)
        mem_index_kD = set_trivial_spline("Anisotropies_approx::kD");
    if (mem_index_eta == -1)
        mem_index_eta = set_trivial_spline("Anisotropies_approx::eta");
}

Anisotropies_approx::~Anisotropies_approx()
{
    if (mem_index_kD != -1)
        free_spline_JC(mem_index_kD);
    if (mem_index_eta != -1)
        free_spline_JC(mem_index_eta);
}

void Anisotropies_approx::set_perturbation_mode(int mode)
{
    if(mode<0 || mode>6){ throw_error("Anisotropies_approx::set_perturbation_mode", "Invalid perturbation mode"); }

    pert_mode=mode;
}

//============================================================================//
// Spline accessors
double Anisotropies_approx::eta_spl(double z)
{
    return exp(calc_spline_JC(log(1.0/(1.0+z)), mem_index_eta));
}

double Anisotropies_approx::kD_spl(double z)
{
    return exp(calc_spline_JC(log(1.0/(1.0+z)), mem_index_kD));
}

//============================================================================//
// Base approximations
double Anisotropies_approx::Phi_f(double z, double k_Mpc)
{
    double k = k_Mpc/const_Mpc;
    double keta3=k*eta_spl(z)/sqrt(3.0);

    double C=0.5; // 2*C==xi in WMAP papers
    double R_Nu=cosm_ptr->R_Nu(1.0e+16);
    double Psi=20.0*C/(15.0+4.0*R_Nu);
    double Phi0=-(1.0+0.4*R_Nu)*Psi;

    if(fabs(keta3)<5.0e-5) return Phi0*(1.0-keta3*keta3/10.0*(1.0-keta3*keta3/28.0));
    return 3.0*Phi0*(sin(keta3)-keta3*cos(keta3))/keta3/keta3/keta3;
}

double Anisotropies_approx::dphi_f_dz(double z, double k_Mpc)
{
    double k = k_Mpc/const_Mpc;
    double keta3 = k*eta_spl(z)/sqrt(3.0);
    double keta = k*eta_spl(z);

    double C=0.5; // 2*C==xi in WMAP papers
    double R_Nu=cosm_ptr->R_Nu(1.0e+16);
    double Psi=20.0*C/(15.0+4.0*R_Nu);
    double Phi0=-(1.0+0.4*R_Nu)*Psi;

    return cosm_ptr->deta_dz(z)*3.0*k*Phi0*(9.0*keta*cos(keta3)+sqrt(3.0)*(-9+keta*keta)*sin(keta3))/keta/keta/keta/keta;
}

double Anisotropies_approx::Theta0_f(double z, double k_Mpc)
{
    double k = k_Mpc/const_Mpc;
    double rs=cosm_ptr->r_s(z), Diff=exp(-pow(k/kD_spl(z), 2.0));

    if(pert_mode==0)
    {
        double C=0.5; // 2*C==xi in WMAP papers
        double R_Nu=cosm_ptr->R_Nu(z);
        double Psi=20.0*C/(15.0+4.0*R_Nu);
        double Theta0_0=fabs(Psi/2.0);

        return 3.0*Theta0_0*cos(k*rs)*Diff;
    }
    else if(pert_mode==1 || pert_mode==2)
    {
        double R_Nu=cosm_ptr->R_Nu(z);
        double k_eq=cosm_ptr->k_eq();
        double fac=cosm_ptr->Get_O_b()/cosm_ptr->Get_O_m();
        if(pert_mode==2) fac=cosm_ptr->Get_O_DM()/cosm_ptr->Get_O_m();

        return -fac*sqrt(6.0)/4.0*(k_eq/k)*(1.0-4.0/15.0*R_Nu)*sin(k*rs)*Diff;
    }
    else if(pert_mode==3)
    {
        double R_Nu=cosm_ptr->R_Nu(z);

        return -2.0/5.0*R_Nu/(1.0-R_Nu)/(1.0+3.0/5.0*R_Nu)*cos(k*rs)*Diff;
    }

    return 0;
}

double Anisotropies_approx::Theta1_f(double z, double k_Mpc)
{
    double k = k_Mpc/const_Mpc;
    double rs=cosm_ptr->r_s(z), Diff=exp(-pow(k/kD_spl(z), 2.0));

    double C=0.5; // 2*C==xi in WMAP papers
    double R_Nu=cosm_ptr->R_Nu(1.0e+16);
    double Psi=20.0*C/(15.0+4.0*R_Nu);
    double Theta0_0=fabs(Psi/2.0);

    return sqrt(3.0)*Theta0_0*sin(k*rs)*Diff;
}

double Anisotropies_approx::Theta2_f(double z, double k_Mpc)
{
    double k = k_Mpc/const_Mpc;
    double taud=cosm_ptr->dtau_deta(z);

    return 4.0/9.0*k/taud*Theta1_f(z, k_Mpc);
}

//============================================================================//
// Approximate potentials
double Anisotropies_approx::heat_approx(double z)
{
    double A_zeta = P_zeta.A_zeta;
    double nS = P_zeta.nS;
    double k0 = P_zeta.k0_Mpc/const_Mpc;
    double kD = kD_spl(z);
    double dkD = cosm_ptr->dkm2_D_dz(z);
    double Gamma = Gamma_JC((1.0+nS)*0.5);
    double fac = 1.0/cosm_ptr->dtau_C_dz(z)/sqrt(1.0+cosm_ptr->R_bg(z));
    double alpha = 1.0/pow(1.0+4.0/15.0*cosm_ptr->R_Nu(z), 2.0);

    return A_zeta*alpha*pow(2.0,-(nS+3.0)/2.0)*pow(kD/k0, nS-1.0)*kD*kD*fabs(fac*dkD)*Gamma;
}

double Anisotropies_approx::Snew_approx(double z)
{
    double A_zeta = P_zeta.A_zeta;
    double nS = P_zeta.nS;
    double k0 = P_zeta.k0_Mpc/const_Mpc;
    double kD = kD_spl(z);
    double rs = cosm_ptr->r_s(z);
    double R_bg = cosm_ptr->R_bg(z);
    double Gamma = Gamma_JC((1.0+nS)*0.5);
    double alpha = 1.0/pow(1.0+4.0/15.0*cosm_ptr->R_Nu(z), 2.0);

    // First order
    //return alpha/45.0*rs*pow(2.0,(7.0-nS)*0.5)*pow(k0, 1.0-nS)*pow(kD,1.0+nS)*Gamma/(1+R_bg);
    // Second order
    //return -alpha/135.0/(1+R_bg)*rs*pow(2.0,(5.0-nS)*0.5)*pow(k0, 1.0-nS)*pow(kD,1.0+nS)*Gamma*(-6.0 + (1+nS)*kD*kD*rs*rs);
    // Third order
    //return alpha/675.0/(1+R_bg)*rs*pow(2.0,(1.0-nS)*0.5)*pow(k0, 1.0-nS)*pow(kD,1.0+nS)*Gamma*(120.0 + (1+nS)*kD*kD*rs*rs*(-20.0 + kD*kD*(3+nS)*rs*rs));
    // Test func
    //return kD*kD*rs*rs;
    // Approximate Fit
    double rval = A_zeta*cosm_ptr->dtau_C_dz(z)*alpha/45.0*rs*pow(2.0,(7.0-nS)*0.5)*pow(k0, 1.0-nS)*pow(kD,1.0+nS)*Gamma/(1+R_bg);
    if (kD*rs < 1) return rval;
    else return rval*pow(10,0.024)*pow(kD*rs,-2.0*0.984697);
}

double Anisotropies_approx::source_E_approx(double z, double kcut_Mpc)
{
    double A_zeta = P_zeta.A_zeta;
    double nS = P_zeta.nS;
    double k0 = P_zeta.k0_Mpc/const_Mpc;
    double kD = kD_spl(z);
    double Gamma = Gamma_JC(2.0*pow(kcut_Mpc/const_Mpc/kD, 2.0), (nS-1.0)*0.5);

    double R = cosm_ptr->R_bg(z);
    double fac = 3.0/5.0*cosm_ptr->ThetaCMB(z)*(1.0+5.0/3.0*R)/(1.0+R);
    double alpha = 1.0/pow(1.0+4.0/15.0*cosm_ptr->R_Nu(z), 2.0);

    return fac*A_zeta*alpha*pow(2.0,-(nS+1.0)/2.0)*pow(kD/k0, nS-1.0)*Gamma;
}

double Anisotropies_approx::source_H_approx(double z, double kcut_Mpc)
{
    double A_zeta = P_zeta.A_zeta;
    double nS = P_zeta.nS;
    double k0 = P_zeta.k0_Mpc/const_Mpc;
    double kD = kD_spl(z);
    double Gamma = Gamma_JC(2.0*pow(kcut_Mpc/const_Mpc/kD, 2.0), (nS-1.0)*0.5);

    double R = cosm_ptr->R_bg(z);
    double fac = cosm_ptr->ThetaCMB(z)*(1.0+0.5*R)/(1.0+R);
    double alpha = 1.0/pow(1.0+4.0/15.0*cosm_ptr->R_Nu(z), 2.0);

    return fac*A_zeta*alpha*pow(2.0,-(nS+1.0)/2.0)*pow(kD/k0, nS-1.0)*Gamma;
}

double Anisotropies_approx::y_av_approx_sub(double z)
{
    double A_zeta = P_zeta.A_zeta;
    double nS = P_zeta.nS;
    double k0 = P_zeta.k0_Mpc/const_Mpc;
    double kD = kD_spl(z);
    double kh = 1.0/eta_spl(z);
    double Gamma = Gamma_JC(2.0*pow(kh/kD, 2.0), (nS-1.0)*0.5);

    double R = cosm_ptr->R_bg(z);
    double fac = (1.0+0.5*R)/(1.0+R);
    double alpha = 1.0/pow(1.0+4.0/15.0*cosm_ptr->R_Nu(z), 2.0);

    return fac*A_zeta*alpha*pow(2.0,-(nS+1.0)/2.0)*pow(kD/k0, nS-1.0)*Gamma;
}

double Anisotropies_approx::y_av_approx_sup(double z, double kcut_Mpc)
{
    double A_zeta = P_zeta.A_zeta;
    double nS = P_zeta.nS;
    double k0 = P_zeta.k0_Mpc/const_Mpc;
    double kh = 1.0/eta_spl(z);
    double Gamma = (1.0-pow(kh/kcut_Mpc*const_Mpc, nS-1.0))/(1.0-nS);

    double fac = 1.0/9.0;
    double alpha = 1.0/pow(1.0+4.0/15.0*cosm_ptr->R_Nu(z), 2.0);

    return fac*A_zeta*alpha*pow(kcut_Mpc/const_Mpc/k0, nS-1.0)*Gamma;
}

//============================================================================//
// Approximate integrated quantities
double Anisotropies_approx::k_int_heating_rate(double z, double kmin_inv_Mpc, double kmax_inv_Mpc)
{
    zz = z;
    int neval = 0;
    double rval = 0.0;
    double alpha_nu=1.0/pow(1.0+4.0/15.0*cosm_ptr->R_Nu(1.0e+16), 2.0);

    Integrate_using_Chebyshev(log(kmin_inv_Mpc/const_Mpc), log(kmax_inv_Mpc/const_Mpc), 16, 1.0e-5, 1.0e-80,
                              [](double logkv, void *pars)
                              {
                                  Anisotropies_approx *d = (Anisotropies_approx *)pars;

                                  double rs = d->cosm_ptr->r_s(d->zz);
                                  double kD = d->kD_spl(d->zz);
                                  double kv = exp(logkv);
                                  double dkD_partial_int = d->cosm_ptr->dkm2_D_dz(d->zz);
                                  double fac=d->P_zeta.integration_measure(kv)*dkD_partial_int;

                                  return 2.0*pow(sin(kv*rs)*kv*exp(-kv*kv/kD/kD), 2.0)*fac;
                              },
                              this, &neval, &rval);

    return alpha_nu*rval;
}

double Anisotropies_approx::heating_rate_higher_order_integrand(double logkv, void *pars)
{
    Anisotropies_approx *d = (Anisotropies_approx *)pars;

    double rs = d->cosm_ptr->r_s(d->zz);
    double kD = kD_spl(d->zz);
    double R_bg = d->cosm_ptr->R_bg(d->zz);
    double cs = d->cosm_ptr->c_s(d->zz);
    double taudot = d->cosm_ptr->dtau_deta(d->zz);
    double kv = exp(logkv);

    double fac=d->P_zeta.integration_measure(kv)*d->cosm_ptr->dkm2_D_dz(d->zz)/sqrt(1.0+R_bg);
    double xi=R_bg*R_bg/(1.0+R_bg);
    double beta=kv*const_cl*cs*R_bg/taudot;

    fac*=(xi/(1.0+beta*beta)+8.0/9.0)/(xi+8.0/9.0);
    //fac*=(xi/(1.0+beta*beta)+16.0/15.0)/(xi+16.0/15.0);

    if(d->zz>=2e+4) return pow(kv*exp(-kv*kv/kD/kD), 2.0)*fac;
    else return 2.0*pow(sin(kv*rs)*kv*exp(-kv*kv/kD/kD), 2.0)*fac;
}

double Anisotropies_approx::k_int_heating_rate_higher_order(double z, double kmin_inv_Mpc)
{
    int neval=0;
    double r, r1=0.0;
    double alpha_nu=1.0/pow(1.0+4.0/15.0*cosm_ptr->R_Nu(1.0e+16), 2.0);
    zz = z;

    auto integrand_lambda = [](double logkv, void *pars)
                            {
                                Anisotropies_approx *d = (Anisotropies_approx *)pars;
                                return d->heating_rate_higher_order_integrand(logkv, pars);
                            };

    Integrate_using_Chebyshev(log(max(1.0e-6, kmin_inv_Mpc)/const_Mpc),
                              log(max(1.0e-4, kmin_inv_Mpc)/const_Mpc),
                              16, 1.0e-5, 1.0e-60,
                              integrand_lambda,
                              this, &neval, &r);
    r1+=r;

    Integrate_using_Chebyshev(log(max(1.0e-4, kmin_inv_Mpc)/const_Mpc),
                              log(max(1.0e+0, kmin_inv_Mpc)/const_Mpc),
                              16, 1.0e-5, 1.0e-60,
                              integrand_lambda,
                              this, &neval, &r);
    r1+=r;

    Integrate_using_Chebyshev(log(max(1.0e+0, kmin_inv_Mpc)/const_Mpc),
                              log(max(1.0e+2, kmin_inv_Mpc)/const_Mpc),
                              16, 1.0e-5, 1.0e-60,
                              integrand_lambda,
                              this, &neval, &r);
    r1+=r;

    Integrate_using_Chebyshev(log(max(1.0e+2, kmin_inv_Mpc)/const_Mpc),
                              log(max(1.0e+4, kmin_inv_Mpc)/const_Mpc),
                              16, 1.0e-5, 1.0e-60,
                              integrand_lambda,
                              this, &neval, &r);
    r1+=r;

    Integrate_using_Chebyshev(log(max(1.0e+4, kmin_inv_Mpc)/const_Mpc),
                              log(max(1.0e+5, kmin_inv_Mpc)/const_Mpc),
                              16, 1.0e-5, 1.0e-60,
                              integrand_lambda,
                              this, &neval, &r);
    r1+=r;

    Integrate_using_Chebyshev(log(max(1.0e+5, kmin_inv_Mpc)/const_Mpc),
                              log(max(1.0e+6, kmin_inv_Mpc)/const_Mpc),
                              16, 1.0e-5, 1.0e-60,
                              integrand_lambda,
                              this, &neval, &r);
    r1+=r;

    return alpha_nu*r1;
}

double Anisotropies_approx::full_integrated_rate(double zs, double ze)
{
    return Integrate_using_Patterson_adaptive(log(ze), log(zs), 1.0e-4, 1.0e-20,
                                              [](double logz, void *pars)
                                              {
                                                  Anisotropies_approx *d = (Anisotropies_approx *)pars;

                                                  double z=exp(logz);
                                                  return z*d->k_int_heating_rate_higher_order(z, 1.0e-6)*exp(-pow(z/1.98e+6, 2.5));
                                              },
                                              this);
}

//============================================================================//
// Output functions
void Anisotropies_approx::create_output_file(string name)
{
    ofstream ofile;
    string fname = params->path + name + params->addname + ".dat";

    ofile.open(fname.c_str());
    if(!ofile) throw_error("Anisotropies_approx::create_output_file", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    vector<double> zvec(1000);
    double kval = 10.0;
    init_xarr(1.0e+8, 5.0e+1, &zvec[0], zvec.size(), 1, 0);

    ofile << "# z a \\phi d\\phi/dz \\Theta_0 \\Theta_1 \\Theta_2 dQ/dz"
          << " \\mathcal{S}_{new\\rm} \\mathcal{S}_E \\mathcal{S}_H y_{av\\rm}\\,sub"
          << " y_{av\\rm}\\,sup"
          << " {full\\,integrated\\,rate\\rm}"
          << endl;
    for (size_t i=0; i<zvec.size(); i++)
    {
        double z = zvec[i];
        double norm = fabs(cosm_ptr->dtau_C_dz(z))*(1.0+z)/P_zeta.A_zeta;
        ofile << z << " "
              << 1.0/(1.0+z) << " "
              << Phi_f(z, kval) << " "
              << dphi_f_dz(z, kval) << " "
              << Theta0_f(z, kval) << " "
              << Theta1_f(z, kval) << " "
              << Theta2_f(z, kval) << " "
              << heat_approx(z)*norm << " "
              << Snew_approx(z)*norm << " "
              << source_E_approx(z, kval) << " "
              << source_H_approx(z, kval) << " "
              << y_av_approx_sub(z) << " "
              << y_av_approx_sup(z, kval) << " "
              << k_int_heating_rate_higher_order(z, 1.0e-6)*norm  << " "
              << endl;
     }

    ofile.close();
    return;
}

//============================================================================//
//============================ Anisotropies Class ============================//
//============================================================================//
Anisotropies::Anisotropies()
{
    n_Nu = 4; n_gamma = 4; n_gamma_P = 4;
    n_rec = 0; n_mu = 0; n_y = 0;
    allocate_splines();
}

Anisotropies::Anisotropies(Parameters_from_initfile *params, Cosmos *cosm_ptr_in)
{
    init(params, cosm_ptr_in);
}

Anisotropies::Anisotropies(Parameters_from_initfile *params, double k_in, Cosmos *cosm_ptr_in)
{
    init(params, cosm_ptr_in);
    set_k(k_in);
}

Anisotropies::~Anisotropies()
{
    if (mem_index_eta != -1)
        free_spline_JC(mem_index_eta);
}

void Anisotropies::allocate_splines()
{
    if (mem_index_eta == -1)
        mem_index_eta = set_trivial_spline("Anisotropies::eta");
}

void Anisotropies::init_splines()
{
    allocate_splines();

    // setup splines for eta and kD
    int n_spline = 2000;
    vector<double> loga(n_spline);
    vector<double> eta(n_spline);
    vector<double> kD(n_spline);

    init_xarr(log(1.0e-17), log(1.0), &loga[0], n_spline, 0, 0);

    for(int i=0; i<n_spline; i++)
    {
        double z=1.0/exp(loga[i])-1.0;
        kD[i]=log(cosm_ptr->k_D(z));
        eta[i]=log(cosm_ptr->eta(z));
    }

    update_spline_coeffies_JC(mem_index_eta, n_spline, &loga[0], &eta[0], "Anisotropies::eta");

    loga.clear();
    eta.clear();
    kD.clear();
}

void Anisotropies::set_k(double k_in)
{
    kv_Mpc = k_in;
    kv = kv_Mpc/const_Mpc;
}

void Anisotropies::init(Parameters_from_initfile *params, Cosmos *cosm_ptr_in)
{
    cosm_ptr = cosm_ptr_in;
    n_Nu = params->lmax; n_gamma = params->lmax; n_gamma_P = params->lmax;
    n_rec = 0; n_mu = 0; n_y = 0;
    init_splines();

    P_zeta.set_power_spectrum(params);
    set_perturbation_mode(params->pertmode);
    set_verbosity(params->verbosity);
}

//============================================================================//
// Setting functions
void Anisotropies::set_perturbation_mode(int mode)
{
    if(mode<0 || mode>6){ throw_error("Anisotropies::set_perturbation_mode",
                                      "Invalid perturbation mode"); }

    pert_mode=mode;

    return;
}

void Anisotropies::set_power_spectrum(double nS_in, double nrun_in, double k0_in, double A_zeta_in)
{
    P_zeta.set_power_spectrum(nS_in, nrun_in, k0_in, A_zeta_in);
}

void Anisotropies::set_power_spectrum(Parameters_from_initfile *params)
{
    P_zeta.set_power_spectrum(params);
}

//============================================================================//
// definition of ODE system
void Anisotropies::set_ODE_indices()
{
    neq = 5;

    // Neutrino equations
    index_Nu = neq;
    n_Nu = max(n_Nu, 4);
    neq += n_Nu;

    // Photons equations
    index_gamma = neq;
    n_gamma = max(n_gamma, 4);
    neq += n_gamma;

    // Polarization recombination equations
    index_gamma_P = neq;
    n_gamma_P = n_gamma;
    neq += n_gamma_P;

    // Recombination (homogeneous + perturbations) equations
    index_rec = neq;
    n_rec = 0;
}

void Anisotropies::compute_jacobian(int *neq, double *z, double *y, double *f, int col,
                                    double kv)
{
    if(col==0)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[0]=-kv*kv;
        f[0]/=3.0*z_data.Hc;
        f[0]+=-z_data.Hc;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[1]=-3.0*f[0];
        f[2]=-kv;

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[3]=-3.0*f[0];
        f[4]=-kv;

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_Nu+0]=-f[0];
        f[index_Nu+1]=-kv/3.0;

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_gamma+0]=-f[0];
        f[index_gamma+1]=-kv/3.0;
    }
    else if(col==1)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[0]=z_data.kappa*z_data.rho_dm;
        f[0]/=3.0*z_data.Hc;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[1]=-3.0*f[0];

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[3]=-3.0*f[0];

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_Nu+0]=-f[0];

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_gamma+0]=-f[0];
    }
    else if(col==2)
    {
        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[1]=-kv;
        f[2]=-z_data.Hc;
    }
    else if(col==3)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[0]=z_data.kappa*z_data.rho_b;
        f[0]/=3.0*z_data.Hc;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[1]=-3.0*f[0];

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[3]=-3.0*f[0];
        f[4]=kv*z_data.sig_s2;

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_Nu+0]=-f[0];

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_gamma+0]=-f[0];
    }
    else if(col==4)
    {
        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[3]=-kv;
        f[4]=-z_data.Hc+z_data.dtau_deta/z_data.R;

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_gamma+1]=-z_data.dtau_deta/3.0;
    }
    else if(col==index_Nu+0)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[0]=z_data.kappa*4.0*z_data.rho_Nu;
        f[0]/=3.0*z_data.Hc;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[1]=-3.0*f[0];

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[3]=-3.0*f[0];

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_Nu+0]=-f[0];
        f[index_Nu+1]=kv/3.0;

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_gamma+0]=-f[0];
    }
    else if(col==index_Nu+1)
    {
        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_Nu+0]=-kv;
        f[index_Nu+2]=0.4*kv;
    }
    else if(col==index_Nu+2)
    {
        double Psi=-8.0*z_data.kappa/kv/kv*z_data.rho_Nu;

        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[0]+=z_data.Hc*Psi;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[1]=-3.0*f[0];
        f[2]=kv*Psi;

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[3]=-3.0*f[0];
        f[4]=kv*Psi;

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_Nu+0]=-f[0];
        f[index_Nu+1]=kv*(Psi-2.0)/3.0;

        if(index_Nu+3<index_gamma)
            f[index_Nu+3] =kv/(2.0+1.0/3.0);

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_gamma+0]=-f[0];
        f[index_gamma+1]=kv*Psi/3.0;
    }
    else if(col>index_Nu+2 && col<index_gamma)
    {
        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        int l=col-index_Nu-1;
        f[index_Nu+l] =-(1.0+1.0/l)*kv/(2.0+1.0/l);

        l=col-index_Nu+1;
        if(index_Nu+l<index_gamma) f[index_Nu+l]=kv/(2.0+1.0/l);

        if(col+1==index_gamma) f[col]=-(1.0+l)/z_data.eta;
        if(col+2==index_gamma) f[col+1]=kv;
    }
    else if(col==index_gamma)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[0]=z_data.kappa*4.0*z_data.rho_g;
        f[0]/=3.0*z_data.Hc;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[1]=-3.0*f[0];

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[3]=-3.0*f[0];

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_Nu+0]=-f[0];

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_gamma+0]=-f[0];
        f[index_gamma+1]=kv/3.0;
    }
    else if(col==index_gamma+1)
    {
        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[4]=-3.0*z_data.dtau_deta/z_data.R;

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_gamma+0]=-kv;
        f[index_gamma+1]=z_data.dtau_deta;
        f[index_gamma+2]=0.4*kv;
    }
    else if(col==index_gamma+2)
    {
        double Psi=-8.0*z_data.kappa/kv/kv*z_data.rho_g;

        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[0]+=z_data.Hc*Psi;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[1]=-3.0*f[0];
        f[2]=kv*Psi;

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[3]=-3.0*f[0];
        f[4]=kv*Psi;

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_Nu+0]=-f[0];
        f[index_Nu+1]=kv*Psi/3.0;

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_gamma+0]=-f[0];
        f[index_gamma+1]=kv*(Psi-2.0)/3.0;
        f[index_gamma+2]=0.9*z_data.dtau_deta;
        f[index_gamma+3] =kv/(2.0+1.0/3.0);

        //==========================================================================================
        // Polarization moments
        //==========================================================================================
        if(include_Pol)
        {
            f[index_gamma_P+0]=-0.5*z_data.dtau_deta;
            f[index_gamma_P+2]=-0.1*z_data.dtau_deta;
        }
    }
    else if(col>index_gamma+2 && col<index_gamma_P)
    {
        //==========================================================================================
        // Photon moments
        //==========================================================================================
        int l=col-index_gamma-1;
        f[index_gamma+l] =-(1.0+1.0/l)*kv/(2.0+1.0/l);

        l=col-index_gamma;
        f[index_gamma+l]+=z_data.dtau_deta;

        l=col-index_gamma+1;
        if(index_gamma+l<index_gamma_P) f[index_gamma+l] =kv/(2.0+1.0/l);

        if(col+1==index_gamma_P) f[col]=-(1.0+l)/z_data.eta+z_data.dtau_deta;
        if(col+2==index_gamma_P) f[col+1]=kv;
    }
    else if(col==index_gamma_P && include_Pol)
    {
        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_gamma+2]=-0.1*z_data.dtau_deta;

        //==========================================================================================
        // Polarization moments
        //==========================================================================================
        f[index_gamma_P+0]=0.5*z_data.dtau_deta;
        f[index_gamma_P+1]=kv;
        f[index_gamma_P+2]=-0.1*z_data.dtau_deta;
    }
    else if(col==index_gamma_P+1 && include_Pol)
    {
        //==========================================================================================
        // Polarization moments
        //==========================================================================================
        f[index_gamma_P+0]=-kv;
        f[index_gamma_P+1]=z_data.dtau_deta;
        f[index_gamma_P+2]=0.4*kv;
    }
    else if(col==index_gamma_P+2 && include_Pol)
    {
        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_gamma+2]=-0.1*z_data.dtau_deta;

        //==========================================================================================
        // Polarization moments
        //==========================================================================================
        f[index_gamma_P+0]=-0.5*z_data.dtau_deta;
        f[index_gamma_P+1]=-2.0*kv/3.0;
        f[index_gamma_P+2]= 0.9*z_data.dtau_deta;
        f[index_gamma_P+3] =kv/(2.0+1.0/3.0);
    }
    else if(col>index_gamma_P+2 && col<index_rec && include_Pol)
    {
        //==========================================================================================
        // Polarization moments
        //==========================================================================================
        int l=col-index_gamma_P-1;
        f[index_gamma_P+l] =-(1.0+1.0/l)*kv/(2.0+1.0/l);

        l=col-index_gamma_P;
        f[index_gamma_P+l]+=z_data.dtau_deta;

        l=col-index_gamma_P+1;
        if(index_gamma_P+l<*neq) f[index_gamma_P+l] =kv/(2.0+1.0/l);

        if(col+1==index_gamma_P) f[col]=-(1.0+l)/z_data.eta+z_data.dtau_deta;
        if(col+2==index_gamma_P) f[col+1]=kv;
    }
    else if(col>=index_rec && n_rec>0)
    {
        int rec_col=col-index_rec;

        if(rec_col<3)
            evaluate_Recfast_System_dyi(rec_col, z_data.zv, z_data.Hz, z_data.NH,
                                        cosm_ptr->fHe(), z_data.TCMB,
                                        &y[index_rec], &f[index_rec], 3);

        if(rec_col>=3 && rec_col<6 )
            evaluate_Recfast_System_dyi(rec_col, z_data.zv, z_data.Hz, z_data.NH*(1.0+y[3]),
                                        cosm_ptr->fHe(), z_data.TCMB*(1.0+y[index_gamma+0]),
                                        &y[index_rec+3], &f[index_rec+3], 3);

        throw_error("Anisotropies::compute_jacobian", "analytic jacobian not working yet", -1);

        for(int k=0; k<n_rec; k++) f[index_rec+k]/=z_data.deta_dz;
    }

    return;
}

void Anisotropies::ODE_evaluation(int *neq, double *z, double *y, double *f, int col, double kv)
{
    //==========================================================================================
    // solutions
    //==========================================================================================
    double Phi=y[0];
    //
    double delta_dm=y[1];
    double vt_dm=y[2];
    //
    double delta_b=y[3];
    double vt_b=y[4];     // vt == i*v

    double Nu0=y[index_Nu+0];
    double Nu1=y[index_Nu+1];
    double Nu2=y[index_Nu+2];

    double Theta0=y[index_gamma+0];
    double Theta1=y[index_gamma+1];
    double Theta2=y[index_gamma+2];

    double G0=y[index_gamma_P+0];
    double G1=y[index_gamma_P+1];
    double G2=y[index_gamma_P+2];

    //==========================================================================================
    // derived variables
    //==========================================================================================
    double del_rho_m0=z_data.rho_dm*delta_dm+z_data.rho_b*delta_b;
    double del_rho_r0=z_data.rho_g*Theta0+z_data.rho_Nu*Nu0;
    double del_rho_r2=z_data.rho_g*Theta2+z_data.rho_Nu*Nu2;

    double Psi=-8.0*z_data.kappa/kv/kv*del_rho_r2-Phi;

    z_data.Psi_m_Phi=Psi-Phi;

    //==========================================================================================
    // potential Phi (after this step f[0] is still derivative with respect to conformal time)
    //==========================================================================================
    f[0]=z_data.kappa*(del_rho_m0+4.0*del_rho_r0)-kv*kv*Phi;
    f[0]/=3.0*z_data.Hc;
    f[0]+=z_data.Hc*Psi;

    //==========================================================================================
    // dark matter density and velocity (velocities are in units of c)
    //==========================================================================================
    f[1]=-3.0*f[0]-kv*vt_dm;
    f[2]=kv*Psi-z_data.Hc*vt_dm;

    //==========================================================================================
    // baryon density and velocity
    //==========================================================================================
    f[3]=-3.0*f[0]-kv*vt_b;
    f[4]=kv*Psi-z_data.Hc*vt_b+kv*z_data.sig_s2*delta_b+z_data.dtau_deta/z_data.R*(vt_b-3.0*Theta1);

    // add a velocity driving term and see what happens...
    //if(z_data.zv<1.0e+4) f[4]+=z_data.dtau_deta/z_data.R*1.0e+0*cos(z_data.eta*kv);

    //==========================================================================================
    // Neutrino moments (massless)
    //==========================================================================================
    f[index_Nu+0]=-f[0]-kv*Nu1;
    f[index_Nu+1]=kv*(Psi+Nu0-2.0*Nu2)/3.0;

    int l;
    for(l=2; l<n_Nu-1; l++)
        f[index_Nu+l] =kv/(2.0+1.0/l)*(y[index_Nu+l-1]-(1.0+1.0/l)*y[index_Nu+l+1]);

    double Nulmaxp1=(2.0*l+1.0)/kv/z_data.eta*y[index_Nu+l]-y[index_Nu+l-1];
    //
    f[index_Nu+l] =kv/(2.0+1.0/l)*(y[index_Nu+l-1]-(1.0+1.0/l)*Nulmaxp1);

    //==========================================================================================
    // Photon moments
    //==========================================================================================
    f[index_gamma+0]=-f[0]-kv*Theta1;
    f[index_gamma+1]=kv*(Psi+Theta0-2.0*Theta2)/3.0+z_data.dtau_deta*(Theta1-vt_b/3.0);
    f[index_gamma+2] =0.4*kv*(Theta1-1.5*y[index_gamma+3]) + 0.9*z_data.dtau_deta*Theta2;
    if(include_Pol) f[index_gamma+2]+=-0.1*z_data.dtau_deta*(G0+G2);

    for(l=3; l<n_gamma-1; l++)
    {
        f[index_gamma+l] =kv/(2.0+1.0/l)*(y[index_gamma+l-1]-(1.0+1.0/l)*y[index_gamma+l+1]);
        f[index_gamma+l]+=z_data.dtau_deta*y[index_gamma+l];
    }

    f[index_gamma+l]=kv*y[index_gamma+l-1]-( (1.0+l)/z_data.eta-z_data.dtau_deta )*y[index_gamma+l];

    //==========================================================================================
    // Photon polarization moments
    //==========================================================================================
    if(include_Pol)
    {
        f[index_gamma_P+0]=-kv*G1+z_data.dtau_deta*(G0-0.5*(Theta2+G0+G2));
        f[index_gamma_P+1]=kv*(G0-2.0*G2)/3.0+z_data.dtau_deta*G1;
        f[index_gamma_P+2]=0.4*kv*(G1-1.5*y[index_gamma_P+3]) +z_data.dtau_deta*(G2-0.1*(Theta2+G0+G2));

        for(l=3; l<n_gamma_P-1; l++)
        {
            f[index_gamma_P+l] =kv/(2.0+1.0/l)*(y[index_gamma_P+l-1]-(1.0+1.0/l)*y[index_gamma_P+l+1]);
            f[index_gamma_P+l]+=z_data.dtau_deta*y[index_gamma_P+l];
        }

        f[index_gamma_P+l]=kv*y[index_gamma_P+l-1]-( (1.0+l)/z_data.eta-z_data.dtau_deta )*y[index_gamma_P+l];
    }

    //==========================================================================================
    // recombination equations
    //==========================================================================================
    if(n_rec>0)
    {
        evaluate_Recfast_System(z_data.zv, z_data.Hz, z_data.NH, cosm_ptr->fHe(), z_data.TCMB,
                                &y[index_rec], &f[index_rec], 3);

        double delta_H=Psi-f[3]/3.0/z_data.Hc;
        evaluate_Recfast_System(z_data.zv, z_data.Hz*(1.0+delta_H), z_data.NH*(1.0+delta_b),
                                cosm_ptr->fHe(), z_data.TCMB*(1.0+Theta0),
                                &y[index_rec+3], &f[index_rec+3], 3);

        for(int k=0; k<n_rec; k++) f[index_rec+k]/=z_data.deta_dz;
    }

    return;
}

void Anisotropies::ODEdef_anisotropies(int *neq, double *z, double *y, double *f, int col)
{
    update_Anisotropy_z_data(*z);

    //==============================================================================================
    // reset everything
    //==============================================================================================
    for(int i=0; i< *neq; i++) f[i]=0.0;

    //==============================================================================================
    // compute jacobian
    //==============================================================================================
    if(col>=0 && !num_jac) compute_jacobian(neq, z, y, f, col, kv);

    //==============================================================================================
    // normal ODE evalutaion
    //==============================================================================================
    else ODE_evaluation(neq, z, y, f, col, kv);

    //==============================================================================================
    // convert from conformal time to redshift
    //==============================================================================================
    for(int i=0; i<*neq; i++) f[i]*=z_data.deta_dz; // recombination equations already dX/dz

    return;
}

void Anisotropies::update_Anisotropy_z_data(double z)
{
    if(z_data.zv == z)
        return;

    z_data.zv=z;
    z_data.Hz=cosm_ptr->H(z);
    z_data.a=1.0/(1.0+z);
    z_data.Hc=z_data.a*z_data.Hz/const_cl;
    z_data.kappa=FOURPI*const_G*pow(z_data.a/const_cl, 2.0);
    z_data.R=cosm_ptr->R_bg(z);
    z_data.dtau_deta=-cosm_ptr->dtau_deta(z);
    z_data.eta=eta_spl(z);
    z_data.deta_dz=cosm_ptr->deta_dz(z);
    z_data.rho_dm=cosm_ptr->rho_dm(z);
    z_data.rho_b=cosm_ptr->rho_baryon(z);
    z_data.rho_g=cosm_ptr->rho_gamma(z);
    z_data.rho_Nu=cosm_ptr->rho_Nu(z);
    z_data.sig_s2=pow(cosm_ptr->c_sb(z), 2.0);
    z_data.TCMB=cosm_ptr->TCMB(z);
    z_data.NH=cosm_ptr->NH(z);
}


//============================================================================//
// Spline access functions
double Anisotropies::eta_spl(double z)
{
    return exp(calc_spline_JC(log(1.0/(1.0+z)), mem_index_eta));
}


//============================================================================//
// Main solver function
void Anisotropies::solve_anisotropy(vector<double> zoutput, vector<Aniso_solution_data> *data_out)
{
    if (verbosity > 0) cout << " Computing solution for k= " << kv_Mpc << " Mpc^-1 " << endl;

    //==============================================================================================
    // allocate memory
    //==============================================================================================
    ODE_solver_Solution ODE_sol;
    ODE_solver_accuracies tols;
    ODE_Solver_data ODE_Solver_info;

    set_ODE_indices();

    ODE_sol.neq = neq;
    tols.neq = neq;
    ODE_sol.y .resize(neq, 0.0);
    ODE_sol.dy.resize(neq, 0.0);
    tols.rel.resize(neq, tol_rel);
    tols.abs.resize(neq, tol_abs);

    z_data.zv=-1.0;
    ODE_Solver_info.p=this;

    //==============================================================================================
    // Initialise perturbation
    //==============================================================================================
    ODE_sol.z=zoutput[0];
    if (verbosity > 0) cout << "Starting keta: " << kv*eta_spl(ODE_sol.z) << "." << endl;
    define_initial_conditions(ODE_sol.z, &(ODE_sol.y[0]));
    update_Anisotropy_z_data(ODE_sol.z);

    ODE_Solver_info.reset_Solver_Info();
    ODE_Solver_set_up_solution_and_memory(ODE_sol, tols,
                                          ODE_Solver_info,
                                          [](int *neq, double *z, double *y, double *f, int col, void *p)
                                          {
                                              Anisotropies *d=(Anisotropies *)p;
                                              d->ODEdef_anisotropies(neq,  z,  y,  f, col);
                                              return;
                                          },
                                          num_jac);

    data_out->push_back( Aniso_solution_data(&ODE_sol, this) );

    //==============================================================================================
    // Start main loop
    //==============================================================================================
    for (size_t z_counter=1; z_counter<zoutput.size(); z_counter++){
        double ze = zoutput[z_counter];
        if (verbosity > 0) cout << "Starting loop with ze=" << ze << "." << endl;

        //================================================================================
        // do time-step
        //================================================================================
        ODE_Solver_Solve_history_PDE_ODE_OAE(ODE_sol.z, ze,
                                             dzmin_fac*fabs(ze-ODE_sol.z),
                                             dzmax_fac*fabs(ze-ODE_sol.z),
                                             ODE_sol, ODE_Solver_info,
                                             neq, 0, solver_maxorder);

        // [TODO] [TKITE] can this be more efficient with pointers
        data_out->push_back( Aniso_solution_data(&ODE_sol, this) );

        //================================================================================
        // Print information to screen
        //================================================================================
        if(verbosity > 0)
        {
            double k_horizon=1.0/cosm_ptr->r_s(ze);
            cout << " redshift= " << ze
                 << " sound horizon scale= " << k_horizon*const_Mpc
                 << " Mpc^-1 "
                 << " ( k= " << kv_Mpc  << " Mpc^-1 ) "
                 << " phi= " << ODE_sol.y[0]
                 << endl;
        }
    }


    // Clear memory and free structures
    ODE_sol.clear();
    tols.clear();
    ODE_Solver_info.clear();

    if (verbosity > 0) cout << " Done." << endl << endl;

    return;
}


//==================================================================================================
// Functions to be implemented!
/*
void Anisotropies::compute_approximations(string path, double zs, double ze)
{
    cout << " Computing approximations " << endl;

    Anisotropies_ptr=this;
    verbosity = Anisotropies_ptr->verbosity;

    string end=".Dod.dat";

    //==============================================================================================
    // output files
    //==============================================================================================
    string fname=path+".heat_appr.z"+end;
    ofstream ofilez(fname.c_str());
    ofilez.precision(16);

    solve_anisotropy_fast("./temp/Source", 1.0e+14, 200.0,
                          1.0e-4, 1.0e+0, 200, 10, 10);
    double mu, y, Drho_rho;
    compute_mu_y_rho(5.0e+4, 2.4e-9, mu, y, Drho_rho);

    cout << mu << " " << y << endl;
    exit(0);

    //==============================================================================================
    // compute nS <--> n_run relation
    //==============================================================================================
    compute_mu_y_parts(path, end, 9.1e+4, 0.5, 1.5, 2.4e-9);
    exit(0);

    compute_integrated_balanced_rate(path, end, 5.0e+4, 2.0e+6, 0.5, 1.5, 2.4e-9);
//    compute_integrated_balanced_rate(path, end, 5.0e+4, 4.0e+7, 0.5, 1.5, 2.4e-9);

    cout << compute_integrated_rate(5.0e+4, 2.0e+6, 0.96, -0.0265, 2.4e-9) << " "
         << 5.6e-10*log(2.0e+6/5.0e+4)<< endl;
    wait_f_r();

    //==============================================================================================
    // simple integral approximations
    //==============================================================================================
    double dz_z=1.0e-4;
    double zin=zs, zout, dz, k_horizon, kD, eta, rs, R;
    int outcount=0, outstep=40;
    do
    {
        //================================================================================
        // set step-size
        //================================================================================
        dz=-dz_z*zin;
        zout=max(ze, zin+dz);

        //================================================================================
        // switch between evolving and not evolving
        //================================================================================
        //================================================================================
        // compute power
        //================================================================================
        if(!(outcount%outstep))
        {
            k_horizon=1.0/cosm_ptr->r_s(zout);
            kD=cosm_ptr->k_D(zout);
            eta=cosm_ptr->eta(zout);
            rs=cosm_ptr->r_s(zout);
            R=cosm_ptr->R_bg(zout);

            //============================================================================
            // total heating rate
            //============================================================================
            double heat_appr=heat_approx(zout, nS, *cosm_ptr);
            double heat_appr_higher=compute_heating_rate_higher_order(zout);
            double dtau_fac=fabs(cosm_ptr->dtau_C_dz(zout));

            double heat_appr_part=compute_partial_heating_rate(zout, log(1.0e+5/const_Mpc),
                                                               log(1.0e+6/const_Mpc));

            heat_appr_part+=compute_partial_heating_rate(zout, log(1.0e+4/const_Mpc),
                                                               log(1.0e+5/const_Mpc));

            heat_appr_part+=compute_partial_heating_rate(zout, log(1.0e+1/const_Mpc),
                                                               log(1.0e+4/const_Mpc));

            //============================================================================
            ofilez << 1.0/(1.0+zout) << " " << zout;
            ofilez << " " << k_horizon*const_Mpc << " " << kD*const_Mpc << " " << eta/const_Mpc;
            ofilez << " " << cosm_ptr->c_s(zout) << " " << cosm_ptr->c_sb(zout);
            ofilez << " " << rs /const_Mpc << " " << R;
            ofilez << " " << heat_appr;
            ofilez << " " << heat_appr*dtau_fac;
            ofilez << " " << heat_appr_part;
            ofilez << " " << heat_appr_higher;
            ofilez << " " << dtau_fac;

            if (verbosity > 0)
            {
              cout << " z= " << zout << endl;
              cout << " total heating approx: " << heat_appr << endl;
              cout << " total heating approx (dz): " << heat_appr*dtau_fac << endl;
              cout << " partial rate above some k1: " << heat_appr_part << endl;
              cout << " total heating II approx (dz): " << heat_appr_higher << endl;
              cout << endl;
            }

            //============================================================================
            // source terms
            //============================================================================
            double Tz_fac=2.0*cosm_ptr->ThetaCMB(zout);
            double kcut=0.001/const_Mpc;
            double E_appr=source_E_approx(zout, nS, kcut, *cosm_ptr);
            double H_appr=source_H_approx(zout, nS, kcut, *cosm_ptr);

            ofilez << " " << E_appr;
            ofilez << " " << E_appr*dtau_fac;
            ofilez << " " << H_appr;
            ofilez << " " << H_appr*dtau_fac;
            ofilez << " " << H_appr/Tz_fac;
            ofilez << endl;

            if (verbosity > 1)
            {
              cout << " total source E approx: " << E_appr << endl;
              cout << " total source E approx (dz): " << E_appr*dtau_fac << endl;
              cout << " total source H approx: " << H_appr << endl;
              cout << " total source H approx (dz): " << H_appr*dtau_fac << endl;
              cout << " averaged spectrum approx: " << H_appr/Tz_fac << endl;
              cout << endl;
            }
        }

        //================================================================================
        //================================================================================

        zin=zout;
        outcount++;
    }
    while(zout>ze);

    ofilez.close();

    cout << "\n Done. " << endl << endl;

    return;
}
*/
//==================================================================================================
// approximate description of mu/y distortion
//==================================================================================================
/*
void Anisotropies::compute_mu_y_rho(double zmuy, double Ax,
                                      double &mu, double &y, double &Drho_rho)
{
    string path=THERMALIZEPATH;

    string end=define_name(".fast.dat");
    load_source_func(path+"./temp/Source.sources.z"+end);

    mu=1.4*compute_integrated_rate_num(zmuy, 4.0e+7, Ax);
    y=0.25*compute_integrated_rate_num(200.0, zmuy, Ax);
    Drho_rho=compute_integrated_rate_num_full(200.0, 4.0e+7, Ax);

    return;
}
*/
//==================================================================================================
/*
void Anisotropies :: compute_mu_y_estimates(double zmuy, double nS_l, double nS_u, double Ax)
{
    string path_f=THERMALIZEPATH, ending;
    double rmu, ry, rrho;

    string name=path_f+"/outputs/mu_estimates.full.dat";
    ofstream fmu(name.c_str());
    fmu.precision(16);

    name=path_f+"/outputs/y_estimates.full.dat";
    ofstream fy(name.c_str());
    fy.precision(16);

    name=path_f+"/outputs/Drho_estimates.full.dat";
    ofstream frho(name.c_str());
    frho.precision(16);

    int npts=13;
    vector<double> nSarr(npts);

    init_xarr(nS_l, nS_u, &nSarr[0], npts, 0, 1);

    for(int k=0; k<npts; k++)
    {
        double nS=nSarr[k];
        double nrun=-0.06;

        fmu << nS << " ";
        fy << nS << " ";
        frho << nS << " ";
        if (verbosity > 0) cout << nS << endl;

        do
        {
            Set_nS(nS);
            Set_nrun(nrun);

            vector<double> k_vector;
            k_vector.push_back(1.0e-4);
            k_vector.push_back(1.0e+0);

            solve_anisotropy(path_f+"./temp/Source", 1.0e+14, 200.0,
                                    k_vector, 200, 10, 10, true);

            ending=define_name(".fast.dat");

            compute_mu_y_rho(zmuy, Ax, rmu, ry, rrho);

            fmu << rmu << " ";
            fy  << ry << " ";
            frho  << rrho << " ";
            if (verbosity > 0) cout << nrun << endl;

            nrun+=0.01;
        }
        while(nrun<0.07);

        fmu << 2.7e-9 << endl;
        fy << 7.3e-10 << endl;
        frho << 6.4e-9 << endl;
    }

    fmu.close();
    fy.close();
    frho.close();

    return;
}
*/

//============================================================================//
//============================= Analysis Classes =============================//
//============================================================================//
Aniso_solution_data::Aniso_solution_data(ODE_solver_Solution *S_sol, Anisotropies *Aniso)
{
    k = Aniso->kv;
    k_Mpc = Aniso->kv_Mpc;
    z = S_sol->z;
    phi = S_sol->y[0];
    delta_dm = S_sol->y[1];
    v_dm = S_sol->y[2];
    delta_b = S_sol->y[3];
    v_b = S_sol->y[4];

    for (int i=0; i<Aniso->get_n_gamma(); i++)
                    Theta.push_back(S_sol->y[Aniso->get_index_gamma()+i]);
    for (int i=0; i<Aniso->get_n_gamma_P(); i++)
                    Theta_P.push_back(S_sol->y[Aniso->get_index_gamma_P()+i]);
    for (int i=0; i<Aniso->get_n_Nu(); i++)
                    Nu.push_back(S_sol->y[Aniso->get_index_Nu()+i]);

    psi = Aniso->z_data.Psi_m_Phi + phi;

    // Phi' from Jacobian
    double del_rho_m0 = Aniso->z_data.rho_dm*delta_dm + Aniso->z_data.rho_b*delta_b;
    double del_rho_r0 = Aniso->z_data.rho_g*Theta[0] + Aniso->z_data.rho_Nu*Nu[0];

    new_source_term = Aniso->z_data.kappa*(del_rho_m0+4.0*del_rho_r0)-k*k*phi;
    new_source_term /= 3.0*Aniso->z_data.Hc;
    new_source_term += Aniso->z_data.Hc*psi;

    // S_new = 4*Theta[0]*phi'/H/dtaudz
    //new_source_term *= Theta[0]/Aniso->z_data.Hc;///Aniso->cosm_ptr->dtau_C_dz(z);
    //new_source_term *= -Theta[0]*Aniso->cosm_ptr->deta_dz(z);
    new_source_term *= -Theta[0]*Aniso->cosm_ptr->deta_dz(z)*fabs(Aniso->cosm_ptr->dtau_C_dz(z))*(1+z);

    return;
}

vector<double> Aniso_solution_data::get_data_vec(int mult_to_show)
{
    // Predefined format vector of outputs:
    // z k phi delta_dm v_dm delta_b v_b Theta Theta_P Nu Psi
    vector<double> rvec;
    rvec.push_back(z);
    rvec.push_back(get_a());
    rvec.push_back(phi);
    rvec.push_back(delta_dm);
    rvec.push_back(v_dm);
    rvec.push_back(delta_b);
    rvec.push_back(v_b);

    for (size_t k=0; k<min(mult_to_show, Theta.size()); k++)
        rvec.push_back(Theta[k]);
    for (size_t k=0; k<min(mult_to_show, Theta_P.size()); k++)
        rvec.push_back(Theta_P[k]);
    for (size_t k=0; k<min(mult_to_show, Nu.size()); k++)
        rvec.push_back(Nu[k]);

    rvec.push_back(psi);
    rvec.push_back(Sac());
    rvec.push_back(new_source_term);

    return rvec;
}

void Aniso_solution_data::show()
{
    cout << "z = " << z << "\t"
         << "k = " << z << "\t"
         << "phi = " << z << "\t"
         << "delta_dm = " << delta_dm << "\t"
         << "v_dm = " << v_dm << "\t"
         << "delta_b = " << delta_b << "\t"
         << "v_b = " << v_b << "\t"
         << "Psi = " << psi << endl;

    cout << "Theta: ";
    for (size_t k=0; k<Theta.size(); k++) cout << "\t" << Theta[k];
    cout << "\nTheta_P: ";
    for (size_t k=0; k<Theta_P.size(); k++) cout << "\t" << Theta_P[k];
    cout << "\nNu: ";
    for (size_t k=0; k<Nu.size(); k++) cout << "\t" << Nu[k];
    cout << endl;

    return;
}

string Aniso_solution_data::get_data_sstream(int mult_to_show)
{
    stringstream rval;
    vector<double> data_vec = this->get_data_vec(mult_to_show);
    for (size_t k=0; k<data_vec.size(); k++)
        rval << data_vec[k] << " ";

    return rval.str();
}

string Aniso_solution_data::generate_header(int mult_to_show)
{
    stringstream rval;
    rval << "#";
    rval << " z";
    rval << " a";
    rval << " phi";
    rval << " delta_dm";
    rval << " v_dm";
    rval << " delta_b";
    rval << " v_b";

    for (size_t k=0; k<min(mult_to_show, Theta.size()); k++)
        rval << " theta_" << k;
    for (size_t k=0; k<min(mult_to_show, Theta_P.size()); k++)
        rval << " thetaP_" << k;
    for (size_t k=0; k<min(mult_to_show, Nu.size()); k++)
        rval << " nu_" << k;

    rval << " psi";
    rval << " S_ac";
    rval << " S_new";

    return rval.str();
}

double Aniso_solution_data::get_Theta_highell(size_t lowest_ell)
{
    if (Theta.size() < lowest_ell)
        return 0.0;

    double rval;
    for(size_t l=lowest_ell; l<Theta.size(); l++)
        rval += (2.0*l+1.0)*pow(Theta[l], 2.0);
    return rval;
}

double Aniso_solution_data::Sac()
{
    double dum = 3.0*pow(Theta[1]-v_b/3.0, 2.0);
    dum += 4.5*pow(Theta[2], 2.0);
    dum -= 0.5*Theta[2]*(Theta_P[0]+Theta_P[2]);
    for (int l=3; l<get_n_gamma(); l++)
        dum += (2.0*l+1.0)*pow(Theta[l], 2.0);

    double Tpol = 3*pow(Theta_P[1],2) + 4.5*pow(Theta_P[2],2) - 0.5*Theta[2]*(Theta_P[0]+Theta_P[2]);
    Tpol += 0.5*Theta_P[0]*(Theta_P[0]-2*Theta_P[2]);
    for(int l=3; l<get_n_gamma_P(); l++)
        Tpol+=(2.0*l+1.0)*pow(Theta_P[l], 2.0);
    Tpol *=2;

    return (dum+Tpol);
}

//==================================================================================================
// Functions for Aniso_sing_controller
//==================================================================================================
Aniso_sing_controller::Aniso_sing_controller(Parameters_from_initfile *params_in, Cosmos *cosm_ptr_in, double k_in)
{
    cosm_ptr = cosm_ptr_in;
    params = params_in;

    k_Mpc = k_in;

    zvec.resize(params->zpts);
    auto zs = full_aniso_z_range(k_Mpc, cosm_ptr, params);
    init_xarr(get<0>(zs), get<1>(zs), &zvec[0], params->zpts, 1, 0);
    fill();
}

Aniso_sing_controller::Aniso_sing_controller(Parameters_from_initfile *params_in, Cosmos *cosm_ptr_in)
{
    cosm_ptr = cosm_ptr_in;
    params = params_in;

    k_Mpc = params_in->kmin;

    zvec.resize(params->zpts);
    auto zs = full_aniso_z_range(k_Mpc, cosm_ptr, params);
    init_xarr(get<0>(zs), get<1>(zs), &zvec[0], params->zpts, 1, 0);
    fill();
}

Aniso_sing_controller::Aniso_sing_controller(Parameters_from_initfile *params_in, Cosmos *cosm_ptr_in, vector<Aniso_solution_data> sol_dat)
{
    cosm_ptr = cosm_ptr_in;
    params = params_in;

    k_Mpc = sol_dat[0].get_k_Mpc();

    zvec.resize(sol_dat.size());
    for (size_t i=0; i<sol_dat.size(); i++)
        zvec[i] = sol_dat[i].get_z();

    solution_data = sol_dat;
}

void Aniso_sing_controller::fill()
{
    Anisotropies *Aniso = new Anisotropies(params, k_Mpc, cosm_ptr);
    Aniso->solve_anisotropy(zvec, &solution_data);
    delete Aniso;
}

void Aniso_sing_controller::show()
{
    cout << " Aniso_sing_controller object with 1 run, of length " << zvec.size() << ":"
         << " k=" << solution_data[0].get_k()*const_Mpc << " Mpc^-1";
    return;
}

double Aniso_sing_controller::get_mu_window()
{
    vector<double> y_vals;
    for (auto& sol : solution_data)
        y_vals.push_back(sol.get_mu_window());

    return -simple_integrate(zvec, y_vals);
}

double Aniso_sing_controller::get_y_window()
{
    vector<double> y_vals;
    for (auto& sol : solution_data)
        y_vals.push_back(sol.get_y_window());

    return -simple_integrate(zvec, y_vals);
}

double Aniso_sing_controller::get_T_window()
{
    vector<double> y_vals;
    for (auto& sol : solution_data)
        y_vals.push_back(sol.get_T_window());

    return -simple_integrate(zvec, y_vals);
}

string Aniso_sing_controller::get_data_sstream()
{
    stringstream rval;
    rval << "# k = " << solution_data[0].get_k() << " #" << endl;
    for (auto sol : solution_data)
            rval << sol.get_data_sstream(multipoles_to_show);

    return rval.str();
}

// Output function that returns all data for all k modes
void Aniso_sing_controller::create_output_file(string name)
{
    ofstream ofile;
    string fname = params->path + name + params->addname + ".dat";

    ofile.open(fname.c_str());
    if(!ofile) throw_error("Aniso_sing_controller::create_output_file", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    ofile << solution_data[0].generate_header(multipoles_to_show) << endl;
    for (auto sol : solution_data)
            ofile << sol.get_data_sstream(multipoles_to_show) << endl;

    ofile.close();
    return;
}

// Output file to test validity of analytic approximations
void Aniso_sing_controller::analytic_approx_comp(string name)
{
    Anisotropies_approx *Aniso_approx = new Anisotropies_approx(params, cosm_ptr);

    ofstream ofile;
    string fname = params->path + name + params->addname + ".dat";
    ofile.open(fname.c_str());
    if(!ofile) throw_error("Aniso_sing_controller::analytic_approx_comp", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    ofile << "# z"
          << " $\\Theta_0$ $\\Theta^{\\rm\\,approx}_0$"
          << " $\\Theta_1$ $\\Theta^{\\rm\\,approx}_1$"
          << " $\\Theta_2$ $\\Theta^{\\rm\\,approx}_2$"
          << " $\\Phi$ $\\Phi^{\\rm\\,approx}$"
          << " $\\mathcal{S}_{new\\rm}$ $\\mathcal{S}_{new,approx\\rm}$"
          << endl;
    for (auto sol : solution_data)
            ofile << sol.get_z()
                  << " " << sol.get_Theta(0)
                  << " " << Aniso_approx->Theta0_f(sol.get_z(), sol.get_k())
                  << " " << sol.get_Theta(1)
                  << " " << Aniso_approx->Theta1_f(sol.get_z(), sol.get_k())
                  << " " << sol.get_Theta(2)
                  << " " << Aniso_approx->Theta2_f(sol.get_z(), sol.get_k())
                  << " " << sol.get_phi()
                  << " " << Aniso_approx->Phi_f(sol.get_z(), sol.get_k())
                  << " " << sol.get_new_source_term()
                  << " " << Aniso_approx->Snew_approx(sol.get_z())
                  << endl;

    delete Aniso_approx;
    ofile.close();
    return;
}

void Aniso_sing_controller::create_output_json(string name)
{
    dict_creator dict_output{};
    dict_output.add_entry("kv", solution_data[0].get_k());
    dict_output.add_entry("kv_Mpc", solution_data[0].get_k_Mpc());
    dict_output.add_entry("z_start", zvec[0]);
    dict_output.add_entry("z_end", zvec[zvec.size()-1]);
    dict_output.add_entry("zpts", zvec.size());
    dict_output.add_entry("eta_start", cosm_ptr->eta(zvec[0])/const_Mpc);
    dict_output.add_entry("eta_end", cosm_ptr->eta(zvec[zvec.size()-1])/const_Mpc);
    dict_output.add_entry("eta_eq", cosm_ptr->eta(cosm_ptr->get_z_eq())/const_Mpc);
    dict_output.add_entry("z_eq", cosm_ptr->get_z_eq());
    dict_output.add_entry("a_lambda", pow(cosm_ptr->Get_O_m()/cosm_ptr->Get_O_L(), 1.0/3.0));
    dict_output.add_entry("eta_star", cosm_ptr->get_eta_star()/const_Mpc);
    dict_output.add_entry("eta_0", cosm_ptr->eta(0.0)/const_Mpc);
    dict_output.add_entry("Om_m", cosm_ptr->Get_O_m());
    dict_output.add_entry("Om_rel", cosm_ptr->Get_O_rel());
    dict_output.add_entry("Om_gam", cosm_ptr->Get_O_g());
    dict_output.add_entry("Om_L", cosm_ptr->Get_O_L());
    dict_output.add_entry("H0_Mpc", cosm_ptr->Get_H0()*const_Mpc/const_cl);
    dict_output.add_entry("H0", cosm_ptr->Get_H0()*const_Mpc/1.0e+5);

    dict_creator labels{};
    labels.add_entry(R"DEL(z)DEL", R"DEL(z)DEL");
    labels.add_entry(R"DEL(a)DEL", R"DEL(a)DEL");
    labels.add_entry(R"DEL(phi)DEL", R"DEL(\Phi)DEL");
    labels.add_entry(R"DEL(delta_dm)DEL", R"DEL(\delta_{dm})DEL");
    labels.add_entry(R"DEL(v_dm)DEL", R"DEL(v_{dm})DEL");
    labels.add_entry(R"DEL(delta_b)DEL", R"DEL(\delta_{b})DEL");
    labels.add_entry(R"DEL(v_b)DEL", R"DEL(v_{b})DEL");
    labels.add_entry(R"DEL(theta_0)DEL", R"DEL(\Theta_{0})DEL");
    labels.add_entry(R"DEL(theta_1)DEL", R"DEL(\Theta_{1})DEL");
    labels.add_entry(R"DEL(theta_2)DEL", R"DEL(\Theta_{2})DEL");
    labels.add_entry(R"DEL(theta_3)DEL", R"DEL(\Theta_{3})DEL");
    labels.add_entry(R"DEL(theta_4)DEL", R"DEL(\Theta_{4})DEL");
    labels.add_entry(R"DEL(theta_5)DEL", R"DEL(\Theta_{5})DEL");
    labels.add_entry(R"DEL(theta_6)DEL", R"DEL(\Theta_{6})DEL");
    labels.add_entry(R"DEL(theta_7)DEL", R"DEL(\Theta_{7})DEL");
    labels.add_entry(R"DEL(thetaP_0)DEL", R"DEL(\Theta^P_{0})DEL");
    labels.add_entry(R"DEL(thetaP_1)DEL", R"DEL(\Theta^P_{1})DEL");
    labels.add_entry(R"DEL(thetaP_2)DEL", R"DEL(\Theta^P_{2})DEL");
    labels.add_entry(R"DEL(thetaP_3)DEL", R"DEL(\Theta^P_{3})DEL");
    labels.add_entry(R"DEL(thetaP_4)DEL", R"DEL(\Theta^P_{4})DEL");
    labels.add_entry(R"DEL(thetaP_5)DEL", R"DEL(\Theta^P_{5})DEL");
    labels.add_entry(R"DEL(thetaP_6)DEL", R"DEL(\Theta^P_{6})DEL");
    labels.add_entry(R"DEL(thetaP_7)DEL", R"DEL(\Theta^P_{7})DEL");
    labels.add_entry(R"DEL(nu_0)DEL", R"DEL(\mathcal{N}_{0})DEL");
    labels.add_entry(R"DEL(nu_1)DEL", R"DEL(\mathcal{N}_{1})DEL");
    labels.add_entry(R"DEL(nu_2)DEL", R"DEL(\mathcal{N}_{2})DEL");
    labels.add_entry(R"DEL(nu_3)DEL", R"DEL(\mathcal{N}_{3})DEL");
    labels.add_entry(R"DEL(nu_4)DEL", R"DEL(\mathcal{N}_{4})DEL");
    labels.add_entry(R"DEL(nu_5)DEL", R"DEL(\mathcal{N}_{5})DEL");
    labels.add_entry(R"DEL(nu_6)DEL", R"DEL(\mathcal{N}_{6})DEL");
    labels.add_entry(R"DEL(nu_7)DEL", R"DEL(\mathcal{N}_{7})DEL");
    labels.add_entry(R"DEL(psi)DEL", R"DEL(\Psi)DEL");
    labels.add_entry(R"DEL(S_ac)DEL", R"DEL(\mathcal{S}_{ac\rm})DEL");
    labels.add_entry(R"DEL(S_new)DEL", R"DEL(\mathcal{S}_{new\rm})DEL");

    dict_output.add_entry("labels", labels);
    dict_output.write_file(params->path + name + params->addname);

    return;

}

//==================================================================================================
// Functions for integrated_quantity_base
//==================================================================================================
Aniso_integrated_controller::Aniso_integrated_controller(Parameters_from_initfile *params_in, Cosmos *cosm_ptr_in)
{
    cosm_ptr = cosm_ptr_in;
    params = params_in;

    zvec.resize(params->zpts);
    double zs = get<0>(full_aniso_z_range(params->kmax, cosm_ptr, params));
    double ze = get<1>(full_aniso_z_range(params->kmin, cosm_ptr, params));
    init_xarr(zs, ze, &zvec[0], params->zpts, 1, 0);

    IDk.build(params);

    raw_vals = vector<vector<vector<double> > >(IDk.kvals.size());
    k_integrated_vals = vector<vector<double> >(zvec.size());
    z_integrated_vals = vector<vector<double> >(IDk.kvals.size());
    set_power_spectrum(params);

    fill();
}

vector<double> Aniso_integrated_controller::get_integrated_quantities(Aniso_solution_data *entry)
{
    vector<double> rval;

    // Basic quantities
    double z = entry->get_z();
    double vb = entry->get_v_b();
    double T0 = entry->get_Theta_monopole();
    double T1 = entry->get_Theta_dipole();
    double T2 = entry->get_Theta_quadrupole();
    double T3 = entry->get_Theta_octopole();
    double P0 = entry->get_Theta_P_monopole();
    double P2 = entry->get_Theta_P_quadrupole();
    double highell = entry->get_Theta_highell(4);

    // Heating rates
    rval.push_back(entry->Sac());
    rval.push_back(entry->get_new_source_term());

    // Partial terms
    rval.push_back(vb*vb);
    rval.push_back(fabs(vb*T1));
    rval.push_back(3.0*pow(T1 - vb/3.0, 2.0));
    rval.push_back(vb*(T1 - vb/3.0));
    rval.push_back(T0*T0);
    rval.push_back(T1*T1);
    rval.push_back(T2*T2);
    rval.push_back(T3*T3);
    rval.push_back(highell);
    rval.push_back(3.0*pow(T1 - vb/3.0, 2.0) + 6.0*T2*T2 + highell);
    rval.push_back(T2*(P0 + P2));

    // Windows
    rval.push_back(entry->get_mu_window());
    rval.push_back(entry->get_y_window());
    rval.push_back(entry->get_T_window());

    double norm = fabs(cosm_ptr->dtau_C_dz(z))*(1.0+z)/P_zeta.A_zeta;
    for (auto &val : rval)
        val *= norm;

    return rval;
}

void Aniso_integrated_controller::fill()
{
    Anisotropies* Aniso_solvers = new Anisotropies[omp_get_max_threads()];
    for (int i=0; i<omp_get_max_threads(); i++)
        Aniso_solvers[i].init(params, cosm_ptr);

    int k_counter = 0;

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(none), schedule(guided) shared(cout, Aniso_solvers, k_counter)
#endif
        for (size_t i=0; i<IDk.kvals.size(); i++)
        {
            Anisotropies* Aniso = &Aniso_solvers[omp_get_thread_num()];
            Aniso->set_k(IDk.kvals[i]*const_Mpc);

            vector<Aniso_solution_data> solution_data;
            Aniso->solve_anisotropy(zvec, &solution_data);
            add_run(solution_data, i);
            solution_data.clear();
#ifdef OPENMP_ACTIVATED
#pragma omp critical
#endif
	    {
	    	k_counter++;
            cout << k_counter << "/" << IDk.kvals.size()+1 << endl;
	    }
	}

    delete[] Aniso_solvers;
}

void Aniso_integrated_controller::set_power_spectrum(double ns_in, double nrun_in, double k0_in, double A_zeta_in)
{
    P_zeta.set_power_spectrum(ns_in, nrun_in, k0_in, A_zeta_in);
}

void Aniso_integrated_controller::set_power_spectrum(Parameters_from_initfile *params)
{
    P_zeta.set_power_spectrum(params);
}

void Aniso_integrated_controller::add_run(vector<Aniso_solution_data> entry, int index)
{
    vector<double> tmp;
    for (size_t i=0; i<entry.size(); i++)
    {
        tmp = get_integrated_quantities(&(entry[i]));
        raw_vals[index].push_back(tmp);
        tmp.clear();
    }
    return;
}

void Aniso_integrated_controller::perform_k_integration()
{
    static bool integrated_k = false;
    if (integrated_k || raw_vals.empty()) return;
    integrated_k = true;

    for (v_ind=0; v_ind<raw_vals[0][0].size(); v_ind++)
    {
        for (z_ind=0; z_ind<zvec.size(); z_ind++)
        {
            double temp_val;
            k_ind=0;
            // Integarate using a lambda function, which passes in this object as optional void *pars
            Integrate_using_Chebyshev(IDk.lgkmin, IDk.lgkmax, -IDk.pmax, 1.0, 1.0,
                                      [](double k_search, void *pars) -> double
                                      {
                                          Aniso_integrated_controller *d = (Aniso_integrated_controller *)pars;
                                          double k = d->IDk.kvals[d->k_ind];
                                          double rval = d->raw_vals[d->k_ind][d->z_ind][d->v_ind];
                                          rval *= d->P_zeta.integration_measure(k);
                                          d->k_ind++;
                                          return rval;
                                      },
                                      this,
                                      &IDk.neval, &temp_val);
            k_integrated_vals[z_ind].push_back(temp_val);
        }
    }


    return;
}

void Aniso_integrated_controller::perform_z_integration()
{
    static bool integrated_z = false;
    if (integrated_z || raw_vals.empty()) return;
    integrated_z = true;

    for (v_ind=0; v_ind<raw_vals[0][0].size(); v_ind++)
    {
        for (k_ind=0; k_ind<raw_vals.size(); k_ind++)
        {
            double temp_val;
            int throw_away;
            /*
            // Integarate using a lambda function, which passes in this object as optional void *pars
            Integrate_using_Chebyshev(log(zvec[zvec.size()-1]), log(zvec[0]), -8, 1.0, 1.0,
                                      [](double z_search, void *pars) -> double
                                      {
                                          Aniso_integrated_controller *d = (Aniso_integrated_controller *)pars;
                                          unsigned long index = 0;
                                          locate_JC(&d->zvec[0], d->zvec.size(), exp(z_search), &index);
                                          double rval = d->raw_vals[d->k_ind][index][d->v_ind];
                                          rval *= d->zvec[index];
                                          return rval;
                                      },
                                      this,
                                      &throw_away, &temp_val);
            */

            temp_val = Integrate_using_Patterson_adaptive(log(zvec[zvec.size()-1]), log(zvec[0]), 1.0e-4, 1.0e-20,
                                                        [](double z_search, void *pars) -> double
                                                        {
                                                            Aniso_integrated_controller *d = (Aniso_integrated_controller *)pars;
                                                            unsigned long index = 0;
                                                            locate_JC(&d->zvec[0], d->zvec.size(), exp(z_search), &index);
                                                            double rval = d->raw_vals[d->k_ind][index][d->v_ind];
                                                            rval *= d->zvec[index];
                                                            return rval;
                                                        },
                                                      this);

            z_integrated_vals[k_ind].push_back(temp_val);
        }
    }

    return;
}

// Output function that returns data integrated over kmodes
string Aniso_integrated_controller::output_header()
{
    // norm string:
    // \\frac{\\dot{\\tau}}{HA_\\zeta}\\times
    string rval;
    rval += "# z";
    rval += " a";
    rval += " S_ac";
    rval += " S_new";
    rval += " beta2";
    rval += " beta_theta_1";
    rval += " 3(theta_1-beta/3)2";
    rval += " beta(theta_1-beta/3)";
    rval += " theta2_0";
    rval += " theta2_1";
    rval += " theta2_2";
    rval += " theta2_3";
    rval += " sum_theta2_l";
    rval += " 3(theta_1-beta/3)2_sum_2l+1_theta2_l";
    rval += " theta2_thetaP_0+thetaP_2";
    rval += " W_y";
    rval += " W_mu";
    rval += " W_T";
    return rval;
}

void Aniso_integrated_controller::full_grid_output(string name)
{
    // [TODO] [TKITE] implement this better!
    vector<string> headers;
    headers.push_back("\\\\mathcal{S}_{ac\\\\rm}");
    headers.push_back("\\\\mathcal{S}_{new\\\\rm}");
    headers.push_back("\\\\beta^2");
    headers.push_back("\\\\beta\\\\Theta_1");
    headers.push_back("3(\\\\Theta_1-\\beta/3)^2");
    headers.push_back("\\\\beta(\\\\Theta_1-\\beta/3)");
    headers.push_back("\\\\Theta^2_0");
    headers.push_back("\\\\Theta^2_1");
    headers.push_back("\\\\Theta^2_2");
    headers.push_back("\\\\Theta^2_3");
    headers.push_back("\\\\sum_{\\\\ell>4}(2\\\\ell+1)\\\\Theta^2_\\\\ell");
    headers.push_back("3(\\\\Theta_1-\\beta/3)^2\\\\sum_{\\\\ell>1}(2\\\\ell+1)\\\\Theta^2_\\\\ell");
    headers.push_back("\\\\Theta_2(\\\\Theta^{P\\rm}_0+\\\\Theta^{P\\rm}_2)");

    auto get_sub_matrix = [](vector<vector<vector<double>>> matrix, int index)
    {
        vector<vector<double>> rval;
        for (size_t i=0; i<matrix.size(); i++)
        {
            vector<double> tmp;
            for (size_t j=0; j<matrix[i].size(); j++)
            {
                tmp.push_back(matrix[i][j][index]);
            }
            rval.push_back(tmp);
        }
        return rval;
    };

    auto sort_matrix = [](vector<vector<double>> matrix, vector<int> order)
    {
        vector<vector<double>> rval;
        for (size_t i=0; i<order.size(); i++)
            rval.push_back(matrix[order[i]]);
        return rval;
    };


    vector<int> order(IDk.kvals.size());
    for (int i=0; i<(int)order.size(); i++)
        order[i] = i;
    sort(order.begin(), order.end(), [this](int x, int y){ return IDk.kvals[x] < IDk.kvals[y]; } );

    vector<double> kvec;
    for (size_t i=0; i<order.size(); i++)
        kvec.push_back(IDk.kvals[order[i]]*const_Mpc);

    for (int v=0; v<(int)raw_vals[0][0].size(); v++)
    {
        vector<vector<double>> tmp_data = get_sub_matrix(raw_vals, v);
        tmp_data = sort_matrix(tmp_data, order);
        output_grid(tmp_data, zvec, kvec, params->path + name + params->addname + to_string(v) + ".dat");
    }

    // Output associated json
    ofstream ofile;
    string fname = params->path + name + params->addname + ".json";

    ofile.open(fname.c_str());
    if(!ofile) throw_error("Aniso_integrated_controller::full_grid_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    ofile << "{";
    ofile << "\n\"kv_min\": " << exp(IDk.lgkmin);
    ofile << ",\n\"kv_max\": " << exp(IDk.lgkmax);
    ofile << ",\n\"kv_min_Mpc\": " << exp(IDk.lgkmin)*const_Mpc;
    ofile << ",\n\"kv_max_Mpc\": " << exp(IDk.lgkmax)*const_Mpc;
    ofile << ",\n\"kpts\": " << IDk.kvals.size();
    ofile << ",\n\"z_start\": " << zvec[0];
    ofile << ",\n\"z_end\": " << zvec[zvec.size()-1];
    ofile << ",\n\"zpts\": " << zvec.size();
    ofile << ",\n\"vpts\": " << raw_vals[0][0].size();
    ofile << ",\n\"eta_start\": " << cosm_ptr->eta(zvec[0])/const_Mpc;
    ofile << ",\n\"eta_end\": " << cosm_ptr->eta(zvec[zvec.size()-1])/const_Mpc;
    ofile << ",\n\"eta_eq\": " << cosm_ptr->eta(cosm_ptr->get_z_eq())/const_Mpc;
    ofile << ",\n\"z_eq\": " << cosm_ptr->get_z_eq();
    ofile << ",\n\"a_lambda\": " << pow(cosm_ptr->Get_O_m()/cosm_ptr->Get_O_L(), 1.0/3.0);
    ofile << ",\n\"eta_star\": " << cosm_ptr->get_eta_star()/const_Mpc;
    ofile << ",\n\"eta_0\": " << cosm_ptr->eta(0.0)/const_Mpc;
    ofile << ",\n\"Om_m\": " << cosm_ptr->Get_O_m();
    ofile << ",\n\"Om_rel\": " << cosm_ptr->Get_O_rel();
    ofile << ",\n\"Om_gam\": " << cosm_ptr->Get_O_g();
    ofile << ",\n\"Om_L\": " << cosm_ptr->Get_O_L();
    ofile << ",\n\"H0_Mpc\": " << cosm_ptr->Get_H0()*const_Mpc/const_cl;
    ofile << ",\n\"H0\": " << cosm_ptr->Get_H0()*const_Mpc/1.0e+5;
    ofile << ",\n\"headers\": [";
    for (size_t i=0; i<headers.size(); i++)
    {
        if (i != 0)
            ofile << ", ";
        ofile << "\"" << headers[i] << "\"";
    }
    ofile << "]";
    ofile << ",\n\"xcol\": \"z\"";
    ofile << ",\n\"ycol\": \"k\\\\,[{\\\\rm\\\\,Mpc}^{-1}]\"";
    ofile << "\n}";

    ofile.close();
    return;
}

void Aniso_integrated_controller::k_integrated_outputs(string name)
{
    ofstream ofile;
    string fname = params->path + name + params->addname + ".dat";

    ofile.open(fname.c_str());
    if(!ofile) throw_error("Aniso_integrated_controller::k_integrated_outputs", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    perform_k_integration();

    ofile << output_header() << endl;
    for (z_ind=0; z_ind<zvec.size(); z_ind++)
    {
        double zz = zvec[z_ind];
        ofile << zz << " "
        << 1.0/(1.0+zz) << " ";
        for (v_ind=0; v_ind<raw_vals[0][0].size(); v_ind++)
            ofile << k_integrated_vals[z_ind][v_ind] << " ";
        ofile << endl;
    }

    ofile.close();
    return;
}

void Aniso_integrated_controller::z_integrated_outputs(string name)
{
    ofstream ofile;
    string fname = params->path + name + params->addname + ".dat";

    ofile.open(fname.c_str());
    if(!ofile) throw_error("Aniso_integrated_controller::output_z_integrated_vals", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    perform_z_integration();

    ofile << "# k\\,[{Mpc\\rm}^{-1}] {k-space-window-function\\rm} bla bla" << endl;
    for (size_t i=0; i<IDk.kvals.size(); i++)
    {
        double kk = IDk.kvals[i];
        ofile << kk*const_Mpc << " ";
        for (v_ind=0; v_ind<raw_vals[0][0].size(); v_ind++)
            ofile << z_integrated_vals[i][v_ind] << " ";
        ofile << endl;
    }

    ofile.close();
    return;
}

void Aniso_integrated_controller::create_output_json(string name)
{
    dict_creator dict_output{};
    dict_output.add_entry("kv_min", exp(IDk.lgkmin));
    dict_output.add_entry("kv_max", exp(IDk.lgkmax));
    dict_output.add_entry("kv_min_Mpc", exp(IDk.lgkmin)*const_Mpc);
    dict_output.add_entry("kv_max_Mpc", exp(IDk.lgkmax)*const_Mpc);
    dict_output.add_entry("kpts", IDk.kvals.size());
    dict_output.add_entry("z_start", zvec[0]);
    dict_output.add_entry("z_end", zvec[zvec.size()-1]);
    dict_output.add_entry("zpts", zvec.size());
    dict_output.add_entry("vpts", raw_vals[0][0].size());
    dict_output.add_entry("eta_start", cosm_ptr->eta(zvec[0])/const_Mpc);
    dict_output.add_entry("eta_end", cosm_ptr->eta(zvec[zvec.size()-1])/const_Mpc);
    dict_output.add_entry("eta_eq", cosm_ptr->eta(cosm_ptr->get_z_eq())/const_Mpc);
    dict_output.add_entry("z_eq", cosm_ptr->get_z_eq());
    dict_output.add_entry("a_lambda", pow(cosm_ptr->Get_O_m()/cosm_ptr->Get_O_L(), 1.0/3.0));
    dict_output.add_entry("eta_star", cosm_ptr->get_eta_star()/const_Mpc);
    dict_output.add_entry("eta_0", cosm_ptr->eta(0.0)/const_Mpc);
    dict_output.add_entry("Om_m", cosm_ptr->Get_O_m());
    dict_output.add_entry("Om_rel", cosm_ptr->Get_O_rel());
    dict_output.add_entry("Om_gam", cosm_ptr->Get_O_g());
    dict_output.add_entry("Om_L", cosm_ptr->Get_O_L());
    dict_output.add_entry("H0_Mpc", cosm_ptr->Get_H0()*const_Mpc/const_cl);
    dict_output.add_entry("H0", cosm_ptr->Get_H0()*const_Mpc/1.0e+5);

    dict_creator labels{};
    labels.add_entry(R"DEL(z)DEL", R"DEL(z)DEL");
    labels.add_entry(R"DEL(a)DEL", R"DEL(a)DEL");
    labels.add_entry(R"DEL(S_ac)DEL", R"DEL(\mathcal{S}_{ac\rm})DEL");
    labels.add_entry(R"DEL(S_new)DEL", R"DEL(\mathcal{S}_{new\rm})DEL");
    labels.add_entry(R"DEL(S_new)DEL", R"DEL(\mathcal{S}_{new\rm})DEL");
    labels.add_entry(R"DEL(beta2)DEL", R"DEL(\beta^2)DEL");
    labels.add_entry(R"DEL(beta_theta_1)DEL", R"DEL(\beta\Theta_1)DEL");
    labels.add_entry(R"DEL(3(theta_1-beta/3)2)DEL", R"DEL(3(\Theta_1-\beta/3)^2)DEL");
    labels.add_entry(R"DEL(beta(theta_1-beta/3))DEL", R"DEL(\beta(\Theta_1-\beta/3))DEL");
    labels.add_entry(R"DEL(theta2_0)DEL", R"DEL(\Theta^2_0)DEL");
    labels.add_entry(R"DEL(theta2_1)DEL", R"DEL(\Theta^2_1)DEL");
    labels.add_entry(R"DEL(theta2_)DEL", R"DEL(\Theta^2_2)DEL");
    labels.add_entry(R"DEL(theta2_3)DEL", R"DEL(\Theta^2_3)DEL");
    labels.add_entry(R"DEL(sum_theta2_l)DEL", R"DEL(\sum_{\ell>4}(2\ell+1)\Theta^2_\ell)DEL");
    labels.add_entry(R"DEL(sum_theta2_l)DEL", R"DEL(\sum_{\ell>4}(2\ell+1)\Theta^2_\ell)DEL");
    labels.add_entry(R"DEL(3(theta_1-beta/3)2_sum_2l+1_theta2_l)DEL", R"DEL(3(\Theta_1-\beta/3)^2\sum_{\ell>1}(2\ell+1)\Theta^2_\ell)DEL");
    labels.add_entry(R"DEL(theta2_thetaP_0+thetaP_2)DEL", R"DEL(\Theta_2(\Theta^{P\rm}_0+\Theta^{P\rm}_2))DEL");
    labels.add_entry(R"DEL(W_y)DEL", R"DEL(W_{y})DEL");
    labels.add_entry(R"DEL(W_mu)DEL", R"DEL(W_{\mu})DEL");
    labels.add_entry(R"DEL(W_T)DEL", R"DEL(W_{T})DEL");

    dict_output.add_entry("labels", labels);
    dict_output.write_file(params->path + name + params->addname);

    return;
}
