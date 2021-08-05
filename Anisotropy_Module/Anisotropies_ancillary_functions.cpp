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

#include "Anisotropies.h"
#include "Cosmos.h"
#include "evalode_perturbed_Rec.h"
#include "Definitions.h"
#include "physical_consts.h"
#include "routines.h"
#include "Integration_routines.h"
#include "ODE_solver.h"
#include <gsl/gsl_sort_double.h>
#include "Anisotropies_ancillary_functions.h"

using namespace std;
using namespace ODE_solver;
/*
bool num_jac=1;
bool include_Pol=1;

int pert_mode=0;  // 0: adiabatic
                  // 1: baryon isocurvature
                  // 2: CDM isocurvature
                  // 3: Neutrino isocurvature density mode
                  // 4: Neutrino isocurvature velocity mode
                  // 5: compensated isocurvature mode
                  // 6: compensated adiabatic and neutrino-isocurvature mode*/

extern bool include_Pol;
extern Anisotropies *Anisotropies_ptr;

extern ODE_solver_Solution *Sz_glob; // [ARAVE] check if thread safe...
extern int nk_glob, index_rho_gamma, index_v_b, n_gamma_glob, index_pol;
unsigned long start_index=0;

double kD_partial_int;
double rs_partial_int;
double dkD_partial_int;

double z_partial_int;
double R_partial_int;
double cs_partial_int;
double taudot_partial_int;

int source_mem_index;

//==================================================================================================
// Energy branching ratios as defined in Arxiv:1603.02496
double SD_branching_ratio_y(double z)
{
    //if (z < 1000) return 0;
    if (z > 5.0e+4) return 0;
    if (z < 1.1e+3) return 0;

    //return 1/(1 + pow((1+z)/(6.0e4),2.58));
    return 1.0;
}

double SD_branching_ratio_mu(double z)
{
    if (z < 5.0e4) return 0;

    double Jbb = exp(-pow(z/2.0e6,2.5));
    //return Jbb*(1-exp(-pow((1+z)/(5.8e4),1.88)));
    return Jbb;
}

double SD_branching_ratio_T(double z)
{
    return 1 - SD_branching_ratio_y(z) - SD_branching_ratio_mu(z);
}

//==================================================================================================
double eta_loc(double z)
{
    return Anisotropies_ptr->eta_spl(z);
//    return Anisotropies_ptr->cosm_ptr->eta(z);
}

double kD_loc(double z)
{
    return Anisotropies_ptr->kD_spl(z);
//    return Anisotropies_ptr->cosm_ptr->k_D(z);
}

//==================================================================================================
// effective heating rate dQ/dtau (per 4 rho_gamma)
//==================================================================================================
double heat_approx(double z, double nS, Cosmos *cosm_ptr)
{
    double A_zeta=1.0;
    //double k0=0.002/const_Mpc;
    double k0=0.05/const_Mpc;
    //double kD=kD_loc(z);
    double kD=cosm_ptr->k_D(z);
    double dkD=cosm_ptr->dkm2_D_dz(z);
    double Gamma=Gamma_JC((1.0+nS)*0.5);

    double fac=1.0/cosm_ptr->dtau_C_dz(z)/sqrt(1.0+cosm_ptr->R_bg(z));
    double alpha=1.0/pow(1.0+4.0/15.0*cosm_ptr->R_Nu(z), 2);

    return A_zeta*alpha*pow(2.0,-(nS+3.0)/2.0)*pow(kD/k0, nS-1.0)*kD*kD*fabs(fac*dkD)*Gamma;
}

double Snew_approx(double z, double nS, Cosmos *cosm_ptr)
{
    double k0=0.05/const_Mpc;
    double kD=cosm_ptr->k_D(z);
    double rs=cosm_ptr->r_s(z);
    double R_bg = cosm_ptr->R_bg(z);
    double Gamma=Gamma_JC((1.0+nS)*0.5);
    double alpha=1.0/pow(1.0+4.0/15.0*cosm_ptr->R_Nu(z), 2);

    // First order
    //return alpha/45.0*rs*pow(2.0,(7.0-nS)*0.5)*pow(k0, 1.0-nS)*pow(kD,1.0+nS)*Gamma/(1+R_bg);
    // Second order
    //return -alpha/135.0/(1+R_bg)*rs*pow(2.0,(5.0-nS)*0.5)*pow(k0, 1.0-nS)*pow(kD,1.0+nS)*Gamma*(-6.0 + (1+nS)*kD*kD*rs*rs);
    // Third order
    //return alpha/675.0/(1+R_bg)*rs*pow(2.0,(1.0-nS)*0.5)*pow(k0, 1.0-nS)*pow(kD,1.0+nS)*Gamma*(120.0 + (1+nS)*kD*kD*rs*rs*(-20.0 + kD*kD*(3+nS)*rs*rs));
    // Test func
    //return kD*kD*rs*rs;
    // Approximate Fit
    double rval = cosm_ptr->dtau_C_dz(z)*alpha/45.0*rs*pow(2.0,(7.0-nS)*0.5)*pow(k0, 1.0-nS)*pow(kD,1.0+nS)*Gamma/(1+R_bg);
    if (kD*rs < 1) return rval;
    else return rval*pow(10,0.024)*pow(kD*rs,-2.0*0.984697);
}

//==================================================================================================
// effective source function for E
//==================================================================================================
double source_E_approx(double z, double nS, double kcut, Cosmos *cosm_ptr)
{
    double A_zeta=1.0;
    double k0=0.002/const_Mpc;
    double kD=kD_loc(z);
    double Gamma=Gamma_JC(2.0*pow(kcut/kD, 2), (nS-1.0)*0.5);

    double R=cosm_ptr->R_bg(z);
    double fac=3.0/5.0*cosm_ptr->ThetaCMB(z)*(1.0+5.0/3.0*R)/(1.0+R);
    double alpha=1.0/pow(1.0+4.0/15.0*cosm_ptr->R_Nu(z), 2);

    return fac*A_zeta*alpha*pow(2.0,-(nS+1.0)/2.0)*pow(kD/k0, nS-1.0)*Gamma;
}

//==================================================================================================
// effective source function for H
//==================================================================================================
double source_H_approx(double z, double nS, double kcut, Cosmos *cosm_ptr)
{
    double A_zeta=1.0;
    double k0=0.002/const_Mpc;
    double kD=kD_loc(z);
    double Gamma=Gamma_JC(2.0*pow(kcut/kD, 2), (nS-1.0)*0.5);

    double R=cosm_ptr->R_bg(z);
    double fac=cosm_ptr->ThetaCMB(z)*(1.0+0.5*R)/(1.0+R);
    double alpha=1.0/pow(1.0+4.0/15.0*cosm_ptr->R_Nu(z), 2);

    return fac*A_zeta*alpha*pow(2.0,-(nS+1.0)/2.0)*pow(kD/k0, nS-1.0)*Gamma;
}

//==================================================================================================
// effective source function for H
//==================================================================================================
double y_av_approx_sub(double z, double nS, Cosmos *cosm_ptr)
{
    double A_zeta=1.0;
    double k0=0.002/const_Mpc;
    double kD=kD_loc(z);
    double kh=1.0/eta_loc(z);
    double Gamma=Gamma_JC(2.0*pow(kh/kD, 2), (nS-1.0)*0.5);

    double R=cosm_ptr->R_bg(z);
    double fac=(1.0+0.5*R)/(1.0+R);
    double alpha=1.0/pow(1.0+4.0/15.0*cosm_ptr->R_Nu(z), 2);

    return fac*A_zeta*alpha*pow(2.0,-(nS+1.0)/2.0)*pow(kD/k0, nS-1.0)*Gamma;
}

double y_av_approx_sup(double z, double nS, double kcut, Cosmos *cosm_ptr)
{
    double A_zeta=1.0;
    double k0=0.002/const_Mpc;
    double kh=1.0/eta_loc(z);
    double Gamma=(1.0-pow(kh/kcut, nS-1.0))/(1.0-nS);

    double fac=1.0/9.0;
    double alpha=1.0/pow(1.0+4.0/15.0*cosm_ptr->R_Nu(z), 2);

    return fac*A_zeta*alpha*pow(kcut/k0, nS-1.0)*Gamma;
}

//==================================================================================================
// power spectrum
//==================================================================================================
double P_zeta(double k, double nS, double n_run)
{
    double A_zeta=1.0;
    //double k0=0.002/const_Mpc;
    double k0=0.05/const_Mpc;

    //if(k<=1.0/const_Mpc) return 2.0*PI2*1.0e-20*pow(k/k0, nS-1.0+n_run*0.5*log(k/k0))/k/k/k;

    return 2.0*PI2*A_zeta*pow(k/k0, nS-1.0+n_run*0.5*log(k/k0))/k/k/k;
}

double P_zeta(double k){ return Anisotropies_ptr->P_zeta.eval(k); } // [ARAVE] useless wrapper


//==================================================================================================
double interpolate_power_betac2(double logkv, void *pars)
{
    double kv=exp(logkv);
    Integral_data_k *d=(Integral_data_k *)pars;
    locate_JC(&d->kvals[0], nk_glob, kv, &start_index);

    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);

    return pow(Sz_glob[start_index].y[index_v_b], 2)*fac;
}

//==================================================================================================
double interpolate_power_betacTheta_1(double logkv, void *pars)
{
    double kv=exp(logkv);
    Integral_data_k *d=(Integral_data_k *)pars;
    locate_JC(&d->kvals[0], nk_glob, kv, &start_index);

    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);

    return fabs(Sz_glob[start_index].y[index_v_b]*Sz_glob[start_index].y[index_rho_gamma+1])*fac;
}

//==================================================================================================
double interpolate_power_betac3Theta_1(double logkv, void *pars)
{
    double kv=exp(logkv);
    Integral_data_k *d=(Integral_data_k *)pars;
    locate_JC(&d->kvals[0], nk_glob, kv, &start_index);

    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);

    return pow(3.0*Sz_glob[start_index].y[index_rho_gamma+1]
               -Sz_glob[start_index].y[index_v_b], 2)*fac;
}

//==================================================================================================
double interpolate_power_betacTheta_g_1(double logkv, void *pars)
{
    double kv=exp(logkv);
    Integral_data_k *d=(Integral_data_k *)pars;
    locate_JC(&d->kvals[0], nk_glob, kv, &start_index);

    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);

    return Sz_glob[start_index].y[index_v_b]*(Sz_glob[start_index].y[index_rho_gamma+1]
                                             -Sz_glob[start_index].y[index_v_b]/3.0)*fac;
}

//==================================================================================================
double interpolate_power_Theta2_0(double logkv, void *pars)
{
    double kv=exp(logkv);
    Integral_data_k *d=(Integral_data_k *)pars;
    locate_JC(&d->kvals[0], nk_glob, kv, &start_index);

    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);

    return pow(Sz_glob[start_index].y[index_rho_gamma], 2)*fac;
}

//==================================================================================================
double interpolate_power_Theta2_1(double logkv, void *pars)
{
    double kv=exp(logkv);
    Integral_data_k *d=(Integral_data_k *)pars;
    locate_JC(&d->kvals[0], nk_glob, kv, &start_index);

    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);

    return pow(Sz_glob[start_index].y[index_rho_gamma+1], 2)*fac;
}

//==================================================================================================
double interpolate_power_Theta2_2(double logkv, void *pars)
{
    double kv=exp(logkv);
    Integral_data_k *d=(Integral_data_k *)pars;
    locate_JC(&d->kvals[0], nk_glob, kv, &start_index);

    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);

    return pow(Sz_glob[start_index].y[index_rho_gamma+2], 2)*fac;
}

//==================================================================================================
double interpolate_power_Theta2_3(double logkv, void *pars)
{
    double kv=exp(logkv);
    Integral_data_k *d=(Integral_data_k *)pars;
    locate_JC(&d->kvals[0], nk_glob, kv, &start_index);

    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);

    return pow(Sz_glob[start_index].y[index_rho_gamma+3], 2)*fac;
}

//==================================================================================================
double interpolate_power_Theta2_high(double logkv, void *pars)
{
    double kv=exp(logkv);
    Integral_data_k *d=(Integral_data_k *)pars;
    locate_JC(&d->kvals[0], nk_glob, kv, &start_index);

    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);

    double dum=0.0;
    for(int l=index_rho_gamma+3; l<index_rho_gamma+n_gamma_glob; l++)
        dum+=(2.0*(l-index_rho_gamma)+1.0)*pow(Sz_glob[start_index].y[l], 2);

    return dum*fac;
}

//==================================================================================================
double interpolate_power_Sac(double logkv, void *pars)
{
    double kv=exp(logkv);
    Integral_data_k *d=(Integral_data_k *)pars;
    locate_JC(&d->kvals[0], nk_glob, kv, &start_index);

    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);

    double dum=3.0*pow(Sz_glob[start_index].y[index_rho_gamma+1]
                      -Sz_glob[start_index].y[index_v_b]/3.0, 2);

    dum+=4.5*pow(Sz_glob[start_index].y[index_rho_gamma+2], 2);

    for(int l=index_rho_gamma+3; l<index_rho_gamma+n_gamma_glob; l++)
        dum+=(2.0*(l-index_rho_gamma)+1.0)*pow(Sz_glob[start_index].y[l], 2);

    return dum*fac;
}

//==================================================================================================
double interpolate_power_yg1(double logkv, void *pars)
{
    double kv=exp(logkv);
    Integral_data_k *d=(Integral_data_k *)pars;
    locate_JC(&d->kvals[0], nk_glob, kv, &start_index);

    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);

    double dum=3.0*pow(Sz_glob[start_index].y[index_rho_gamma+1]
                       -Sz_glob[start_index].y[index_v_b]/3.0, 2);

    for(int l=index_rho_gamma+2; l<index_rho_gamma+n_gamma_glob; l++)
        dum+=(2.0*(l-index_rho_gamma)+1.0)*pow(Sz_glob[start_index].y[l], 2);

    return dum*fac;
}

//==================================================================================================
double interpolate_power_polarization(double logkv, void *pars)
{
    //if(!include_Pol) return 1.0e-300;

    double kv=exp(logkv);
    Integral_data_k *d=(Integral_data_k *)pars;
    locate_JC(&d->kvals[0], nk_glob, kv, &start_index);

    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);

    return Sz_glob[start_index].y[index_rho_gamma+2]
         *(Sz_glob[start_index].y[index_pol]+Sz_glob[start_index].y[index_pol+2])*fac;
}

//==================================================================================================
// approximation for partial heating rate taking the integral explicitly
//==================================================================================================
double int_partial_heating_rate(double logkv, void *pars)
{
    double rs=rs_partial_int;
    double kD=kD_partial_int;
    double kv=exp(logkv);
    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3)*dkD_partial_int;

    return 2.0*pow(sin(kv*rs)*kv*exp(-kv*kv/kD/kD), 2)*fac;
//    return pow(kv*exp(-kv*kv/kD/kD), 2)*fac;
}

double compute_partial_heating_rate(double z, double lgkmin, double lgkmax)
{
    rs_partial_int=Anisotropies_ptr->cosm_ptr->r_s(z);
    kD_partial_int=kD_loc(z);
    dkD_partial_int=Anisotropies_ptr->cosm_ptr->dkm2_D_dz(z);

    int neval=0;
    double r=0.0;
    double alpha_nu=1.0/pow(1.0+4.0/15.0*Anisotropies_ptr->cosm_ptr->R_Nu(1.0e+16), 2);

    Integrate_using_Chebyshev(lgkmin, lgkmax, 16, 1.0e-5, 1.0e-80,
                              int_partial_heating_rate, &neval, &r);

    return alpha_nu*r;
}

//==================================================================================================
double int_heating_rate_higher_order(double logkv, void *pars)
{
    double rs=rs_partial_int;
    double kD=kD_partial_int;
    double kv=exp(logkv);
    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3)*dkD_partial_int/sqrt(1.0+R_partial_int);

    double xi=R_partial_int*R_partial_int/(1.0+R_partial_int);
    double beta=kv*const_cl*cs_partial_int*R_partial_int/taudot_partial_int;

    fac*=(xi/(1.0+beta*beta)+8.0/9.0)/(xi+8.0/9.0);
//    fac*=(xi/(1.0+beta*beta)+16.0/15.0)/(xi+16.0/15.0);

    if(z_partial_int>=2e+4) return pow(kv*exp(-kv*kv/kD/kD), 2)*fac;
    else return 2.0*pow(sin(kv*rs)*kv*exp(-kv*kv/kD/kD), 2)*fac;
}

double compute_heating_rate_higher_order(double z, double kmin_inv_Mpc)
{
    z_partial_int=z;
    rs_partial_int=Anisotropies_ptr->cosm_ptr->r_s(z);
    kD_partial_int=kD_loc(z);
    dkD_partial_int=Anisotropies_ptr->cosm_ptr->dkm2_D_dz(z);
    R_partial_int=Anisotropies_ptr->cosm_ptr->R_bg(z);
    taudot_partial_int=Anisotropies_ptr->cosm_ptr->dtau_deta(z);
    cs_partial_int=Anisotropies_ptr->cosm_ptr->c_s(z);

    int neval=0;
    double r, r1=0.0;
    double alpha_nu=1.0/pow(1.0+4.0/15.0*Anisotropies_ptr->cosm_ptr->R_Nu(1.0e+16), 2);

    Integrate_using_Chebyshev(log(max(1.0e-6, kmin_inv_Mpc)/const_Mpc),
                              log(max(1.0e-4, kmin_inv_Mpc)/const_Mpc),
                              16, 1.0e-5, 1.0e-60,
                              int_heating_rate_higher_order, &neval, &r);
    r1+=r;

    Integrate_using_Chebyshev(log(max(1.0e-4, kmin_inv_Mpc)/const_Mpc),
                              log(max(1.0e+0, kmin_inv_Mpc)/const_Mpc),
                              16, 1.0e-5, 1.0e-60,
                              int_heating_rate_higher_order, &neval, &r);
    r1+=r;

    Integrate_using_Chebyshev(log(max(1.0e+0, kmin_inv_Mpc)/const_Mpc),
                              log(max(1.0e+2, kmin_inv_Mpc)/const_Mpc),
                              16, 1.0e-5, 1.0e-60,
                              int_heating_rate_higher_order, &neval, &r);
    r1+=r;

    Integrate_using_Chebyshev(log(max(1.0e+2, kmin_inv_Mpc)/const_Mpc),
                              log(max(1.0e+4, kmin_inv_Mpc)/const_Mpc),
                              16, 1.0e-5, 1.0e-60,
                              int_heating_rate_higher_order, &neval, &r);
    r1+=r;

    Integrate_using_Chebyshev(log(max(1.0e+4, kmin_inv_Mpc)/const_Mpc),
                              log(max(1.0e+5, kmin_inv_Mpc)/const_Mpc),
                              16, 1.0e-5, 1.0e-60,
                              int_heating_rate_higher_order, &neval, &r);
    r1+=r;

    Integrate_using_Chebyshev(log(max(1.0e+5, kmin_inv_Mpc)/const_Mpc),
                              log(max(1.0e+6, kmin_inv_Mpc)/const_Mpc),
                              16, 1.0e-5, 1.0e-60,
                              int_heating_rate_higher_order, &neval, &r);
    r1+=r;

    return alpha_nu*r1;
}

//==================================================================================================
// (rho_g)^-1 dQ/dz
//==================================================================================================
double dcompute_integrated_rate_dz(double logz)
{
    double z=exp(logz);
    return z*compute_heating_rate_higher_order(z)*exp(-pow(z/1.98e+6, 2.5));
}

//==================================================================================================
double compute_integrated_rate(double ze, double zs, double nS, double nrun, double Ax)
{
    Anisotropies_ptr->P_zeta.nS = nS;
    Anisotropies_ptr->P_zeta.n_run = nrun;

    double f=4.0*Ax;
    return f*Integrate_using_Patterson_adaptive(log(ze), log(zs), 1.0e-4, 1.0e-20,
                                                dcompute_integrated_rate_dz);
}

//==================================================================================================
double dcompute_integrated_rate_dz_full(double logz)
{
    double z=exp(logz);
    return z*compute_heating_rate_higher_order(z);
}

//==================================================================================================
double compute_integrated_rate_full(double ze, double zs, double nS, double nrun, double Ax)
{
    Anisotropies_ptr->P_zeta.nS = nS;
    Anisotropies_ptr->P_zeta.n_run = nrun;

    double f=4.0*Ax;
    return f*Integrate_using_Patterson_adaptive(log(ze), log(zs), 1.0e-4, 1.0e-20,
                                                dcompute_integrated_rate_dz_full);
}

//==================================================================================================
double func_for_brent(double *n_run, void *p)
{
    double *d=(double *)p;

    return compute_integrated_rate(d[0], d[1], d[2], *n_run, d[3])-5.6e-10*log(d[1]/d[0]);
//    return compute_integrated_rate(d[0], d[1], d[2], *n_run, d[3])-1.936e-9;
}

void compute_integrated_balanced_rate(string path, string end,
                                      double ze, double zs,
                                      double nS_l, double nS_u, double Ax)
{
    double dd[4], r;

    dd[0]=ze;
    dd[1]=zs;
    dd[3]=Ax;

    string name=path+".balanced"+end;
    ofstream f(name.c_str());
    f.precision(16);

    int npts=50;
    vector<double> nSarr(npts);
    vector<double> nrunarr(npts);

    init_xarr(nS_l, nS_u, &nSarr[0], npts, 0, 1);
    init_xarr(-0.1, 0.1, &nrunarr[0], npts, 0, 1);

    for(int k=0; k<npts; k++)
    {
        dd[2]=nSarr[k];
        void *p=&dd;

        r=find_root_brent(func_for_brent, p, -0.5, 0.5, 1.0e-3);

        cout << dd[2] << " " << r
                      << " " << log(compute_integrated_rate(ze, zs, dd[2], 0.0, 1.0))
                      << " " << nrunarr[k]
                      << " " << log(compute_integrated_rate(ze, zs, 1.0, nrunarr[k], 1.0))
                      << endl;

        f << dd[2] << " " << r
                   << " " << log(compute_integrated_rate(ze, zs, dd[2], 0.0, 1.0))
                   << " " << nrunarr[k]
                   << " " << log(compute_integrated_rate(ze, zs, 1.0, nrunarr[k], 1.0))
                   << endl;
    }

    cout <<
    ((log(compute_integrated_rate(ze, zs, 1.0+0.01, 0.01, 1.0))-
      log(compute_integrated_rate(ze, zs, 1.0+0.01, -0.01, 1.0)))
    -(log(compute_integrated_rate(ze, zs, 1.0-0.01, 0.01, 1.0))-
      log(compute_integrated_rate(ze, zs, 1.0-0.01, -0.01, 1.0))))/4.0/0.01/0.01 << endl << endl;

    cout << (compute_integrated_rate(ze, zs, 1.0, -0.03, 1.0)) << endl;
    cout << (compute_integrated_rate(ze, zs, 1.0, +0.03, 1.0)) << endl;
    cout << (compute_integrated_rate(ze, zs, 0.96, -0.03, 1.0)) << endl;
    cout << (compute_integrated_rate(ze, zs, 0.96, -0.01, 1.0)) << endl;
    cout << (compute_integrated_rate(ze, zs, 0.9, 0.05, 1.0)) << endl;
    cout << (compute_integrated_rate(ze, zs, 0.9, -0.05, 1.0)) << endl;

    wait_f_r();

    return;
}

//==================================================================================================
void compute_mu_y_parts(string path, string end, double zmuy, double nS_l, double nS_u, double Ax)
{
    double rmu, ry;

    string name=path+".mu_estimates"+end;
    ofstream fmu(name.c_str());
    fmu.precision(16);

    name=path+".y_estimates"+end;
    ofstream fy(name.c_str());
    fy.precision(16);

    cout << name << endl;

    int npts=50;
    vector<double> nSarr(npts);

    init_xarr(nS_l, nS_u, &nSarr[0], npts, 0, 1);

    zmuy=5.0e+4;
/*
    cout << 2.0*const_h/const_cl/const_cl*pow(const_kB*2.725/const_h, 3) << endl;
//    exit(0);
    double nSv=0.96;
    double n_runv=-0.0265;
    cout <<  compute_integrated_rate(200.0, zmuy, nSv, n_runv, Ax)/4.0 << endl;
    cout << (compute_integrated_rate(zmuy, 4.0e+7, nSv, n_runv, Ax)-2.7e-9)/2.2 << endl;
    cout << 1.4*compute_integrated_rate(zmuy, 4.0e+7, nSv, n_runv, Ax)-2.7e-9 << endl;
    cout << 0.25*compute_integrated_rate(200.0, zmuy, nSv, n_runv, Ax)-7.3e-10 << endl;
    cout << compute_integrated_rate_full(200.0, 4.0e+7, nSv, n_runv, Ax)-6.348e-9 << endl;
    exit(0);
*/
    for(int k=0; k<npts; k++)
    {
        double nS=nSarr[k];
        double nrun=-0.06;

        fmu << nS << " ";
        fy << nS << " ";
        cout << nS << endl;

        do
        {
            rmu=compute_integrated_rate(zmuy, 4.0e+7, nS, nrun, Ax);
            ry=compute_integrated_rate(200.0, zmuy, nS, nrun, Ax);

            fmu << 1.4*rmu << " ";
            fy  << 0.25*ry << " ";
            cout << nrun << endl;

            nrun+=0.01;
        }
        while(nrun<0.07);

        fmu << 2.7e-9 << endl;
        fy << 7.3e-10 << endl;
    }

    fmu.close();
    fy.close();
    wait_f_r();

    return;
}

//==================================================================================================
void output_photon_solution(ofstream &of, int index_g, int n_gamma, ODE_solver_Solution &Sz)
{
    //[ARAVE] in my opinion the output format might be rethought
    of << "# solutions for the theta_l of the photon field as a function redshift.\n"
       << "# The first few mode functions are shown.\n#" << endl;

    of << 1.0/(1.0+Sz.z) << " " << Sz.z;

    for(int l=0; l<n_gamma; l++) of << " " << Sz.y[index_g+l];

    of << endl;

    return;
}

//==================================================================================================
// approximate description of mu/y distortion
//==================================================================================================
void load_source_func(string sources)
{
    vector<int> def_spline_mem_indices;

    load_data_from_file_loglin(sources, 7, def_spline_mem_indices);

    source_mem_index=def_spline_mem_indices[0];

    return;
}

double source_Sac_spline(double z)
{ return calc_spline_JC(log(1.0/(1.0+z)), source_mem_index)/(1.0+z); }

//==================================================================================================
// (rho_g)^-1 dQ/dz
//==================================================================================================
double dcompute_integrated_rate_dz_spline(double logz)
{
    double z=exp(logz);
    return z*source_Sac_spline(z)*exp(-pow(z/1.98e+6, 2.5));
}

double compute_integrated_rate_num(double ze, double zs, double Ax)
{
    double f=4.0*Ax;
    return f*Integrate_using_Patterson_adaptive(log(ze), log(zs), 1.0e-4, 1.0e-20,
                                                dcompute_integrated_rate_dz_spline);
}

//==================================================================================================
double dcompute_integrated_rate_dz_spline_full(double logz)
{
    double z=exp(logz);
    return z*source_Sac_spline(z);
}

double compute_integrated_rate_num_full(double ze, double zs, double Ax)
{
    double f=4.0*Ax;
    return f*Integrate_using_Patterson_adaptive(log(ze), log(zs), 1.0e-4, 1.0e-20,
                                                dcompute_integrated_rate_dz_spline_full);
}


//==================================================================================================
//==================================================================================================
