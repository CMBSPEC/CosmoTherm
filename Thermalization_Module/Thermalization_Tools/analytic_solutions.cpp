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
// 29.10.2013: added xcnr/xc rescaling for Imu integral
// 17.10.2013: added first set of analytic solutions for mu-parameters
// 14.10.2013: modified effective temperature and mu expressions to make them numerically stable

#include <iostream>
#include <string>
#include <fstream>
#include <cmath>
#include <vector>

#include "physical_consts.h"
#include "routines.h"
#include "Integration_routines.h"
#include "analytic_solutions.h"
#include "Gaunt_factors.h"
#include "Cosmos.h"

#include <gsl/gsl_sf_bessel.h>

using namespace std;

const double G21_Int=2.404113806319189;
const double G31_Int=6.493939402266829;
const double kappa_pl=2.141851504502378;
const double gamma_E=0.5772156649015328606059182;

// Historical hard-coded value for the analytic routines. This differs from
// FH_constants::gamma_N in freq_hierarchy.hpp, computed from blackbody integrals
// as approximately 0.77681143705 (a relative difference of about 0.0114%).
const double gamma_N=0.7769;

bool use_matching=0;
bool dlnxcdy_on=1;
bool Dem_on=1;
bool DK_on=0;
bool DCS_on=0;
double tau_Int_corrs=1.8e+5;

//==================================================================================================
//
// simple conversion functions
//
//==================================================================================================
// this is the same as 'double log_term(double x, double Dn)'
double log_1_p_1_over_n_x_m1(double x, double Dn)
{
    double npl=exp(-x)/one_minus_exp_mx(x), Dn_n=Dn/npl, n=npl+Dn;

    if(fabs(n)<=1.0e-30) return -( log(n)+x-n*(1.0-n/2.0+n*n/3.0) )/x;

    if(fabs(Dn_n)<=1.0e-4)
    {
        double D1=-one_minus_exp_mx(x)/x, D2=one_minus_exp_mx(2.0*x)/(2.0*x);
        double D3=-one_minus_exp_mx(3.0*x)/(3.0*x), D4=one_minus_exp_mx(4.0*x)/(4.0*x);
        double D5=-one_minus_exp_mx(5.0*x)/(5.0*x), D6=one_minus_exp_mx(6.0*x)/(6.0*x);
        return Dn_n*(D1+Dn_n*(D2+Dn_n*(D3+Dn_n*(D4+Dn_n*(D5+Dn_n*D6)))));
    }
    
    return log(1.0+1.0/(npl+Dn))/x-1.0;
}

//==================================================================================================
// ln[ (1+e^-x * Dn_n_pl) / (1+Dn_n_pl) ] / x
// == ln[ 1 - (1-e^-x) * Dn_n_pl / (1+Dn_n_pl) ] / x
// == ln[ 1 - (1-e^-x) * Dn_n ] / x
//==================================================================================================
double log_term(double x, double Dn)
{
    if(Dn==0.0) return 0.0;

    double f=one_minus_exp_mx(x);
    double npl=nbb_func(x), n=npl+Dn, Dn_n=Dn/n;
    double d=f*Dn_n;
    
    if(fabs(d)<=1.0e-4) return -d*(1.0+0.5*d+d*d/3.0+d*d*d/4.0)/x;

    return log(1.0-d)/x;
}

//==================================================================================================
double compute_mu(double x, double Dnx, double Tg, double Te)
{
    //double npl=exp(-x)/one_minus_exp_mx(x);
    //return log(1.0/(Dnx+npl)+1.0)-x*Tg/Te;
    return ( (1.0-Tg/Te) + log_1_p_1_over_n_x_m1(x, Dnx) )*x;
}

//==================================================================================================
double compute_Tg_x(double x, double Dn, double Tg) 
{ return Tg*( 1.0+compute_DTg_x(x, Dn, Tg) ); }

//==================================================================================================
double compute_DTg_x(double x, double Dn, double Tg)
{   
    // DT == T*-Tg = - Tg * G/(1+G) with G=ln [ 1 - (1-e^-x) * Dn_n ] / x
    //double G=log_term(x, Dn);
    double G=log_1_p_1_over_n_x_m1(x, Dn);

    if(fabs(G)>=1.0e-4) return -Tg*G/(1.0+G);
    
    return -Tg*G*(1.0-G*(1.0-G*(1.0-G*(1.0-G))));
}

//==================================================================================================
//
// superposition of black bodies according to Burigana et al. 1991
//
//==================================================================================================
double glob_u, glob_phi, glob_xv;

double sup_bb_integrand(double logx)
{
    double u=glob_u, norm=1.0/sqrt(4.0*PI*u), xv=glob_xv, phi=glob_phi, xx=glob_xv+logx; 
    return norm/(exp(xx/phi)-1.0)*exp(-pow(log(xv/xx)+3.0*u, 2)/(4.0*u))/xx;
}

double superposition_of_bb(double x, double phi_0, double ye)
{
    if(fabs(ye)<1.0e-14) return 0.0;
    
    glob_u=ye;
    glob_xv=x;
    glob_phi=phi_0;
    
    double epsrel=1.0e-6, epsabs=1.0e-60;
    double a=x*min(1.0/20.0, exp(-200.0*ye))-x, b=x*min(20.0, exp(200.0*ye))-x;
    
    cout << " superposition_of_bb:: " << ye << " " << a << " " << b << endl;
    
    double r=Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, sup_bb_integrand);

    return r-1.0/(exp(x/phi_0)-1.0);
}

//==================================================================================================
//
// analytic solutions for mu(x) using Chluba 2013
//
//==================================================================================================

//==================================================================================================
// emission functions
//==================================================================================================
double Lambda_func_DC_nr(double x, double Tg, double Np, double NHeII, double NHeIII)
{
    return Gaunt_fac_DC_nr(x, Tg, Tg, Np, NHeII, NHeIII);
}

double Lambda_func_DC(double x, double Tg, double Np, double NHeII, double NHeIII)
{
    return Gaunt_fac_DC(x, Tg, Tg, Np, NHeII, NHeIII);
}

double Lambda_func_DC_BR_nr(double x, double Tg, double Np, double NHeII, double NHeIII)
{
    return Gaunt_fac_DC_BR_nr(x, Tg, Tg, Np, NHeII, NHeIII);
}

double Lambda_func_DC_BR(double x, double Tg, double Np, double NHeII, double NHeIII)
{
    return Gaunt_fac_DC_BR(x, Tg, Tg, Np, NHeII, NHeIII);
}

//==================================================================================================
// critical frequency (standard)
//==================================================================================================
double compute_xc_nr_func(double *xc, void *p)
{
    double *d=((double *)p);
    double x=exp(*xc);
    double G=Lambda_func_DC_BR_nr(x*d[4], d[0], d[1], d[2], d[3])/(const_kb_mec2*d[0]);
    return G/(x*x)-1.0;
}

double compute_xc_nr(double Tg, double Np, double NHeII, double NHeIII, double fac)
{
    double d[]={Tg, Np, NHeII, NHeIII, fac};
    void *p=&d;
    double lx1=log(1.0e-5), lx2=log(1.0), lxacc=1.0e-8;
    
    return exp(find_root_brent(compute_xc_nr_func, p, lx1, lx2, lxacc,
                               "compute_xc_nr"));
}

//==================================================================================================
double compute_xc_DC_nr_func(double *xc, void *p)
{
    double *d=((double *)p);
    double x=exp(*xc);
    double G=Lambda_func_DC_nr(x*d[4], d[0], d[1], d[2], d[3])/(const_kb_mec2*d[0]);
    return G/(x*x)-1.0;
}

double compute_xc_DC_nr(double Tg, double Np, double NHeII, double NHeIII, double fac)
{
    double d[]={Tg, Np, NHeII, NHeIII, fac};
    void *p=&d;
    double lx1=log(1.0e-5), lx2=log(1.0), lxacc=1.0e-8;
    
    return exp(find_root_brent(compute_xc_DC_nr_func, p, lx1, lx2, lxacc,
                               "compute_xc_DC_nr"));
}

//==================================================================================================
double compute_dlnxc_nr_dy(double z, Cosmos &cosm, double fac)
{
    if(!dlnxcdy_on) return 0.0;

    double dz=z*1.0e-3;
    double fp=log(compute_xc_nr(cosm.TCMB(z+dz), cosm.Np(z+dz), cosm.NHeII(z+dz), cosm.NHeII(z+dz), fac));
    double fm=log(compute_xc_nr(cosm.TCMB(z-dz), cosm.Np(z-dz), cosm.NHeII(z-dz), cosm.NHeII(z-dz), fac));
    return (fp-fm)/(2.0*dz)/cosm.ThetaCMB(z)/cosm.dtau_C_dz(z);
}

//==================================================================================================
// critical frequency (depends on choice in Gaunt-factor function)
//==================================================================================================
double compute_xc_func(double *xc, void *p)
{
    double *d=((double *)p);
    double x=exp(*xc);
    double G=Lambda_func_DC_BR(x*d[4], d[0], d[1], d[2], d[3])/(const_kb_mec2*d[0]);
    return G/(x*x)-1.0;

//    double fac=(1.0-exp(-x*d[4]))/(x*d[4]);
//    cout << d[4] << endl;
//    return G*fac/(x*x)-1.0;
}

double compute_xc(double Tg, double Np, double NHeII, double NHeIII, double fac)
{
    double d[]={Tg, Np, NHeII, NHeIII, fac};
    void *p=&d;
    double lx1=log(1.0e-6), lx2=log(5.0e+2), lxacc=1.0e-8;

    return exp(find_root_brent(compute_xc_func, p, lx1, lx2, lxacc, "compute_xc"));
}

double compute_dlnxc_dy(double z, Cosmos &cosm, double fac)
{
    if(!dlnxcdy_on) return 0.0;
    
    double dz=z*1.0e-3;
    double fp=log(compute_xc(cosm.TCMB(z+dz), cosm.Np(z+dz), cosm.NHeII(z+dz), cosm.NHeII(z+dz), fac));
    double fm=log(compute_xc(cosm.TCMB(z-dz), cosm.Np(z-dz), cosm.NHeII(z-dz), cosm.NHeII(z-dz), fac));
    return (fp-fm)/(2.0*dz)/cosm.ThetaCMB(z)/cosm.dtau_C_dz(z);
}

//==================================================================================================
struct kappa_Int_info
{
    double fac;
    double z;
    Cosmos *C;
};

double dkappamu(double logx, void *p)
{
    double *d=((double *)p);
    double x=exp(logx), xc=d[0], expf=exp(-x);
    double muhat=exp( -xc/x );
    return x*(4.0/G21_Int-3.0/G31_Int*x)*muhat*expf*pow(x/one_minus_exp_mx(x), 2);
}

double kappa_integral(double xc)
{
    double d[1]={xc};
    void *p=&d;
    double epsrel=5.0e-6, epsabs=1.0e-30;
    double a=log(1.0e-8), b=log(1.0e+5);
    
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dkappamu, p)/kappa_pl;
}

//==================================================================================================
double dkappamu_O1(double logx, void *p)
{
    kappa_Int_info *d=((kappa_Int_info *)p);
    double x=exp(logx), expf=exp(-x);
    double muhat=mu_sol_O1(1.0, x, d->z, *(d->C), d->fac);
    return x*(4.0/G21_Int-3.0/G31_Int*x)*muhat*expf*pow(x/one_minus_exp_mx(x), 2);
}

double kappa_integral_O1(double z, Cosmos &cosm, double fac)
{
    kappa_Int_info d;
    d.z=z;
    d.fac=fac;
    d.C=&cosm;
    
    void *p=&d;
    double epsrel=5.0e-6, epsabs=1.0e-30;
    double a=log(1.0e-8), b=log(1.0e+5);
    
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dkappamu_O1, p)/kappa_pl;
}

//==================================================================================================
double dkappamu_O1_log_only(double logx, void *p)
{
    kappa_Int_info *d=((kappa_Int_info *)p);
    double x=exp(logx), expf=exp(-x);
    double muhat=mu_sol_O1_log_only(1.0, x, d->z, *(d->C), d->fac);
    return x*(4.0/G21_Int-3.0/G31_Int*x)*muhat*expf*pow(x/one_minus_exp_mx(x), 2);
}

double kappa_integral_O1_log_only(double z, Cosmos &cosm, double fac)
{
    kappa_Int_info d;
    d.z=z;
    d.fac=fac;
    d.C=&cosm;
    
    void *p=&d;
    double epsrel=5.0e-6, epsabs=1.0e-30;
    double a=log(1.0e-8), b=log(1.0e+5);
    
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dkappamu_O1_log_only, p)/kappa_pl;
}

//==================================================================================================
// normalization constants
//==================================================================================================
double A_std=0.0, z_std=0;
double A_standard(double z, Cosmos &cosm, double fac)
{
    if(z_std==z) return A_std;
    
    z_std=z;
    double xc=compute_xc(cosm.TCMB(z), cosm.Np(z), cosm.NHeII(z), cosm.NHeIII(z), fac);
    A_std=1.0/kappa_integral(xc);
    
    return A_std;
}

double A_standard_approx(double z, Cosmos &cosm, double fac)
{
    double xc=compute_xc(cosm.TCMB(z), cosm.Np(z), cosm.NHeII(z), cosm.NHeIII(z), fac);
    return 1.0/(1.0-1.85*pow(xc, 0.83)/(1.0+2.44*xc));
}

//==================================================================================================
double dA_standard_plus_log(double logx, void *p)
{
    kappa_Int_info *d=((kappa_Int_info *)p);
    double x=exp(logx), expf=exp(-x);
    double muhat=mu_sol_O1_log_only(0.0, x, d->z, *(d->C), d->fac);
    return x*(4.0/G21_Int-3.0/G31_Int*x)*muhat*expf*pow(x/one_minus_exp_mx(x), 2);
}

double A_std_p_log=0.0, z_std_p_log=0;
double A_standard_plus_log(double z, Cosmos &cosm, double fac)
{
    if(z_std_p_log==z) return A_std_p_log;

    z_std_p_log=z;
    kappa_Int_info d;
    d.z=z;
    d.fac=fac;
    d.C=&cosm;
    
    double kappa_0=1.0/A_standard(z, cosm, fac);
    
    void *p=&d;
    double epsrel=5.0e-6, epsabs=1.0e-30;
    double a=log(1.0e-8), b=log(1.0e+5);
    A_std_p_log=(1.0-Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dA_standard_plus_log, p)/kappa_pl)/kappa_0;
    
    return A_std_p_log;
}

double A_standard_plus_log_approx(double z, Cosmos &cosm, double fac)
{
    double xc=compute_xc(cosm.TCMB(z), cosm.Np(z), cosm.NHeII(z), cosm.NHeIII(z), fac);
    double dlnmu=-0.7769*xc;

    return ( 1.0+1.06*(1.0+0.98*log(xc))*dlnmu ) /(1.0-1.85*pow(xc, 0.83)/(1.0+2.44*xc));
}

//==================================================================================================
double dA_all(double logx, void *p)
{
    kappa_Int_info *d=((kappa_Int_info *)p);
    double x=exp(logx), expf=exp(-x);
    double muhat=mu_sol_O1(0.0, x, d->z, *(d->C), d->fac);
    return x*(4.0/G21_Int-3.0/G31_Int*x)*muhat*expf*pow(x/one_minus_exp_mx(x), 2);
}

double A_all_v=0.0, z_all=0;
double A_all(double z, Cosmos &cosm, double fac)
{
    if(z_all==z) return A_all_v;

    z_all=z;
    kappa_Int_info d;
    d.z=z;
    d.fac=fac;
    d.C=&cosm;
    
    double kappa_0=1.0/A_standard(z, cosm, fac);
    
    void *p=&d;
    double epsrel=5.0e-6, epsabs=1.0e-30;
    double a=log(1.0e-8), b=log(1.0e+5);
    
    A_all_v=(1.0-Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dA_all, p)/kappa_pl)/kappa_0;
    
    return A_all_v;
}

double A_all_approx(double z, Cosmos &cosm, double fac)
{
    double xc=compute_xc(cosm.TCMB(z), cosm.Np(z), cosm.NHeII(z), cosm.NHeIII(z), fac);
    double dlnmu=-0.7769*xc;
    double alpha=dlnmu+0.5*compute_dlnxc_dy(z, cosm);
    //double d=-2.12*xc*(1.0+2.11*log(xc)/(1.0+32.8*pow(xc, 0.57)));
    double d=1.15*xc*(1.0+22.7*(1.0-0.97*pow(xc, 0.029))*log(xc));
    
    return ( 1.0+1.06*(1.0+0.98*log(xc))*dlnmu +d*alpha)/(1.0-1.85*pow(xc, 0.83)/(1.0+2.44*xc));
}

//==================================================================================================
// optical depth corrections
//==================================================================================================
double Get_gamma_N(Cosmos &cosm)
{ return fabs(0.7769*cosm.dtau_C_dz(1e+14)*cosm.ThetaCMB(1.0e+14)/1.0e+14); }

double Get_xc_DC0(Cosmos &cosm)
{ return sqrt(cosm.ThetaCMB(1.0e+14)/1.0e+14*4.0/3.0*25.976*const_alpha/PI); }

double Get_zmu_DC(Cosmos &cosm)
{ return 1.0/pow(Get_gamma_N(cosm)*0.4*Get_xc_DC0(cosm), 0.4); }

//==================================================================================================
// correction term D_mu
//==================================================================================================
double D_mu_func(double x, double xc)
{
    double xi=xc/x;
    if(xi>1.0e+3) return 0.0;
    
    return exp(-xi)*(log(2.0*xi)+gamma_E - ex_Ei_JC(-2.0*xi));
}

//==================================================================================================
// correction term D_em
//==================================================================================================
double dD_em_0inf(double logx, void *p)
{
    double *d=((double *)p);
    double xc=d[0], xp=exp(logx);
    double xip=xc/xp;
    double Gc=xc*xc;
    double G=Lambda_func_DC_BR(xp, d[1], d[2], d[3], d[4])/(const_kb_mec2*d[1]);
    
    return xip*(G/Gc*one_minus_exp_mx(xp)/xp-1.0)*(exp(-2.0*xip)-1.0);
}

double dD_em_0x(double logx, void *p)
{
    double *d=((double *)p);
    double xc=d[0], xp=exp(logx);
    double xi=d[1], xip=xc/xp;
    double Gc=xc*xc;
    double G=Lambda_func_DC_BR(xp, d[2], d[3], d[4], d[5])/(const_kb_mec2*d[2]);
    
    return xip*(G/Gc*one_minus_exp_mx(xp)/xp-1.0)*(exp(-2.0*xi)-1.0)*exp(2.0*(xi-xip));
}

double D_em_inf_corr(double x, double xc, double Tg, double Np, double NHeII, double NHeIII)
{
    if(xc/x>1.0e+3 || x>=7.0e+2) return 0.0;
    
    double d[]={xc, Tg, Np, NHeII, NHeIII};
    void *p=&d;
    
    double epsrel=1.0e-6, epsabs=1.0e-50;
    double a=log(x), b=log(7.0e+2);
    
    return 1.0/(2.0*xc)*exp(-xc/x)*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dD_em_0inf, p);
}

double D_em_func(double x, double xc, double Tg, double Np, double NHeII, double NHeIII)
{
    if(xc/x>1.0e+3 || x>=7.0e+2) return 0.0;
    
    double Dem_corr=D_em_inf_corr(x, xc, Tg, Np, NHeII, NHeIII);
    
    double d[]={xc, xc/x, Tg, Np, NHeII, NHeIII};
    void *p=&d;
    
    double epsrel=1.0e-6, epsabs=1.0e-50;
    double a=log(1.0e-8), b=log(x);
    
    double Dem_0x=1.0/(2.0*xc)*exp(-xc/x)*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dD_em_0x, p);
    
    return Dem_0x+Dem_corr;
}

//==================================================================================================
// correction term D_T
//==================================================================================================
double D_T_func(double x, double xc)
{
    double xi=xc/x;
    if(xi>1.0e+3) return 0.0;
    return 0.5*(ex_Ei_JC(xi)-ex_Ei_JC(-xi));
}

//==================================================================================================
// correction term D_K
//==================================================================================================
double dD_K_0x(double logx, void *p)
{
    double *d=((double *)p);
    double xc=d[0], xp=exp(logx);
    double xi=d[1], xip=xc/xp;
    double YSZtilde=xp*(1.0+exp(-xp))/one_minus_exp_mx(xp)-2.0;
    
    return YSZtilde*( 1.0-exp(2.0*(xi-xip)) );
}

double D_K_func(double x, double xc, double Tg, double Np, double NHeII, double NHeIII)
{
    if(xc/x>1.0e+3 || x>=7.0e+2) return 0.0;
    
    double d[]={xc, xc/x, Tg, Np, NHeII, NHeIII};
    void *p=&d;
    
    double epsrel=1.0e-6, epsabs=1.0e-50;
    double a=log(1.0e-8), b=log(x);
    double expxi=exp(-xc/x);
    double FK=expxi*(Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dD_K_0x, p)/(2.0*xc)-log(x))/6.0;
    
    x=7.0e+2;
    b=log(x); d[1]=xc/x;
    double FKinf_exp=(Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dD_K_0x, p)/(2.0*xc)-log(x))/6.0;

    return FK-FKinf_exp*expxi;
}

//==================================================================================================
// correction term D_K
//==================================================================================================
double D_CS_func(double x, double xc)
{
    if(xc/x>1.0e+3 || x>=7.0e+2) return 0.0;
    double zeta=xc/x;
    return zeta*0.5*(11.0/4.0+(21.0/20.0-7.0/30.0*zeta)*zeta)*exp(-zeta);
}

//==================================================================================================
//
// solutions at different orders in perturbation
//
//==================================================================================================
double mu_sol_O0(double mu0, double x, double z, Cosmos &cosm, double fac)
{
    double xc=compute_xc(cosm.TCMB(z), cosm.Np(z), cosm.NHeII(z), cosm.NHeIII(z), fac);
    if(xc/x>1.0e+3) return 0.0;

    return mu0*exp(-xc/x);
}

double mu_sol_O1_log_only(double mu0, double x, double z, Cosmos &cosm, double fac)
{
    double xc=compute_xc(cosm.TCMB(z), cosm.Np(z), cosm.NHeII(z), cosm.NHeIII(z), fac);
    if(xc/x>1.0e+3) return 0.0;
    
    double xi=xc/x;
    double dlnmu_dy=-0.7769*xc;
    double A=A_standard_plus_log(z, cosm, fac);
    double expmxi=exp(-xi), logterm=log(1.0/xi)*expmxi;
    
    if(mu0==0) A=0.0;
    
    if(use_matching)
    {
        double xmat=1.8;
        double dlogxc_dy=compute_dlnxc_dy(z, cosm);
        double dlnTe_dy=dlnmu_dy*0.2777-0.25*xc*(1.0+0.88*log(xc))*(1.0+1.81*xc)*dlogxc_dy;

        if(x>xmat) return (A + (dlnmu_dy-dlnTe_dy)*log(xmat/xc))*expmxi +dlnTe_dy*logterm;
    }
    
    return expmxi*A + logterm*dlnmu_dy;
}

double mu_sol_O1(double mu0, double x, double z, Cosmos &cosm, double fac)
{
    double xc=compute_xc(cosm.TCMB(z), cosm.Np(z), cosm.NHeII(z), cosm.NHeIII(z), fac);
    if(xc/x>1.0e+3) return 0.0;
    
    double xi=xc/x;
    double dlnmu_dy=-0.7769*xc;
    double dlogxc_dy=compute_dlnxc_dy(z, cosm);
    double dlnTe_dy=dlnmu_dy*0.2777-0.25*xc*(1.0+0.88*log(xc))*(1.0+1.81*xc)*dlogxc_dy;

    double A=A_all(z, cosm, fac);

    if(mu0==0) A=0.0;
    
    double expmxi=exp(-xi), logterm=log(1.0/xi)*expmxi;
    double Dmu=0, Dem=0, DK=0, DT=0, DCS=0;
    Dmu=D_mu_func(x, xc);
    if(Dem_on) Dem=D_em_func(x, xc, cosm.TCMB(z), cosm.Np(z), cosm.NHeII(z), cosm.NHeIII(z));
    if(DK_on) DK=D_K_func(x, xc, cosm.TCMB(z), cosm.Np(z), cosm.NHeII(z), cosm.NHeIII(z));
    //DT =D_T_func(x, xc);
    if(DCS_on) DCS=D_CS_func(x, xc);
    
    //return Dmu;
    //return Dem;
    //return DT;
    //return DK;
    
    if(use_matching)
    {
        double xmat=(DK_on==1 ? 1.5 : 1.8);
        if(x>xmat)
        {
            double muref=mu_sol_O1(mu0, xmat, z, cosm, fac);
            double add_corr=(x*(x+1.0)+2.0/3.0)*pow(x, -3);
            add_corr-=(xmat*(xmat+1.0)+2.0/3.0)*pow(xmat, -3);
            
            return muref+dlnTe_dy*log(x/xmat)*exp(-xc/x)+(dlnmu_dy-3.0*dlnTe_dy)*DK_on*add_corr*exp(-xc/x);
        }
    }
    return expmxi*A + logterm*(xc*DK_on+dlnmu_dy) + Dmu*(dlnmu_dy+0.5*dlogxc_dy)
                    + Dem*xc + 6.0*DK*xc + 0.5*DT*xc*dlnTe_dy -  cosm.ThetaCMB(z)*DCS;
}

double mu_sol_Khatri(double mu0, double x, double z, Cosmos &cosm)
{
    double xc=compute_xc(cosm.TCMB(z), cosm.Np(z), cosm.NHeII(z), cosm.NHeIII(z));
    if(xc/x>1.0e+3) return 0.0;

    double A=1.007 + 3.5*xc;
    double xi=xc/x, nu=sqrt(1.0-4.0*0.7769*xc)/2.0;
    return A*sqrt(xi*2.0/PI)*exp(gsl_sf_bessel_lnKnu(nu, xi));
}


//==================================================================================================
// energy integrals
//==================================================================================================
double dInt_Energy_mu0(double logx, void *p)
{
    double x=exp(logx);
    double *d=((double *)p);
    
    return -exp(-x)*pow(x*x/one_minus_exp_mx(x), 2)*exp(-d[0]/x);
}

double Int_Energy_mu0(double xc)
{
    double d[]={xc};
    void *p=&d;
    
    double epsrel=5.0e-6, epsabs=1.0e-30;
    double a=log(1.0e-8), b=log(1.0e+6);
    
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dInt_Energy_mu0, p)/G31_Int;
}

//==================================================================================================
double dInt_Energy_mu1_log(double logx, void *p)
{
    double x=exp(logx);
    double *d=((double *)p);
    
    return -exp(-x)*pow(x*x/one_minus_exp_mx(x), 2)*exp(-d[0]/x)*log(x/d[0]);
}

double Int_Energy_mu1_log(double xc)
{
    double d[]={xc};
    void *p=&d;
    
    double epsrel=5.0e-6, epsabs=1.0e-30;
    double a=log(1.0e-8), b=log(1.0e+6);
    
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dInt_Energy_mu1_log, p)/G31_Int;
}

//==================================================================================================
double dInt_Energy_mu1_Dmu(double logx, void *p)
{
    double x=exp(logx);
    double *d=((double *)p);
    return -exp(-x)*pow(x*x/one_minus_exp_mx(x), 2)*D_mu_func(x, d[0]);
}

double Int_Energy_mu1_Dmu(double xc)
{
    double d[]={xc};
    void *p=&d;
    
    double epsrel=5.0e-6, epsabs=1.0e-30;
    double a=log(1.0e-8), b=log(1.0e+6);
    
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dInt_Energy_mu1_Dmu, p)/G31_Int;
}

//==================================================================================================
struct Energy_mu1_Dem_Int_info
{
    double xc;
    double z;
    Cosmos *C;
};

double dInt_Energy_mu1_Dem(double logx, void *p)
{
    Energy_mu1_Dem_Int_info *d=((Energy_mu1_Dem_Int_info *)p);
    double x=exp(logx);
    double z=d->z;

    double Dem=D_em_func(x, d->xc, d->C->TCMB(z), d->C->Np(z), d->C->NHeII(z), d->C->NHeIII(z));

    return -exp(-x)*pow(x*x/one_minus_exp_mx(x), 2)*Dem;
}

double Int_Energy_mu1_Dem(double z, Cosmos &cosm, double fac)
{
    double xc=compute_xc(cosm.TCMB(z), cosm.Np(z), cosm.NHeII(z), cosm.NHeIII(z), fac);

    Energy_mu1_Dem_Int_info d;
    d.xc=xc;
    d.z=z;
    d.C=&cosm;
    void *p=&d;
    
    double epsrel=1.0e-6, epsabs=1.0e-40;
    double a=log(1.0e-8), b=log(7.0e+2);
    
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dInt_Energy_mu1_Dem, p)/G31_Int;
}


//==================================================================================================
// compute I_mu integral
//==================================================================================================
struct I_mu_Int_info
{
    double xc;
    double z, Tg, Np, NHeII, NHeIII, Lam0, fac;
    Cosmos *C;
};

double dImu_Int_O0(double logx, void *p)
{
    I_mu_Int_info *d=((I_mu_Int_info *)p);
    double x=exp(logx), xc=d->xc, expf=exp(-x);
    double muhat=mu_sol_O0(1.0, x, d->z, *(d->C), d->fac);
    double G=Lambda_func_DC_BR(x, d->Tg, d->Np, d->NHeII, d->NHeIII);
    return G/d->Lam0*muhat*xc*expf/one_minus_exp_mx(x);
}

double Imu_integral_O0(double z, Cosmos &cosm, double fac)
{
    I_mu_Int_info d;
    d.z=z;
    d.C=&cosm;
    //
    d.Tg=cosm.TCMB(z);
    d.Np=cosm.Np(z);
    d.NHeII=cosm.NHeII(z);
    d.NHeIII=cosm.NHeIII(z);
    d.fac=fac;
    d.xc=compute_xc(d.Tg, d.Np, d.NHeII, d.NHeIII, d.fac);
    d.Lam0=d.xc*d.xc*const_kb_mec2*d.Tg;
    void *p=&d;
    
    double epsrel=5.0e-5, epsabs=1.0e-30;
    double a=log(1.0e-8), b=log(1.0e+5);
    
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dImu_Int_O0, p);
}

double DImu_integral_O0_no_norm(double z, Cosmos &cosm, double fac)
{ return Imu_integral_O0(z, cosm, fac)-1.0; }

double DImu_integral_O0(double z, Cosmos &cosm, double fac)
{
    double xc=compute_xc(cosm.TCMB(z), cosm.Np(z), cosm.NHeII(z), cosm.NHeIII(z), fac);
    return Imu_integral_O0(z, cosm, fac)/kappa_integral(xc)-1.0;
}

//==================================================================================================
double dImu_Int_O1(double logx, void *p)
{
    I_mu_Int_info *d=((I_mu_Int_info *)p);
    double x=exp(logx), xc=d->xc, expf=exp(-x);
    double muhat=mu_sol_O1(1.0, x, d->z, *(d->C), d->fac);
    
    double G=Lambda_func_DC_BR(x, d->Tg, d->Np, d->NHeII, d->NHeIII);
    return G/d->Lam0*muhat*xc*expf/one_minus_exp_mx(x);
}

double Imu_integral_O1(double z, Cosmos &cosm, double fac)
{
    I_mu_Int_info d;
    d.z=z;
    d.C=&cosm;
    //
    d.Tg=cosm.TCMB(z);
    d.Np=cosm.Np(z);
    d.NHeII=cosm.NHeII(z);
    d.NHeIII=cosm.NHeIII(z);
    d.fac=fac;
    d.xc=compute_xc(d.Tg, d.Np, d.NHeII, d.NHeIII, d.fac);
    d.Lam0=d.xc*d.xc*const_kb_mec2*d.Tg;
    void *p=&d;
    
    double epsrel=5.0e-5, epsabs=1.0e-30;
    double a=log(1.0e-8), b=log(1.0e+5);
    
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dImu_Int_O1, p);
}

double DImu_integral_O1(double z, Cosmos &cosm, double fac)
{ return Imu_integral_O1(z, cosm, fac)/kappa_integral_O1(z, cosm, fac)-1.0; }

//==================================================================================================
double dImu_Int_O1_log_only(double logx, void *p)
{
    I_mu_Int_info *d=((I_mu_Int_info *)p);
    double x=exp(logx), xc=d->xc, expf=exp(-x);
    double muhat=mu_sol_O1_log_only(1.0, x, d->z, *(d->C), d->fac);
    double G=Lambda_func_DC_BR(x, d->Tg, d->Np, d->NHeII, d->NHeIII);
    return G/d->Lam0*muhat*xc*expf/one_minus_exp_mx(x);
}

double Imu_integral_O1_log_only(double z, Cosmos &cosm, double fac)
{
    I_mu_Int_info d;
    d.z=z;
    d.C=&cosm;
    //
    d.Tg=cosm.TCMB(z);
    d.Np=cosm.Np(z);
    d.NHeII=cosm.NHeII(z);
    d.NHeIII=cosm.NHeIII(z);
    d.fac=fac;
    d.xc=compute_xc(d.Tg, d.Np, d.NHeII, d.NHeIII, d.fac);
    d.Lam0=d.xc*d.xc*const_kb_mec2*d.Tg;
    void *p=&d;
    
    double epsrel=5.0e-5, epsabs=1.0e-30;
    double a=log(1.0e-8), b=log(1.0e+5);
    
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dImu_Int_O1_log_only, p);
}

double DImu_integral_O1_log_only(double z, Cosmos &cosm, double fac)
{ return Imu_integral_O1_log_only(z, cosm, fac)/kappa_integral_O1_log_only(z, cosm, fac)-1.0; }

//==================================================================================================
double dImu_Int_Khatri(double logx, void *p)
{
    I_mu_Int_info *d=((I_mu_Int_info *)p);
    double x=exp(logx), xc=d->xc, expf=exp(-x);
    double muhat=mu_sol_Khatri(1.0, x, d->z, *(d->C));
    double G=Lambda_func_DC_BR(x, d->Tg, d->Np, d->NHeII, d->NHeIII);
    return G/d->Lam0*muhat*xc*expf/one_minus_exp_mx(x);
}

double Imu_integral_Khatri(double z, Cosmos &cosm, double fac)
{
    I_mu_Int_info d;
    d.z=z;
    d.C=&cosm;
    //
    d.Tg=cosm.TCMB(z);
    d.Np=cosm.Np(z);
    d.NHeII=cosm.NHeII(z);
    d.NHeIII=cosm.NHeIII(z);
    d.fac=fac;
    d.xc=compute_xc(d.Tg, d.Np, d.NHeII, d.NHeIII, d.fac);
    d.Lam0=d.xc*d.xc*const_kb_mec2*d.Tg;
    void *p=&d;
    
    double epsrel=5.0e-5, epsabs=1.0e-30;
    double a=log(1.0e-8), b=log(1.0e+5);
    
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dImu_Int_Khatri, p);
}

double DImu_integral_Khatri(double z, Cosmos &cosm, double fac)
{ return Imu_integral_Khatri(z, cosm, fac)-1.0; }

//==================================================================================================
struct tau_mu_Int_info
{
    double fac;
    Cosmos *C;
};

//==================================================================================================
double dDtau_mu_Int_DC(double logz, void *p)
{
    tau_mu_Int_info *d=((tau_mu_Int_info *)p);
    double z=exp(logz);
    double Thg=d->C->ThetaCMB(z);
    double xc=compute_xc(d->C->TCMB(z), d->C->Np(z), d->C->NHeII(z), d->C->NHeIII(z), d->fac);
    double xcdc=compute_xc_DC_nr(d->C->TCMB(z), d->C->Np(z), d->C->NHeII(z), d->C->NHeIII(z), d->fac);
   
    return -z*Thg*(xc-xcdc)*d->C->dtau_C_dz(z);
}

double Dtau_mu_Int_DC(double z, Cosmos &cosm, double fac)
{
    tau_mu_Int_info d;
    d.C=&cosm;
    d.fac=fac;
    void *p=&d;
    
    double epsrel=1.0e-5, epsabs=1.0e-30;
    double a=log(tau_Int_corrs), b=log(z);
    
    return gamma_N*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dDtau_mu_Int_DC, p);
}

//==================================================================================================
double dtau_mu_Int_DC(double logz, void *p)
{
    tau_mu_Int_info *d=((tau_mu_Int_info *)p);
    double z=exp(logz);
    double Thg=d->C->ThetaCMB(z);
    double xcdc=compute_xc_DC_nr(d->C->TCMB(z), d->C->Np(z), d->C->NHeII(z), d->C->NHeIII(z), d->fac);
    
    return -z*Thg*xcdc*d->C->dtau_C_dz(z);
}

double tau_mu_Int_DC(double z, Cosmos &cosm, double fac)
{
    tau_mu_Int_info d;
    d.C=&cosm;
    d.fac=fac;
    void *p=&d;
    
    double epsrel=1.0e-5, epsabs=1.0e-30;
    double a=log(1.0e+3), b=log(z);

    return gamma_N*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dtau_mu_Int_DC, p);
}

//==================================================================================================
double zmin_spline=1.0e+4, zmax_spline=5.0e+7;
vector<int> mem_index_tau(10, -10);
int np_spline=100, current_mem_index;

void compute_splines(int si, double (*fptr)(double, void *p), void *p)
{
    if(mem_index_tau[si]!=-10) return;
 
    cout << " spline setup for tau "  << endl;
    
    vector<double> xa(np_spline), ya(np_spline);
    init_xarr(log(zmin_spline), log(zmax_spline), &xa[0], np_spline, 0, 0);
    
    for(int k=0; k<np_spline; k++) ya[k]=fptr(xa[k], p);
    
    mem_index_tau[si]=calc_spline_coeffies_JC(np_spline, &xa[0], &ya[0]);
    
    return;
}

double dDtau_Int_spline(double logz, void *p){ return calc_spline_JC(logz, current_mem_index); }

//==================================================================================================
double dtau_mu_Int_O0(double logz, void *p)
{
    tau_mu_Int_info *d=((tau_mu_Int_info *)p);
    double z=exp(logz);
    double Thg=d->C->ThetaCMB(z);
    double xc=compute_xc(d->C->TCMB(z), d->C->Np(z), d->C->NHeII(z), d->C->NHeIII(z), d->fac);
    
    return -z*Thg*xc*DImu_integral_O0(z, *d->C, d->fac)*d->C->dtau_C_dz(z);
}

double tau_mu_Int_O0(double z, Cosmos &cosm, double fac)
{
    tau_mu_Int_info d;
    d.C=&cosm;
    d.fac=fac;
    void *p=&d;
    
    double epsrel=5.0e-5, epsabs=1.0e-30;
    double a=log(tau_Int_corrs), b=log(z);
 
    compute_splines(0, dtau_mu_Int_O0, p);
    current_mem_index=mem_index_tau[0];

    return gamma_N*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dDtau_Int_spline, p);
}

//==================================================================================================
double dtau_mu_Int_O1(double logz, void *p)
{
    tau_mu_Int_info *d=((tau_mu_Int_info *)p);
    double z=exp(logz);
    double Thg=d->C->ThetaCMB(z);
    double xc=compute_xc(d->C->TCMB(z), d->C->Np(z), d->C->NHeII(z), d->C->NHeIII(z), d->fac);
    
    return -z*Thg*xc*DImu_integral_O1(z, *d->C, d->fac)*d->C->dtau_C_dz(z);
}

double tau_mu_Int_O1(double z, Cosmos &cosm, double fac)
{
    tau_mu_Int_info d;
    d.C=&cosm;
    d.fac=fac;
    void *p=&d;
    
    double epsrel=5.0e-5, epsabs=1.0e-30;
    double a=log(tau_Int_corrs), b=log(z);
    
    compute_splines(1, dtau_mu_Int_O1, p);
    current_mem_index=mem_index_tau[1];
    
    return gamma_N*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dDtau_Int_spline, p);
}

//==================================================================================================
double dtau_mu_Int_O1_log_only(double logz, void *p)
{
    tau_mu_Int_info *d=((tau_mu_Int_info *)p);
    double z=exp(logz);
    double Thg=d->C->ThetaCMB(z);
    double xc=compute_xc(d->C->TCMB(z), d->C->Np(z), d->C->NHeII(z), d->C->NHeIII(z), d->fac);
    
    return -z*Thg*xc*DImu_integral_O1_log_only(z, *d->C, d->fac)*d->C->dtau_C_dz(z);
}

double tau_mu_Int_O1_log_only(double z, Cosmos &cosm, double fac)
{
    tau_mu_Int_info d;
    d.C=&cosm;
    d.fac=fac;
    void *p=&d;
    
    double epsrel=5.0e-5, epsabs=1.0e-30;
    double a=log(tau_Int_corrs), b=log(z);
    
    compute_splines(2, dtau_mu_Int_O1_log_only, p);
    current_mem_index=mem_index_tau[2];
    
    return gamma_N*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dDtau_Int_spline, p);
}

//==================================================================================================
double dtau_mu_Int_Khatri(double logz, void *p)
{
    tau_mu_Int_info *d=((tau_mu_Int_info *)p);
    double z=exp(logz);
    double Thg=d->C->ThetaCMB(z);
    double xc=compute_xc(d->C->TCMB(z), d->C->Np(z), d->C->NHeII(z), d->C->NHeIII(z), d->fac);
    
    return -z*Thg*xc*DImu_integral_Khatri(z, *d->C, d->fac)*d->C->dtau_C_dz(z);
}

double tau_mu_Int_Khatri(double z, Cosmos &cosm, double fac)
{
    tau_mu_Int_info d;
    d.C=&cosm;
    d.fac=fac;
    void *p=&d;
    
    double epsrel=1.0e-5, epsabs=1.0e-30;
    double a=log(tau_Int_corrs), b=log(z);
    
    compute_splines(3, dtau_mu_Int_Khatri, p);
    current_mem_index=mem_index_tau[3];
    
    return gamma_N*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dDtau_Int_spline, p);
}

//==================================================================================================
//==================================================================================================
