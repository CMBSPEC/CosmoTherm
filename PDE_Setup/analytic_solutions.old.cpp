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

const double gamma_N=0.7769;

//==================================================================================================
//
// simple conversion functions
//
//==================================================================================================
double one_minus_exp_mx_l(double x)
{
    //==============================================================================================
    // for small x use series expansion for 1-exp(-x)
    //==============================================================================================
    if(x<=0.001) return x*(1.0+(-0.5+(1.0/6+(-1.0/24+(1.0/120-1.0/720*x)*x)*x)*x)*x);
    else return 1.0-exp(-x);
}

double log_1_p_1_over_n_x_m1(double x, double Dn)
{
    double npl=exp(-x)/one_minus_exp_mx_l(x), Dn_n=Dn/npl;

    if(fabs(Dn_n)<=1.0e-4)
    {
        double D1=-one_minus_exp_mx_l(x)/x, D2=one_minus_exp_mx_l(2.0*x)/(2.0*x);
        double D3=-one_minus_exp_mx_l(3.0*x)/(3.0*x), D4=one_minus_exp_mx_l(4.0*x)/(4.0*x);
        double D5=-one_minus_exp_mx_l(5.0*x)/(5.0*x), D6=one_minus_exp_mx_l(6.0*x)/(6.0*x);
        return Dn_n*(D1+Dn_n*(D2+Dn_n*(D3+Dn_n*(D4+Dn_n*(D5+Dn_n*D6)))));
    }
    
    return log(1.0+1.0/(npl+Dn))/x-1.0;
}

//==================================================================================================
double compute_mu(double x, double Dnx, double Tg, double Te)
{
    //double npl=exp(-x)/one_minus_exp_mx_l(x);
    //return log(1.0/(Dnx+npl)+1.0)-x*Tg/Te;
    return ( (1.0-Tg/Te) + log_1_p_1_over_n_x_m1(x, Dnx) )*x;
}

//==================================================================================================
double compute_Tg_x(double x, double Dn, double Tg) 
{
    if(x>=0.01) return Tg/( 1.0+log_1_p_1_over_n_x_m1(x, Dn) );
    
    double npl=exp(-x)/one_minus_exp_mx_l(x), Dn_n=Dn/npl, DD1=1.0+Dn_n;
    return Tg*(DD1-Dn_n*x*( 0.5-(1.0+DD1)*x/(12.0*DD1)+x*x/(24.0*DD1*DD1) ) );
}

//==================================================================================================
double compute_DTg_x(double x, double Dn, double Tg) 
{   
    if(x>=0.01){ double GH=log_1_p_1_over_n_x_m1(x, Dn); return -Tg*GH/(1.0+GH); }
    
    double npl=exp(-x)/one_minus_exp_mx_l(x), Dn_n=Dn/npl, DD1=1.0+Dn_n;
    return Tg*Dn_n*( 1.0-x*( 0.5-(1.0+DD1)*x/(12.0*DD1)+x*x/(24.0*DD1*DD1) ) );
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
    if(x>=7.0e+2) return 0.0;
    double expf=exp(-x);
    return Gaunt_fac_DC_nr(x, expf, expf, Tg, Tg, Np, NHeII, NHeIII)/expf;
}

double Lambda_func_DC(double x, double Tg, double Np, double NHeII, double NHeIII)
{
    if(x>=7.0e+2) return 0.0;
    double expf=exp(-x);
    return Gaunt_fac_DC(x, expf, expf, Tg, Tg, Np, NHeII, NHeIII)/expf;
}

double Lambda_func_DC_BR_nr(double x, double Tg, double Np, double NHeII, double NHeIII)
{
    if(x>=7.0e+2) return 0.0;
    double expf=exp(-x);
    return Gaunt_fac_DC_BR_nr(x, expf, expf, Tg, Tg, Np, NHeII, NHeIII)/expf;
}

double Lambda_func_DC_BR(double x, double Tg, double Np, double NHeII, double NHeIII)
{
    if(x>=7.0e+2) return 0.0;
    double expf=exp(-x);
    return Gaunt_fac_DC_BR(x, expf, expf, Tg, Tg, Np, NHeII, NHeIII)/expf;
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
    double lx1=log(1.0e-4), lx2=log(1.0), lxacc=1.0e-5;
    
    return exp(find_root_brent(compute_xc_nr_func, p, lx1, lx2, lxacc));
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
    double lx1=log(1.0e-4), lx2=log(1.0), lxacc=1.0e-5;
    
    return exp(find_root_brent(compute_xc_DC_nr_func, p, lx1, lx2, lxacc));
}

//==================================================================================================
double compute_dlnxc_nr_dy(double z, Cosmos &cosm, double fac)
{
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
}

double compute_xc(double Tg, double Np, double NHeII, double NHeIII, double fac)
{
    double d[]={Tg, Np, NHeII, NHeIII, fac};
    void *p=&d;
    double lx1=log(1.0e-4), lx2=log(1.0), lxacc=1.0e-5;
    
    return exp(find_root_brent(compute_xc_func, p, lx1, lx2, lxacc));
}

double compute_dlnxc_dy(double z, Cosmos &cosm, double fac)
{
    double dz=z*1.0e-3;
    double fp=log(compute_xc(cosm.TCMB(z+dz), cosm.Np(z+dz), cosm.NHeII(z+dz), cosm.NHeII(z+dz), fac));
    double fm=log(compute_xc(cosm.TCMB(z-dz), cosm.Np(z-dz), cosm.NHeII(z-dz), cosm.NHeII(z-dz), fac));
    return (fp-fm)/(2.0*dz)/cosm.ThetaCMB(z)/cosm.dtau_C_dz(z);
}

//==================================================================================================
// compute I_mu integral
//==================================================================================================
double dImu(double logx, void *p)
{
    double *d=((double *)p);
    double x=exp(logx), xc=d[5], xe=x*d[4], expf=exp(-xe);
    double muhat=exp( -xc/xe );
    double G=Lambda_func_DC_BR(xe, d[0], d[1], d[2], d[3]);
//    return muhat*xc*expf/one_minus_exp_mx_l(xe);
    return G/d[6]*muhat*xc*expf/one_minus_exp_mx_l(xe);
}

double Imu_integral(double xc, double Tg, double Np, double NHeII, double NHeIII, double fac)
{
    double xcnr=compute_xc_nr(Tg, Np, NHeII, NHeIII, fac);
    double xcfull=compute_xc(Tg, Np, NHeII, NHeIII, fac);
    double Lam0=xcfull*xcfull*const_kb_mec2*Tg;
    double d[]={Tg, Np, NHeII, NHeIII, fac, xc, Lam0};
    void *p=&d;
    
    double epsrel=5.0e-6, epsabs=1.0e-30;
    double a=log(1.0e-8), b=log(1.0e+3);
    
    //return xcfull/xcnr*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dImu, p);
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dImu, p);
}

//==================================================================================================
struct kappa_Int_info
{
    double xc, fac;
    double z;
    Cosmos *C;
};

double dkappamu(double logx, void *p)
{
    double *d=((double *)p);
    double x=exp(logx), xc=d[0], expf=exp(-x);
    double muhat=exp( -xc/x );
    return x*(4.0/G21_Int-3.0/G31_Int*x)*muhat*expf*pow(x/one_minus_exp_mx_l(x), 2);
}

double kappa_integral(double xc)
{
    kappa_Int_info d;
    d.xc=xc;
    void *p=&d;
    double epsrel=5.0e-6, epsabs=1.0e-30;
    double a=log(1.0e-8), b=log(1.0e+5);
    
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dkappamu, p)/kappa_pl;
}

//==================================================================================================
double dkappamu_O1(double logx, void *p)
{
    kappa_Int_info *d=((kappa_Int_info *)p);
    double x=exp(logx), xc=d->xc, expf=exp(-x);
    double muhat=mu_sol_O1(1.0, x, d->z, *(d->C), d->fac);
    return x*(4.0/G21_Int-3.0/G31_Int*x)*muhat*expf*pow(x/one_minus_exp_mx_l(x), 2);
}

double kappa_integral_O1(double xc, double z, Cosmos &cosm, double fac)
{
    kappa_Int_info d;
    d.xc=xc;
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
    double x=exp(logx), xc=d->xc, expf=exp(-x);
    double muhat=mu_sol_O1_log_only(1.0, x, d->z, *(d->C), d->fac);
    return x*(4.0/G21_Int-3.0/G31_Int*x)*muhat*expf*pow(x/one_minus_exp_mx_l(x), 2);
}

double kappa_integral_O1_log_only(double xc, double z, Cosmos &cosm, double fac)
{
    kappa_Int_info d;
    d.xc=xc;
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
    double x=exp(logx), xc=d->xc, expf=exp(-x);
    double muhat=mu_sol_O1_log_only(0.0, x, d->z, *(d->C), d->fac);
    return x*(4.0/G21_Int-3.0/G31_Int*x)*muhat*expf*pow(x/one_minus_exp_mx_l(x), 2);
}

double A_std_p_log=0.0, z_std_p_log=0;
double A_standard_plus_log(double z, Cosmos &cosm, double fac)
{
    if(z_std_p_log==z) return A_std_p_log;

    z_std_p_log=z;
    kappa_Int_info d;
    d.xc=compute_xc(cosm.TCMB(z), cosm.Np(z), cosm.NHeII(z), cosm.NHeIII(z), fac);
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
    double x=exp(logx), xc=d->xc, expf=exp(-x);
    double muhat=mu_sol_O1(0.0, x, d->z, *(d->C), d->fac);
    return x*(4.0/G21_Int-3.0/G31_Int*x)*muhat*expf*pow(x/one_minus_exp_mx_l(x), 2);
}

double A_all_v=0.0, z_all=0;
double A_all(double z, Cosmos &cosm, double fac)
{
    if(z_all==z) return A_all_v;

    z_all=z;
    kappa_Int_info d;
    d.xc=compute_xc(cosm.TCMB(z), cosm.Np(z), cosm.NHeII(z), cosm.NHeIII(z), fac);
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
double dDImu(double logx, void *p)
{
    double *d=((double *)p);
    double x=exp(logx), xc=d[4], expf=exp(-x);
    double muhat=exp( -xc/x );
    double G=Lambda_func_DC_BR(x, d[0], d[1], d[2], d[3]);

    double kap=x*(4.0/G21_Int-3.0/G31_Int*x)*pow(x, 2)/one_minus_exp_mx_l(x);

    
    return (G/d[5]*xc-kap/kappa_pl)*muhat*expf/one_minus_exp_mx_l(x)/exp(lnkappaterm(xc));
}

double DImu_integral(double xc, double Tg, double Np, double NHeII, double NHeIII)
{
    double xcnr=compute_xc_nr(Tg, Np, NHeII, NHeIII);
    double xcfull=compute_xc(Tg, Np, NHeII, NHeIII);
    double Lam0=xcfull*xcfull*const_kb_mec2*Tg;
    double d[]={Tg, Np, NHeII, NHeIII, xc, Lam0};
    void *p=&d;
    
    double epsrel=5.0e-6, epsabs=1.0e-30;
    double a=log(1.0e-8), b=log(1.0e+3);
    
    //return xcfull/xcnr*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dDImu, p);
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dDImu, p);
}

//==================================================================================================
// compute I_mu integral O1 correction
//==================================================================================================
double dImu_O1(double logx, void *p)
{
    double *d=((double *)p);
    double x=exp(logx), xc=d[5], xe=x*d[4], expf=exp(-xe);
    double muhat=exp( -xc/xe );
    double G=Lambda_func_DC_BR(xe, d[0], d[1], d[2], d[3]);

    double Dmu_muhat=log(2.0*xc/x)+gamma_E-ex_Ei_JC(-2.0*xc/x);
    
    //    return muhat*xc*expf/one_minus_exp_mx_l(xe);
    return G/d[6]*muhat*xc*(log(x/xc)+Dmu_muhat)*expf/one_minus_exp_mx_l(xe);
}

double Imu_integral_O1(double xc, double Tg, double Np, double NHeII, double NHeIII, double fac)
{
    double xcnr=compute_xc_nr(Tg, Np, NHeII, NHeIII, fac);
    double xcfull=compute_xc(Tg, Np, NHeII, NHeIII, fac);
    double Lam0=xcfull*xcfull*const_kb_mec2*Tg;
    double d[]={Tg, Np, NHeII, NHeIII, fac, xc, Lam0};
    void *p=&d;
    
    double epsrel=5.0e-6, epsabs=1.0e-30;
    double a=log(1.0e-8), b=log(1.0e+3);
    
    //return xcfull/xcnr*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dImu_O1, p);
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dImu_O1, p);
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

double dtaumu(double logz, void *p)
{
    Cosmos *d=((Cosmos *)p);
    double z=exp(logz);
    double xc=compute_xc(d->TCMB(z), d->Np(z), d->NHeII(z), d->NHeIII(z));
    return xc*z*z;
}

double tau_integral(Cosmos &cosm, double z)
{
    void *p=&cosm;
    double epsrel=5.0e-6, epsabs=1.0e-30;
    double a=log(1.0e+3), b=log(z);
    double gamma_N=Get_gamma_N(cosm);
    
    return gamma_N*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dtaumu, p);
}

//==================================================================================================
double lnkappaterm(double xc)
{ return log(1.0 - 1.69*pow(xc, 0.810)/(1.0 + 1.67*xc) ); }

//==================================================================================================
double dtauImu(double logz, void *p)
{
    Cosmos *d=((Cosmos *)p);
    double z=exp(logz);
    double xc=compute_xc(d->TCMB(z), d->Np(z), d->NHeII(z), d->NHeIII(z));
    double Imu=Imu_integral(xc, d->TCMB(z), d->Np(z), d->NHeII(z), d->NHeIII(z));
//    double kappa=exp(lnkappaterm(xc));
    double kappa=kappa_integral(xc);
    
//    return xc*z*z*0.63*pow(xc, 0.83)/(1.0+0.37*xc);
    
    return xc*z*z*(Imu/kappa-1.0);
}

double tauImu_integral(Cosmos &cosm, double z)
{
    void *p=&cosm;
    double epsrel=1.0e-4, epsabs=1.0e-30;
    double a=log(1.0e+3), b=log(z);
    double gamma_N=Get_gamma_N(cosm);
    
    return gamma_N*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dtauImu, p);
}

//==================================================================================================
double dtauImu_II(double logz, void *p)
{
    Cosmos *d=((Cosmos *)p);
    double z=exp(logz);
    double xc=compute_xc(d->TCMB(z), d->Np(z), d->NHeII(z), d->NHeIII(z));
    double DImu=DImu_integral(xc, d->TCMB(z), d->Np(z), d->NHeII(z), d->NHeIII(z));
    return xc*z*z*DImu;
}

double tauImu_integral_II(Cosmos &cosm, double z)
{
    void *p=&cosm;
    double epsrel=1.0e-4, epsabs=1.0e-30;
    double a=log(1.0e+3), b=log(z);
    double gamma_N=Get_gamma_N(cosm);
    
    return gamma_N*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dtauImu_II, p);
}

//==================================================================================================
double dtauImu_III(double logz, void *p)
{
    Cosmos *d=((Cosmos *)p);
    double z=exp(logz);
    double xc=compute_xc(d->TCMB(z), d->Np(z), d->NHeII(z), d->NHeIII(z));
    double Imu=Imu_integral(xc, d->TCMB(z), d->Np(z), d->NHeII(z), d->NHeIII(z));

    double Imu_O1=Imu_integral_O1(xc, d->TCMB(z), d->Np(z), d->NHeII(z), d->NHeIII(z));
    double dlnmu=-0.7769*xc;
    double A=1.0-(1.091-log(xc))*dlnmu;
    Imu=Imu*A+Imu_O1*dlnmu;

    //double Imu=1.0;
    
    //double kappa=kappa_integral(xc)/A;
    double kappa=kappa_integral_O1(xc, z, *d);
    //double kappa=kappa_integral_O1_log_only(xc, z, *d);
    return xc*z*z*Imu/kappa;
}

double tauImu_integral_III(Cosmos &cosm, double z)
{
    void *p=&cosm;
    double epsrel=1.0e-4, epsabs=1.0e-30;
    double a=log(1.0e+3), b=log(z);
    double gamma_N=Get_gamma_N(cosm);
    
    return gamma_N*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dtauImu_III, p);
}

//==================================================================================================
// lowest order solution
//==================================================================================================
double mu_hat_0(double x, double xc){ return exp(-xc/x); }
double F_log_corr(double x, double xc){ return log(x/xc)*exp(-xc/x); }

//==================================================================================================
// correction from Kompaneets terms for large x
//==================================================================================================
double dmu_hat_1_K(double logx, void *p)
{
    double *d=((double *)p);
    double xc=d[0], xp=exp(logx);
    double xi=d[1], xip=xc/xp;
    
    return (0.5*xp*(1.0+exp(-xp))/one_minus_exp_mx_l(xp)-1.0)*(exp(2.0*(xi-xip))-1.0)+xc*exp(-xip)*(1.0+xip*log(xp));
    
//    return (0.5*xp*(1.0+exp(-xp))/one_minus_exp_mx_l(xp)-1.0)*(exp(2.0*(xi-xip))-1.0);
}

double mu_hat_1_K(double x, double xc)
{
    if(xc/x>1.0e+3) return 0.0;
    
    double d[2]={xc, xc/x};
    void *p=&d;
    
    double epsrel=5.0e-6, epsabs=1.0e-30;
    double a=log(1.0e-7), b=log(x);
    
    return -1.0/6.0*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dmu_hat_1_K, p)/xc;
    
//    return exp(-xc/x)*(log(x)+Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dmu_hat_1_K, p)/xc);
}

//==================================================================================================
// correction from emission terms
//==================================================================================================
double dmu_hat_1_em(double logx, void *p)
{
    double *d=((double *)p);
    double xc=d[0], xp=exp(logx);
    double xi=d[1], xip=xc/xp;
    double Gc=xc*xc;
    double G=Lambda_func_DC_BR(xp, d[2], d[3], d[4], d[5])/(const_kb_mec2*d[2]);
    
    return xip*(G/Gc*one_minus_exp_mx_l(xp)/xp-1.0)*(exp(2.0*(xi-xip))-1.0);
}

double mu_hat_1_em(double x, double xc, double Tg, double Np, double NHeII, double NHeIII)
{
    if(xc/x>1.0e+3) return 0.0;
    
    double d[]={xc, xc/x, Tg, Np, NHeII, NHeIII};
    void *p=&d;

    double epsrel=1.0e-6, epsabs=1.0e-50;
    double a=log(1.0e-8), b=log(x);
    
    return -4.0*0.5*exp(-xc/x)*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dmu_hat_1_em, p)/xc;
}

//==================================================================================================
// correction term F_mu
//==================================================================================================
double F_mu_func(double x, double xc)
{
    double xi=xc/x;
    if(xi>1.0e+3) return 0.0;

    return exp(-xi)*(log(2.0*xi)+gamma_E - ex_Ei_JC(-2.0*xi)); // upper limit removed
//    return -exp(-xi)*( ex_Ei_JC(-2.0*xi)+log(x) );
}

//==================================================================================================
// correction term F_T
//==================================================================================================
double F_T_func(double x, double xc)
{
    double xi=xc/x;
    if(xi>1.0e+3) return 0.0;
    return -0.5*(ex_Ei_JC(-xi)-ex_Ei_JC(xi));
}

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
    
    return xip*(G/Gc*one_minus_exp_mx_l(xp)/xp-1.0)*(exp(-2.0*xip)-1.0);
}

double dD_em_0x(double logx, void *p)
{
    double *d=((double *)p);
    double xc=d[0], xp=exp(logx);
    double xi=d[1], xip=xc/xp;
    double Gc=xc*xc;
    double G=Lambda_func_DC_BR(xp, d[2], d[3], d[4], d[5])/(const_kb_mec2*d[2]);
    
    return xip*(G/Gc*one_minus_exp_mx_l(xp)/xp-1.0)*(exp(-2.0*xi)-1.0)*exp(2.0*(xi-xip));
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
    
double mu_sol_O1(double mu0, double x, double z, Cosmos &cosm, double fac)
{
    double xc=compute_xc(cosm.TCMB(z), cosm.Np(z), cosm.NHeII(z), cosm.NHeIII(z), fac);
    if(xc/x>1.0e+3) return 0.0;
    
    double xi=xc/x;
    double dlnmu_dy=-0.7769*xc;
    double dlogxc_dy=compute_dlnxc_dy(z, cosm);
    //double A=1.0-(1.091-log(xc))*dlnmu_dy;
    double A=A_all(z, cosm, fac);
    
    if(mu0==0) A=0.0;
    
    //cout << 0.5*compute_dlnxc_dy(2e+6, cosm) << " " << 0.5*compute_dlnxc_dy(2e+5, cosm) << endl;
    
    double expmxi=exp(-xi), logterm=log(1.0/xi)*expmxi;
    double Dmu=D_mu_func(x, xc);
    double Dem=D_em_func(x, xc, cosm.TCMB(z), cosm.Np(z), cosm.NHeII(z), cosm.NHeIII(z));
    
    return expmxi*A + logterm*dlnmu_dy + Dmu*(dlnmu_dy+0.5*dlogxc_dy) + Dem*xc;
    //return Dem;
}

double mu_sol_O1_log_only(double mu0, double x, double z, Cosmos &cosm, double fac)
{
    double xc=compute_xc(cosm.TCMB(z), cosm.Np(z), cosm.NHeII(z), cosm.NHeIII(z), fac);
    if(xc/x>1.0e+3) return 0.0;

    double xi=xc/x;
    double dlnmu_dy=-0.7769*xc; // *0.2777;
    //double A=1.0-(1.091-log(xc))*dlnmu_dy;
    double A=A_standard_plus_log(z, cosm, fac);
    double expmxi=exp(-xi), logterm=log(1.0/xi)*expmxi;

    if(mu0==0) A=0.0;
    
    double xmat=1.78*A+xc*(log(xc/A)-gamma_E);
    
    if(x>xmat) return (A + dlnmu_dy*0.7222*log(xmat/xc))*expmxi +dlnmu_dy*0.2778*logterm;
    
    return expmxi*A + logterm*dlnmu_dy;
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
    
    return -exp(-x)*pow(x*x/one_minus_exp_mx_l(x), 2)*exp(-d[0]/x);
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
    
    return -exp(-x)*pow(x*x/one_minus_exp_mx_l(x), 2)*exp(-d[0]/x)*log(x/d[0]);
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
    return -exp(-x)*pow(x*x/one_minus_exp_mx_l(x), 2)*D_mu_func(x, d[0]);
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
    double xi=d->xc/x, z=d->z;

    double Dem=D_em_func(x, d->xc, d->C->TCMB(z), d->C->Np(z), d->C->NHeII(z), d->C->NHeIII(z));

    return -exp(-x)*pow(x*x/one_minus_exp_mx_l(x), 2)*Dem;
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
    return G/d->Lam0*muhat*xc*expf/one_minus_exp_mx_l(x);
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
    return G/d->Lam0*muhat*xc*expf/one_minus_exp_mx_l(x);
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
{
    double xc=compute_xc(cosm.TCMB(z), cosm.Np(z), cosm.NHeII(z), cosm.NHeIII(z), fac);
    return Imu_integral_O1(z, cosm, fac)/kappa_integral_O1(xc, z, cosm, fac)-1.0;
}

//==================================================================================================
double dImu_Int_O1_log_only(double logx, void *p)
{
    I_mu_Int_info *d=((I_mu_Int_info *)p);
    double x=exp(logx), xc=d->xc, expf=exp(-x);
    double muhat=mu_sol_O1_log_only(1.0, x, d->z, *(d->C), d->fac);
    double G=Lambda_func_DC_BR(x, d->Tg, d->Np, d->NHeII, d->NHeIII);
    return G/d->Lam0*muhat*xc*expf/one_minus_exp_mx_l(x);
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
{
    double xc=compute_xc(cosm.TCMB(z), cosm.Np(z), cosm.NHeII(z), cosm.NHeIII(z), fac);
    return Imu_integral_O1_log_only(z, cosm, fac)/kappa_integral_O1_log_only(xc, z, cosm, fac)-1.0;
}

//==================================================================================================
struct tau_mu_Int_info
{
    double fac;
    Cosmos *C;
};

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
    
    double epsrel=1.0e-4, epsabs=1.0e-30;
    double a=log(5e+4), b=log(z);
    
    return gamma_N*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dDtau_mu_Int_DC, p);
}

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
    
    double epsrel=1.0e-4, epsabs=1.0e-30;
    double a=log(5e+4), b=log(z);
    
    return gamma_N*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dtau_mu_Int_O0, p);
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
    
    double epsrel=1.0e-4, epsabs=1.0e-30;
    double a=log(5e+4), b=log(z);
    
    return gamma_N*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dtau_mu_Int_O1, p);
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
    
    double epsrel=1.0e-4, epsabs=1.0e-30;
    double a=log(5e+4), b=log(z);
    
    return gamma_N*Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dtau_mu_Int_O1_log_only, p);
}

//==================================================================================================
//==================================================================================================
