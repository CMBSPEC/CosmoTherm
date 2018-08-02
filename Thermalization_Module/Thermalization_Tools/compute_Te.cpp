//==================================================================================================
//
// Purpose: compute integrals Gij and Ik as well as the Compton equilibrium electron temperature
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June  2011
// last modification   : Nov   2017
//
//==================================================================================================
// Nov 8 2017: added linearized version for BR + DC emission integral

#include <iostream>
#include <string>
#include <fstream>
#include <cmath>
#include <vector>

#include "physical_consts.h"
#include "routines.h"
#include "Cosmos.h"
#include "Gaunt_factors.h"
#include "define_PDE.h"
#include "Spectral_functions.h"
#include "Integration_routines.h"
#include "compute_Te.h"

using namespace std;

//==================================================================================================
// accuracy for integrator
//==================================================================================================
double epsrel_Te_Ints=1.0e-6;
int indbuf_low=1, indbuf_high=1;

//==================================================================================================
//
// to compute the integrals over the solution for the photon field
//
//==================================================================================================
bool Te_Ints_splines_are_set=0;
int Te_Ints_memindex;

//==================================================================================================
//
// integrand for escape integral
//
//==================================================================================================
double Dn_func_Te_Ints(double x)
{ return calc_spline_JC(x, Te_Ints_memindex); }

//==================================================================================================
double DG21_integral(double logx)
{
    double x=exp(logx);
    double Dn=Dn_func_Te_Ints(x);
    return pow(x, 3)*Dn;
}

//==================================================================================================
double DG31_integral(double logx)
{
    double x=exp(logx);
    double Dn=Dn_func_Te_Ints(x);
    return pow(x, 4)*Dn;
}

//==================================================================================================
double DI4_integral(double logx)
{
    double x=exp(logx);
    double Dn=Dn_func_Te_Ints(x);
    return pow(x, 5)*Dn*one_plus_2_np(x);
}

//==================================================================================================
void compute_Te_eq_and_Integrals(const vector<double> &xarr, 
                                 const vector<double> &yarr,
                                 double Tg,
                                 double &G21, double &DG21,
                                 double &G31, double &DG31,
                                 double &I4, double &DI4, double &Teq)
{
    int np=xarr.size();
    
    //==============================================================================================
    // Set the splines required for integral
    //==============================================================================================
    if(!Te_Ints_splines_are_set)
    {
        Te_Ints_memindex=calc_spline_coeffies_JC(np, &xarr[0], &yarr[0], "Dn");
        Te_Ints_splines_are_set=1;        
    }
    else update_spline_coeffies_JC(Te_Ints_memindex, np, &xarr[0], &yarr[0]);
    
    //==============================================================================================
    // Integrals
    //==============================================================================================
    double xmin=log(max(1.0e-6, xarr[indbuf_low])), xmax=log(xarr[np-1-indbuf_high]);
    double epsrel=epsrel_Te_Ints, epsabs=1.0e-20;

    DG21=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, DG21_integral);
    DG31=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, DG31_integral);
    DI4 =Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, DI4_integral);
    
    G21=G21_Int_pl+DG21;
    G31=G31_Int_pl+DG31;
    I4=I4_Int_pl+DI4;
    Teq=0.25*I4/G31*Tg;
    
    return;
}

//==================================================================================================
void compute_DGi_Integrals(const vector<double> &xarr,
                           const vector<double> &yarr,
                           const vector<double> Int_li,
                           double &G31, double &DG31,
                           double &G21, double &DG21)
{
    double D1=0.0;
    double D2=0.0;
    
    for(int k=indbuf_low; k<(int)xarr.size()-indbuf_high; k++)
    {
        double x3=pow(xarr[k], 3);
        double dum=yarr[k]*Int_li[k]*x3;
        D1+=dum;
        D2+=dum/xarr[k];
    }
    
    DG31=D1;
    DG21=D2;
    
    G21=G21_Int_pl+DG21;
    G31=G31_Int_pl+DG31;
    
    return;
}

//==================================================================================================
void compute_Te_eq_and_Integrals(const vector<double> &xarr, 
                                 const vector<double> &yarr,
                                 const vector<double> Int_li,
                                 const vector<double> xi_x,
                                 double Tg, double &G31, double &DG31, double &DG21,
                                 double &I4, double &DI4, double &Teq)
{
    double D1=0.0;
    double D2=0.0;
    double D3=0.0;

    for(int k=indbuf_low; k<(int)xarr.size()-indbuf_high; k++)
    {
        double x3=pow(xarr[k], 3);
        double dum=yarr[k]*Int_li[k]*x3;
        D1+=dum;
        D2+=dum*xarr[k]*xi_x[k];
        D3+=dum/xarr[k];
    }
    
    DG31=D1;
    DI4 =D2;
    DG21=D3;
    
    G31=G31_Int_pl+DG31;
    I4=I4_Int_pl+DI4;
    Teq=Tg*(1.0+DI4/I4)/(1.0+DG31/G31);
    
    return;
}

//==================================================================================================
//
// integrand for emission integral in terms of energy density (== int x^3 * dn_dtau dx)
//
//==================================================================================================
double Dn_func_TDC_BR_Ints(double logx)
{ 
    double x=exp(logx);
    return x*calc_spline_JC(x, Te_Ints_memindex); 
}

//==================================================================================================
void compute_TDC_BR_Integrals(const vector<double> &xarr, 
                              const vector<double> &yarr,
                              const vector<double> &exp_mx,
                              const vector<double> &n_plx,
                              const vector<double> &K_x,
                              double Tg, double Te, 
                              double &drho_dtau, 
                              double &drho_dtau_drho_e)
{
    int np=xarr.size();
    vector<double> Fwork(np, 0.0);
    double phi=Tg/Te;
    
    for(int k=0; k<np; k++)
        Fwork[k]=K_x[k]*( 1.0 - (n_plx[k]+yarr[k])*( pow(exp_mx[k], -phi)-1.0 ) );
    
    //==============================================================================================
    // Set the splines required for integral
    //==============================================================================================
    if(!Te_Ints_splines_are_set)
    {
        Te_Ints_memindex=calc_spline_coeffies_JC(np, &xarr[0], &Fwork[0], "Dn");
        Te_Ints_splines_are_set=1;        
    }
    else update_spline_coeffies_JC(Te_Ints_memindex, np, &xarr[0], &Fwork[0]);
    
    //==============================================================================================
    // Integrals
    //==============================================================================================
    double xmin=log(max(1.0e-6, xarr[indbuf_low])), xmax=log(xarr[np-1-indbuf_high]);
    double epsrel=epsrel_Te_Ints, epsabs=1.0e-20;
    drho_dtau=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, Dn_func_TDC_BR_Ints);

    //==============================================================================================
    // second Integral
    //==============================================================================================
    for(int k=0; k<np; k++)
        Fwork[k]=K_x[k]*(n_plx[k]+yarr[k])*pow(exp_mx[k], -phi)*xarr[k]*phi*phi; 

    //==============================================================================================
    // Set the splines required for integral
    //==============================================================================================
    if(!Te_Ints_splines_are_set)
    {
        Te_Ints_memindex=calc_spline_coeffies_JC(np, &xarr[0], &Fwork[0], "Dn");
        Te_Ints_splines_are_set=1;        
    }
    else update_spline_coeffies_JC(Te_Ints_memindex, np, &xarr[0], &Fwork[0]);

    drho_dtau_drho_e=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel,
                                                        epsabs, Dn_func_TDC_BR_Ints);
    
    return;
}

//==================================================================================================
void compute_TDC_BR_C_Integrals(const vector<double> &xarr, 
                                const vector<double> &yarr,
                                const vector<double> &exp_mx,
                                const vector<double> &n_plx,
                                const vector<double> &K_x,
                                double Tg, double Te, 
                                double &drho_dtau)
{
    int np=xarr.size();
    vector<double> Fwork(np, 0.0);
    double phi=Tg/Te, Th_e=const_kb_mec2*Te;
    
    for(int k=0; k<np; k++) 
    {
        double nx=n_plx[k]+yarr[k], x=xarr[k];
        Fwork[k]=Th_e*pow(x, 3)*(x*nx*(1.0+nx)-nx)-K_x[k]*( 1.0 - nx*(pow(exp_mx[k], -phi)-1.0) ); 
    }
    
    //==============================================================================================
    // Set the splines required for integral
    //==============================================================================================
    if(!Te_Ints_splines_are_set)
    {
        Te_Ints_memindex=calc_spline_coeffies_JC(np, &xarr[0], &Fwork[0], "Dn");
        Te_Ints_splines_are_set=1;        
    }
    else update_spline_coeffies_JC(Te_Ints_memindex, np, &xarr[0], &Fwork[0]);
    
    //==============================================================================================
    // Integrals
    //==============================================================================================
    double xmin=log(max(1.0e-6, xarr[indbuf_low])), xmax=log(xarr[np-1-indbuf_high]);
    double epsrel=epsrel_Te_Ints, epsabs=1.0e-20;
    drho_dtau=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, Dn_func_TDC_BR_Ints);
    
    return;
}


//==================================================================================================
// 
// Compute numerical derivative with respect to rho
//
//==================================================================================================
double compute_TDC_BR(const vector<double> &xarr, 
                      const vector<double> &yarr,
                      double phi,
                      const vars_PDE_def &DEF)
{
    int np=xarr.size();
    vector<double> Fwork(np, 0.0);
    
    //==============================================================================================
    for(int k=0; k<np; k++) 
    {
        double nx=DEF.Fx.n_plx[k]+yarr[k], x=xarr[k];
        double exp_mx_phi=pow(DEF.Fx.exp_mx[k], phi);
        
        double K_x=DEF.Gaunt(x, DEF.Fx.exp_mx[k], exp_mx_phi, DEF.Tg,
                             DEF.Te, DEF.Np, DEF.NHeII, DEF.NHeIII);
        
        Fwork[k]=K_x*( 1.0 - nx*(1.0/exp_mx_phi-1.0) ); 
    }
    
    //==============================================================================================
    // Set the splines required for integral
    //==============================================================================================
    if(!Te_Ints_splines_are_set)
    {
        Te_Ints_memindex=calc_spline_coeffies_JC(np, &xarr[0], &Fwork[0], "compute_TDC_BR");
        Te_Ints_splines_are_set=1;        
    }
    else update_spline_coeffies_JC(Te_Ints_memindex, np, &xarr[0], &Fwork[0]);
    
    //==============================================================================================
    // Integrals
    //==============================================================================================
    double xmin=log(max(1.0e-6, xarr[indbuf_low])), xmax=log(xarr[np-1-indbuf_high]);
    double epsrel=epsrel_Te_Ints, epsabs=1.0e-20;
    
    return Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, Dn_func_TDC_BR_Ints);
}

//==================================================================================================
double compute_TDC_BR(const vector<double> &xarr, 
                      const vector<double> &yarr,
                      const vector<double> Int_li,
                      double phi,
                      const vars_PDE_def &DEF)
{
    double r=0.0;
    
    for(int k=indbuf_low; k<(int)xarr.size()-indbuf_high; k++)
    {
        double x=xarr[k], exp_mx_phi=pow(DEF.Fx.exp_mx[k], phi);
        
        double K_x=DEF.Gaunt(x, DEF.Fx.exp_mx[k], exp_mx_phi, DEF.Tg,
                             DEF.Te, DEF.Np, DEF.NHeII, DEF.NHeIII);
        
        // prevent heating integral from going crazy at high frequencies
        if(K_x==0.0) continue;

        double dF=one_minus_exp_mx((1.0-phi)*x)/ DEF.Fx.one_m_exp_mx[k];
        dF+=one_minus_exp_mx(-phi*x)*yarr[k];

        r+=K_x*dF*Int_li[k];
    }

    return r;
}

//==================================================================================================
double compute_TDC_BR_drho(const vector<double> &xarr, 
                           const vector<double> &yarr,
                           const vars_PDE_def &DEF)
{
    double drho=DEF.Te/DEF.Tg*1.0e-8;
    double phi=DEF.Tg/(DEF.Te+drho*DEF.Tg);
    double dHDCBR_drho=compute_TDC_BR(xarr, yarr, phi, DEF);
    
    phi=DEF.Tg/(DEF.Te-drho*DEF.Tg);
    dHDCBR_drho-=compute_TDC_BR(xarr, yarr, phi, DEF);
    dHDCBR_drho/=2.0*drho;
    
    return dHDCBR_drho;
}

//==================================================================================================
double compute_TDC_BR_drho(const vector<double> &xarr, 
                           const vector<double> &yarr,
                           const vector<double> Int_li,
                           const vars_PDE_def &DEF)
{
    double drho=DEF.Te/DEF.Tg*1.0e-8;
    double phi=DEF.Tg/(DEF.Te+drho*DEF.Tg);
    double dHDCBR_drho=compute_TDC_BR(xarr, yarr, Int_li, phi, DEF);
    
    phi=DEF.Tg/(DEF.Te-drho*DEF.Tg);
    dHDCBR_drho-=compute_TDC_BR(xarr, yarr, Int_li, phi, DEF);
    dHDCBR_drho/=2.0*drho;
    
    return dHDCBR_drho;
}

//==================================================================================================
void compute_TDC_BR_drho(const vector<double> &xarr, 
                         const vector<double> &yarr,
                         const vars_PDE_def &DEF,
                         double &HDCBR, double &dHDCBR_drho)
{
    dHDCBR_drho=compute_TDC_BR_drho(xarr, yarr, DEF);
    HDCBR=compute_TDC_BR(xarr, yarr, DEF.phi, DEF);
    
    return;
}

//==================================================================================================
// emission integral derivative with respect to rho assuming (rho - 1) << 1
//==================================================================================================
double compute_TDC_BR_drho_linearized(const vector<double> &xarr,
                                      const vector<double> &yarr,
                                      const vector<double> Int_li,
                                      const vars_PDE_def &DEF)
{
    double dHDCBR_drho=0.0;
    
    for(int k=indbuf_low; k<(int)xarr.size()-indbuf_high; k++)
    {
        double x=xarr[k];
        double dF=x/DEF.Fx.one_m_exp_mx[k];
        double K_x=DEF.Gaunt(x, DEF.Fx.exp_mx[k], DEF.Fx.exp_mx[k],
                             DEF.Tg, DEF.Tg, DEF.Np, DEF.NHeII, DEF.NHeIII);
        
        dHDCBR_drho+=K_x*dF*Int_li[k];
    }

    return dHDCBR_drho;
}


//==================================================================================================
//==================================================================================================




