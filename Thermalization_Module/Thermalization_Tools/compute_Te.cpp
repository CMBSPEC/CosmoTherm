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
                                 double &I4, double &DI4, double &Teq,
                                 int buf)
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
    double xmin=log(max(1.0e-6, xarr[buf])), xmax=log(xarr[np-1-buf]);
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
                           const vector<double> &Int_wx3,
                           double &G31, double &DG31,
                           double &G21, double &DG21,
                           int buf)
{
    double D1=0.0;
    double D2=0.0;
    
    for(int k=buf; k<(int)xarr.size()-buf; k++)
    {
        double dum=yarr[k]*Int_wx3[k];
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
                                 const vector<double> &Int_wx3,
                                 const vector<double> &xi_x,
                                 double Tg, double &G31, double &DG31, double &DG21,
                                 double &I4, double &DI4, double &Teq,
                                 int buf)
{
    double D1=0.0;
    double D2=0.0;
    double D3=0.0;

    for(int k=buf; k<(int)xarr.size()-buf; k++)
    {
        double dum=yarr[k]*Int_wx3[k];
        D1+=dum;
        D2+=dum*xarr[k]*xi_x[k];
        //D2+=dum*xarr[k]*(xi_x[k]+yarr[k]); // not working non-linear terms...
        D3+=dum/xarr[k];
    }
    
    DG31=D1;
    DI4 =D2;
    DG21=D3;
    
    G31=G31_Int_pl+DG31;
    I4=I4_Int_pl+DI4;
    //Teq=Tg*(1.0+DI4/I4)/(1.0+DG31/G31);
    Teq=Tg*(1.0+DI4/(4.0*G31)-DG31/G31);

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
                              double &drho_dtau_drho_e,
                              int buf)
{
    int np=xarr.size();
    vector<double> Fwork(np, 0.0);
    double phi=Tg/Te;
    
    for(int k=0; k<np; k++)
    {
        double nx=n_plx[k]+yarr[k], exp_mxe=pow(exp_mx[k], phi);
        Fwork[k]=K_x[k]*( exp_mxe - nx*one_minus_exp_mx(phi*xarr[k]) );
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
    double xmin=log(max(1.0e-6, xarr[buf])), xmax=log(xarr[np-1-buf]);
    double epsrel=epsrel_Te_Ints, epsabs=1.0e-20;
    drho_dtau=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, Dn_func_TDC_BR_Ints);

    //==============================================================================================
    // second Integral
    //==============================================================================================
    for(int k=0; k<np; k++) Fwork[k]=K_x[k]*(n_plx[k]+yarr[k])*xarr[k]*phi*phi;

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
                                double &drho_dtau,
                                int buf)
{
    int np=xarr.size();
    vector<double> Fwork(np, 0.0);
    double phi=Tg/Te, Th_e=const_kb_mec2*Te;
    
    for(int k=0; k<np; k++) 
    {
        double nx=n_plx[k]+yarr[k], x=xarr[k], exp_mxe=pow(exp_mx[k], phi);
        Fwork[k]=Th_e*pow(x, 3)*(x*nx*(1.0+nx)-nx)-K_x[k]*( exp_mxe - nx*one_minus_exp_mx(phi*x) );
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
    double xmin=log(max(1.0e-6, xarr[buf])), xmax=log(xarr[np-1-buf]);
    double epsrel=epsrel_Te_Ints, epsabs=1.0e-20;
    drho_dtau=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, Dn_func_TDC_BR_Ints);
    
    return;
}

//
////==================================================================================================
//// 
//// Compute numerical derivative with respect to rho
////
////==================================================================================================
//double compute_TDC_BR(const vector<double> &xarr, 
//                      const vector<double> &yarr,
//                      double phi,
//                      const vars_PDE_def &DEF)
//{
//    int np=xarr.size();
//    vector<double> Fwork(np, 0.0);
//    
//    //==============================================================================================
//    for(int k=0; k<np; k++) 
//    {
//        double nx=DEF.Fx.n_plx[k]+yarr[k], x=xarr[k];
//        double exp_mxe=pow(DEF.Fx.exp_mx[k], phi);
//        
//        double K_x=DEF.Gaunt(x, DEF.Tg, DEF.Te, DEF.Np, DEF.NHeII, DEF.NHeIII);
//        
//        Fwork[k]=K_x*( exp_mxe - nx*one_minus_exp_mx(phi*x) );
//    }
//    
//    //==============================================================================================
//    // Set the splines required for integral
//    //==============================================================================================
//    if(!Te_Ints_splines_are_set)
//    {
//        Te_Ints_memindex=calc_spline_coeffies_JC(np, &xarr[0], &Fwork[0], "compute_TDC_BR");
//        Te_Ints_splines_are_set=1;        
//    }
//    else update_spline_coeffies_JC(Te_Ints_memindex, np, &xarr[0], &Fwork[0]);
//    
//    //==============================================================================================
//    // Integrals
//    //==============================================================================================
//    double xmin=log(max(1.0e-6, xarr[DEF.runflags.buf])), xmax=log(xarr[np-1-DEF.runflags.buf]);
//    double epsrel=epsrel_Te_Ints, epsabs=1.0e-20;
//    
//    return Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, Dn_func_TDC_BR_Ints);
//}
//
////==================================================================================================
//double compute_TDC_BR(const vector<double> &xarr, 
//                      const vector<double> &yarr,
//                      const vector<double> &Int_w,
//                      double phi,
//                      const vars_PDE_def &DEF)
//{
//    double r=0.0;
//    
//    for(int k=DEF.runflags.buf; k<(int)xarr.size()-DEF.runflags.buf; k++)
//    {
//        double x=xarr[k], xe=phi*x;
//        
//        double K_x=DEF.Gaunt(x, DEF.Tg, DEF.Te, DEF.Np, DEF.NHeII, DEF.NHeIII);
//
//        double dF=one_minus_exp_mx(xe-x) * DEF.Fx.exp_mx[k] / DEF.Fx.one_m_exp_mx[k];
//        dF+=one_minus_exp_mx(xe)*yarr[k];
//
//        r+=-K_x*dF*Int_w[k];
//    }
//
//    return r;
//}
//
////==================================================================================================
//double compute_TDC_BR_drho(const vector<double> &xarr, 
//                           const vector<double> &yarr,
//                           const vars_PDE_def &DEF)
//{
//    double drho=DEF.Te/DEF.Tg*1.0e-8;
//    double phi=DEF.Tg/(DEF.Te+drho*DEF.Tg);
//    double dHDCBR_drho=compute_TDC_BR(xarr, yarr, phi, DEF);
//    
//    phi=DEF.Tg/(DEF.Te-drho*DEF.Tg);
//    dHDCBR_drho-=compute_TDC_BR(xarr, yarr, phi, DEF);
//    dHDCBR_drho/=2.0*drho;
//    
//    return dHDCBR_drho;
//}
//
////==================================================================================================
//double compute_TDC_BR_drho(const vector<double> &xarr, 
//                           const vector<double> &yarr,
//                           const vector<double> &Int_w,
//                           const vars_PDE_def &DEF)
//{
//    double drho=DEF.Te/DEF.Tg*1.0e-8;
//    double phi=DEF.Tg/(DEF.Te+drho*DEF.Tg);
//    double dHDCBR_drho=compute_TDC_BR(xarr, yarr, Int_w, phi, DEF);
//    
//    phi=DEF.Tg/(DEF.Te-drho*DEF.Tg);
//    dHDCBR_drho-=compute_TDC_BR(xarr, yarr, Int_w, phi, DEF);
//    dHDCBR_drho/=2.0*drho;
//    
//    return dHDCBR_drho;
//}
//
////==================================================================================================
//void compute_TDC_BR_drho(const vector<double> &xarr, 
//                         const vector<double> &yarr,
//                         const vars_PDE_def &DEF,
//                         double &HDCBR, double &dHDCBR_drho)
//{
//    dHDCBR_drho=compute_TDC_BR_drho(xarr, yarr, DEF);
//    HDCBR=compute_TDC_BR(xarr, yarr, DEF.phi, DEF);
//    
//    return;
//}
//
////==================================================================================================
//// emission integral derivative with respect to rho assuming (rho - 1) << 1
////==================================================================================================
//double compute_TDC_BR_drho_linearized(const vector<double> &xarr,
//                                      const vector<double> &yarr,
//                                      const vector<double> &Int_w,
//                                      const vars_PDE_def &DEF)
//{
//    double dHDCBR_drho=0.0;
//    
//    for(int k=DEF.runflags.buf; k<(int)xarr.size()-DEF.runflags.buf; k++)
//    {
//        double x=xarr[k];
//        double dF=x*DEF.Fx.exp_mx[k]/DEF.Fx.one_m_exp_mx[k];
//        double K_x=DEF.Gaunt(x, DEF.Tg, DEF.Tg, DEF.Np, DEF.NHeII, DEF.NHeIII);
//        
//        dHDCBR_drho+=K_x*dF*Int_w[k];
//    }
//
//    return dHDCBR_drho;
//}


//==================================================================================================
//==================================================================================================




