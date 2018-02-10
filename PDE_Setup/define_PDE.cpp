//==================================================================================================
//
// Purpose: Setup routine for PDE of form
//
// du/dt = A(x,t) d^2u/dx^2 + B(x,t) du/dx + C(x,t) u + D(x,t)
//
// This PDE should describe the evolution of photons under electron scattering, Bremsstrahlung
// and Double Compton scattering in the expanding Universe
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June  2011
// last modification   : June  2015
///
//==================================================================================================
// 01.03.2016: adiabatic cooling term used Xe=NH/Nb instead of Ne/NH, which made a tiny difference
// 31.05.2015: changed T_eff_Num --> T_eff_N and fixed bug with respect to this definition
// 11.07.2011: cleaned code up and checked the whole implementation again.
// 03.04.2012: added runmode that starts with mu=const
// 08.04.2013: separated heating methods; added possibility to reset reference temperature
// 13.10.2013: added temperature shift term to avoid noisy contribution caused by this
// 14.10.2013: - added function to get temperature different from number integral
//             - replaced all rho-1 --> Drho terms
// 15.10.2013: added yg-function + fixed bugs for y-function
// 16.10.2013: added DG31_G31 and density access functions

#include <iostream>
#include <string>
#include <fstream>
#include <cmath>
#include <vector>

#include "physical_consts.h"
#include "routines.h"
#include "Cosmos.h"
#include "Gaunt_factors.h"
#include "PDE_solver.h"
#include "define_PDE.h"
#include "compute_Te.h"
#include "Spectral_functions.h"
#include "Integration_routines.h"

//==================================================================================================
// for atomic source term
//==================================================================================================
#include "define_PDE_Atomic_Source_term.h"
extern bool include_Atomic_Source_term;
extern int nShells;
extern bool do_bb, do_fb;

int Atomic_approx=0;
double z_crit_atomic=1.0e+7;

//==================================================================================================
// Compton scattering Kernel corrections
//==================================================================================================
#include "Compton_Kernel.h"
bool include_Kernel=0;

//==================================================================================================
using namespace std;

//==================================================================================================
int define_PDE_verbosity=0;

//==================================================================================================
//
// run-flags
//
//==================================================================================================
struct define_PDE_runflags
{
    bool emission;
    bool escattering;
};

define_PDE_runflags def_run={1, 1};  // default setting

//--------------------------------------------------------------------------------------------------
// use derivative extrapolation for upper boundary condition at low z [JC, Nov 2017]
//--------------------------------------------------------------------------------------------------
bool derivative_extrapolation=0;

//--------------------------------------------------------------------------------------------------
// these are settings for temperature evolution equation
//--------------------------------------------------------------------------------------------------
bool include_distortion=1;
bool include_H_DCBR=1;
bool include_dH_DCBR=1;
bool rescale_Tg=1;

vars_PDE_def def_PDE_thermalization_Vars;

//==================================================================================================
//
// Things related to energy release terms
//
//==================================================================================================
#include "define_PDE.heating.cpp"

//==================================================================================================
//
// update all redshift dependent variables
//
//==================================================================================================
void update_densities(double z, vars_PDE_def &DEF)
{
    DEF.Hz=DEF.C->H(z);
    //
    DEF.t_cos=DEF.C->t(z);
    DEF.Ne=DEF.C->Ne(z);
    //
    DEF.Np=DEF.C->Np(z);
    DEF.NHI=DEF.C->N1s(z);
    //
    DEF.NHeI  =DEF.C->NHeI(z);
    DEF.NHeII =DEF.C->NHeII(z);
    DEF.NHeIII=DEF.C->NHeIII(z);
    DEF.NH    =DEF.C->NH(z);
    DEF.NHe   =DEF.C->NHe(z);
    //
    DEF.tau_C=const_cl*const_sigT*DEF.Ne;
    DEF.alpha_h=1.5*( DEF.Ne + DEF.NH + DEF.NHe);
    DEF.dyg_dlnz=const_kb_mec2*DEF.C->TCMB(z)*DEF.tau_C/DEF.Hz;
    
    return;
}

//==================================================================================================
void update_temperatures(double z, vars_PDE_def &DEF, double Drho)
{
    DEF.rho=1.0+Drho;
    DEF.Drho=Drho;
    //
    DEF.Tz=DEF.C->TCMB(z);
    DEF.Tg=DEF.Tz*DEF.Tg_fac;
    DEF.Te=DEF.Tg*DEF.rho;
    DEF.phi =  1.0/DEF.rho;
    DEF.Dphi=-Drho/DEF.rho;
    //
    DEF.Th_z=const_kb_mec2*DEF.Tz;
    DEF.Th_g=const_kb_mec2*DEF.Tg;
    DEF.Th_e=const_kb_mec2*DEF.Te;
    //
    DEF.kappa_g_h=-compute_rho_g(DEF.Tg, 1.0)*DEF.tau_C/(1.0+z)/DEF.Hz/DEF.alpha_h;
    
    return;
}

//==================================================================================================
// compute approximate ye-parameter
//==================================================================================================
void update_ye(double z, double Dz)
{
    vars_PDE_def *DEF=&def_PDE_thermalization_Vars;
    
    //==============================================================================================
    // Compton y-parameter
    //==============================================================================================
    double new_yg_Int = DEF->Th_g*DEF->tau_C/(1.0+z)/DEF->Hz;
    double new_ye_Int = DEF->rho*new_yg_Int;
    double new_Dye_Int= DEF->Drho*new_yg_Int; // bug-fixed here... Oct 15th 2013

    double dum_I=new_ye_Int+DEF->ye_temp;
    dum_I*=-Dz*0.5;
    DEF->ye+=dum_I;
    
    dum_I=new_Dye_Int+DEF->Dye_temp;
    dum_I*=-Dz*0.5;
    DEF->Dye+=dum_I;

    dum_I=new_yg_Int+DEF->yg_temp;
    dum_I*=-Dz*0.5;
    DEF->yg+=dum_I;

    DEF->ye_temp =new_ye_Int;
    DEF->Dye_temp=new_Dye_Int;
    DEF->yg_temp =new_yg_Int;
    
    return;
}

//==================================================================================================
// update Gi integrals
//==================================================================================================
void update_DGi_Integrals(const vector<double> &xarr,
                          const vector<double> &yarr,
                          const vector<double> Int_li)
{
    vars_PDE_def *DEF=&def_PDE_thermalization_Vars;

    compute_DGi_Integrals(xarr, yarr, Int_li, DEF->G31, DEF->DG31, DEF->G21, DEF->DG21);

    return;
}

//==================================================================================================
void initialze_PDE_def_vars(int mode, const vector<double> &xa, Cosmos &cosm,
                            vars_PDE_def &DEF, bool show_mess)
{
    if(show_mess) cout << " initialze_PDE_def_vars:: entering setup." << endl; 

    int np=xa.size();
    
    //==============================================================================================
    // set pointer to Cosmos object
    //==============================================================================================
    DEF.C=&cosm;
    
    //==============================================================================================
    // set exp(-x) and n_lp(x)
    //==============================================================================================
    DEF.exp_mx  .resize(np);
    DEF.n_plx   .resize(np);
    DEF.chi_x   .resize(np);
    DEF.xi_x    .resize(np);
    DEF.dlnxi_dx.resize(np);
    DEF.K_x     .resize(np, 0.0);
    DEF.one_m_exp_mx.resize(np);
    
    //==============================================================================================
    // these are x-dependent functions that will remain the same for the whole computation
    //==============================================================================================
    for(int i=0; i<np; i++)
    {
        DEF.exp_mx  [i]=exp(-xa[i]);
        DEF.one_m_exp_mx[i]=one_minus_exp_mx(xa[i]);
        //
        DEF.n_plx   [i]= DEF.exp_mx[i]/DEF.one_m_exp_mx[i];
        DEF.chi_x   [i]=-DEF.n_plx [i]/DEF.one_m_exp_mx[i];
        DEF.xi_x    [i]=(1.0+DEF.exp_mx[i])/DEF.one_m_exp_mx[i];
        DEF.dlnxi_dx[i]=-2.0*DEF.exp_mx[i] /one_minus_exp_mx(2.0*xa[i]);
    }
    //==============================================================================================

    if(mode<0){ def_run.emission=0; }
    else if(mode==0){ DEF.Gaunt=Gaunt_fac_DC_BR; }
    else if(mode==1){ DEF.Gaunt=Gaunt_fac_DC; }
    else if(mode==2){ DEF.Gaunt=Gaunt_fac_BR; }
    else
    { 
        cerr << " initialze_PDE_def_vars::Sorry this emission mode does not exist." << endl; 
        exit(0);
    }
    
    return;
}

//==================================================================================================
void initialze_PDE_def_vars(int mode, 
                            const vector<double> &xa, 
                            vector<double> &ya, 
                            Cosmos &cosm, double zs, double ze,  
                            int Te_mode, double f_ann, double z_h, 
                            double &Drho_rho, int mem_index, bool Sac_on,
                            bool show_mess)
{
    vars_PDE_def *DEF=&def_PDE_thermalization_Vars;

    initialze_PDE_def_vars(mode, xa, cosm, *DEF, show_mess);
    
    //==============================================================================================
    // for cosmological dissipation problem
    //==============================================================================================
    if(!Sac_on) source_Sac_ptr=source_Sac_zero; //1.58689e-09
    else source_Sac_ptr=source_Sac_heat; 
    
    //==============================================================================================
    // parameters for energy injection
    //==============================================================================================
    DEF->Te_mode=Te_mode;
    DEF->f_ann=f_ann;
    DEF->z_h=z_h;
    
    if(DEF->z_h!=0) DEF->Gamma_X=1.0/DEF->C->t(DEF->z_h);
    DEF->f_X=f_ann;
    
    DEF->f_delta=f_ann*pow(1.0+DEF->z_h, 4);
    DEF->t_h=DEF->C->t(DEF->z_h);
    DEF->sig_h=0.025*DEF->t_h;
    DEF->dzh=fabs(sqrt(2.4e+19/(DEF->t_h-DEF->sig_h))-DEF->z_h);

    DEF->DN_N_in=0.0;
    DEF->Drho_rho_in=Drho_rho;
    
    // for delta-function d(Q/rho)/dz
    if(Te_mode==7) 
    {
        DEF->f_delta=f_ann;
        DEF->t_h=DEF->C->t(DEF->z_h);
        DEF->sig_h=0.001*DEF->z_h;
        DEF->dzh=DEF->sig_h;
    }
    
    // for delta-function in N_nu
    if(Te_mode==9)
    {
        DEF->xinj=z_h;
        DEF->sig_h=0.01*DEF->xinj;
        DEF->DN_N_in=f_ann*(f_ann < 0 ? -pow(DEF->xinj, 2) : 1.0); // to keep constant height in DT rescale...
        DEF->Drho_rho_in=Drho_rho=G21_Int_pl/G31_Int_pl*DEF->xinj*DEF->DN_N_in;
        
        cout << " N-injection parameters: x0= " << DEF->xinj
             << " DN/N= " << DEF->DN_N_in << " Drho/rho= " << Drho_rho << endl;
    }
    
    DEF->nS  =f_ann;
    DEF->nrun=z_h;
    
    DEF->zs=zs;
    DEF->ze=ze;    
    DEF->mem_index=mem_index;
    
    //==============================================================================================
    // other settings
    //==============================================================================================
    DEF->include_distortion=include_distortion;
    DEF->include_H_DCBR=include_H_DCBR;
    DEF->include_dH_DCBR=include_dH_DCBR;

    //==============================================================================================
    // don't include cooling term when calculating J_function or Greens functions!
    //==============================================================================================
    DEF->include_Hubble=(!(Te_mode==6 || Te_mode==7 || Te_mode==9) ? 1 : 0);
    
    //==============================================================================================
    DEF->rho_pre=-1.0e+300;
    DEF->z_pre=-1.0;
    
    //==============================================================================================
    // compute the initial spectrum and temperature
    //==============================================================================================
    double Drho_rho_est=compute_Drho_rho(ze, zs);
    if(Drho_rho==1.0e+300) DEF->Drho_rho_in=Drho_rho=Drho_rho_est;
    
    double Tz=DEF->C->TCMB(zs), Teff=Tz/pow(1.0+Drho_rho, 0.25), Te;
    
    if(rescale_Tg)
    {
        DEF->Tg_fac=Teff/Tz;
        Te=Teff;
    }
    else 
    {
        DEF->Tg_fac=1.0;
        Te=Tz;
    }
    
    //==============================================================================================
    // initial spectrum
    //==============================================================================================
    for(int i=0; i<(int)xa.size(); i++) ya[i]=0.0; // no distortion
    
    if(Te_mode==6) // const mu with x==xe
    {
        DEF->Drho_rho_in=Drho_rho=f_ann/1.4;
        Teff=Tz/pow(1. - 1.110626535*f_ann + 0.7599088773*f_ann*f_ann, 0.25);
        DEF->Tg_fac=Teff/Tz;
        Te=Tz;

//        for(int i=0; i<(int)xa.size(); i++)
//            ya[i]=( exp(-f_ann)/one_minus_exp_mx(xa[i]+f_ann)-1.0/one_minus_exp_mx(xa[i]) )*exp(-xa[i]);

        for(int i=0; i<(int)xa.size(); i++)
        {
            double xe=DEF->Tg_fac*xa[i];
            ya[i]=( exp(-f_ann)/one_minus_exp_mx(xe+f_ann)-exp(xe-xa[i])/one_minus_exp_mx(xa[i]) )*exp(-xe);
        }
    }
    
    if(Te_mode==9) // injection at x0 using a narrow Gaussian
    {
        for(int i=0; i<(int)xa.size(); i++)
        {
            double x=xa[i];
            ya[i]=G21_Int_pl*DEF->DN_N_in/pow(x, 2)
                   *exp(-min(pow((x-DEF->xinj)/DEF->sig_h, 2)/2.0, 200.0) )/sqrt(TWOPI)/DEF->sig_h;
        }
        
        cout << " Dn_max= " << G21_Int_pl*DEF->DN_N_in/pow(DEF->xinj, 2)/sqrt(TWOPI)/DEF->sig_h << endl;
    }
    
    //==============================================================================================
    // update simple functions
    //==============================================================================================
    update_densities(zs, *DEF);        
    update_temperatures(zs, *DEF, Te/Tz/DEF->Tg_fac-1.0);        
    
    DEF->Tg_in=Teff/(1.0+zs);
    DEF->Tg_rho_in=Teff/(1.0+zs);
    DEF->Tg_N_in=Teff/(1.0+zs)*pow(1.0+DEF->DN_N_in, 1.0/3.0);
    
    DEF->DTg_Tz_in=-0.25*Drho_rho;
    DEF->DTg_rho_Tz_in=-0.25*Drho_rho;
    DEF->DTg_N_Tz_in=DEF->DN_N_in/3.0-Drho_rho/4.0;

    DEF->DT_Tg_shift_tot=0.0;     // cumulative temperature shift (initially == 0)
    
    DEF->ye=DEF->Dye=DEF->yg=0.0;
    DEF->yg_temp = DEF->Th_g*DEF->tau_C/(1.0+zs)/DEF->Hz;
    DEF->ye_temp = DEF->rho*DEF->yg_temp;
    DEF->Dye_temp= DEF->Drho*DEF->yg_temp;
    
    DEF->rho_old=DEF->rho;
    
    //==============================================================================================
    if(show_mess)
    {
        cout << "\n initial Tg = " << DEF->Tg  << " Te= " << DEF->Te 
             << " Te/Tg= " << DEF->rho << " Drho==DTe/Tg = " << DEF->Drho
             << " DT_eff/Tz= " << Teff/Tz-1.0 
             << "\n Drho/rho= " << Drho_rho 
             << " Drho/rho|_est= " << Drho_rho_est << endl << endl;
    
        //wait_f_r();
    }
    
    return;
}

//==================================================================================================
void reinitialize_PDE_def_vars(const vector<double> &xa,
                               vector<double> &ya, double zrein,
                               bool show_mess)
{
    vars_PDE_def *DEF=&def_PDE_thermalization_Vars;
    
    //==============================================================================================
    // temperature solutions at zrein
    //==============================================================================================
    double Tz=DEF->Tz, Tg_old=DEF->Tg, Teff=def_PDE_thermalization_Get_Tg_eff_N();
    double DTref_Tg=def_PDE_thermalization_Get_DTg_eff_N()/Tg_old;

    // rescale temperature Tg --> Tg* = Teff_Num (set by number conservation)
    double Tref=Teff;
    
    DEF->Tg_fac=Tref/Tz;
    DEF->Tg=Tref;
    DEF->DT_Tg_shift_tot+=DTref_Tg + DEF->DT_Tg_shift_tot*DTref_Tg;  // Tg*/Tgin=(1+D)=(1+D1)*(1+D2)
    
    //==============================================================================================
    // shift spectrum from one blackbody to the other. This means Dn(x) == n(x)-npl(x) has to be
    // replaced by Dn'(x) = n(x)-npl(x') == Dn(x) - [npl(x')-npl(x)], where x'=x/(1+DT_T). However,
    // then one still needs to transform from x to x' coordinates to keep the solution in the same
    // range of the x-array, which afterwards is interpreted as x'-array. This is done as a second
    // step using interpolation of the old Dn'(x) tables to finally obtain Dn'(x').
    //==============================================================================================
    // 1) shift temperature of reference blackbody
    for(int i=0; i<(int)xa.size(); i++) ya[i]+=-temperature_shift_pre(xa[i], DTref_Tg);
    
    // 2) prepare interpolation and then do a shift on the x-array
    int mem=calc_spline_coeffies_JC((int)xa.size(), &xa[0], &ya[0], "spec");
    
    for(int i=0; i<(int)xa.size(); i++)
    {
        // remember that in the new coordinates x now represents x' = x/(1+DT_T) or x = x' (1+DT_T)
        double xp=xa[i], x=xp*Tref/Tg_old;
        
        // interpolate spectrum Dn(x) --> Dn(x') [which does nothing but shift the x-axis]
        if(x<xa[0]) ya[i]=ya[0];
        else if(x>xa[xa.size()-1]) ya[i]=ya[xa.size()-1];
        else ya[i]=calc_spline_JC(x, mem);
    }
    
    free_spline_JC(mem);
    
    //==============================================================================================
    // update simple functions
    //==============================================================================================
    DEF->rho_pre=-1.0e+300;
    DEF->z_pre=-1.0;
    DEF->rho_old=DEF->rho;
    
    update_densities(zrein, *DEF);
    update_temperatures(zrein, *DEF, (DEF->Drho-DTref_Tg)/(1.0+DTref_Tg) ); // JC: checked May 2015
    
    //==============================================================================================
    if(show_mess)
    {
        cout << " shifted temperature Tg = " << DEF->Tg  << " Te= " << DEF->Te
             << " Te/Tg= " << DEF->rho << " Drho==DTe/Tg = " << DEF->Drho
             << " DTref_Tg= " << DTref_Tg << " DT_Tg_shift = " << (DEF->Drho-DTref_Tg)/(1.0+DTref_Tg)
             << endl << endl;
    }
    
    return;
}

//==================================================================================================
//
// access some variables
//
//==================================================================================================
double def_PDE_thermalization_Get_Te()
{ return def_PDE_thermalization_Vars.Te; }

double def_PDE_thermalization_Get_Tz()
{ return def_PDE_thermalization_Vars.Tz; }

double def_PDE_thermalization_Get_Tg()
{ return def_PDE_thermalization_Vars.Tg; }

double def_PDE_thermalization_Get_Tg_fac()
{ return def_PDE_thermalization_Vars.Tg_fac; }

//==================================================================================================
// effective temperature with respect to rho
//==================================================================================================
double def_PDE_thermalization_Get_Tg_eff_rho()
{return def_PDE_thermalization_Vars.Tg*pow(1.0+def_PDE_thermalization_Get_DG31_G31(), 0.25);}


/*
//==================================================================================================
// effective temperature with respect to N (old definition which seems incorrect...)
//==================================================================================================
double def_PDE_thermalization_Get_Tg_eff_N()
{return def_PDE_thermalization_Vars.Tg*pow(1.0+def_PDE_thermalization_Get_DG21_G21(), 0.25);}

double def_PDE_thermalization_Get_DTg_eff_N() // JC mod Oct 14th, 2013
{
    double del=def_PDE_thermalization_Get_DG21_G21();
    
    if(fabs(del) < 1.0e-4)
        return 0.25*def_PDE_thermalization_Vars.Tg*del*( 1.0-del*(3.0/8.0-del*(7.0/32.0-77.0/512.0*del)) );
    
    return def_PDE_thermalization_Vars.Tg*(pow(1.0+del, 0.25)-1.0);
}
*/

//==================================================================================================
// effective temperature with respect to N
//==================================================================================================
double def_PDE_thermalization_Get_Tg_eff_N()
{return def_PDE_thermalization_Vars.Tg*pow(1.0+def_PDE_thermalization_Get_DG21_G21(), 1.0/3.0);}

double def_PDE_thermalization_Get_DTg_eff_N() // JC mod May, 2015
{
    double del=def_PDE_thermalization_Get_DG21_G21();
    
    if(fabs(del) < 1.0e-4)
        return def_PDE_thermalization_Vars.Tg*del/3.0*( 1.0-del*(1.0/3.0-del*(5.0/27.0-10.0/81.0*del)) );
    
    return def_PDE_thermalization_Vars.Tg*( pow(1.0+del, 1.0/3.0)-1.0 );
}

//==================================================================================================
// integrals over numerical solution
//==================================================================================================
double def_PDE_thermalization_Get_DG21_G21()        // fractional number density in current distortion
{return def_PDE_thermalization_Vars.DG21/G21_Int_pl;}

double def_PDE_thermalization_Get_DG31_G31()        // fractional energy density in current distortion
{return def_PDE_thermalization_Vars.DG31/G31_Int_pl;}

double def_PDE_thermalization_Get_Drho_rho_d()      // fractional energy density in current distortion ONLY
{return (3.0*def_PDE_thermalization_Get_DG31_G31()-4.0*def_PDE_thermalization_Get_DG21_G21())/3.0;}

double def_PDE_thermalization_Get_mueff()           // effective chemical potential mu=(3 DE_E-4DN_N)/kappa^c
{return (3.0*def_PDE_thermalization_Get_DG31_G31()-4.0*def_PDE_thermalization_Get_DG21_G21())/kappa_Int_pl;}

//==================================================================================================
// y-parameters
//==================================================================================================
double def_PDE_thermalization_Get_ye()              // == int The * Ne sigT c dt
{ return def_PDE_thermalization_Vars.ye; }

double def_PDE_thermalization_Get_Dye()             // == int (The-Thg) * Ne sigT c dt
{ return def_PDE_thermalization_Vars.Dye; }

double def_PDE_thermalization_Get_yg()              // == int Thg * Ne sigT c dt
{ return def_PDE_thermalization_Vars.yg; }

double def_PDE_thermalization_Get_dyg_dlnz()        // == Thg * Ne sigT c / H
{ return def_PDE_thermalization_Vars.dyg_dlnz; }

double def_PDE_thermalization_Get_Drhoe()
{ return def_PDE_thermalization_Vars.Drho; } // JC mod Oct 14th, 2013: this is more accurate

//==================================================================================================
// densities
//==================================================================================================
double def_PDE_thermalization_Get_Np() { return def_PDE_thermalization_Vars.Np; }
double def_PDE_thermalization_Get_NHeII(){ return def_PDE_thermalization_Vars.NHeII; }
double def_PDE_thermalization_Get_NHeIII(){ return def_PDE_thermalization_Vars.NHeIII; }

//==================================================================================================
// initial energy and number densities of photons etc
//==================================================================================================
double def_PDE_thermalization_Get_DN_N_i() { return def_PDE_thermalization_Vars.DN_N_in; }
double def_PDE_thermalization_Get_Drho_rho_i() { return def_PDE_thermalization_Vars.Drho_rho_in; }
double def_PDE_thermalization_Get_Tg_i() { return def_PDE_thermalization_Vars.Tg_in; }
double def_PDE_thermalization_Get_Tg_rho_i() { return def_PDE_thermalization_Vars.Tg_rho_in; }
double def_PDE_thermalization_Get_Tg_N_i() { return def_PDE_thermalization_Vars.Tg_N_in; }
double def_PDE_thermalization_Get_DTg_Tz_i() { return def_PDE_thermalization_Vars.DTg_Tz_in; }
double def_PDE_thermalization_Get_DTg_rho_Tz_i() { return def_PDE_thermalization_Vars.DTg_rho_Tz_in; }
double def_PDE_thermalization_Get_DTg_N_Tz_i() { return def_PDE_thermalization_Vars.DTg_N_Tz_in; }
double def_PDE_thermalization_Get_DT_Tg_shift_tot() { return def_PDE_thermalization_Vars.DT_Tg_shift_tot; }
double def_PDE_thermalization_Get_x0() { return def_PDE_thermalization_Vars.xinj; }
    
//==================================================================================================
// emission term
//==================================================================================================
vector<double> & def_PDE_thermalization_Get_Kx()
{ return def_PDE_thermalization_Vars.K_x; }

//==================================================================================================
// pointer to all PDE data
//==================================================================================================
const vars_PDE_def& Get_def_PDE_Data(){ return def_PDE_thermalization_Vars; }

//==================================================================================================
//
// electron scattering term
//
//==================================================================================================
void add_electron_scattering(double z, const vars_PDE_def &V, 
                             const vector<double> &xi, 
                             vector<double> &Ai, vector<double> &Bi, 
                             vector<double> &Ci, vector<double> &Di)
{
    double kappa_electron_sc=-V.tau_C/V.Hz/(1.0+z)*V.Th_e;
    
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
    for(int k=0; k<(int)xi.size(); k++) 
    {
        double x=xi[k], xi_T=V.phi*V.xi_x[k];
        double D_x=kappa_electron_sc*x*x;

        Ai[k]= D_x;
        Bi[k]= D_x * (4.0/x+xi_T);
        Ci[k]= D_x * xi_T * (4.0/x+V.dlnxi_dx[k]);
        Di[k]=-D_x * V.Dphi * V.chi_x[k] * (4.0/x-V.xi_x[k]);
    }       
    
    return;
}

//==================================================================================================
//
// photon emission and absorption term
//
//==================================================================================================
void add_photon_emission(double z, vars_PDE_def &V, 
                         const vector<double> &xi, 
                         vector<double> &Ai, vector<double> &Bi, 
                         vector<double> &Ci, vector<double> &Di)
{
    double kappa_emission=-V.tau_C/V.Hz/(1.0+z);
    
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
    for(int k=0; k<(int)xi.size(); k++) 
    {
        Ai[k]=Bi[k]=0.0;
        
        double x=xi[k], pexp=pow(V.exp_mx[k], -V.phi);
        V.K_x[k]=V.Gaunt(x, V.exp_mx[k], 1.0/pexp, V.Tg, V.Te, V.Np, V.NHeII, V.NHeIII);
        double D_x=kappa_emission*V.K_x[k]/pow(x, 3);

        Ci[k]= D_x * one_minus_exp_mx(-V.phi *x);
        Di[k]= D_x * one_minus_exp_mx(-V.Dphi*x) / V.one_m_exp_mx[k];
    }       

    return;
}

//==================================================================================================
//
// photon emission and absorption term plus electron scattering
//
//==================================================================================================
void add_emission_e_scat(double z, vars_PDE_def &V, 
                         const vector<double> &xi, 
                         vector<double> &Ai, vector<double> &Bi, 
                         vector<double> &Ci, vector<double> &Di)
{
    double kappa_emission=-V.tau_C/V.Hz/(1.0+z);
    double kappa_electron_sc=kappa_emission*V.Th_e;
    
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
    for(int k=0; k<(int)xi.size(); k++) 
    {
        double x=xi[k], pexp=pow(V.exp_mx[k], -V.phi);
        V.K_x[k]=V.Gaunt(x, V.exp_mx[k], 1.0/pexp, V.Tg, V.Te, V.Np, V.NHeII, V.NHeIII);
        double D_x=kappa_emission*V.K_x[k]/pow(x, 3);
        
        Ci[k]= D_x * one_minus_exp_mx(-V.phi*x);
        Di[k]= D_x * one_minus_exp_mx(-V.Dphi*x) / V.one_m_exp_mx[k];
        //-------------------------------------------------------------
        // alternative way of writing this for small Dxe/xe (CKS2012)
        //Di[k]=-D_x * (-V.chi_x[k]*x) * one_minus_exp_mx(-xi[k]) * V.Drho;

        double xi_T=V.phi*V.xi_x[k];
        D_x=kappa_electron_sc*x*x;
        
        Ai[k] = D_x;
        Bi[k] = D_x * (4.0/x+xi_T);
        Ci[k]+= D_x * xi_T * (4.0/x+V.dlnxi_dx[k]);
        Di[k]+=-D_x * V.Dphi * V.chi_x[k] * (4.0/x-V.xi_x[k]);
        
        //-------------------------------------------------------------
        // some testing for DC emission from high frequency photons...
        //-------------------------------------------------------------
        //double xin=1.0e+4;
        //double DN_N=6.0e-5/xin/alpha_rho_pl;
        //double xh=xin/(1.0+xin*V.yg), w=xh*V.Th_g;
        //double gDC=1.0/(1.0+21.0/5.0*w+84.0/25.0*w*w-2041.0/875.0*w*w*w+9663.0/4375.0*w*w*w*w);
        //
        //Di[k]+=kappa_emission*const_kappa_dc*V.Th_g*V.Th_g*G21_Int_pl*pow(xh, 2)*gDC*DN_N/pow(x, 3);
    }       
    
    return;
}

//==================================================================================================
void add_emission_e_scat_linearized(double z, vars_PDE_def &V,
                                    const vector<double> &xi,
                                    vector<double> &Ai, vector<double> &Bi,
                                    vector<double> &Ci, vector<double> &Di)
{
    double kappa_emission=-V.tau_C/V.Hz/(1.0+z);
    double kappa_electron_sc=kappa_emission*V.Th_z;
    
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<(int)xi.size(); k++)
    {
        double x=xi[k];
        V.K_x[k]=V.Gaunt(x, V.exp_mx[k], V.exp_mx[k], V.Tg, V.Tg, V.Np, V.NHeII, V.NHeIII);
        double D_x=kappa_emission*V.K_x[k]/pow(x, 3);
        Ci[k]= D_x * (-V.one_m_exp_mx[k])/V.exp_mx[k];
        Di[k]= D_x * (-V.Dphi*x) / V.one_m_exp_mx[k];

        D_x=kappa_electron_sc*x*x;
        Ai[k] = D_x;
        Bi[k] = D_x * (4.0/x+V.xi_x[k]);
        Ci[k]+= D_x * V.xi_x[k] * (4.0/x+V.dlnxi_dx[k]);
        Di[k]+=-D_x * V.Dphi * V.chi_x[k] * (4.0/x-V.xi_x[k]);
    }
    
    return;
}

//==================================================================================================
//
// photon emission and absorption term from atomic transitions
//
//==================================================================================================
void add_photon_emission_atomic(double z, vars_PDE_def &V,
                                const vector<double> &xi,
                                vector<double> &Ci, vector<double> &Di)
{
    double kappa_emission=-V.tau_C/V.Hz/(1.0+z);
    
    vector<double> sigma(xi.size());
    //compute_sigma_atomic(z, *(V.C), nShells, xi, V.Tg, V.Te, do_bb, do_fb, sigma, 1);
    compute_sigmaLyc_atomic(z, *(V.C), nShells, xi, V.Tg, V.Te, sigma, 1);
    
    for(int k=0; k<(int)xi.size(); k++)
    {
        double x=xi[k];
        double D_x=kappa_emission*sigma[k]*V.NH;
        
        Ci[k]+= D_x * one_minus_exp_mx(-V.phi*x);
        Di[k]+= D_x * one_minus_exp_mx(-V.Dphi*x) / V.one_m_exp_mx[k];
    }
    
    return;
}

//==================================================================================================
//
// Define PDE for thermalization problem
//
//==================================================================================================
void def_thermalization(double z, const vector<double> &xi, 
                        vector<double> &Ai, vector<double> &Bi, 
                        vector<double> &Ci, vector<double> &Di)
{
    //==============================================================================================
    // emission and absorption term only
    //==============================================================================================
    if(def_run.emission && !def_run.escattering) 
        add_photon_emission(z, def_PDE_thermalization_Vars, xi, Ai, Bi, Ci, Di);
    
    //==============================================================================================
    // electron scattering only
    //==============================================================================================
    if(!def_run.emission && def_run.escattering) 
        add_electron_scattering(z, def_PDE_thermalization_Vars, xi, Ai, Bi, Ci, Di);
    
    //==============================================================================================
    // both on emission and absorption and electron scattering
    //==============================================================================================
    if(def_run.emission && def_run.escattering) 
        add_emission_e_scat(z, def_PDE_thermalization_Vars, xi, Ai, Bi, Ci, Di);
//        add_emission_e_scat_linearized(z, def_PDE_thermalization_Vars, xi, Ai, Bi, Ci, Di);

    //==============================================================================================
    // add effect of atomic transitions purely using Ne NH c sig_at [1-n {exp(xe)-1} ] term
    //==============================================================================================
    if(include_Atomic_Source_term && Atomic_approx==1 && z < z_crit_atomic)
        add_photon_emission_atomic(z, def_PDE_thermalization_Vars, xi, Ci, Di);
    
    return;
}

//==================================================================================================
//
// Define PDE with CODE for thermalization problem
//
//==================================================================================================

//==================================================================================================
// normal temperature equation (rho_e)
//==================================================================================================
void def_drho_dz_f(double z, 
                   const vector<double> &xi, 
                   const vector<double> &yi,
                   vars_PDE_def &DEF,
                   PDE_Stepper_Data &PDE_D, 
                   double &drho_dz)
{
    //==============================================================================================
    // heating because of energy injection
    //==============================================================================================
    drho_dz=compute_heating_term(z, DEF, DEF.alpha_h, DEF.Th_g);

    //==============================================================================================
    // Compton term
    //==============================================================================================
    double rho_g=compute_rho_g(DEF.Tg), Drho_eq=0.0;

    if(DEF.include_distortion)
    {
        double Teq;
        compute_Te_eq_and_Integrals(xi, yi, PDE_D.LG.Int_li, DEF.xi_x, 
                                    DEF.Tg, DEF.G31, DEF.DG31, DEF.DG21,
                                    DEF.I4, DEF.DI4, Teq);
        
        rho_g=compute_rho_g(DEF.Tg, DEF.G31);
        Drho_eq=(0.25*DEF.DI4-DEF.DG31)/DEF.G31;
    }

    double L_C=4.0*rho_g*DEF.tau_C/DEF.alpha_h;

    drho_dz+=L_C*(Drho_eq-DEF.Drho);
    
    //==============================================================================================
    // Hubble term
    //==============================================================================================
    if(DEF.include_Hubble) drho_dz+=-DEF.Hz*DEF.rho;
    
    //==============================================================================================
    // Bremsstrahlung & DC cooling
    //==============================================================================================
    if(def_run.emission && DEF.include_H_DCBR)
    {
        double HDCBR=compute_TDC_BR(xi, yi, PDE_D.LG.Int_li, DEF.phi, DEF)/(4.0*DEF.G31*DEF.Th_g);

        if(include_Atomic_Source_term==1 && Atomic_approx==1 && z < z_crit_atomic)
        {
            double Hatomic=compute_T_atomic(z, xi, yi, PDE_D.LG.Int_li, DEF.phi, nShells, DEF);
            cout << HDCBR << " " << Hatomic << endl;
            HDCBR+=Hatomic;
        }

        drho_dz+=-L_C*HDCBR;
    }
    
    //==============================================================================================
    // convert to redshift
    //==============================================================================================
    drho_dz/=-(1.0+z)*DEF.Hz;
        
    return;
}

//==================================================================================================
// derivative of the temperature equation with respect to rho_e
//==================================================================================================
void def_d2rho_dz_drho(double z,
                       const vector<double> &xi, 
                       const vector<double> &yi,
                       vars_PDE_def &DEF, 
                       PDE_Stepper_Data &PDE_D, 
                       double &drho_dz)
{
    //==============================================================================================
    // Compton term
    //==============================================================================================
    double rho_g=compute_rho_g(DEF.Tg);
    
    if(DEF.include_distortion)
    {
        double Teq;
        compute_Te_eq_and_Integrals(xi, yi, PDE_D.LG.Int_li, DEF.xi_x, 
                                    DEF.Tg, DEF.G31, DEF.DG31, DEF.DG21,
                                    DEF.I4, DEF.DI4, Teq);

        rho_g=compute_rho_g(DEF.Tg, DEF.G31);
    }

    double L_C=4.0*rho_g*DEF.tau_C/DEF.alpha_h;
    
    drho_dz=-L_C;
    
    //==============================================================================================
    // Hubble term
    //==============================================================================================
    if(DEF.include_Hubble) drho_dz+=-DEF.Hz;
    
    //==============================================================================================
    // Bremsstrahlung & DC cooling
    //==============================================================================================
    if(def_run.emission && DEF.include_H_DCBR && DEF.include_dH_DCBR)
    {
        double dHDCBR=compute_TDC_BR_drho(xi, yi, PDE_D.LG.Int_li, DEF)/(4.0*DEF.G31*DEF.Th_g);

        //double dte=compute_TDC_BR_drho_linearized(xi, yi, PDE_D.LG.Int_li, DEF)/(4.0*DEF.G31*DEF.Th_g);
        //cout << " " << dHDCBR << " " << dte << endl;
        
        drho_dz+=-L_C*dHDCBR;
    }
    
    //==============================================================================================
    // convert to redshift
    //==============================================================================================
    drho_dz/=-(1.0+z)*DEF.Hz;
    
    return;
}

//==================================================================================================
void electron_kernel_corr_func(double z, const vars_PDE_def &V,
                               const vector<double> &xi, const vector<double> &yi,
                               double xKmin, double xKmax,
                               vector<double> &corr_v);

void PDE_CODE_def(int neq, double z,
                  const vector<double> &xi, 
                  vector<double> &yi, 
                  double Drho,
                  PDE_Stepper_Data &PDE_D,
                  double *f, int col)
{
    vars_PDE_def *DEF=&def_PDE_thermalization_Vars;
    
    //==============================================================================================
    // update time-dependent variables 
    //==============================================================================================
    if(DEF->rho_pre!=1.0+Drho || DEF->z_pre!=z)
    {
        DEF->rho_pre=1.0+Drho;
        DEF->z_pre=z;
        //
        update_densities(z, *DEF);
        update_temperatures(z, *DEF, Drho);
        
        //==========================================================================================
        // variables needed to set up PDE part 
        //==========================================================================================
        def_thermalization(z, xi, PDE_D.Ai, PDE_D.Bi, PDE_D.Ci, PDE_D.Di);
    }
    
    //==============================================================================================
    // reset everything in jacobian mode 
    //==============================================================================================
    if(col>=0) for(int i=0; i<neq; i++) f[i]=0.0;
    
    //==============================================================================================
    // choose with type of boundary condition 
    //==============================================================================================
    bool l_bound_D=0;
    bool u_bound_D=(z>1200.0 ? 0 : derivative_extrapolation);
    double fac_dphi_phi=0.0;
    
    //==============================================================================================
    //
    // f evaluation mode
    //
    //==============================================================================================
    if(col==-1)
    {
        //==========================================================================================
        // PDE 
        //==========================================================================================
        compute_derivatives(yi, PDE_D.Ai, PDE_D.Bi, PDE_D, PDE_D.dyi, PDE_D.ddyi);
        
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
        for(int i=1; i<(int)xi.size()-1; i++) 
        {
            f[i] =PDE_D.ddyi[i];
            f[i]+=PDE_D.dyi [i];
            f[i]+=PDE_D.Ci  [i]*yi[i];
            f[i]+=PDE_D.Di  [i];
        } 
        
        //==========================================================================================
        // add atomic emission and absorption term
        //==========================================================================================
        if(include_Atomic_Source_term && Atomic_approx==2 && z<z_crit_atomic)
        {
            cout << " adding atomic transistions " << endl;
            vector<double> dnx_dz(xi.size());
            compute_source_terms_atomic(z, *(DEF->C), nShells, xi, yi,
                                        DEF->Tg, DEF->Te, do_bb, do_fb, dnx_dz);
            
            for(int i=1; i<(int)xi.size()-1; i++) f[i]+=dnx_dz[i];
        }

        //==========================================================================================
        // add Compton Kernel corrections
        //==========================================================================================
        if(include_Kernel && def_run.escattering && z<4.8e+6 && z>1.0e+5)
        {
            double xKmin=0.0001, xKmax=50.0;
            vector<double> corr_v(xi.size());
            electron_kernel_corr_func(z, *DEF, xi, yi, xKmin, xKmax, corr_v);
            
            //add_electron_scattering(z, *DEF, xi, PDE_D.Ai, PDE_D.Bi, PDE_D.Ci, PDE_D.Di);
            
            int sel=1000;
            cout << corr_v[sel] << " " << PDE_D.ddyi[sel]+PDE_D.dyi[sel]+PDE_D.Ci[sel]*yi[sel]+PDE_D.Di[sel] << endl;
            
            // add Kernel description and remove Kompaneetz terms
            for(int i=1; i<(int)xi.size()-1; i++)
                if(xi[i]>xKmin && xi[i]<xKmax)
                    f[i]+=corr_v[i]; //-(PDE_D.ddyi[i]+PDE_D.dyi[i]+PDE_D.Ci[i]*yi[i]+PDE_D.Di[i]);

            // restore state of A, B, C, D arrays
            //def_thermalization(z, xi, PDE_D.Ai, PDE_D.Bi, PDE_D.Ci, PDE_D.Di);
        }
            
        //==========================================================================================
        // ODE for Drho 
        //==========================================================================================
        def_drho_dz_f(z, xi, yi, *DEF, PDE_D, f[neq-1]);

        //==========================================================================================
        //
        // boundary conditions (blackbody at Te)
        //
        //==========================================================================================
        double xlp=xi[0], exp_mxe=exp(-xlp*DEF->phi);
        //means: y =( exp_mxe-exp_mx )/(1.0-exp_mx)/(1.0-exp_mxe);
        double y_lower=exp_mxe*one_minus_exp_mx(-xlp*DEF->Dphi)
                              /one_minus_exp_mx(xlp)/one_minus_exp_mx(xlp*DEF->phi);

        xlp=xi[xi.size()-1]; exp_mxe=exp(-xlp*DEF->phi);
        //means: y =( exp_mxe-exp_mx )/(1.0-exp_mx)/(1.0-exp_mxe);
        double y_upper=exp_mxe*one_minus_exp_mx(-xlp*DEF->Dphi)
                              /one_minus_exp_mx(xlp)/one_minus_exp_mx(xlp*DEF->phi);
        // use derivative to smoothly extrapolate
        y_upper=yi[xi.size()-2]+(yi[xi.size()-2]-yi[xi.size()-3])
                               *(xi[xi.size()-1]-xi[xi.size()-2])/(xi[xi.size()-2]-xi[xi.size()-3]);

        //==========================================================================================
        // lower bound
        //==========================================================================================
        if(l_bound_D) f[0]=y_lower-yi[0];
        else 
        {
            f[0]=yi[0]*DEF->phi;
            for(int m=0; m<5; m++) f[0]+=PDE_D.LG.dli_dx[0][m]/DEF->xi_x[0]*yi[m];
            f[0]+=-DEF->Dphi*DEF->dlnxi_dx[0]/2.0;
        }
        
        //==========================================================================================
        // upper bound
        //==========================================================================================
        int ku=xi.size()-1;
        if(u_bound_D) f[ku]=y_upper-yi[ku];
        else 
        {
            f[ku]=yi[ku]*DEF->phi;
            for(int m=0; m<5; m++) f[ku]+=PDE_D.LG.dli_dx[ku][m]/DEF->xi_x[ku]*yi[ku-4+m];
            f[ku]+=-DEF->Dphi*DEF->dlnxi_dx[ku]/2.0;

            // use time-derivative of rho to close boundary condition
            DEF->drho_dy_u=-fac_dphi_phi*DEF->Hz*(1.0+z)/DEF->Th_e/DEF->tau_C*f[neq-1];
            f[ku]+=(DEF->n_plx[ku]+yi[ku])*DEF->phi*DEF->drho_dy_u/xi[ku]/DEF->xi_x[ku];
        }
        //==========================================================================================
        //==========================================================================================
    }
    //==============================================================================================
    //
    // f correction evaluation mode. This includes Integral equation parts that would make the
    // Jacobian matrix dense but can be treated as a perturbation.
    //
    //==============================================================================================
/*    if(col==-2)
    {
        cout << " correction evaluation " << endl;
        for(int i=0; i<neq; i++) f[i]=0.0;
        
        if(include_Atomic_Source_term && z<z_crit_atomic)
        {
            vector<double> dnx_dz(xi.size());
            
            cout << xi.size() << " " << neq << endl;
            compute_source_terms_atomic(z, *(DEF->C), nShells, xi, yi, DEF->Tg, DEF->Te, do_bb, do_fb, dnx_dz);
        }
    }
*/    //==============================================================================================
    //
    // jacobian evaluation mode
    //
    //==============================================================================================
    else if(col==0)
    {
        if(l_bound_D) f[0]=-1.0;
        else f[0]=PDE_D.LG.dli_dx[0][0]/DEF->xi_x[0]+DEF->phi;
        
        f[1]=PDE_D.Ai[1]*PDE_D.LG.d2li_d2x[1][0]
            +PDE_D.Bi[1]*PDE_D.LG.dli_dx  [1][0];
        
        f[2]=PDE_D.Ai[2]*PDE_D.LG.d2li_d2x[2][0]
            +PDE_D.Bi[2]*PDE_D.LG.dli_dx  [2][0];
    }
    //==============================================================================================
    else if(1<=col && col<=4)
    {
        if(!l_bound_D) f[0]=PDE_D.LG.dli_dx[0][col]/DEF->xi_x[0];  
            
        f[1]=PDE_D.Ai[1]*PDE_D.LG.d2li_d2x[1][col]
            +PDE_D.Bi[1]*PDE_D.LG.dli_dx  [1][col];

        for(int k=2; k<=col+2; k++)
            f[k]=PDE_D.Ai[k]*PDE_D.LG.d2li_d2x[k][2-(k-col)]
                +PDE_D.Bi[k]*PDE_D.LG.dli_dx  [k][2-(k-col)];
        
        f[col]+=PDE_D.Ci[col];
    }
    //==============================================================================================
    else if(4<col && col<neq-6)
    {
        for(int k=col-2; k<=col+2; k++)
            f[k]=PDE_D.Ai[k]*PDE_D.LG.d2li_d2x[k][2-(k-col)]
                +PDE_D.Bi[k]*PDE_D.LG.dli_dx  [k][2-(k-col)];

        f[col]+=PDE_D.Ci[col];
    }
    //==============================================================================================
    else if(neq-6<=col && col<=neq-3)
    {
        if(!u_bound_D) f[neq-2]=PDE_D.LG.dli_dx[neq-2][col-(neq-6)]/DEF->xi_x[neq-2];
        
        f[neq-3]=PDE_D.Ai[neq-3]*PDE_D.LG.d2li_d2x[neq-3][3-((neq-3)-col)]
                +PDE_D.Bi[neq-3]*PDE_D.LG.dli_dx  [neq-3][3-((neq-3)-col)];
        
        for(int k=col-2; k<=neq-4; k++)
        {
            f[k]=PDE_D.Ai[k]*PDE_D.LG.d2li_d2x[k][2-(k-col)]
                +PDE_D.Bi[k]*PDE_D.LG.dli_dx  [k][2-(k-col)];
        }

        f[col]+=PDE_D.Ci[col];
    }
    //==============================================================================================
    else if(col==neq-2)
    {
        if(u_bound_D) f[col]=-1.0;
        else f[col]=PDE_D.LG.dli_dx[col][4]/DEF->xi_x[col]
                   +DEF->phi*(1.0+DEF->drho_dy_u/xi[col]/DEF->xi_x[col]);
        
        f[col-1]=PDE_D.Ai[col-1]*PDE_D.LG.d2li_d2x[col-1][4]
                +PDE_D.Bi[col-1]*PDE_D.LG.dli_dx  [col-1][4];
        f[col-2]=PDE_D.Ai[col-2]*PDE_D.LG.d2li_d2x[col-2][4]
                +PDE_D.Bi[col-2]*PDE_D.LG.dli_dx  [col-2][4];
    }
    //==============================================================================================
    else if(col==neq-1)
    {
        double kap=-DEF->tau_C/(1.0+z)/DEF->Hz;

#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
        for(int ind=1; ind<neq-2; ind++) // !! do not include boundary terms here !!
        {
            double x2=pow(xi[ind], 2);
            
            if(def_run.escattering)
            {
                f[ind]+=PDE_D.ddyi[ind];
                f[ind]+=4.0/xi[ind]*PDE_D.dyi[ind];
                f[ind]+=DEF->chi_x[ind]*(4.0/xi[ind]-DEF->xi_x[ind]);
                f[ind]*=DEF->Th_g*kap*x2;    
            }
            
            if(def_run.emission)
            {
                //==================================================================================
                // Source term
                //==================================================================================
                double nx=DEF->n_plx[ind]+yi[ind];
                double exp_xe=pow(DEF->exp_mx[ind], -DEF->phi);
                double dF=one_minus_exp_mx(-DEF->Dphi*xi[ind])/DEF->one_m_exp_mx[ind];
                dF+=-yi[ind]*exp_xe*one_minus_exp_mx(DEF->phi*xi[ind]);
                
                //==================================================================================
                // derivative of K_x_p_exp_xe
                //==================================================================================
                double drho=DEF->rho*1.0e-8;
                // x+dx
                double exp_mx_phi=pow(DEF->exp_mx[ind], DEF->Tg/(DEF->Te+drho*DEF->Tg));
                double K_x_p=DEF->Gaunt(xi[ind], DEF->exp_mx[ind], exp_mx_phi,
                                        DEF->Tg, DEF->Te+drho*DEF->Tg, 
                                        DEF->Np, DEF->NHeII, DEF->NHeIII);
                // x-dx
                exp_mx_phi=pow(DEF->exp_mx[ind], DEF->Tg/(DEF->Te-drho*DEF->Tg));
                double K_x_m=DEF->Gaunt(xi[ind], DEF->exp_mx[ind], exp_mx_phi,
                                        DEF->Tg, DEF->Te-drho*DEF->Tg, 
                                        DEF->Np, DEF->NHeII, DEF->NHeIII);
                
                // derivative with respect to rho
                double dK_x_drho=(K_x_p-K_x_m)/(2.0*drho);
                double dF_drho=dF*dK_x_drho+nx*DEF->K_x[ind]*DEF->phi*DEF->phi*xi[ind]*exp_xe;
                dF_drho*=kap/(x2*xi[ind]);
                
                f[ind]+=dF_drho;
                //==================================================================================
                //==================================================================================
           }
        }        

        //==========================================================================================
        // rhoe derivative itself
        //==========================================================================================
        def_d2rho_dz_drho(z, xi,  yi, *DEF, PDE_D, f[neq-1]);

        //==========================================================================================
        // boundary terms
        //==========================================================================================
        double exp_mxe=pow(DEF->exp_mx[0], DEF->phi);
        
        if(l_bound_D) f[0]=xi[0]*exp_mxe*pow(DEF->phi/one_minus_exp_mx(xi[0]*DEF->phi), 2);
        else f[0]=DEF->phi*DEF->phi*(DEF->dlnxi_dx[0]/2.0-yi[0]);
        
        int ku=neq-2;
        exp_mxe=pow(DEF->exp_mx[ku], DEF->phi);
        if(u_bound_D) f[ku]=DEF->phi*DEF->phi*xi[ku]*exp_mxe/(1.0-exp_mxe)/(1.0-exp_mxe); 
        else
        { 
            double d2rho_dz_drho=-fac_dphi_phi*DEF->Hz*(1.0+z)/DEF->Th_e/DEF->tau_C*f[neq-1];
            double ff=(d2rho_dz_drho-DEF->phi*DEF->drho_dy_u)*DEF->phi;
            
            f[ku]=DEF->phi*DEF->phi*(DEF->dlnxi_dx[ku]/2.0-yi[ku]);
            // use time-derivative of rho to close boundary condition
            f[ku]+=(DEF->n_plx[ku]+yi[ku])*ff/xi[ku]/DEF->xi_x[ku];
        }
        //==========================================================================================
        //==========================================================================================
    }
    
    //==============================================================================================
    // include effect of distortions into temperature equation
    //==============================================================================================    
    if(DEF->include_distortion && col>=2 && col<neq-4) // modified Dec 3rd, 2013
    {
        f[neq-1]=pow(xi[col], 4)*(DEF->xi_x[col]-4.0/xi[col]*DEF->rho);
        
        if(DEF->include_H_DCBR)
            f[neq-1]+=-DEF->K_x[col]*one_minus_exp_mx(-DEF->phi*xi[col])/DEF->Th_g;

/*        if(DEF->include_H_DCBR)
        {
            double Kx=DEF->Gaunt(xi[col], DEF->exp_mx[col], pow(DEF->exp_mx[col], DEF->phi),
                                 DEF->Tg, DEF->Te, DEF->Np, DEF->NHeII, DEF->NHeIII);
            
            //cout << Kx/DEF->K_x[col] << endl;
            
            f[neq-1]+=-Kx*one_minus_exp_mx(-DEF->phi*xi[col])/DEF->Th_g;
        }
*/        
        f[neq-1]*=DEF->kappa_g_h*PDE_D.LG.Int_li[col];
    }

    return;
}

//==================================================================================================
//
// to compute solution for total energetics of the problem
//
//==================================================================================================
void fcn_jac_energy(int *neq, double *z, double *y, double *f, int col)
{
    vars_PDE_def *DEF=&def_PDE_thermalization_Vars;

    f[0]=f[1]=f[2]=0.0;
        
    double zn= *z, z3=pow(1.0+zn, 3), z4=z3*(1.0+zn);
    //
    double rho_x =y[0]*z3; // y[0]==a^3 rho_x
    double Drho_g=y[1]*z4; // y[1]==a^4 Drho_g
    double Drho  =y[2];    // y[2]==rho-1; rho=Te/Tg
    
    update_densities(zn, *DEF);
    update_temperatures(zn, *DEF, Drho);
    
    double rho_g=compute_rho_g(DEF->Tg)+Drho_g;
    
    double rho_tot_0=DEF->C->rho_tot(zn);
    double rho_tot=rho_tot_0+const_me_gr*(rho_x+Drho_g);
    double Hubble_tot=sqrt(8.0*PI*const_G*rho_tot/3.0);
    
    double qfac=1.0;
    double Hfac=0.0;
    Hubble_tot=DEF->Hz;
    
    double dz_dt=-Hubble_tot*(1.0+zn);

    if(col==-1)
    {
        //==========================================================================================
        // heating because of energy injection (here only Xp, NH, etc are needed in DEF)
        //==========================================================================================
        double Qdot=qfac*compute_heating_term(zn, *DEF, DEF->alpha_h, DEF->Th_g);
        
        f[0]+=-Qdot*DEF->alpha_h*DEF->Th_g/z3;
        f[2]+= Qdot;
        
        //==========================================================================================
        // Compton term
        //==========================================================================================
        double Ge=-4.0*rho_g*DEF->tau_C*DEF->Th_g*Drho;
        
        f[1]+=-Ge/z4;
        f[2]+= Ge/(DEF->alpha_h*DEF->Th_g);
        
        //==========================================================================================
        // Hubble term
        //==========================================================================================
        if(DEF->include_Hubble) f[2]+=-Hubble_tot*(1.0+Drho);

        //==========================================================================================
        // convert to redshift
        //==========================================================================================
        for(int i=0; i<3; i++) f[i]/=dz_dt;        

        //==========================================================================================
        // heating from the dissipation of acoustic modes (already dQ/dz except for sign!!!)
        //==========================================================================================
        double Sav=source_Sac_ptr(zn);
        f[1]+=-4.0*rho_g*Sav/z4;        
    }
    else
    {
        if(col==0)
        {
            //======================================================================================
            // heating because of energy injection (here only Xp, NH, etc are needed in DEF)
            //======================================================================================
            double Qdot=qfac*compute_heating_term(zn, *DEF, DEF->alpha_h, DEF->Th_g);
            
            f[0]+=-Qdot*DEF->alpha_h*DEF->Th_g/z3;
            f[2]+= Qdot;
            
            //======================================================================================
            // Compton term
            //======================================================================================
            double Ge=-4.0*rho_g*DEF->tau_C*DEF->Th_g*Drho;
            
            f[1]+=-Ge/z4;
            f[2]+= Ge/(DEF->alpha_h*DEF->Th_g);
            
            //======================================================================================
            // convert to redshift
            //======================================================================================
            double dH_dyX=-0.5*const_me_gr*z3/dz_dt/rho_tot*Hfac;

            for(int i=0; i<3; i++) f[i]*=dH_dyX;        
        }
        
        else if(col==1)
        {
            double dH_dyg=-0.5*const_me_gr*z4/dz_dt/rho_tot*Hfac;

            //======================================================================================
            // heating because of energy injection (here only Xp, NH, etc are needed in DEF)
            //======================================================================================
            double Qdot=qfac*compute_heating_term(zn, *DEF, DEF->alpha_h, DEF->Th_g);
            
            f[0]+=-Qdot*DEF->alpha_h*DEF->Th_g/z3*dH_dyg;
            f[2]+= Qdot*dH_dyg;
            
            //======================================================================================
            // Compton term
            //======================================================================================
            double Ge=-4.0*Drho_g*DEF->tau_C*DEF->Th_g*Drho;
            double dGe_dy_g=-4.0*z4*DEF->tau_C*DEF->Th_g*Drho;
            double dGe_H_drho_g=dGe_dy_g/dz_dt+Ge*dH_dyg;
            
            f[1]+=-dGe_H_drho_g/z4;
            f[2]+= dGe_H_drho_g/(DEF->alpha_h*DEF->Th_g);

            //======================================================================================
            // heating from the dissipation of acoustic modes (already dQ/dz except for sign!!!)
            //======================================================================================
            double Sav=source_Sac_ptr(zn);
            f[1]+=-4.0*Drho_g*Sav/z4;
        }
        
        else if(col==2)
        {
            
            //======================================================================================
            // Compton term
            //======================================================================================
            double dGe_drho_e=-4.0*rho_g*DEF->tau_C*DEF->Th_g;
            
            f[1]+=-dGe_drho_e/z4;
            f[2]+= dGe_drho_e/(DEF->alpha_h*DEF->Th_g);
            
            //======================================================================================
            // Hubble term
            //======================================================================================
            if(DEF->include_Hubble) f[2]+=-Hubble_tot;

            //======================================================================================
            // convert to redshift
            //======================================================================================
            for(int i=0; i<3; i++) f[i]/=dz_dt;        
        }
    }

    return;
}

//==================================================================================================
//
// Solve the thermalization problem for energy release from acoustic modes
//
//==================================================================================================
#include "./define_PDE.CKS.cpp"

//==================================================================================================
//
// PDE setup with Drho not coupling back on photons
//
//==================================================================================================
#include "./define_PDE.nu.cpp"

//==================================================================================================
//
// to include Kernel corrections to Compton scattering
//
//==================================================================================================
#include "./define_PDE.Kernel.cpp"

//==================================================================================================
//==================================================================================================



