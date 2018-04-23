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

int Atomic_approx=0;
double z_crit_atomic=1.0e+5;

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
    
    // default setting
    define_PDE_runflags()
    {
        emission=1;
        escattering=1;
    }
};

define_PDE_runflags def_run;

//--------------------------------------------------------------------------------------------------
// use derivative extrapolation for upper boundary condition at low z [JC, Nov 2017]
//--------------------------------------------------------------------------------------------------
bool derivative_extrapolation=1;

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
    DEF.Hz=DEF.cosm->H(z);
    //
    DEF.t_cos=DEF.cosm->t(z);
    DEF.Ne=DEF.cosm->Ne(z);
    //
    DEF.Np=DEF.cosm->Np(z);
    DEF.NHI=DEF.cosm->N1s(z);
    //
    DEF.NHeI  =DEF.cosm->NHeI(z);
    DEF.NHeII =DEF.cosm->NHeII(z);
    DEF.NHeIII=DEF.cosm->NHeIII(z);
    DEF.NH    =DEF.cosm->NH(z);
    DEF.NHe   =DEF.cosm->NHe(z);
    //
    DEF.tau_C=const_cl*const_sigT*DEF.Ne;
    DEF.alpha_h=1.5*( DEF.Ne + DEF.NH + DEF.NHe);
    DEF.dyg_dlnz=const_kb_mec2*DEF.cosm->TCMB(z)*DEF.tau_C/DEF.Hz;
    
    return;
}

//==================================================================================================
void update_temperatures(double z, vars_PDE_def &DEF, double Drho)
{
    DEF.rho=1.0+Drho;
    DEF.Drho=Drho;
    //
    DEF.Tz=DEF.cosm->TCMB(z);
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
// setup for frequecy-dependent functions to improve performance
//==================================================================================================
void initialze_PDE_def_vars_x(int emission_mode, const vector<double> &xa,
                              vars_PDE_def &DEF, bool show_mess)
{
    if(show_mess) cout << " initialze_PDE_def_vars_x:: entering x-dependent setup." << endl;

    int np=xa.size();
    
    //==============================================================================================
    // set exp(-x) and n_lp(x) etcs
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

    if(emission_mode<0){ def_run.emission=0; }
    else if(emission_mode==0){ DEF.Gaunt=Gaunt_fac_DC_BR; }
    else if(emission_mode==1){ DEF.Gaunt=Gaunt_fac_DC; }
    else if(emission_mode==2){ DEF.Gaunt=Gaunt_fac_BR; }
    else
    { 
        cerr << " initialze_PDE_def_vars_x::Sorry this emission mode does not exist." << endl;
        exit(0);
    }
    
    return;
}

//==================================================================================================
void initialze_PDE_def_vars(int emission_mode,
                            const vector<double> &xa, vector<double> &ya,
                            Cosmos &cosm, inputs_PDE_def &startup,
                            double &Drho_rho, bool Sac_on, bool show_mess)
{
    vars_PDE_def *DEF=&def_PDE_thermalization_Vars;
    
    //==============================================================================================
    // set pointer to Cosmos object, which was initialized outside
    //==============================================================================================
    DEF->cosm=&cosm;

    //==============================================================================================
    // setup for frequency-dependent functions
    //==============================================================================================
    initialze_PDE_def_vars_x(emission_mode, xa, *DEF, show_mess);

    //==============================================================================================
    // for cosmological dissipation problem
    //==============================================================================================
    if(!Sac_on) source_Sac_ptr=source_Sac_zero; //1.58689e-09
    else source_Sac_ptr=source_Sac_heat; 
    
    //==============================================================================================
    // general parameters
    //==============================================================================================
    int heating_mode=startup.heating_mode;
    double zs=startup.zs, ze=startup.ze;
    
    DEF->inputs=startup;

    //==============================================================================================
    // computing derived parameters (as required) and converting variables
    //==============================================================================================
    // annihilation case
    //----------------------------------------------------------------------------------------------
    if(heating_mode==1) { }

    //----------------------------------------------------------------------------------------------
    // decaying particle parameters
    //----------------------------------------------------------------------------------------------
    if(heating_mode==2)
    {
        if(DEF->inputs.f_X==0 || DEF->inputs.z_X <= 0.0)
        {
            cerr << " initialze_PDE_def_vars::check decay parameters "
                 << " f_X = " << DEF->inputs.f_X << " z_X = " << DEF->inputs.z_X << endl;
            exit(1);
        }
        
        DEF->inputs.Gamma_X=1.0/DEF->cosm->t(DEF->inputs.z_X);
    }
    
    //----------------------------------------------------------------------------------------------
    // delta-function energy injection cases in time
    //----------------------------------------------------------------------------------------------
    if(heating_mode==3)
    {
        DEF->inputs.f_h=startup.f_h*pow(1.0+DEF->inputs.z_h, 4); // add factor of (1+z)^4
        // -->
        DEF->inputs.t_h=DEF->cosm->t(DEF->inputs.z_h);
        DEF->inputs.sig_h=0.025*DEF->inputs.t_h;
        DEF->inputs.dzh=fabs(sqrt(2.4e+19/(DEF->inputs.t_h-DEF->inputs.sig_h))-DEF->inputs.z_h);
    }
    
    //----------------------------------------------------------------------------------------------
    // acoustic heating using CKS 2012 approximation for heating rate
    //----------------------------------------------------------------------------------------------
    if(heating_mode==4) { }
    
    //----------------------------------------------------------------------------------------------
    // loaded external heating function. No setting required here
    //----------------------------------------------------------------------------------------------
    if(heating_mode==5) { }
    
    //----------------------------------------------------------------------------------------------
    // constant initial mu case. No extra heating after initial moment
    //----------------------------------------------------------------------------------------------
    if(heating_mode==6)
    {
        DEF->inputs.Drho_rho_inj=Drho_rho=DEF->inputs.mu_in/1.401;
    }
    
    //----------------------------------------------------------------------------------------------
    // for delta-function d(Q/rho)/dz for Greens function case
    //----------------------------------------------------------------------------------------------
    if(heating_mode==7)
    {
        DEF->inputs.t_h=DEF->cosm->t(DEF->inputs.z_h);
        DEF->inputs.sig_h=0.001*DEF->inputs.z_h;
        DEF->inputs.dzh=DEF->inputs.sig_h;
    }

    //----------------------------------------------------------------------------------------------
    // not existing actually
    //----------------------------------------------------------------------------------------------
    if(heating_mode==8) { }
    
    //----------------------------------------------------------------------------------------------
    // for delta-function in N_nu
    //----------------------------------------------------------------------------------------------
    if(heating_mode==9)
    {
        // to keep constant height in DT rescale...
        if(startup.DN_N_inj<0) DEF->inputs.DN_N_inj*=-pow(DEF->inputs.xinj, 2);
        // -->
        DEF->inputs.sig_inj=0.01*DEF->inputs.xinj;
        DEF->inputs.Drho_rho_inj=Drho_rho=G21_Int_pl/G31_Int_pl*DEF->inputs.xinj*DEF->inputs.DN_N_inj;
        
        cout << " N-injection parameters: xinj= " << DEF->inputs.xinj
             << " DN/N= " << DEF->inputs.DN_N_inj << " Drho/rho= " << Drho_rho << endl;
    }
    
    //==============================================================================================
    //
    // other settings that are controlling the solver, are derived or set locally
    //
    //==============================================================================================
    DEF->include_distortion=include_distortion;
    DEF->include_H_DCBR=include_H_DCBR;
    DEF->include_dH_DCBR=include_dH_DCBR;

    //==============================================================================================
    // don't include cooling term when calculating J_function or Greens functions!
    //==============================================================================================
    DEF->include_Hubble=startup.include_Hubble;
    DEF->include_Hubble=(!(heating_mode==6 || heating_mode==7 || heating_mode==9) ? DEF->include_Hubble : 0);
    
    //==============================================================================================
    // compute the initial temperature and rescale if requested
    //==============================================================================================
    double Drho_rho_est=compute_Drho_rho(ze, zs);
    if(Drho_rho==1.0e+300) DEF->inputs.Drho_rho_inj=Drho_rho=Drho_rho_est;
    
    double Tz=DEF->cosm->TCMB(zs), Teff=Tz/pow(1.0+Drho_rho, 0.25), Te;
    
    if(rescale_Tg) {
        DEF->Tg_fac=Teff/Tz;
        Te=Teff;
    }
    else {
        DEF->Tg_fac=1.0;
        Te=Tz;
    }
    
    //==============================================================================================
    //
    // initial spectrum
    //
    //==============================================================================================
    for(int i=0; i<(int)xa.size(); i++) ya[i]=0.0; // no distortion
    
    if(heating_mode==6) // const mu with x==xe
    {
        double mu_in=startup.mu_in;
        Teff=Tz/pow(1.-1.110626535*mu_in + 0.7599088773*mu_in*mu_in, 0.25); // 2. order approx
        DEF->Tg_fac=Teff/Tz;
        Te=Tz;

        for(int i=0; i<(int)xa.size(); i++)
        {
            double xe=DEF->Tg_fac*xa[i];
            // Dn = 1/[exp(xe+mu)-1] - 1/[exp(x)-1]
            ya[i]=( exp(-mu_in)/one_minus_exp_mx(xe+mu_in)-exp(xe-xa[i])/one_minus_exp_mx(xa[i]) )*exp(-xe);
        }
    }
    
    if(heating_mode==9) // injection at x0 using a narrow Gaussian
    {
        double xinj=DEF->inputs.xinj, sig_inj=DEF->inputs.sig_inj;
        double DN_inj=G21_Int_pl*DEF->inputs.DN_N_inj;
        
        for(int i=0; i<(int)xa.size(); i++)
        {
            double x=xa[i];
            ya[i]=DN_inj/pow(x, 2)*Gaussian(x, xinj, sig_inj);
        }
        
        cout << " Dn_max= " << DN_inj/pow(xinj, 2) * Gaussian(xinj, xinj, sig_inj) << endl;
    }
    
    //==============================================================================================
    //
    // update simple functions and starting values for solver
    //
    //==============================================================================================
    update_densities(zs, *DEF);        
    update_temperatures(zs, *DEF, Te/Tz/DEF->Tg_fac-1.0);        
    
    DEF->Tg_in=Teff/(1.0+zs);
    DEF->Tg_rho_in=Teff/(1.0+zs);
    DEF->Tg_N_in=Teff/(1.0+zs)*pow(1.0+DEF->inputs.DN_N_inj, 1.0/3.0);
    
    DEF->DT_Tg_shift_tot=0.0;     // cumulative temperature shift (initially == 0)
    DEF->DTg_Tz_in=-0.25*Drho_rho;
    DEF->DTg_rho_Tz_in=-0.25*Drho_rho;
    DEF->DTg_N_Tz_in=DEF->inputs.DN_N_inj/3.0-Drho_rho/4.0;
    
    DEF->yg_temp = DEF->Th_g*DEF->tau_C/(1.0+zs)/DEF->Hz;
    DEF->ye_temp = DEF->rho*DEF->yg_temp;
    DEF->Dye_temp= DEF->Drho*DEF->yg_temp;
    DEF->ye=DEF->Dye=DEF->yg=0.0;

    DEF->rho_old=DEF->rho;
    DEF->rho_pre=-1.0e+300;
    DEF->z_pre=-1.0;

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
    
    //==============================================================================================
    // display input variables and derived parameters as needed
    //==============================================================================================
    //DEF->inputs.show_inputs_PDE_def();
    //exit(0);
    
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
    double Tz=DEF->Tz, Tg_old=DEF->Tg, Teff=define_PDE::Get_Tg_eff_N();
    double DTref_Tg=define_PDE::Get_DTg_eff_N()/Tg_old;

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
namespace define_PDE
{
double Get_Te() { return def_PDE_thermalization_Vars.Te; }

double Get_Tz() { return def_PDE_thermalization_Vars.Tz; }

double Get_Tg() { return def_PDE_thermalization_Vars.Tg; }

double Get_Te_Tg() { return Get_Te()/Get_Tg(); } // == Te/Tg

double Get_Tg_fac() { return def_PDE_thermalization_Vars.Tg_fac; }

//==================================================================================================
// effective temperature with respect to rho
//==================================================================================================
double Get_Tg_eff_rho() {return Get_Tg()*pow(1.0+Get_DG31_G31(), 0.25);}

//==================================================================================================
// effective temperature with respect to N
//==================================================================================================
double Get_Tg_eff_N() {return Get_Tg()*pow(1.0+Get_DG21_G21(), 1.0/3.0);}

double Get_DTg_eff_N() // JC mod May, 2015
{
    double del=Get_DG21_G21();
    
    if(fabs(del) < 1.0e-4)
        return Get_Tg()*del/3.0*( 1.0-del*(1.0/3.0-del*(5.0/27.0-10.0/81.0*del)) );
    
    return Get_Tg()*( pow(1.0+del, 1.0/3.0)-1.0 );
}

//==================================================================================================
// integrals over numerical solution
//==================================================================================================
// fractional number density in current distortion
double Get_DG21_G21() { return def_PDE_thermalization_Vars.DG21/G21_Int_pl; }

// fractional energy density in current distortion
double Get_DG31_G31() { return def_PDE_thermalization_Vars.DG31/G31_Int_pl; }

// fractional energy density in current distortion ONLY
double Get_Drho_rho_d() { return (3.0*Get_DG31_G31()-4.0*Get_DG21_G21())/3.0; }

// effective chemical potential mu=(3 DE_E-4DN_N)/kappa^c
double Get_mueff() { return (3.0*Get_DG31_G31()-4.0*Get_DG21_G21())/kappa_Int_pl; }

//==================================================================================================
// y-parameters
//==================================================================================================
// == int The * Ne sigT c dt
double Get_ye() { return def_PDE_thermalization_Vars.ye; }

// == int (The-Thg) * Ne sigT c dt
double Get_Dye() { return def_PDE_thermalization_Vars.Dye; }

// == int Thg * Ne sigT c dt
double Get_yg() { return def_PDE_thermalization_Vars.yg; }

// == Thg * Ne sigT c / H
double Get_dyg_dlnz() { return def_PDE_thermalization_Vars.dyg_dlnz; }

// JC mod Oct 14th, 2013: this is more accurate
double Get_Drhoe() { return def_PDE_thermalization_Vars.Drho; }

//==================================================================================================
// densities
//==================================================================================================
double Get_Np() { return def_PDE_thermalization_Vars.Np; }
double Get_NHeII(){ return def_PDE_thermalization_Vars.NHeII; }
double Get_NHeIII(){ return def_PDE_thermalization_Vars.NHeIII; }

//==================================================================================================
// initial energy and number densities of photons etc
//==================================================================================================
double Get_Tg_i() { return def_PDE_thermalization_Vars.Tg_in; }
double Get_Tg_rho_i() { return def_PDE_thermalization_Vars.Tg_rho_in; }
double Get_Tg_N_i() { return def_PDE_thermalization_Vars.Tg_N_in; }
double Get_DTg_Tz_i() { return def_PDE_thermalization_Vars.DTg_Tz_in; }
double Get_DTg_rho_Tz_i() { return def_PDE_thermalization_Vars.DTg_rho_Tz_in; }
double Get_DTg_N_Tz_i() { return def_PDE_thermalization_Vars.DTg_N_Tz_in; }
double Get_DT_Tg_shift_tot() { return def_PDE_thermalization_Vars.DT_Tg_shift_tot; }

//==================================================================================================
// emission term
//==================================================================================================
vector<double> & Get_Kx() { return def_PDE_thermalization_Vars.K_x; }
}

//==================================================================================================
// pointer to PDE data
//==================================================================================================
const inputs_PDE_def& Get_inputs_PDE_Data(){ return def_PDE_thermalization_Vars.inputs; }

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
    //compute_sigma_atomic(z, *(V.cosm), V.inputs.nShells, xi, V.Tg, V.Te, V.inputs.bb_trans, V.inputs.fb_trans, sigma, 1);
    compute_sigmaLyc_atomic(z, *(V.cosm), V.inputs.nShells, xi, V.Tg, V.Te, sigma, 1);
    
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
    vars_PDE_def *DEF=&def_PDE_thermalization_Vars;

    //==============================================================================================
    // emission and absorption term only
    //==============================================================================================
    if(def_run.emission && !def_run.escattering) 
        add_photon_emission(z, *DEF, xi, Ai, Bi, Ci, Di);
    
    //==============================================================================================
    // electron scattering only
    //==============================================================================================
    if(!def_run.emission && def_run.escattering) 
        add_electron_scattering(z, *DEF, xi, Ai, Bi, Ci, Di);
    
    //==============================================================================================
    // both on emission and absorption and electron scattering
    //==============================================================================================
    if(def_run.emission && def_run.escattering) 
        add_emission_e_scat(z, *DEF, xi, Ai, Bi, Ci, Di);
//        add_emission_e_scat_linearized(z, *DEF, xi, Ai, Bi, Ci, Di);

    //==============================================================================================
    // add effect of atomic transitions purely using Ne NH c sig_at [1-n {exp(xe)-1} ] term
    //==============================================================================================
    if(DEF->inputs.include_Atomic_Source_term && Atomic_approx==1 && z < z_crit_atomic)
        add_photon_emission_atomic(z, *DEF, xi, Ci, Di);
    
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

        if(DEF.inputs.include_Atomic_Source_term==1 && Atomic_approx==1 && z < z_crit_atomic)
        {
            double Hatomic=compute_T_atomic(z, xi, yi, PDE_D.LG.Int_li, DEF.phi, DEF.inputs.nShells, DEF);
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
        if(DEF->inputs.include_Atomic_Source_term && Atomic_approx==2 && z<z_crit_atomic)
        {
            cout << " adding atomic transistions " << endl;
            vector<double> dnx_dz(xi.size());
            compute_source_terms_atomic(z, *(DEF->cosm), DEF->inputs.nShells, xi, yi,
                                        DEF->Tg, DEF->Te,
                                        DEF->inputs.bb_trans, DEF->inputs.fb_trans,
                                        xi, dnx_dz);
            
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
        
        if(DEF->inputs.include_Atomic_Source_term && z<z_crit_atomic)
        {
            vector<double> dnx_dz(xi.size());
            
            cout << xi.size() << " " << neq << endl;
            compute_source_terms_atomic(z, *(DEF->cosm), V.inputs.nShells, xi, yi,
                                        DEF->Tg, DEF->Te,
                                        DEF->inputs.bb_trans, DEF->inputs.fb_trans,
                                        xi, dnx_dz);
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
    
    double rho_tot_0=DEF->cosm->rho_tot(zn);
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



