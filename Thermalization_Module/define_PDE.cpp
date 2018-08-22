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
//
//==================================================================================================
// 22.08.2018: added Ly-c absorption switch
// 02.08.2018: added control of Te cooling terms and buffer region for emission / scatt integrals
// 29.05.2018: tidied up code into sub-files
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
#include "Reionization.Recfast.h"

//==================================================================================================
// for atomic source term
//==================================================================================================
#include "define_PDE_Atomic_Source_term.h"

int Atomic_approx=1;
double z_crit_atomic=1.0e+6;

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
    
    //----------------------------------------------------------------------------------------------
    // use derivative extrapolation for upper boundary condition at low z [JC, Nov 2017]
    //----------------------------------------------------------------------------------------------
    bool derivative_extrapolation;
    
    //----------------------------------------------------------------------------------------------
    // these are settings for temperature evolution equation
    //----------------------------------------------------------------------------------------------
    bool include_distortion_Te_cooling, include_H_DCBR, include_dH_DCBR, rescale_Tg;
    
    int indbuf_low, indbuf_high;

    // default setting
    define_PDE_runflags()
    {
        emission=1;
        escattering=1;
        
        derivative_extrapolation=1; // derivative extrapolation
        
        include_distortion_Te_cooling=1;
        include_H_DCBR=1;
        include_dH_DCBR=1;
        rescale_Tg=1;
        
        // for compton scattering integrals
        indbuf_low=1;
        indbuf_high=1;
    }
};

define_PDE_runflags defs_run;

vars_PDE_def def_PDE_thermalization_Vars;

//==================================================================================================
// pointer to PDE data
//==================================================================================================
const inputs_def_PDE& Get_inputs_def_PDE(){ return def_PDE_thermalization_Vars.inputs; }
const initial_def_PDE_vars& Get_initial_def_PDE(){ return def_PDE_thermalization_Vars.inputs.initial;}
const derived_def_PDE_vars& Get_derived_def_PDE(){ return def_PDE_thermalization_Vars.inputs.derived;}

//==================================================================================================
//
// add photon injection functionality for decaying particles (depends on lifetime and abundance)
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_photon_injection_decay.cpp"

//==================================================================================================
//
// add effect of Ly-continuua
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_Ly_continuua.cpp"

//==================================================================================================
//
// Functions related to energy release terms
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_heating.cpp"

//==================================================================================================
//
// routines to allow update of local runtime variables and access values
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_variable_access_and_update.cpp"

//==================================================================================================
//
// Initialization routines
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_initialization.cpp"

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
        double x=xi[k], xi_T=V.phi*V.Fx.xi_x[k];
        double D_x=kappa_electron_sc*x*x;

        Ai[k]+= D_x;
        Bi[k]+= D_x * (4.0/x+xi_T);
        Ci[k]+= D_x * xi_T * (4.0/x+V.Fx.dlnxi_dx[k]);
        Di[k]+=-D_x * V.Dphi * V.Fx.chi_x[k] * (4.0/x-V.Fx.xi_x[k]);
    }       
    
    return;
}

//==================================================================================================
void add_electron_scattering_linearized(double z, vars_PDE_def &V,
                                        const vector<double> &xi,
                                        vector<double> &Ai, vector<double> &Bi,
                                        vector<double> &Ci, vector<double> &Di)
{
    double kappa_electron_sc=-V.tau_C/V.Hz/(1.0+z)*V.Th_z;
    
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<(int)xi.size(); k++)
    {
        double x=xi[k], D_x=kappa_electron_sc*x*x;
        
        Ai[k]+= D_x;
        Bi[k]+= D_x * (4.0/x+V.Fx.xi_x[k]);
        Ci[k]+= D_x * V.Fx.xi_x[k] * (4.0/x+V.Fx.dlnxi_dx[k]);
        Di[k]+=-D_x * V.Dphi * V.Fx.chi_x[k] * (4.0/x-V.Fx.xi_x[k]);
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
                         vector<double> &Ci, vector<double> &Di)
{
    double kappa_emission=-V.tau_C/V.Hz/(1.0+z);
    
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
    for(int k=0; k<(int)xi.size(); k++) 
    {
        double x=xi[k];
        V.K_x[k]=V.Gaunt(x, V.Tg, V.Te, V.Np, V.NHeII, V.NHeIII);
        double D_x=kappa_emission*V.K_x[k]/pow(x, 3);

        Ci[k]+= -D_x * one_minus_exp_mx(V.phi *x);
        Di[k]+= -D_x * one_minus_exp_mx(V.Dphi*x) * V.Fx.exp_mx[k] / V.Fx.one_m_exp_mx[k];
        //-------------------------------------------------------------
        // alternative way of writing this for small Dxe/xe (CKS2012)
        //Di[k]+=-D_x * (-V.Fx.chi_x[k]*x) * one_minus_exp_mx(-xi[k]) * V.Drho;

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
void add_photon_emission_linearized(double z, vars_PDE_def &V,
                                    const vector<double> &xi,
                                    vector<double> &Ci, vector<double> &Di)
{
    double kappa_emission=-V.tau_C/V.Hz/(1.0+z);
    
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<(int)xi.size(); k++)
    {
        double x=xi[k];
        V.K_x[k]=V.Gaunt(x, V.Tg, V.Tg, V.Np, V.NHeII, V.NHeIII);
        double D_x=kappa_emission*V.K_x[k]/pow(x, 3);
        
        Ci[k]+= D_x * (-V.Fx.one_m_exp_mx[k]);
        Di[k]+= D_x * (-V.Dphi*x) * V.Fx.exp_mx[k] / V.Fx.one_m_exp_mx[k];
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
    const initial_def_PDE_vars iV=Get_initial_def_PDE();

    compute_Lyc_terms_atomic(z, *(V.cosm), iV.nShells, 1, xi, V.Tg, V.Te, Ci, Di);
    
    if(iV.include_HeII)
        compute_Lyc_terms_atomic(z, *(V.cosm), iV.nShells, 2, xi, V.Tg, V.Te, Ci, Di);
    
    return;
    
    double kappa_emission=-V.tau_C/V.Hz/(1.0+z);
    
    vector<double> sigma(xi.size());
    //compute_sigma_atomic(z, *(V.cosm), iV.nShells, xi, V.Tg, V.Te, iV.bb_trans, iV.initial.fb_trans, sigma, 1);
    compute_sigmaLyc_atomic(z, *(V.cosm), iV.nShells, xi, V.Tg, V.Te, sigma, 1);
    
    for(int k=0; k<(int)xi.size(); k++)
    {
        double x=xi[k];
        double D_x=kappa_emission*sigma[k]*V.NH;   // == Ne Nc sig_i exp(-xe) * [ -c / [H (1+z)] ]
        
        Ci[k]+= D_x * one_minus_exp_mx(-V.phi*x);
        Di[k]+= D_x * one_minus_exp_mx(-V.Dphi*x) / V.Fx.one_m_exp_mx[k];
    }
    
    return;
}

//==================================================================================================
//
// boundary condition setup
//
//==================================================================================================
void compute_boundary_condition_BB_Te(int neq, int i,
                                      const vars_PDE_def &DEF,
                                      const vector<double> &xi,
                                      const vector<double> &yi,
                                      double *f, int col)
{
    //==========================================================================================
    // boundary condition using blackbody at Te
    //==========================================================================================
    if(col==i) f[i]=-1.0;
    else if(col==neq-1)
    {
        // dne/dDrho == exp(xe)/(exp(xe)-1)^2 * xe * phi
        double xe=xi[i]*DEF.phi, exp_mxe=exp(-xe);
        f[i]=xe*DEF.phi*exp_mxe/pow(one_minus_exp_mx(xe), 2);
    }
    else if(col<0)
    {
        double xlp=xi[i], exp_mxe=exp(-xlp*DEF.phi);
        //means: y =( exp_mxe-exp_mx )/(1.0-exp_mx)/(1.0-exp_mxe);
        double y_b=exp_mxe*one_minus_exp_mx(-xlp*DEF.Dphi)
                    /one_minus_exp_mx(xlp)/one_minus_exp_mx(xlp*DEF.phi);
        
        f[i]=y_b-yi[i];
    }
    
    return;
}

//==================================================================================================
void compute_boundary_condition_Flux(int neq, int i,
                                     const vars_PDE_def &DEF,
                                     const vector<double> &xi,
                                     const vector<double> &yi,
                                     const PDE_Stepper_Data &PDE_D,
                                     double *f, int col)
{
    //==========================================================================================
    // boundary condition using dDn/dx + phi * Dn * (1+2 n_0) + DTe/Te * zeta == 0
    //------------------------------------------------------------------------------------------
    // here xi == 2 n_0+1 and zeta = dxi_dx/2 and DTe/Te = - Dphi
    //==========================================================================================
    int offset=0;
    if(i>0) offset=4;
    
    if(col==i) f[i]=DEF.phi+PDE_D.LG.dli_dx[i][0+offset]/DEF.Fx.xi_x[i];
    else if(col==i+0-offset) f[i]=PDE_D.LG.dli_dx[i][0]/DEF.Fx.xi_x[i+0-offset];
    else if(col==i+1-offset) f[i]=PDE_D.LG.dli_dx[i][1]/DEF.Fx.xi_x[i+1-offset];
    else if(col==i+2-offset) f[i]=PDE_D.LG.dli_dx[i][2]/DEF.Fx.xi_x[i+2-offset];
    else if(col==i+3-offset) f[i]=PDE_D.LG.dli_dx[i][3]/DEF.Fx.xi_x[i+3-offset];
    else if(col==i+4-offset) f[i]=PDE_D.LG.dli_dx[i][4]/DEF.Fx.xi_x[i+4-offset];
    else if(col==neq-1)
    {
        // dphi/dDrho=-phi^2
        f[i] =-yi[i]*DEF.phi*DEF.phi;
        // dDphi/dDrho=1/rho^2
        f[i]+=-DEF.Fx.dlnxi_dx[i]/2.0 / DEF.rho / DEF.rho;
    }
    else if(col<0)
    {
        f[i] =yi[i]*DEF.phi;
        for(int m=0; m<5; m++) f[i]+=PDE_D.LG.dli_dx[i][m]/DEF.Fx.xi_x[i]*yi[i+m-offset];
        f[i]+=-DEF.Dphi*DEF.Fx.dlnxi_dx[i]/2.0;
        
//        // use time-derivative of rho to close boundary condition
//        DEF.drho_dy_u=-DEF.Hz*(1.0+z)/DEF.Th_e/DEF.tau_C*f[neq-1];
//        f[ku]+=(DEF.Fx.n_plx[ku]+yi[ku])*DEF.phi*DEF.drho_dy_u/xi[ku]/DEF.Fx.xi_x[ku];
    }
    
    return;
}

//==================================================================================================
void compute_boundary_condition_derivative_extrapol(const vector<double> &xi,
                                                    const vector<double> &yi,
                                                    double *f, int col)
{
    //==========================================================================================
    // use derivative to smoothly extrapolate
    //==========================================================================================
    int nx=xi.size();
    if(col==nx-1) f[nx-1]=-1.0;
    else if(col==nx-2) f[nx-1]=1.0+(xi[nx-1]-xi[nx-2])/(xi[nx-2]-xi[nx-3]);
    else if(col==nx-3) f[nx-1]=   -(xi[nx-1]-xi[nx-2])/(xi[nx-2]-xi[nx-3]);
    else if(col<0)
    {
        double y_b=yi[nx-2]+(yi[nx-2]-yi[nx-3])*(xi[nx-1]-xi[nx-2])/(xi[nx-2]-xi[nx-3]);
        f[nx-1]=y_b-yi[nx-1];
    }
    
    return;
}

//==================================================================================================
void compute_boundary_condition_value(double y_val,
                                      const vector<double> &xi,
                                      const vector<double> &yi,
                                      double *f, int col)
{
    //==========================================================================================
    // use given value
    //==========================================================================================
    int nx=xi.size();
    if(col==nx-1) f[nx-1]=-1.0;
    else if(col<0) f[nx-1]=y_val-yi[nx-1];
    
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
    vars_PDE_def &DEF=def_PDE_thermalization_Vars;

    //==============================================================================================
    // reset everything
    //==============================================================================================
    for(int k=0; k<(int)xi.size(); k++) Ai[k]=Bi[k]=Ci[k]=Di[k]=0.0;

    //==============================================================================================
    // select standard scattering and emission combinations
    //==============================================================================================

    //----------------------------------------------------------------------------------------------
    // DC and ff terms
    //----------------------------------------------------------------------------------------------
    //if(defs_run.emission) add_photon_emission_linearized(z, DEF, xi, Ci, Di);
    if(defs_run.emission) add_photon_emission(z, DEF, xi, Ci, Di);

    //----------------------------------------------------------------------------------------------
    // electron scattering
    //----------------------------------------------------------------------------------------------
    //if(defs_run.escattering) add_electron_scattering_linearized(z, DEF, xi, Ai, Bi, Ci, Di);
    if(defs_run.escattering) add_electron_scattering(z, DEF, xi, Ai, Bi, Ci, Di);

    //==============================================================================================
    // select additional scattering terms or source functions
    //==============================================================================================

    //----------------------------------------------------------------------------------------------
    // add effect of Ly-c absorption only
    //----------------------------------------------------------------------------------------------
    if(Get_initial_def_PDE().include_Lyc_absorption) add_Lyc_absorption(z, DEF, xi, Ci);

    //----------------------------------------------------------------------------------------------
    // add effect of atomic transitions purely using Ne NH c sig_at [1-n {exp(xe)-1} ] term
    //----------------------------------------------------------------------------------------------
    if(Get_initial_def_PDE().include_Atomic_Source_term && Atomic_approx==1 && z < z_crit_atomic)
        add_photon_emission_atomic(z, DEF, xi, Ci, Di);
    
    //----------------------------------------------------------------------------------------------
    // add photon injection for decaying particles (depends on lifetime and abundance)
    //----------------------------------------------------------------------------------------------
    if(Get_initial_def_PDE().include_photon_injection_decay)
       add_photon_injection_decaying_particle(z, DEF, xi, Ai, Bi, Ci, Di);
    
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
    double drho_dt=compute_heating_term(z, DEF, DEF.alpha_h, DEF.Th_g);

    //==============================================================================================
    // Compton term
    //==============================================================================================
    double rho_g=compute_rho_g(DEF.Tg), Drho_eq=0.0;

    if(defs_run.include_distortion_Te_cooling)
    {
        double Teq;
        compute_Te_eq_and_Integrals(xi, yi, PDE_D.LG.Int_li, DEF.Fx.xi_x,
                                    DEF.Tg, DEF.G31, DEF.DG31, DEF.DG21,
                                    DEF.I4, DEF.DI4, Teq);
        
        rho_g=compute_rho_g(DEF.Tg, DEF.G31);
        Drho_eq=(0.25*DEF.DI4-DEF.DG31)/DEF.G31;
    }
    
    double L_C=4.0*rho_g*DEF.tau_C/DEF.alpha_h;

    drho_dt+=L_C*(Drho_eq-DEF.Drho);
    
    //==============================================================================================
    // Hubble term
    //==============================================================================================
    if(DEF.inputs.initial.include_Hubble) drho_dt+=-DEF.Hz*DEF.rho;
    
    //==============================================================================================
    // photon emission cooling / heating
    //==============================================================================================
    double dDI_dt=0.0; // == int x^3 dn_dt dx

    //----------------------------------------------------------------------------------------------
    // Bremsstrahlung & DC cooling
    //----------------------------------------------------------------------------------------------
    if(defs_run.emission && defs_run.include_H_DCBR)
        dDI_dt+=compute_TDC_BR(xi, yi, PDE_D.LG.Int_li, DEF.phi, DEF);

    //----------------------------------------------------------------------------------------------
    // Atomic cooling processes
    //----------------------------------------------------------------------------------------------
    // CAREFULLY CHECK DEFINITION AGAIN
    //if(Get_initial_def_PDE().include_Atomic_Source_term && Atomic_approx==1 && z < z_crit_atomic)
    //    dDI_dt+=compute_T_atomic(z, xi, yi, PDE_D.LG.Int_li, DEF.phi, DEF.inputs.nShells, DEF);

    //----------------------------------------------------------------------------------------------
    // add Ly-c heating term
    //----------------------------------------------------------------------------------------------
    if(Get_initial_def_PDE().include_Lyc_absorption)
       dDI_dt+=compute_dDI_dt_Lyc_absorption(z, DEF, xi, yi, PDE_D.LG.Int_li);

    //----------------------------------------------------------------------------------------------
    // convert int x^3 dn_dt dx to drho/dt
    //----------------------------------------------------------------------------------------------
    drho_dt+=-L_C/(4.0*DEF.G31*DEF.Th_g) * dDI_dt;

    //==============================================================================================
    // return result after converting to redshift
    //==============================================================================================
    drho_dz=-drho_dt/((1.0+z)*DEF.Hz);
        
    //==============================================================================================
    // add some heating terms like in Recfast++ module...
    //==============================================================================================
    double fvec[3];
    evaluate_reionization_terms(z, DEF.Hz, DEF.Np/DEF.NH, DEF.NHeII/DEF.NH, 0.0, 0.0, fvec);
    
    drho_dz+=fvec[2]/DEF.Tg;
    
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
                       double &d2rho_dzdrho)
{
    //==============================================================================================
    // Compton term
    //==============================================================================================
    double rho_g=compute_rho_g(DEF.Tg);
    
    if(defs_run.include_distortion_Te_cooling)
    {
        double Teq;
        compute_Te_eq_and_Integrals(xi, yi, PDE_D.LG.Int_li, DEF.Fx.xi_x,
                                    DEF.Tg, DEF.G31, DEF.DG31, DEF.DG21,
                                    DEF.I4, DEF.DI4, Teq);

        rho_g=compute_rho_g(DEF.Tg, DEF.G31);
    }

    double L_C=4.0*rho_g*DEF.tau_C/DEF.alpha_h;
    
    double d2rho_dtdrho=-L_C;
    
    //==============================================================================================
    // Hubble term
    //==============================================================================================
    if(DEF.inputs.initial.include_Hubble) d2rho_dtdrho+=-DEF.Hz;
    
    //==============================================================================================
    // photon emission cooling / heating
    //==============================================================================================
    double d2DI_dtdrho=0.0; // == int x^3 d2n_dtdrho dx
    
    //----------------------------------------------------------------------------------------------
    // Bremsstrahlung & DC cooling
    //----------------------------------------------------------------------------------------------
    if(defs_run.emission && defs_run.include_H_DCBR && defs_run.include_dH_DCBR)
        d2DI_dtdrho+=compute_TDC_BR_drho(xi, yi, PDE_D.LG.Int_li, DEF);
        //double dte=compute_TDC_BR_drho_linearized(xi, yi, PDE_D.LG.Int_li, DEF);
        //cout << " " << dHDCBR << " " << dte << endl;

    //----------------------------------------------------------------------------------------------
    // Atomic cooling processes
    //----------------------------------------------------------------------------------------------
    // CAREFULLY CHECK DEFINITION AGAIN
    //if(Get_initial_def_PDE().include_Atomic_Source_term && Atomic_approx==1 && z < z_crit_atomic)
    //    d2DI_dtdrho+=compute_T_atomic(z, xi, yi, PDE_D.LG.Int_li, DEF.phi, DEF.inputs.nShells, DEF);
    
    //----------------------------------------------------------------------------------------------
    // add Ly-c heating term
    //----------------------------------------------------------------------------------------------
    if(Get_initial_def_PDE().include_Lyc_absorption)
        d2DI_dtdrho+=compute_d2DI_dtdrho_Lyc_absorption(z, DEF, xi, yi, PDE_D.LG.Int_li);
    
    //----------------------------------------------------------------------------------------------
    // convert int x^3 d2n_dtdrho dx to drho/dt
    //----------------------------------------------------------------------------------------------
    d2rho_dtdrho+=-L_C/(4.0*DEF.G31*DEF.Th_g) * d2DI_dtdrho;

    //==============================================================================================
    // return result after converting to redshift
    //==============================================================================================
    d2rho_dzdrho=-d2rho_dtdrho/((1.0+z)*DEF.Hz);

    return;
}

//==================================================================================================
void electron_kernel_corr_func(double z, const vars_PDE_def &V,
                               const vector<double> &xi, const vector<double> &yi,
                               double xKmin, double xKmax,
                               vector<double> &corr_v);

//==================================================================================================
void PDE_CODE_def(int neq, double z,
                  const vector<double> &xi, 
                  vector<double> &yi, 
                  double Drho,
                  PDE_Stepper_Data &PDE_D,
                  double *f, int col)
{
    vars_PDE_def &DEF=def_PDE_thermalization_Vars;
    const initial_def_PDE_vars iV=Get_initial_def_PDE();
    int nx=xi.size();

    //==============================================================================================
    // switch off DC emission at very late times
    //==============================================================================================
    if(z<2.0e+3 && (iV.emission_mode==0 || iV.emission_mode==2)) DEF.Gaunt=Gaunt_fac_BR;
    
    //==============================================================================================
    // update time-dependent variables 
    //==============================================================================================
    if(DEF.rho_pre!=1.0+Drho || DEF.z_pre!=z)
    {
        DEF.rho_pre=1.0+Drho;
        DEF.z_pre=z;
        //
        update_densities(z, DEF);
        update_temperatures(z, DEF, Drho);
        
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
    //
    // choose with type of boundary condition
    //
    //==============================================================================================
    int l_bound_D=0;    // 0: n=ne; 1: Flux condition
    int u_bound_D=1;    // 0: n=ne; 1: Flux condition, 2: derivative-extrapolation
    
    //if(!Get_initial_def_PDE().include_photon_injection_decay)
    u_bound_D=(z<1200.0 && defs_run.derivative_extrapolation ? 2 : u_bound_D);
    //u_bound_D=(iV.x_dec/(1.0+z)<xi.back() ? 1 : 3);
    if(iV.include_photon_injection_decay && xi.back()>500.0) u_bound_D=3;
    double y_up=1.0e-300;
    
    //==============================================================================================
    // set boundary condition [they are always required and only affect f[0] and f[nx-1]
    //==============================================================================================
    if(l_bound_D==0) compute_boundary_condition_BB_Te(neq, 0, DEF, xi, yi, f, col);
    else if(l_bound_D==1) compute_boundary_condition_Flux(neq, 0, DEF, xi, yi, PDE_D, f, col);
    else throw_error("PDE_CODE_def", "lower boundary condition invalid", -1);
    
    if(u_bound_D==0) compute_boundary_condition_BB_Te(neq, nx-1, DEF, xi, yi, f, col);
    else if(u_bound_D==1) compute_boundary_condition_Flux(neq, nx-1, DEF, xi, yi, PDE_D, f, col);
    else if(u_bound_D==2) compute_boundary_condition_derivative_extrapol(xi, yi, f, col);
    else if(u_bound_D==3) compute_boundary_condition_value(y_up, xi, yi, f, col);
    else throw_error("PDE_CODE_def", "upper boundary condition invalid", -1);
    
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
        for(int i=1; i<nx-1; i++)
        {
            f[i] =PDE_D.ddyi[i];
            f[i]+=PDE_D.dyi [i];
            f[i]+=PDE_D.Ci  [i]*yi[i];
            f[i]+=PDE_D.Di  [i];
        } 
        
        //==========================================================================================
        // ODE for Drho
        //==========================================================================================
        def_drho_dz_f(z, xi, yi, DEF, PDE_D, f[neq-1]);

        //==========================================================================================
        // add atomic emission and absorption term
        //==========================================================================================
        if(iV.include_Atomic_Source_term && Atomic_approx==2 && z<z_crit_atomic)
        {
            cout << " adding atomic transistions " << endl;
            vector<double> dnx_dz(nx);
            compute_source_terms_atomic(z, *(DEF.cosm), iV.nShells, xi, yi,
                                        DEF.Tg, DEF.Te,
                                        iV.bb_trans, iV.fb_trans,
                                        xi, dnx_dz, DEF.b1s_HI, DEF.b1s_HeII);
            
            for(int i=1; i<nx-1; i++) f[i]+=dnx_dz[i];
        }

        //==========================================================================================
        // add Compton Kernel corrections
        //==========================================================================================
        if(include_Kernel && defs_run.escattering && z<4.8e+6 && z>1.0e+5)
        {
            double xKmin=0.0001, xKmax=50.0;
            vector<double> corr_v(nx);
            electron_kernel_corr_func(z, DEF, xi, yi, xKmin, xKmax, corr_v);
            
            //add_electron_scattering(z, DEF, xi, PDE_D.Ai, PDE_D.Bi, PDE_D.Ci, PDE_D.Di);
            
            int sel=1000;
            cout << corr_v[sel] << " " << PDE_D.ddyi[sel]+PDE_D.dyi[sel]+PDE_D.Ci[sel]*yi[sel]+PDE_D.Di[sel] << endl;
            
            // add Kernel description and remove Kompaneetz terms
            for(int i=1; i<nx-1; i++)
                if(xi[i]>xKmin && xi[i]<xKmax)
                    f[i]+=corr_v[i]; //-(PDE_D.ddyi[i]+PDE_D.dyi[i]+PDE_D.Ci[i]*yi[i]+PDE_D.Di[i]);

            // restore state of A, B, C, D arrays
            //def_thermalization(z, xi, PDE_D.Ai, PDE_D.Bi, PDE_D.Ci, PDE_D.Di);
        }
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
        
        if(iV.include_Atomic_Source_term && z<z_crit_atomic)
        {
            vector<double> dnx_dz(nx);
            
            cout << nx << " " << neq << endl;
            compute_source_terms_atomic(z, *(DEF.cosm), iV.nShells, xi, yi,
                                        DEF.Tg, DEF.Te,
                                        iV.bb_trans, iV.fb_trans,
                                        xi, dnx_dz, DEF.b1s_HI, DEF.b1s_HeII);
        }
    }
*/
    //==============================================================================================
    //
    // jacobian evaluation mode
    //
    //==============================================================================================
    else if(col==0)
    {
        f[1]=PDE_D.Ai[1]*PDE_D.LG.d2li_d2x[1][0]
            +PDE_D.Bi[1]*PDE_D.LG.dli_dx  [1][0];
        
        f[2]=PDE_D.Ai[2]*PDE_D.LG.d2li_d2x[2][0]
            +PDE_D.Bi[2]*PDE_D.LG.dli_dx  [2][0];
    }
    //==============================================================================================
    else if(1<=col && col<=4)
    {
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
        f[col-1]=PDE_D.Ai[col-1]*PDE_D.LG.d2li_d2x[col-1][4]
                +PDE_D.Bi[col-1]*PDE_D.LG.dli_dx  [col-1][4];
        f[col-2]=PDE_D.Ai[col-2]*PDE_D.LG.d2li_d2x[col-2][4]
                +PDE_D.Bi[col-2]*PDE_D.LG.dli_dx  [col-2][4];
    }
    //==============================================================================================
    else if(col==neq-1)
    {
        double kap=-DEF.tau_C/(1.0+z)/DEF.Hz;

#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif
        for(int ind=1; ind<neq-2; ind++) // !! do not include boundary terms here !!
        {
            double x2=pow(xi[ind], 2);
            
            if(defs_run.escattering)
            {
                f[ind]+=PDE_D.ddyi[ind];
                f[ind]+=4.0/xi[ind]*PDE_D.dyi[ind];
                f[ind]+=DEF.Fx.chi_x[ind]*(4.0/xi[ind]-DEF.Fx.xi_x[ind]);
                f[ind]*=DEF.Th_g*kap*x2;
            }
            
            if(defs_run.emission)
            {
                //==================================================================================
                // derivative of K_x_p_exp_xe
                //==================================================================================
                double drho=DEF.rho*1.0e-8;
                // x+dx
                double K_x_p=DEF.Gaunt(xi[ind], DEF.Tg, DEF.Te+drho*DEF.Tg,
                                       DEF.Np, DEF.NHeII, DEF.NHeIII);
                // x-dx
                double K_x_m=DEF.Gaunt(xi[ind], DEF.Tg, DEF.Te-drho*DEF.Tg,
                                       DEF.Np, DEF.NHeII, DEF.NHeIII);
                
                if(K_x_p==0.0 || K_x_m==0.0) continue;
                
                //==================================================================================
                // Source term
                //==================================================================================
                double nx=DEF.Fx.n_plx[ind]+yi[ind];
                double dF=-one_minus_exp_mx(DEF.Dphi*xi[ind])*DEF.Fx.exp_mx[ind]/DEF.Fx.one_m_exp_mx[ind];
                dF+=-yi[ind]*one_minus_exp_mx(DEF.phi*xi[ind]);
                
                //==================================================================================
                // derivatives with respect to rho
                //==================================================================================
                double dK_x_drho=(K_x_p-K_x_m)/(2.0*drho);
                double exp_mxe=pow(DEF.Fx.exp_mx[ind], DEF.phi);
                double dF_drho=dF*dK_x_drho+DEF.K_x[ind]*exp_mxe*DEF.phi*DEF.phi*xi[ind]*(1.0+nx);
                dF_drho*=kap/(x2*xi[ind]);
                
                f[ind]+=dF_drho;
                //==================================================================================
                //==================================================================================
            }
            
            //======================================================================================
            // add Ly-c emission term
            //======================================================================================
            if(Get_initial_def_PDE().include_Lyc_absorption)
                f[ind]+=DEF.dnx_dz_drho_Lyc_x[ind]*yi[ind];
        }

        //==========================================================================================
        // rhoe derivative itself
        //==========================================================================================
        def_d2rho_dz_drho(z, xi,  yi, DEF, PDE_D, f[neq-1]);
    }
    
    //==============================================================================================
    // include effect of distortions into temperature equation
    //==============================================================================================    
    if(col>=defs_run.indbuf_low && col<neq-1-defs_run.indbuf_high) // modified Dec 3rd, 2013
    {
        f[neq-1]=0.0;
        
        // did partial integration by hand
        if(defs_run.include_distortion_Te_cooling)
            f[neq-1]+=pow(xi[col], 4)*(DEF.Fx.xi_x[col]-4.0/xi[col]*DEF.rho);
        
        if(defs_run.include_H_DCBR)
            f[neq-1]+=DEF.K_x[col]*one_minus_exp_mx(DEF.phi*xi[col])/DEF.Th_g;

        // Ly-c heating terms
        if(iV.include_Lyc_absorption)
            f[neq-1]+= pow(xi[col], 2) * DEF.K_Lyc_x[col] / DEF.Th_g;

        f[neq-1]*=DEF.kappa_g_h*PDE_D.LG.Int_li[col];
    }

    return;
}

//==================================================================================================
//
// to compute solution for total energetics of the problem
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_global_energetics.cpp"

//==================================================================================================
//
// Solve the thermalization problem for energy release from acoustic modes
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_CKS.cpp"

//==================================================================================================
//
// PDE setup with Drho not coupling back on photons
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_nu.cpp"

//==================================================================================================
//
// to include Kernel corrections to Compton scattering
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_Kernel.cpp"

//==================================================================================================
//==================================================================================================



