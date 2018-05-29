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
    bool include_distortion, include_H_DCBR, include_dH_DCBR, rescale_Tg;
    
    // default setting
    define_PDE_runflags()
    {
        emission=1;
        escattering=1;
        
        derivative_extrapolation=0; // derivative extrapolation
        
        include_distortion=1;
        include_H_DCBR=1;
        include_dH_DCBR=1;
        rescale_Tg=1;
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
// Things related to energy release terms
//
//==================================================================================================
#include "define_PDE.heating.cpp"

//==================================================================================================
//
// routines to allow update of local runtime variables and access values
//
//==================================================================================================
#include "define_PDE_variable_access_and_update.cpp"

//==================================================================================================
//
// Initialization routines
//
//==================================================================================================
#include "define_PDE_initialization.cpp"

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

        Ai[k]= D_x;
        Bi[k]= D_x * (4.0/x+xi_T);
        Ci[k]= D_x * xi_T * (4.0/x+V.Fx.dlnxi_dx[k]);
        Di[k]=-D_x * V.Dphi * V.Fx.chi_x[k] * (4.0/x-V.Fx.xi_x[k]);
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
        
        double x=xi[k], pexp=pow(V.Fx.exp_mx[k], -V.phi);
        V.K_x[k]=V.Gaunt(x, V.Fx.exp_mx[k], 1.0/pexp, V.Tg, V.Te, V.Np, V.NHeII, V.NHeIII);
        double D_x=kappa_emission*V.K_x[k]/pow(x, 3);

        Ci[k]= D_x * one_minus_exp_mx(-V.phi *x);
        Di[k]= D_x * one_minus_exp_mx(-V.Dphi*x) / V.Fx.one_m_exp_mx[k];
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
        double x=xi[k], pexp=pow(V.Fx.exp_mx[k], -V.phi);
        V.K_x[k]=V.Gaunt(x, V.Fx.exp_mx[k], 1.0/pexp, V.Tg, V.Te, V.Np, V.NHeII, V.NHeIII);
        double D_x=kappa_emission*V.K_x[k]/pow(x, 3);
        
        Ci[k]= D_x * one_minus_exp_mx(-V.phi*x);
        Di[k]= D_x * one_minus_exp_mx(-V.Dphi*x) / V.Fx.one_m_exp_mx[k];
        //-------------------------------------------------------------
        // alternative way of writing this for small Dxe/xe (CKS2012)
        //Di[k]=-D_x * (-V.Fx.chi_x[k]*x) * one_minus_exp_mx(-xi[k]) * V.Drho;

        double xi_T=V.phi*V.Fx.xi_x[k];
        D_x=kappa_electron_sc*x*x;
        
        Ai[k] = D_x;
        Bi[k] = D_x * (4.0/x+xi_T);
        Ci[k]+= D_x * xi_T * (4.0/x+V.Fx.dlnxi_dx[k]);
        Di[k]+=-D_x * V.Dphi * V.Fx.chi_x[k] * (4.0/x-V.Fx.xi_x[k]);
        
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
        V.K_x[k]=V.Gaunt(x, V.Fx.exp_mx[k], V.Fx.exp_mx[k], V.Tg, V.Tg, V.Np, V.NHeII, V.NHeIII);
        double D_x=kappa_emission*V.K_x[k]/pow(x, 3);
        Ci[k]= D_x * (-V.Fx.one_m_exp_mx[k])/V.Fx.exp_mx[k];
        Di[k]= D_x * (-V.Dphi*x) / V.Fx.one_m_exp_mx[k];

        D_x=kappa_electron_sc*x*x;
        Ai[k] = D_x;
        Bi[k] = D_x * (4.0/x+V.Fx.xi_x[k]);
        Ci[k]+= D_x * V.Fx.xi_x[k] * (4.0/x+V.Fx.dlnxi_dx[k]);
        Di[k]+=-D_x * V.Dphi * V.Fx.chi_x[k] * (4.0/x-V.Fx.xi_x[k]);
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
    if(defs_run.emission && !defs_run.escattering) 
        add_photon_emission(z, *DEF, xi, Ai, Bi, Ci, Di);
    
    //==============================================================================================
    // electron scattering only
    //==============================================================================================
    if(!defs_run.emission && defs_run.escattering) 
        add_electron_scattering(z, *DEF, xi, Ai, Bi, Ci, Di);
    
    //==============================================================================================
    // both on emission and absorption and electron scattering
    //==============================================================================================
    if(defs_run.emission && defs_run.escattering) 
        add_emission_e_scat(z, *DEF, xi, Ai, Bi, Ci, Di);
//        add_emission_e_scat_linearized(z, *DEF, xi, Ai, Bi, Ci, Di);

    //==============================================================================================
    // add effect of atomic transitions purely using Ne NH c sig_at [1-n {exp(xe)-1} ] term
    //==============================================================================================
    if(Get_initial_def_PDE().include_Atomic_Source_term && Atomic_approx==1 && z < z_crit_atomic)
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

    if(defs_run.include_distortion)
    {
        double Teq;
        compute_Te_eq_and_Integrals(xi, yi, PDE_D.LG.Int_li, DEF.Fx.xi_x,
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
    if(DEF.inputs.initial.include_Hubble) drho_dz+=-DEF.Hz*DEF.rho;
    
    //==============================================================================================
    // Bremsstrahlung & DC cooling
    //==============================================================================================
    if(defs_run.emission && defs_run.include_H_DCBR)
    {
        double HDCBR=compute_TDC_BR(xi, yi, PDE_D.LG.Int_li, DEF.phi, DEF)/(4.0*DEF.G31*DEF.Th_g);

/*        if(DEF.inputs.include_Atomic_Source_term==1 && Atomic_approx==1 && z < z_crit_atomic)
        {
            double Hatomic=compute_T_atomic(z, xi, yi, PDE_D.LG.Int_li, DEF.phi, DEF.inputs.nShells, DEF);
            cout << HDCBR << " " << Hatomic << endl;
            HDCBR+=Hatomic;
        }
*/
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
    
    if(defs_run.include_distortion)
    {
        double Teq;
        compute_Te_eq_and_Integrals(xi, yi, PDE_D.LG.Int_li, DEF.Fx.xi_x,
                                    DEF.Tg, DEF.G31, DEF.DG31, DEF.DG21,
                                    DEF.I4, DEF.DI4, Teq);

        rho_g=compute_rho_g(DEF.Tg, DEF.G31);
    }

    double L_C=4.0*rho_g*DEF.tau_C/DEF.alpha_h;
    
    drho_dz=-L_C;
    
    //==============================================================================================
    // Hubble term
    //==============================================================================================
    if(DEF.inputs.initial.include_Hubble) drho_dz+=-DEF.Hz;
    
    //==============================================================================================
    // Bremsstrahlung & DC cooling
    //==============================================================================================
    if(defs_run.emission && defs_run.include_H_DCBR && defs_run.include_dH_DCBR)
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
    const initial_def_PDE_vars iV=Get_initial_def_PDE();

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
    bool u_bound_D=(z>1200.0 ? 0 : defs_run.derivative_extrapolation);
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
        if(iV.include_Atomic_Source_term && Atomic_approx==2 && z<z_crit_atomic)
        {
            cout << " adding atomic transistions " << endl;
            vector<double> dnx_dz(xi.size());
            compute_source_terms_atomic(z, *(DEF->cosm), iV.nShells, xi, yi,
                                        DEF->Tg, DEF->Te,
                                        iV.bb_trans, iV.fb_trans,
                                        xi, dnx_dz, DEF->b1s_HI, DEF->b1s_HeII);
            
            for(int i=1; i<(int)xi.size()-1; i++) f[i]+=dnx_dz[i];
        }

        //==========================================================================================
        // add Compton Kernel corrections
        //==========================================================================================
        if(include_Kernel && defs_run.escattering && z<4.8e+6 && z>1.0e+5)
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
            for(int m=0; m<5; m++) f[0]+=PDE_D.LG.dli_dx[0][m]/DEF->Fx.xi_x[0]*yi[m];
            f[0]+=-DEF->Dphi*DEF->Fx.dlnxi_dx[0]/2.0;
        }
        
        //==========================================================================================
        // upper bound
        //==========================================================================================
        int ku=xi.size()-1;
        if(u_bound_D) f[ku]=y_upper-yi[ku];
        else 
        {
            f[ku]=yi[ku]*DEF->phi;
            for(int m=0; m<5; m++) f[ku]+=PDE_D.LG.dli_dx[ku][m]/DEF->Fx.xi_x[ku]*yi[ku-4+m];
            f[ku]+=-DEF->Dphi*DEF->Fx.dlnxi_dx[ku]/2.0;

            // use time-derivative of rho to close boundary condition
            DEF->drho_dy_u=-fac_dphi_phi*DEF->Hz*(1.0+z)/DEF->Th_e/DEF->tau_C*f[neq-1];
            f[ku]+=(DEF->Fx.n_plx[ku]+yi[ku])*DEF->phi*DEF->drho_dy_u/xi[ku]/DEF->Fx.xi_x[ku];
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
        
        if(iV.include_Atomic_Source_term && z<z_crit_atomic)
        {
            vector<double> dnx_dz(xi.size());
            
            cout << xi.size() << " " << neq << endl;
            compute_source_terms_atomic(z, *(DEF->cosm), iV.nShells, xi, yi,
                                        DEF->Tg, DEF->Te,
                                        iV.bb_trans, iV.fb_trans,
                                        xi, dnx_dz, DEF->b1s_HI, DEF->b1s_HeII);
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
        else f[0]=PDE_D.LG.dli_dx[0][0]/DEF->Fx.xi_x[0]+DEF->phi;
        
        f[1]=PDE_D.Ai[1]*PDE_D.LG.d2li_d2x[1][0]
            +PDE_D.Bi[1]*PDE_D.LG.dli_dx  [1][0];
        
        f[2]=PDE_D.Ai[2]*PDE_D.LG.d2li_d2x[2][0]
            +PDE_D.Bi[2]*PDE_D.LG.dli_dx  [2][0];
    }
    //==============================================================================================
    else if(1<=col && col<=4)
    {
        if(!l_bound_D) f[0]=PDE_D.LG.dli_dx[0][col]/DEF->Fx.xi_x[0];
            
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
        if(!u_bound_D) f[neq-2]=PDE_D.LG.dli_dx[neq-2][col-(neq-6)]/DEF->Fx.xi_x[neq-2];
        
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
        else f[col]=PDE_D.LG.dli_dx[col][4]/DEF->Fx.xi_x[col]
                   +DEF->phi*(1.0+DEF->drho_dy_u/xi[col]/DEF->Fx.xi_x[col]);
        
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
            
            if(defs_run.escattering)
            {
                f[ind]+=PDE_D.ddyi[ind];
                f[ind]+=4.0/xi[ind]*PDE_D.dyi[ind];
                f[ind]+=DEF->Fx.chi_x[ind]*(4.0/xi[ind]-DEF->Fx.xi_x[ind]);
                f[ind]*=DEF->Th_g*kap*x2;    
            }
            
            if(defs_run.emission)
            {
                //==================================================================================
                // Source term
                //==================================================================================
                double nx=DEF->Fx.n_plx[ind]+yi[ind];
                double exp_xe=pow(DEF->Fx.exp_mx[ind], -DEF->phi);
                double dF=one_minus_exp_mx(-DEF->Dphi*xi[ind])/DEF->Fx.one_m_exp_mx[ind];
                dF+=-yi[ind]*exp_xe*one_minus_exp_mx(DEF->phi*xi[ind]);
                
                //==================================================================================
                // derivative of K_x_p_exp_xe
                //==================================================================================
                double drho=DEF->rho*1.0e-8;
                // x+dx
                double exp_mx_phi=pow(DEF->Fx.exp_mx[ind], DEF->Tg/(DEF->Te+drho*DEF->Tg));
                double K_x_p=DEF->Gaunt(xi[ind], DEF->Fx.exp_mx[ind], exp_mx_phi,
                                        DEF->Tg, DEF->Te+drho*DEF->Tg, 
                                        DEF->Np, DEF->NHeII, DEF->NHeIII);
                // x-dx
                exp_mx_phi=pow(DEF->Fx.exp_mx[ind], DEF->Tg/(DEF->Te-drho*DEF->Tg));
                double K_x_m=DEF->Gaunt(xi[ind], DEF->Fx.exp_mx[ind], exp_mx_phi,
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
        double exp_mxe=pow(DEF->Fx.exp_mx[0], DEF->phi);
        
        if(l_bound_D) f[0]=xi[0]*exp_mxe*pow(DEF->phi/one_minus_exp_mx(xi[0]*DEF->phi), 2);
        else f[0]=DEF->phi*DEF->phi*(DEF->Fx.dlnxi_dx[0]/2.0-yi[0]);
        
        int ku=neq-2;
        exp_mxe=pow(DEF->Fx.exp_mx[ku], DEF->phi);
        if(u_bound_D) f[ku]=DEF->phi*DEF->phi*xi[ku]*exp_mxe/(1.0-exp_mxe)/(1.0-exp_mxe); 
        else
        { 
            double d2rho_dz_drho=-fac_dphi_phi*DEF->Hz*(1.0+z)/DEF->Th_e/DEF->tau_C*f[neq-1];
            double ff=(d2rho_dz_drho-DEF->phi*DEF->drho_dy_u)*DEF->phi;
            
            f[ku]=DEF->phi*DEF->phi*(DEF->Fx.dlnxi_dx[ku]/2.0-yi[ku]);
            // use time-derivative of rho to close boundary condition
            f[ku]+=(DEF->Fx.n_plx[ku]+yi[ku])*ff/xi[ku]/DEF->Fx.xi_x[ku];
        }
        //==========================================================================================
        //==========================================================================================
    }
    
    //==============================================================================================
    // include effect of distortions into temperature equation
    //==============================================================================================    
    if(defs_run.include_distortion && col>=2 && col<neq-4) // modified Dec 3rd, 2013
    {
        f[neq-1]=pow(xi[col], 4)*(DEF->Fx.xi_x[col]-4.0/xi[col]*DEF->rho);
        
        if(defs_run.include_H_DCBR)
            f[neq-1]+=-DEF->K_x[col]*one_minus_exp_mx(-DEF->phi*xi[col])/DEF->Th_g;

/*        if(defs_run.include_H_DCBR)
        {
            double Kx=DEF->Gaunt(xi[col], DEF->Fx.exp_mx[col], pow(DEF->Fx.exp_mx[col], DEF->phi),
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
        if(Get_initial_def_PDE().include_Hubble) f[2]+=-Hubble_tot*(1.0+Drho);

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
            if(Get_initial_def_PDE().include_Hubble) f[2]+=-Hubble_tot;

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



