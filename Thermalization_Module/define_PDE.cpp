//==================================================================================================
//
// Purpose: Setup routine for PDE of form
//
// du/dt = A(x,t) d^2u/dx^2 + B(x,t) du/dx + C(x,t) u + D(x,t) + E(x,t) u du/dx + F(x,t) u^2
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
// 07.09.2024: improved and simplified treatment of Jacobian and heating terms [JC]
// 10.06.2021: big rework of PDE setup + addition of kernel treatment [JC]
// 31.03.2019: fixed bugs in Flux boundary condition and emission term contribution to rho [JC]
// 22.08.2018: reworked Jacobian setup [JC]
// 22.08.2018: added Ly-c absorption switch [JC]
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
//==================================================================================================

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
#include "Solution_handling.h"
#include "define_PDE.h"

#include "compute_Te.h"
#include "Spectral_functions.h"
#include "Integration_routines.h"
#include "Reionization.Recfast.h"
#include "Magnetic_fields.Recfast.h"
#include "Collisions.Recfast.h"
#include "DM_annihilation_decay.Recfast.h"

//==================================================================================================
// for atomic source term
//==================================================================================================
#include "define_PDE_Atomic_Source_term.h"

//==================================================================================================
// Compton scattering Kernel corrections
//==================================================================================================
#include "Compton_Kernel.h"
#include "CSpack.h"
#include "DC_mixing_matrix.h"

using namespace CSpack_functions;
using namespace CSpack_kernels;
using namespace CSpack_kernel_moments;
using namespace CSpack_scattering_matrix;
using namespace CSpack_weights;

//==================================================================================================
using namespace std;

#ifdef OPENMP_ACTIVATED
//#define OPENMP_ACTIVATED_DEFPDE
#endif

//==================================================================================================
//
// treatment of photon source terms
//
//==================================================================================================
#include "Distortion_constraints.hpp"
#include "./define_PDE_Plugins/define_PDE_photon_sources.cpp"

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
// DCpack pair redistribution and electron energy exchange
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_DCpack.cpp"

//==================================================================================================
//
// Initialization routines
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_initialization.cpp"

//==================================================================================================
//
// follow HI, HeI and HeII
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_collisions.cpp"
#include "./define_PDE_Plugins/define_PDE_Xi.cpp"

//==================================================================================================
//
// electron scattering term [as in https://arxiv.org/abs/1109.6552]
//
//==================================================================================================
void add_electron_scattering(double z,
                             const vars_PDE_def &V,
                             vector<double> &Asc, vector<double> &Bsc,
                             vector<double> &Csc, vector<double> &Dsc,
                             vector<double> &Esc, vector<double> &Fsc)
{
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<V.nx; k++)
    {
        double x=V.x[k], xi_T=V.phi*V.Fx.xi_x[k];
        double D_x=V.Th_e*V.dtau_C_dz*x*x;

        Asc[k]= D_x;
        Bsc[k]= D_x * (4.0/x+xi_T);
        Csc[k]= D_x * xi_T * (4.0/x+V.Fx.dlnxi_dx[k]);
        Dsc[k]=-D_x * V.Dphi * V.Fx.chi_x[k] * (4.0/x-V.Fx.xi_x[k]);

        // non-linear terms E Dn Dn' + F Dn^2 [SKA]
        // Always evaluate but do not add unless requested [JC]
        Esc[k]= D_x * V.phi * 2.0;
        Fsc[k]= D_x * V.phi *(4.0/x);

        //-------------------------------------------------------------
        // linearized terms for Bi and Ci; others are unchanged
        //-------------------------------------------------------------
        //Bsc[k]= D_x * (4.0/x+V.Fx.xi_x[k]);
        //Csc[k]= D_x * V.Fx.xi_x[k] * (4.0/x+V.Fx.dlnxi_dx[k]);
    }

    return;
}

//==================================================================================================
// form in terms of G, A and Y functions
//==================================================================================================
// Mapping is as follows
//--------------------------------------------------------------------------------------------------
// G  = -x * chi
// Y  =  G * (x * xi - 4)
// A  = xi
//--------------------------------------------------------------------------------------------------
void add_electron_scattering_GY(double z,
                                const vars_PDE_def &V,
                                vector<double> &Asc, vector<double> &Bsc,
                                vector<double> &Csc, vector<double> &Dsc,
                                vector<double> &Esc, vector<double> &Fsc)
{
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<V.nx; k++)
    {
        double x=V.x[k];
        double D_x=V.Th_g*V.dtau_C_dz*x;  // using Th_g here instead of Th_e

        Asc[k]= D_x * x * V.rho;
        Bsc[k]= D_x * (4.0 * V.rho + x * V.Fx.A[k]);
        Csc[k]= D_x * (4.0 * V.Fx.A[k] - 2.0 * V.Fx.G[k]);
        Dsc[k]= D_x * V.Drho * V.Fx.Y[k] / x;

        // non-linear terms E Dn Dn' + F Dn^2 [SKA]
        // Always evaluate but do not add unless requested [JC]
        Esc[k]= D_x * 2.0 * x;
        Fsc[k]= D_x * 4.0;
    }

    return;
}

//==================================================================================================
// linearized version
//==================================================================================================
void add_electron_scattering_GY_linear(double z,
                                       const vars_PDE_def &V,
                                       vector<double> &Asc, vector<double> &Bsc,
                                       vector<double> &Csc, vector<double> &Dsc,
                                       vector<double> &Esc, vector<double> &Fsc)
{
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<V.nx; k++)
    {
        double x=V.x[k];
        double D_x=V.Th_g*V.dtau_C_dz*x;  // using Th_g here instead of Th_e

        Asc[k]= D_x * x;
        Bsc[k]= D_x * (4.0 + x * V.Fx.A[k]);
        Csc[k]= D_x * (4.0 * V.Fx.A[k] - 2.0 * V.Fx.G[k]);
        Dsc[k]= D_x * V.Drho * V.Fx.Y[k] / x;
        // non-linear terms --> 0
        Esc[k]=Fsc[k]=0.0;
    }

    return;
}

//==================================================================================================
//
// photon emission and absorption term
//
//==================================================================================================
// The built-in Gaunt convention factors exp(-x_e) out of the emissivity.
// DCpack already includes the full suppression in K. Undo the convention here
// using the current trial Te, including during temperature differentiation.
static double DCpack_gaunt(double K, double xe)
{
    if(K==0.0) return 0.0;
    if(xe>700.0) return copysign(exp(log(fabs(K))+xe), K);
    return K*exp(xe);
}

void add_photon_emission(double z,
                         const vars_PDE_def &V,
                         vector<double> &Ci, vector<double> &Di)
{
    // DC-equivalent shares the built-in electron balance and heating integral.
    // The pair module adds thermal DC exchange separately in full_Y and full.
    const bool equivalent=V.inputs.initial.DCpack_equivalent();
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<V.nx; k++)
    {
        double x=V.x[k];
        double g=V.Gtot[k];
        if(equivalent) g+=DCpack_gaunt(V.Gdc[k], V.phi*x);
        double D_x=V.dtau_C_dz*g/V.Fx.x3[k];

        Ci[k]+= -D_x * one_minus_exp_mx(V.phi *x);
        Di[k]+= -D_x * one_minus_exp_mx(V.Dphi*x) * V.Fx.n_plx[k];

        //-------------------------------------------------------------
        // linearized
        //-------------------------------------------------------------
        //Ci[k]+= D_x * (-V.Fx.one_m_exp_mx[k]);
        //Di[k]+= D_x * (-V.Dphi*x) * V.Fx.n_plx[k];

        //-------------------------------------------------------------
        // alternative way of writing this for small Dxe/xe (CKS2012)
        //-------------------------------------------------------------
        //Di[k]+=-D_x * (-V.Fx.chi_x[k]*x) * one_minus_exp_mx(-xi[k]) * V.Drho;
    }

    return;
}

//==================================================================================================
//
// photon emission and absorption term from atomic transitions
//
//==================================================================================================
void add_photon_emission_atomic(double z,
                                const vars_PDE_def &V,
                                vector<double> &Ci, vector<double> &Di)
{
    const initial_def_PDE_vars &iV=V.inputs.initial;
    bool include_HeII=iV.include_HeII;

    compute_Lyc_terms_atomic(z, *(V.cosm), iV.nShells, 1, V.x, V.Tg, V.Te, Ci, Di);

    if(iV.include_HeII)
        compute_Lyc_terms_atomic(z, *(V.cosm), iV.nShells, 2, V.x, V.Tg, V.Te, Ci, Di);

    return;

    vector<double> sigma(V.nx);
    //compute_sigma_atomic(z, *(V.cosm), iV.nShells, V.x, V.Tg, V.Te, iV.bb_trans, iV.fb_trans, sigma, include_HeII, 1);
    compute_sigmaLyc_atomic(z, *(V.cosm), iV.nShells, V.x, V.Tg, V.Te, sigma, include_HeII, 1);

    for(int k=0; k<V.nx; k++)
    {
        double x=V.x[k];
        double D_x=V.dtau_C_dz*sigma[k]*V.NH;   // == Ne Nc sig_i exp(-xe) * [ -c / [H (1+z)] ]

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
void compute_boundary_condition_BB_Te(const vars_PDE_def &DEF,
                                      const vector<double> &yi,
                                      int i,
                                      double *f, int col)
{
    //==========================================================================================
    // boundary condition using blackbody at Te
    //==========================================================================================
    if(col==i) f[i]=-1.0;
    else if(col==DEF.nx)
    {
        // dne/dDrho == exp(xe)/(exp(xe)-1)^2 * xe * phi
        double xe=DEF.x[i]*DEF.phi, exp_mxe=exp(-xe);
        f[i]=xe*DEF.phi*exp_mxe/pow(one_minus_exp_mx(xe), 2);
    }
    else if(col<0)
    {
        double xlp=DEF.x[i], exp_mxe=exp(-xlp*DEF.phi);
        //means: y =( exp_mxe-exp_mx )/(1.0-exp_mx)/(1.0-exp_mxe);
        double y_b=exp_mxe*one_minus_exp_mx(-xlp*DEF.Dphi)
                    /one_minus_exp_mx(xlp)/one_minus_exp_mx(xlp*DEF.phi);

        f[i]=y_b-yi[i];
    }

    return;
}

//==================================================================================================
void compute_boundary_condition_Flux(const vars_PDE_def &DEF,
                                     const vector<double> &yi,
                                     int i,
                                     double *f, int col)
{
    const PDE_Stepper_Data &PDE_D=DEF.PDE_D;

    //==========================================================================================
    // boundary condition using dDn/dx + phi * Dn * (1+2 n_0) + DTe/Te * chi == 0
    //------------------------------------------------------------------------------------------
    // here xi == 2 n_0+1 and chi = -n_0 (1+n_0) and DTe/Te = - Dphi = 1-phi
    //==========================================================================================
    int offset=(i>0 ? 4 : 0);

    if(col==i) f[i]=DEF.phi*DEF.Fx.xi_x[i]+PDE_D.LG.dli_dx[i][0+offset];
    else if(col==i+0-offset) f[i]=PDE_D.LG.dli_dx[i][0];
    else if(col==i+1-offset) f[i]=PDE_D.LG.dli_dx[i][1];
    else if(col==i+2-offset) f[i]=PDE_D.LG.dli_dx[i][2];
    else if(col==i+3-offset) f[i]=PDE_D.LG.dli_dx[i][3];
    else if(col==i+4-offset) f[i]=PDE_D.LG.dli_dx[i][4];
    else if(col==DEF.nx)
    {
        f[i] =-DEF.phi*DEF.phi*DEF.Fx.xi_x [i]*yi[i]; // dphi /dDrho=-phi^2
        f[i]+= DEF.phi*DEF.phi*DEF.Fx.chi_x[i];       // dDphi/dDrho=-phi^2 [JC: sign error]
    }
    else if(col<0)
    {
        f[i] = DEF.phi *DEF.Fx.xi_x [i]*yi[i];
        f[i]+=-DEF.Dphi*DEF.Fx.chi_x[i];
        for(int m=0; m<5; m++) f[i]+=PDE_D.LG.dli_dx[i][m]*yi[i+m-offset]; // dDn/dx terms
    }

    return;
}

//==================================================================================================
void compute_boundary_condition_derivative_extrapol_up(const vars_PDE_def &DEF,
                                                       const vector<double> &yi,
                                                       double *f, int col)
{
    //==========================================================================================
    // use derivative to smoothly extrapolate
    //==========================================================================================
    int nx=DEF.nx, nr=nx-2;
    if(col==nx-1) f[nx-1]=-1.0;
    else if(col==nr  ) f[nx-1]=1.0+log(DEF.x[nx-1]/DEF.x[nr])/log(DEF.x[nr]/DEF.x[nr-1]);
    else if(col==nr-1) f[nx-1]=    log(DEF.x[nx-1]/DEF.x[nr])/log(DEF.x[nr]/DEF.x[nr-1]);
    else if(col<0)
    {
        double y_b=yi[nr]+(yi[nr]-yi[nr-1])*log(DEF.x[nx-1]/DEF.x[nr])/log(DEF.x[nr]/DEF.x[nr-1]);
        f[nx-1]=y_b-yi[nx-1];
    }

    return;
}

//==================================================================================================
void compute_boundary_condition_derivative_extrapol_low(const vars_PDE_def &DEF,
                                                        const vector<double> &yi,
                                                        double *f, int col)
{
    //==========================================================================================
    // use derivative to smoothly extrapolate
    //==========================================================================================
    if(col==0) f[0]=-1.0;
    else if(col==1) f[0]=1.0-log(DEF.x[0]/DEF.x[1])/log(DEF.x[2]/DEF.x[1]);
    else if(col==2) f[0]=    log(DEF.x[0]/DEF.x[1])/log(DEF.x[2]/DEF.x[1]);
    else if(col<0)
    {
        double y_b=yi[1]+(yi[2]-yi[1])*log(DEF.x[0]/DEF.x[1])/log(DEF.x[2]/DEF.x[1]);
        f[0]=y_b-yi[0];
    }

    return;
}

//==================================================================================================
void compute_boundary_condition_value(const vars_PDE_def &DEF,
                                      const vector<double> &yi,
                                      double y_val,
                                      double *f, int col)
{
    //==========================================================================================
    // use given value
    //==========================================================================================
    int nx=DEF.nx;
    if(col==nx-1) f[nx-1]=-1.0;
    else if(col<0) f[nx-1]=y_val-yi[nx-1];

    return;
}

//==================================================================================================
void compute_boundary_condition_inner_y1(const vars_PDE_def &DEF,
                                         const vector<double> &yi,
                                         double *f, int col)
{
    //==========================================================================================
    // use given value
    //==========================================================================================
    if(col==0) f[0]=-1.0;
    if(col==1) f[1]= 1.0;
    else if(col<0) f[0]=yi[1]-yi[0];

    return;
}

//==============================================================================================
//
// set boundary condition [they are always required and only affect f[0] and f[nx-1]
//
//==============================================================================================
void compute_boundary_condition_switch(double z, const vars_PDE_def &DEF,
                                       double *f, int nx, int col)
{
    const define_PDE_runflags &runflags=DEF.runflags;
    const initial_def_PDE_vars &iV=DEF.inputs.initial;

    int l_bound_D=0;    // 0: n=ne; 1: Flux condition, 2: derivative-extrapolation
    int u_bound_D=1;    // 0: n=ne; 1: Flux condition, 2: derivative-extrapolation
    
    //if(!iV.include_photon_injection_decay)
    u_bound_D=(z<1200.0 && runflags.derivative_extrapolation ? 2 : u_bound_D);
    //u_bound_D=(iV.x_dec/(1.0+z)<DEF.x.back() ? 1 : 3);
    if(iV.include_photon_injection_decay && DEF.x.back()>500.0) u_bound_D=3;
    double y_up=1.0e-300;
    // late time evolution of lower boundary
    if(z<1.0e+3) l_bound_D=2;
    
    if(l_bound_D==0) compute_boundary_condition_BB_Te(DEF, DEF.Dnx, 0, f, col);
    else if(l_bound_D==1) compute_boundary_condition_Flux(DEF, DEF.Dnx, 0, f, col);
    else if(l_bound_D==2) compute_boundary_condition_derivative_extrapol_low(DEF, DEF.Dnx, f, col);
    else if(l_bound_D==3) compute_boundary_condition_inner_y1(DEF, DEF.Dnx, f, col);
    else throw_error("PDE_CODE_def", "lower boundary condition invalid", -1);
    
    if(u_bound_D==0) compute_boundary_condition_BB_Te(DEF, DEF.Dnx, nx-1, f, col);
    else if(u_bound_D==1) compute_boundary_condition_Flux(DEF, DEF.Dnx, nx-1, f, col);
    else if(u_bound_D==2) compute_boundary_condition_derivative_extrapol_up(DEF, DEF.Dnx, f, col);
    else if(u_bound_D==3) compute_boundary_condition_value(DEF, DEF.Dnx, y_up, f, col);
    else throw_error("PDE_CODE_def", "upper boundary condition invalid", -1);
}

//==================================================================================================
//
// Define PDE for thermalization problem
//
//==================================================================================================
void def_thermalization_matter_emission(double z,
                                        vars_PDE_def &DEF,
                                        vector<double> &Cem, vector<double> &Dem)
{
    const define_PDE_runflags &runflags=DEF.runflags;
    const initial_def_PDE_vars &iV=DEF.inputs.initial;

    //----------------------------------------------------------------------------------------------
    // reset everything, if requested
    //----------------------------------------------------------------------------------------------
    for(int k=0; k<DEF.nx; k++) Cem[k]=Dem[k]=0.0;

    //----------------------------------------------------------------------------------------------
    // standard DC and ff terms
    //----------------------------------------------------------------------------------------------
    if(runflags.emission) add_photon_emission(z, DEF, Cem, Dem);

    //----------------------------------------------------------------------------------------------
    // add effect of Ly-c absorption only
    //----------------------------------------------------------------------------------------------
    if(iV.include_Lyc_absorption) add_Lyc_absorption(z, DEF, Cem, Dem);

    //----------------------------------------------------------------------------------------------
    // add effect of atomic transitions purely using Ne NH c sig_at [1-n {exp(xe)-1} ] term
    //----------------------------------------------------------------------------------------------
    if(iV.include_Atomic_Source_term && runflags.Atomic_approx==1 && z < runflags.z_crit_atomic)
        add_photon_emission_atomic(z, DEF, Cem, Dem);

    return;
}

//==================================================================================================
void def_thermalization(double z, vars_PDE_def &DEF)
{
    //==============================================================================================
    // electron scattering
    //==============================================================================================
    if(DEF.runflags.escattering)
        add_electron_scattering_GY(z, DEF, DEF.Asc, DEF.Bsc, DEF.Csc, DEF.Dsc, DEF.Esc, DEF.Fsc);

    //==============================================================================================
    // matter-photon emission processes [separate info used to compute heating integrals]
    //==============================================================================================
    def_thermalization_matter_emission(z, DEF, DEF.Cem, DEF.Dem);

    return;
}

//==================================================================================================
//
// Define PDE with CODE for thermalization problem
//
//==================================================================================================

//==================================================================================================
// compute the emission integral heating/cooling terms
//==================================================================================================
double compute_dDI_dz_emission(double z, const vars_PDE_def &DEF,
                               const vector<double> &yi,
                               const vector<double> &Ci, const vector<double> &Di)
{
    int nx=DEF.nx, nl=DEF.runflags.buf, nu=nx-DEF.runflags.buf;

    double dDI_dz=0.0;
    for(int k=nl; k<nu; k++) dDI_dz+= DEF.Int_wx3[k] * (Ci[k]*yi[k]+Di[k]);

    return dDI_dz;
}

//==================================================================================================
// normal temperature equation (rho_e == Te/Tz)
//==================================================================================================
void def_drho_dz(double z,
                 vars_PDE_def &DEF,
                 const vector<double> &yi,
                 const vector<double> &Cem,
                 const vector<double> &Dem,
                 double &drho_dz)
{
    const define_PDE_runflags &runflags=DEF.runflags;
    const initial_def_PDE_vars &iV=DEF.inputs.initial;

    //==============================================================================================
    // reset heating rates
    //==============================================================================================
    DEF.drhodz_external=DEF.drhodz_Hubble=DEF.drhodz_em=DEF.drhodz_Lyc=DEF.drhodz_reion=0.0;

    //==============================================================================================
    // heating because of energy injection and untreated photon injections
    //==============================================================================================
    DEF.drhodz_external=compute_heating_term(z, DEF, DEF.CV, DEF.Th_g);

    //==============================================================================================
    // Hubble term
    //==============================================================================================
    if(iV.include_Hubble) DEF.drhodz_Hubble=-DEF.Hz*DEF.rho*(1.0-DEF.lambda_h)/(1.0+DEF.lambda_h);
    
    //==============================================================================================
    // convert to dz
    //==============================================================================================
    DEF.drhodz_external*=DEF.dt_dz;
    DEF.drhodz_Hubble  *=DEF.dt_dz;
    
    //==============================================================================================
    // photon emission cooling / heating
    //==============================================================================================
    if(runflags.include_H_DCBR)
    {
        // == int x^3 dn_dz dx
        double dDI_dz_em=compute_dDI_dz_emission(z, DEF, yi, Cem, Dem);

        //------------------------------------------------------------------------------------------
        // subtract terms from Lyc that are lost for ionization
        //------------------------------------------------------------------------------------------
        double dDI_dz_Lyc=0.0;
        if(iV.include_Lyc_absorption && runflags.Lyc_cooling) dDI_dz_Lyc=compute_dI_dz_Lyc(DEF);

        //------------------------------------------------------------------------------------------
        // convert int x^3 dn_dt dx to drho/dz
        //------------------------------------------------------------------------------------------
        DEF.drhodz_em =DEF.convert_drhog_dz * dDI_dz_em;
        DEF.drhodz_Lyc=DEF.convert_drhog_dz * dDI_dz_Lyc;
    }

    //==============================================================================================
    // add reionization heating terms [no terms added if Recfast++ solution was not including them]
    //==============================================================================================
    double f_Te=0.0; //JDMOD: Added Te
    evaluate_reionization_Te_terms(z, DEF.Hz, DEF.Xe, DEF.XHI, DEF.XHeI, DEF.XHeII, DEF.Te, f_Te);
    DEF.drhodz_reion=f_Te/DEF.Tg;

    // return total heating/cooling rate
    drho_dz+=DEF.drhodz_external+DEF.drhodz_Hubble+DEF.drhodz_em+DEF.drhodz_Lyc+DEF.drhodz_reion;
    
    return;
}

//==================================================================================================
// derivative of the temperature equation with respect to rho_e
//==================================================================================================
// TODO: The derivative not right when including relativistic corrections [may be fine...]
// TODO: is the Xe dependence of the heat capacity important?
//--------------------------------------------------------------------------------------------------
void def_d2rho_dzdrho(double z,
                      vars_PDE_def &DEF,
                      const vector<double> &yi,
                      const vector<double> &dCem_drho,
                      const vector<double> &dDem_drho,
                      double &d2rho_dzdrho)
{
    const define_PDE_runflags &runflags=DEF.runflags;
    const initial_def_PDE_vars &iV=DEF.inputs.initial;
    double d2rho_dtdrho=0.0;

    //==============================================================================================
    // Hubble term
    //==============================================================================================
    if(iV.include_Hubble) d2rho_dtdrho+=-DEF.Hz*(1.0-DEF.lambda_h)/(1.0+DEF.lambda_h);

    //==============================================================================================
    // return result after converting to redshift
    //==============================================================================================
    d2rho_dzdrho+= d2rho_dtdrho * DEF.dt_dz;

    //==============================================================================================
    // photon emission cooling / heating
    //==============================================================================================
    if(runflags.include_H_DCBR)
    {
        // == int x^3 dn_dzdrho dx
        double d2DI_dzdrho=compute_dDI_dz_emission(z, DEF, yi, dCem_drho, dDem_drho);

        //------------------------------------------------------------------------------------------
        // subtract terms from Lyc that are lost for ionization
        //------------------------------------------------------------------------------------------
        if(iV.include_Lyc_absorption && runflags.Lyc_cooling)
            d2DI_dzdrho+=compute_dI_dz_Lyc_Drho(DEF);

        //------------------------------------------------------------------------------------------
        // convert int x^3 dn_dt dx to d2rho/dzdrho
        //------------------------------------------------------------------------------------------
        d2rho_dzdrho+=DEF.convert_drhog_dz * d2DI_dzdrho;
    }

    return;
}

//==================================================================================================
// compute numerical derivatives of emission terms with respect to rho.
//==================================================================================================
void compute_rho_derivative_emission(double z,
                                     vars_PDE_def &DEF,
                                     double Drho,
                                     const vector<double> &yi,
                                     // will contain dDX_drho afterwards
                                     double f_Xi[])
{
    const initial_def_PDE_vars &iV=DEF.inputs.initial;
    vector<double> &dCem=DEF.dCem_drho, &dDem=DEF.dDem_drho;

    int nx=DEF.nx, nl=DEF.runflags.buf, nu=nx-DEF.runflags.buf;

    //==============================================================================================
    // BR and DC terms
    //==============================================================================================
    if(DEF.runflags.emission)
    {
        double dDrho=Drho*1.0e-7+1.0e-14;

        //==========================================================================================
        // terms f(rho-Drho)
        //==========================================================================================
        DEF.update_temperatures(z, Drho-dDrho);
        for(int k=0; k<nx; k++) DEF.dCemtemp[k]=DEF.dDemtemp[k]=0.0;
        add_photon_emission(z, DEF, DEF.dCemtemp, DEF.dDemtemp);
        for(int ind=nl; ind<nu; ind++){ dCem[ind]=-DEF.dCemtemp[ind]; dDem[ind]=-DEF.dDemtemp[ind]; }

        //==========================================================================================
        // terms f(rho+Drho)
        //==========================================================================================
        DEF.update_temperatures(z, Drho+dDrho);
        for(int k=0; k<nx; k++) DEF.dCemtemp[k]=DEF.dDemtemp[k]=0.0;
        add_photon_emission(z, DEF, DEF.dCemtemp, DEF.dDemtemp);
        for(int ind=nl; ind<nu; ind++){ dCem[ind]+=DEF.dCemtemp[ind]; dDem[ind]+=DEF.dDemtemp[ind]; }

        //==========================================================================================
        // reset all rho-dependent values that were affected
        //==========================================================================================
        DEF.update_temperatures(z, Drho);

        //==========================================================================================
        // convert to derivative
        //==========================================================================================
        for(int ind=nl; ind<nu; ind++){ dCem[ind]/=2.0*dDrho; dDem[ind]/=2.0*dDrho;  }
    }

    //==============================================================================================
    // Ly-c terms
    //==============================================================================================
    if(iV.include_Lyc_absorption)
    {
        for(int ind=nl; ind<nu; ind++)
        {
            dCem[ind]+=DEF.dCx_HI1s_Drho[ind]+DEF.dCx_HeI1s_Drho[ind]+DEF.dCx_HeII1s_Drho[ind];
            dDem[ind]+=DEF.dDx_HI1s_Drho[ind]+DEF.dDx_HeI1s_Drho[ind]+DEF.dDx_HeII1s_Drho[ind];
        }

        f_Xi[0]=compute_DXHI1s_Lyc_absorption_Drho(DEF, yi);
        f_Xi[1]=compute_DXHeI1s_Lyc_absorption_Drho(DEF, yi);
        f_Xi[2]=compute_DXHeII1s_Lyc_absorption_Drho(DEF, yi);
    }

    return;
}

//==================================================================================================
// compute terms needed to obtain numerical derivatives of emission terms
//==================================================================================================
void update_relevant_emission_terms(double z,
                                    vars_PDE_def &DEF,
                                    double Drho, double XHI, double XHeI, double XHeII,
                                    const vector<double> &yi,
                                    vector<double> &dCem, vector<double> &dDem,
                                    // will contain dDX_drho afterwards
                                    double f[])
{
    //------------------------------------------------------------------------------------------
    // compute all relevant density and temperature terms [some time may be wasted but not much]
    //------------------------------------------------------------------------------------------
    DEF.update_densities(z, XHI, XHeI, XHeII);
    DEF.update_temperatures(z, Drho);
    def_thermalization_matter_emission(z, DEF, dCem, dDem);

    f[0]=f[1]=f[2]=f[3]=0.0;

    //------------------------------------------------------------------------------------------
    // terms from Lyc
    //------------------------------------------------------------------------------------------
    if(DEF.inputs.initial.include_Lyc_absorption)
    {
        update_all_Lyc_net_rates(DEF, yi);

        f[0]=compute_dI_dz_Lyc(DEF);

        if(DEF.inputs.initial.evolve_Xe)
        {
            f[1]=DEF.Get_dXHI1s_dz_phot();
            f[2]=DEF.Get_dXHeI1s_dz_phot();
            f[3]=DEF.Get_dXHeII1s_dz_phot();
        }
    }

    return;
}

//==========================================================================================
// compute numerical derivatives of Dn and Te coupling terms with respect to Xi
//==========================================================================================
void compute_Xi_derivative_Dn_Te(double z, vars_PDE_def &DEF, int iX,
                                 double Drho, double XHI0, double XHeI0, double XHeII0,
                                 const vector<double> &yi,
                                 // will contain dDX_dXi afterwards
                                 double f_Te_Xi[])
{
    const initial_def_PDE_vars &iV=DEF.inputs.initial;
    vector<double> &dCem=DEF.dCem_dXi, &dDem=DEF.dDem_dXi;

    int nx=DEF.nx, nl=DEF.runflags.buf, nu=nx-DEF.runflags.buf;
    double DXHI=0.0, DXHeI=0.0, DXHeII=0.0, f[4];
    double DXi=0.0, eps=1.0e-7, drho_dzdXi;

    //==========================================================================================
    // terms f(Xi-DXi)
    //==========================================================================================
    if(iX==0) DXi=DXHI=XHI0*eps+1.0e-40;
    else if(iX==1) DXi=DXHeI=XHeI0*eps+1.0e-40;
    else if(iX==2) DXi=DXHeII=XHeII0*eps+1.0e-40;

    update_relevant_emission_terms(z, DEF, Drho, XHI0-DXHI, XHeI0-DXHeI, XHeII0-DXHeII,
                                   yi, DEF.dCemtemp, DEF.dDemtemp, f);

    for(int ind=nl; ind<nu; ind++){ dCem[ind]=-DEF.dCemtemp[ind]; dDem[ind]=-DEF.dDemtemp[ind]; }

    //------------------------------------------------------------------------------------------
    // terms from Lyc
    //------------------------------------------------------------------------------------------
    if(iV.include_Lyc_absorption && iV.evolve_Xe) for(int k=1; k<4; k++) f_Te_Xi[k]=-f[k];

    drho_dzdXi=0.0;
    def_drho_dz(z, DEF, yi, DEF.dCemtemp, DEF.dDemtemp, drho_dzdXi);
    f_Te_Xi[0]=-drho_dzdXi;

    //==========================================================================================
    // terms f(Xi+DXi)
    //==========================================================================================
    update_relevant_emission_terms(z, DEF, Drho, XHI0+DXHI, XHeI0+DXHeI, XHeII0+DXHeII,
                                   yi, DEF.dCemtemp, DEF.dDemtemp, f);

    for(int ind=nl; ind<nu; ind++){ dCem[ind]+=DEF.dCemtemp[ind]; dDem[ind]+=DEF.dDemtemp[ind]; }

    //------------------------------------------------------------------------------------------
    // terms from Lyc
    //------------------------------------------------------------------------------------------
    if(iV.include_Lyc_absorption && iV.evolve_Xe) for(int k=1; k<4; k++) f_Te_Xi[k]+=f[k];

    drho_dzdXi=0.0;
    def_drho_dz(z, DEF, yi, DEF.dCemtemp, DEF.dDemtemp, drho_dzdXi);
    f_Te_Xi[0]+=drho_dzdXi;

    //==========================================================================================
    // convert to derivative
    //==========================================================================================
    for(int ind=nl; ind<nu; ind++){ dCem[ind]/=2.0*DXi; dDem[ind]/=2.0*DXi;  }
    for(int k=0; k<4; k++) f_Te_Xi[k]/=2.0*DXi;

    //==========================================================================================
    // reset Xi-dependent values
    //==========================================================================================
    update_relevant_emission_terms(z, DEF, Drho, XHI0, XHeI0, XHeII0,
                                   yi, DEF.dCemtemp, DEF.dDemtemp, f);

    return;
}

//==================================================================================================
// The term nY * Dnx in the Kompaneets energy integral also sets the linear shift of T_C.
// Accumulate that moment in the same loop. The nonlinear part still belongs to the electron equation.
//==================================================================================================
void add_Compton_heating(vars_PDE_def &V, double &heating, double dyg_dz,
                         const Solver_data_setup *SD=nullptr)
{
    const bool use_TC=V.inputs.initial.DCpack_uses_TC();
    const bool nonlinear=SD || V.runflags.add_nonlinear_terms;
    const vector<double> &G=SD ? SD->G : V.Fx.G;
    const vector<double> &nY=SD ? SD->Y : V.Fx.nY;

    double dTC=0.0;
    for(int i=V.runflags.buf; i<V.nx-V.runflags.buf; i++)
    {
        const double nY_Dn=nY[i]*V.Dnx[i];
        if(use_TC) dTC+=V.Int_wx3[i]*nY_Dn;

        double dum=V.Drho*(4.0*V.Dnx[i]+G[i])-nY_Dn;
        if(nonlinear) dum-=V.x[i]*V.Dnx[i]*V.Dnx[i];
        heating+=dyg_dz*V.Int_wx3[i]*dum;
    }
    if(use_TC) V.Theta_C_spectrum=dTC/I4_Int_pl;
}

//==================================================================================================
// The last two constraints set T_N and, when needed, T_C relative to Tg.
// In emissivity_Y the integral of the net soft source supplies one additional
// scalar constraint. This keeps the photon block diagonal for double Compton.
//==================================================================================================
void fcn_jac_DCpack(vars_PDE_def &V, double *f, int col, int band)
{
    const bool use_TC=V.inputs.initial.DCpack_uses_TC();
    const bool equivalent=V.inputs.initial.DCpack_equivalent();
    const bool compensate=V.inputs.initial.DCpack_emissivity_Y();
    const int iE=V.neq-3, iC=V.neq-2, iN=V.neq-1;
    int nl=V.runflags.buf, nu=V.nx-nl;

    //----------------------------------------------------------------------------------------------
    // Algebraic temperature and energy constraints
    //----------------------------------------------------------------------------------------------
    if(col==-1)
    {
        V.update_DGi_Integrals();
        if(compensate) f[iE]=V.DC_soft_energy;
        if(use_TC) f[iC]=V.Theta_C-V.Theta_C_spectrum;
        // ((1+Theta_N)^3 - 1 - Delta N/N_pl)/3, accurate also near zero.
        f[iN]=V.Theta_N*(1.0+V.Theta_N*(1.0+V.Theta_N/3.0))-V.Get_DG21_G21()/3.0;
    }
    else if(compensate && col==iE) f[iE]=1.0;
    else if(use_TC && col==iC) f[iC]=1.0;
    else if(col==iN) f[iN]=(1.0+V.Theta_N)*(1.0+V.Theta_N);
    else if(nl<=col && col<nu)
    {
        if(use_TC) f[iC]=-V.Int_wx3[col]*V.Fx.nY[col]/I4_Int_pl;
        f[iN]=-V.Int_wx3[col]/(V.x[col]*3.0*G21_Int_pl);
        nl=col;
        nu=col+1;
    }
    else if(!V.DC_pairs || col<V.nx || col>=V.nx+V.nODE) return;

    //----------------------------------------------------------------------------------------------
    // The pair treatments need only the number-temperature constraint.
    //----------------------------------------------------------------------------------------------
    if(V.DC_pairs)
    {
        if(V.runflags.emission && V.z>2.0e+3) V.DC_pairs->add_source(V, f, col, band);
        return;
    }

    //----------------------------------------------------------------------------------------------
    // Diagonal emissivity and optional Y compensation
    //----------------------------------------------------------------------------------------------
    // In DC-equivalent the ordinary emission terms already supply the rates and
    // their photon and Te derivatives. Only the dependence on T_N remains here.
    if(equivalent && col!=iN) return;
    if(!V.runflags.emission || V.z<=2.0e+3) return;

    // Keep the energy unknown in units of kappa_DC, independent of the redshift
    // step variable. Only the photons supply the energy of the net soft source.
    const double kappa=const_kappa_dc*V.Th_g*V.Th_g*I4_Int_pl;
    const double scale=V.dtau_C_dz*kappa;
    if(compensate && scale==0.0) return;
    if(compensate && (col==-1 || col==iE))
    {
        const double energy=scale*(col==-1 ? V.DC_soft_energy : 1.0);
        for(int i=nl; i<nu; i++) f[i]-=V.DC_Y[i]*energy;
        if(col==iE) return;
    }

    // Only the number-temperature column needs derivatives of the fit.
    const double r=1.0+V.Theta_N, h=1.0e-6*r;
    const double hi=(V.Th_g*(r+h)>0.03 ? r : r+h);
    vector<double> Hlo, Hhi;
    if(col==iN)
    {
        DCpack_H_grid(V, r-h, Hlo);
        DCpack_H_grid(V, hi, Hhi);
    }
    double soft_energy=0.0;
    for(int i=nl; i<nu; i++)
    {
        if(V.Gdc[i]==0.0) continue;
        const double x=V.x[i];
        const double rate=V.dtau_C_dz/(x*x*V.Fx.one_m_exp_mx[i]);
        // Accumulate the DC contribution separately only when its integral is needed.
        double soft=0.0;
        double &source=compensate ? soft : f[i];
        if(col==-1)
            source+=rate*V.Gdc[i]*(V.Theta_C-V.Dnx[i]/V.Fx.G[i]);
        else if(col==iC)
            source+=rate*V.Gdc[i];
        else if(col==iN)
        {
            // Differentiate the complete fit, including r^5, y=x/r and theta_N=r*theta_ref.
            // Use a one-sided difference at the edges of the DCpack fit.
            const double lo=(x/(r-h)>DC_mixing_matrix::y_cutoff ? r : r-h);
            if(hi<=lo) continue;
            const double dH=Hhi[i]-(lo==r ? DC_mixing_matrix::H_DC_Tz(x,V.Th_g,r) : Hlo[i]);
            if(equivalent)
            {
                const double dg=DCpack_gaunt(kappa*dH/(hi-lo), V.phi*x);
                const double df=-V.dtau_C_dz*dg/V.Fx.x3[i]
                               *(one_minus_exp_mx(V.phi*x)*V.Dnx[i]
                                +one_minus_exp_mx(V.Dphi*x)*V.Fx.n_plx[i]);
                f[i]+=df;
                if(V.runflags.include_H_DCBR)
                    f[V.nx]+=V.convert_drhog_dz*V.Int_wx3[i]*df;
                continue;
            }
            source+=rate*kappa*dH/(hi-lo)*(V.Theta_C-V.Dnx[i]/V.Fx.G[i]);
        }
        else source-=rate*V.Gdc[i]/V.Fx.G[i];

        if(compensate)
        {
            f[i]+=soft;
            soft_energy+=V.Int_wx3[i]*soft;
        }
    }
    // Apply the same quadrature to the rate and to every Jacobian column.
    if(compensate) f[iE]-=soft_energy/scale;
}

//==================================================================================================

// evaluate integral Idc=int x^4 n(1+n) dx
//==================================================================================================
void fcn_jac_DC_emissivity(double z, vars_PDE_def &DEF, double *f, int col)
{
    int nx=DEF.nx, nl=DEF.runflags.buf, nu=nx-DEF.runflags.buf;
    int ind_DC=DEF.neq-1;

    if(col==-1)
    {
        DEF.DIdc=0.0;
        for(int i=nl; i<nu; i++)
            DEF.DIdc+=DEF.Int_wx3[i]*DEF.x[i]*DEF.Dnx[i]*(1.0+2.0*DEF.Fx.n_plx[i]+DEF.Dnx[i]);

        f[ind_DC]=DEF.Idc-(DEF.DIdc+I4_Int_pl);
    }

    else if(nl<=col && col<nu)
        f[ind_DC]=-DEF.Int_wx3[col]*DEF.x[col]*(1.0+2.0*(DEF.Fx.n_plx[col]+DEF.Dnx[col]));

    else if(col==ind_DC)
    {
        for(int i=nl; i<nu; i++)
        {
            double x=DEF.x[i];
            double D_x=DEF.dtau_C_dz * (DEF.Gdc[i]/DEF.Idc) /DEF.Fx.x3[i];

            double Delta=-D_x * ( one_minus_exp_mx(DEF.phi *x)*DEF.Dnx[i]
                                 +one_minus_exp_mx(DEF.Dphi*x)*DEF.Fx.n_plx[i] );
            f[i] = Delta;
        }

        // The electron-temperature row includes the energy of the same
        // DC collision term, integrated over the active frequency grid.
        if(DEF.runflags.include_H_DCBR)
            for(int i=nl; i<nu; i++)
                f[nx]+=DEF.convert_drhog_dz * DEF.Int_wx3[i] * f[i];
        f[ind_DC]=1.0;
    }

    return;
}

//==================================================================================================
// this version is highly unstable and not recommended...
//==================================================================================================
void fcn_jac_electron_scattering_PDE_new(double z,
                                         vars_PDE_def &DEF,
                                         double *f, int col)
{
    const define_PDE_runflags &runflags=DEF.runflags;
    const initial_def_PDE_vars &iV=DEF.inputs.initial;
    PDE_Stepper_Data &PDE_D=DEF.PDE_D;

    int nx=DEF.nx, nl=DEF.runflags.buf, nu=nx-DEF.runflags.buf;
    int ind_Te=nx, ind_Xi=nx+1;
    double dyg_dz=DEF.Th_g*DEF.dtau_C_dz;

    //==============================================================================================
    //
    // choose which type of boundary condition
    //
    //==============================================================================================
    compute_boundary_condition_switch(z, DEF, f, nx, col);

    // setup required derivative terms
    array<int, 2> range={0, -1}; // Nonzero rows of this photon column.
    
    if(col==-1) compute_derivatives(DEF.Dnx, PDE_D, PDE_D.dyi, PDE_D.ddyi);
    else if(col<=nx-1) range=compute_derivatives_yj(col, DEF.Dnx, PDE_D, PDE_D.dyi_dyj, PDE_D.ddyi_dyj);
    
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
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
        for(int i=nl; i<nu; i++)
        {
            DEF.fsc[i] =DEF.Asc[i]*PDE_D.ddyi[i]; // save evaluation for later
            DEF.fsc[i]+=DEF.Bsc[i]*PDE_D.dyi [i];
            DEF.fsc[i]+=DEF.Csc[i]*DEF.Dnx[i];
            DEF.fsc[i]+=DEF.Dsc[i];

            // non-linear terms E Dn Dn' + F Dn^2, when requested [SKA]
            if(runflags.add_nonlinear_terms)
            {
                DEF.fsc[i]+=DEF.Esc[i]*DEF.Dnx[i]*PDE_D.dyi[i];
                DEF.fsc[i]+=DEF.Fsc[i]*DEF.Dnx[i]*DEF.Dnx[i];
            }

            f[i]=DEF.fsc[i];  // save Compton terms to evaluate dfe/dXi below
        }

        // electron temperature equation [do in serial!]
        for(int i=nl; i<nu; i++) f[ind_Te]+=dyg_dz*DEF.Int_wx3[i]*DEF.fsc[i];

        DEF.fe=f[ind_Te];     // save Compton term to evaluate dfe/dXi below
    }

    //==============================================================================================
    //
    // jacobian evaluation mode
    //
    //==============================================================================================
    else if(col<=nx-1)
    {
        for(int k=max(nl, range[0]); k<=min(nu-1, range[1]); k++)
        {
            f[k]=DEF.Asc[k]*PDE_D.ddyi_dyj[k]+DEF.Bsc[k]*PDE_D.dyi_dyj[k];
            
            // add non-linear term, if requested [SKA]
            if(runflags.add_nonlinear_terms)
                f[k]+=DEF.Esc[k]*DEF.Dnx[k]*PDE_D.dyi_dyj[k];
        }
        
        if(0<col && col<nx-1)
        {
            // absorption term without boundary
            f[col]+=DEF.Csc[col];

            // add non-linear term, if requested [SKA]
            if(runflags.add_nonlinear_terms)
            {
                f[col]+=DEF.Esc[col]*PDE_D.dyi[col];
                f[col]+=DEF.Fsc[col]*2.0*DEF.Dnx[col];
            }
        }
    }
    //==============================================================================================
    // derivatives with respect to Drho
    //==============================================================================================
    else if(col==ind_Te)
    {
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
        for(int ind=nl; ind<nu; ind++)
        {
            f[ind]+=dyg_dz*pow(DEF.x[ind], 2)*PDE_D.ddyi[ind];
            f[ind]+=dyg_dz* 4.0 * DEF.x[ind] *PDE_D.dyi [ind];
            f[ind]+=dyg_dz* DEF.Fx.Y[ind];
        }

        // temperature equation part [serial]
        double Int=0.0;
        for(int row=nl; row<nu; row++)
            Int+=DEF.Int_wx3[row]*(      pow(DEF.x[row], 2)*PDE_D.ddyi[row]
                                   + 4.0 *   DEF.x[row]    *PDE_D.dyi [row]
                                   + DEF.Fx.Y[row]);

        f[ind_Te]+=dyg_dz*Int;
    }
    //==============================================================================================
    // derivatives with respect to XHI, XHeI and XHeII
    //==============================================================================================
    else if(iV.evolve_Xe && (col==ind_Xi+0 || col==ind_Xi+1 || col==ind_Xi+2))
    {
        int iX=col-ind_Xi;
        // Xe = 1-XHI + XHeII + 2*(fHe-XHeI-XHeII)
        double dXe_dXi=(iX==1 ? -2.0 : -1.0)/DEF.Xe;

#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
        for(int ind=nl; ind<nu; ind++) f[ind]+= DEF.fsc[ind]*dXe_dXi;
        f[ind_Te]+=DEF.fe*dXe_dXi;
    }

    //==============================================================================================
    // include effect of Compton scattering into temperature equation
    //==============================================================================================
    if(nl<=col && col<nu)
    {
        double dI_dz_sc=0.0;
        
        for(int i=max(nl, range[0]); i<=min(nu-1, range[1]); i++)
        {
            double dum=DEF.Asc[i]*PDE_D.ddyi_dyj[i]+DEF.Bsc[i]*PDE_D.dyi_dyj[i];

            if(i==col) dum+=DEF.Csc[i];
            
            // non-linear terms E Dn Dn' + F Dn^2, when requested [SKA]
            if(runflags.add_nonlinear_terms)
            {
                dum+=DEF.Esc[i]*DEF.Dnx[i]*PDE_D.dyi_dyj[i];
                
                if(i==col)
                {
                    dum+=DEF.Esc[i]*PDE_D.dyi[i];
                    dum+=DEF.Fsc[i]*2.0*DEF.Dnx[i];
                }
            }

            dI_dz_sc+=DEF.Int_wx3[i]*dum;
        }

        f[ind_Te]+=dyg_dz*dI_dz_sc;
    }

    f[ind_Te]*=DEF.convert_drhog_dz;

    // Compton heating rate for outputs
    DEF.drhodz_CS=DEF.convert_drhog_dz * DEF.fe;

    return;
}

//==================================================================================================
void fcn_jac_electron_scattering_PDE(double z,
                                     vars_PDE_def &DEF,
                                     double *f, int col)
{
    const define_PDE_runflags &runflags=DEF.runflags;
    const initial_def_PDE_vars &iV=DEF.inputs.initial;
    PDE_Stepper_Data &PDE_D=DEF.PDE_D;

    int nx=DEF.nx, nl=DEF.runflags.buf, nu=nx-DEF.runflags.buf;
    int ind_Te=nx, ind_Xi=nx+1;
    double dyg_dz=DEF.Th_g*DEF.dtau_C_dz;

    //==============================================================================================
    //
    // choose which type of boundary condition
    //
    //==============================================================================================
    compute_boundary_condition_switch(z, DEF, f, nx, col);

    //----------------------------------------------------------------------------------------------
    // setup required derivative terms
    //----------------------------------------------------------------------------------------------
    array<int, 2> range={0, -1}; // Nonzero rows of this photon column.
    
    if(col==-1) compute_derivatives(DEF.Dnx, PDE_D, PDE_D.dyi, PDE_D.ddyi);
    else if(col<=nx-1) range=compute_derivatives_yj(col, DEF.Dnx, PDE_D, PDE_D.dyi_dyj, PDE_D.ddyi_dyj);
    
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
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
        for(int i=nl; i<nu; i++)
        {
            DEF.fsc[i] =DEF.Asc[i]*PDE_D.ddyi[i]; // save evaluation for later
            DEF.fsc[i]+=DEF.Bsc[i]*PDE_D.dyi [i];
            DEF.fsc[i]+=DEF.Csc[i]*DEF.Dnx[i];
            DEF.fsc[i]+=DEF.Dsc[i];

            // non-linear terms E Dn Dn' + F Dn^2, when requested [SKA]
            if(runflags.add_nonlinear_terms)
            {
                DEF.fsc[i]+=DEF.Esc[i]*DEF.Dnx[i]*PDE_D.dyi[i];
                DEF.fsc[i]+=DEF.Fsc[i]*DEF.Dnx[i]*DEF.Dnx[i];
            }

            f[i]=DEF.fsc[i];  // save Compton terms to evaluate dfe/dXi below
        }

        add_Compton_heating(DEF, f[ind_Te], dyg_dz);

        DEF.fe=f[ind_Te];     // save Compton term to evaluate dfe/dXi below
    }

    //==============================================================================================
    //
    // jacobian evaluation mode
    //
    //==============================================================================================
    else if(col<=nx-1)
    {
        for(int k=max(nl, range[0]); k<=min(nu-1, range[1]); k++)
        {
            f[k]=DEF.Asc[k]*PDE_D.ddyi_dyj[k]+DEF.Bsc[k]*PDE_D.dyi_dyj[k];
            
            // add non-linear term, if requested [SKA]
            if(runflags.add_nonlinear_terms)
                f[k]+=DEF.Esc[k]*DEF.Dnx[k]*PDE_D.dyi_dyj[k];
        }
        
        if(0<col && col<nx-1)
        {
            // absorption term without boundary
            f[col]+=DEF.Csc[col];

            // add non-linear term, if requested [SKA]
            if(runflags.add_nonlinear_terms)
            {
                f[col]+=DEF.Esc[col]*PDE_D.dyi[col];
                f[col]+=DEF.Fsc[col]*2.0*DEF.Dnx[col];
            }
        }
    }
    //==============================================================================================
    // derivatives with respect to Drho
    //==============================================================================================
    else if(col==ind_Te)
    {
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
        for(int ind=nl; ind<nu; ind++)
        {
            f[ind]+=dyg_dz*pow(DEF.x[ind], 2)*PDE_D.ddyi[ind];
            f[ind]+=dyg_dz* 4.0 * DEF.x[ind] *PDE_D.dyi [ind];
            f[ind]+=dyg_dz * DEF.Fx.Y[ind];
        }

        // temperature equation part [no change to drho terms from non-linear terms. SKA]
        double Int=0.0;
        for(int row=nl; row<nu; row++) Int+=DEF.Int_wx3[row]*(4.0*DEF.Dnx[row]+DEF.Fx.G[row]);
        //for(int row=nl; row<nu; row++) Int+=DEF.Int_wx3[row]*4.0*(DEF.Dnx[row]+DEF.Fx.n_plx[row]);

        f[ind_Te]+=dyg_dz*Int;
    }
    //==============================================================================================
    // derivatives with respect to XHI, XHeI and XHeII
    //==============================================================================================
    else if(iV.evolve_Xe && (col==ind_Xi+0 || col==ind_Xi+1 || col==ind_Xi+2))
    {
        int iX=col-ind_Xi;
        // Xe = 1-XHI + XHeII + 2*(fHe-XHeI-XHeII)
        double dXe_dXi=(iX==1 ? -2.0 : -1.0)/DEF.Xe;

#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
        for(int ind=nl; ind<nu; ind++) f[ind]+= DEF.fsc[ind]*dXe_dXi;
        f[ind_Te]+=DEF.fe*dXe_dXi;
    }

    //==============================================================================================
    // include effect of Compton scattering into temperature equation
    //==============================================================================================
    if(nl<=col && col<nu)
    {
        double d2Dn_dzdDni=4.0*DEF.Drho-DEF.Fx.nY[col]; // the same for all versions of setup [JC]
        // non-linear term to temperature equation from Dn^2 [JC]
        if(runflags.add_nonlinear_terms) d2Dn_dzdDni+=-2.0*DEF.x[col]*DEF.Dnx[col];
        // add back to temperature equation
        f[ind_Te]+= dyg_dz * DEF.Int_wx3[col] * d2Dn_dzdDni;
    }

    f[ind_Te]*=DEF.convert_drhog_dz;

    // Compton heating rate for outputs
    DEF.drhodz_CS=DEF.convert_drhog_dz * DEF.fe;

    return;
}

//==================================================================================================
// simplified version for scattering that only includes the source term from Te != Tz
// complemented by the correct Te equation based of Compton equilibrium
//==================================================================================================
void fcn_jac_electron_scattering_PDE_late(double z,
                                          vars_PDE_def &DEF,
                                          double *f, int col)
{
    //cout << " entering late solver (zlate= " << DEF.inputs.initial.zlate << ")" << endl;
    
    const define_PDE_runflags &runflags=DEF.runflags;
    const initial_def_PDE_vars &iV=DEF.inputs.initial;

    int nx=DEF.nx, nl=DEF.runflags.buf, nu=nx-DEF.runflags.buf;
    int ind_Te=nx, ind_Xi=nx+1;
    double dyg_dz=DEF.Th_g*DEF.dtau_C_dz;

    //==============================================================================================
    //
    // choose which type of boundary condition
    //
    //==============================================================================================
    compute_boundary_condition_switch(z, DEF, f, nx, col);

    //==============================================================================================
    //
    // f evaluation mode
    //
    //==============================================================================================
    if(col==-1)
    {
        // source term from difference in electron to photon temperature
        for(int i=nl; i<nu; i++) DEF.fsc[i]=f[i]=DEF.Dsc[i];

        add_Compton_heating(DEF, f[ind_Te], dyg_dz);

        DEF.fe=f[ind_Te];     // save Compton term to evaluate dfe/dXi below
    }

    //==============================================================================================
    //
    // jacobian evaluation mode
    //
    //==============================================================================================

    //==============================================================================================
    // derivatives with respect to Drho
    //==============================================================================================
    if(col==ind_Te)
    {
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
        for(int ind=nl; ind<nu; ind++)
            f[ind]+=dyg_dz * DEF.Fx.Y[ind];

        // temperature equation part [no change to drho terms from non-linear terms. SKA]
        double Int=0.0;
        for(int row=nl; row<nu; row++) Int+=DEF.Int_wx3[row]*(4.0*DEF.Dnx[row]+DEF.Fx.G[row]);

        f[ind_Te]+=dyg_dz*Int;
    }
    //==============================================================================================
    // derivatives with respect to XHI, XHeI and XHeII
    //==============================================================================================
    else if(iV.evolve_Xe && (col==ind_Xi+0 || col==ind_Xi+1 || col==ind_Xi+2))
    {
        int iX=col-ind_Xi;
        // Xe = 1-XHI + XHeII + 2*(fHe-XHeI-XHeII)
        double dXe_dXi=(iX==1 ? -2.0 : -1.0)/DEF.Xe;

#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
        for(int ind=nl; ind<nu; ind++) f[ind]+= DEF.fsc[ind]*dXe_dXi;
        f[ind_Te]+=DEF.fe*dXe_dXi;
    }

    //==============================================================================================
    // include effect of Compton scattering into temperature equation
    //==============================================================================================
    if(nl<=col && col<nu)
    {
        // did partial integration by hand assuming Dn/npl << 1
        //double d2Dn_dzdDni=4.0*DEF.rho-DEF.x[col]*DEF.Fx.xi_x[col]; // equivalent [JC]
        double d2Dn_dzdDni=4.0*DEF.Drho-DEF.Fx.nY[col];
        // non-linear term to temperature equation from Dn^2 [JC]
        if(runflags.add_nonlinear_terms) d2Dn_dzdDni+=-2.0*DEF.x[col]*DEF.Dnx[col];
        // add back to temperature equation
        f[ind_Te]+= dyg_dz * DEF.Int_wx3[col] * d2Dn_dzdDni;
    }

    f[ind_Te]*=DEF.convert_drhog_dz;

    // Compton heating rate for outputs
    DEF.drhodz_CS=DEF.convert_drhog_dz * DEF.fe;

    return;
}

//==================================================================================================
//
// setup problem using full kernel
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_CSpack.cpp"

//==================================================================================================
//
// setup problem using PDE
//
//==================================================================================================
void PDE_CODE_def(int neq, double z,
                  vars_PDE_def &DEF, Solver_data_setup &SD,
                  double *f, int col, const string &mode, int band)
{
    const define_PDE_runflags &runflags=DEF.runflags;
    const initial_def_PDE_vars &iV=DEF.inputs.initial;

    int nx=DEF.nx, nl=DEF.runflags.buf, nu=nx-DEF.runflags.buf;
    int ind_Te=nx, ind_Xi=nx+1;

    double Drho=DEF.Drho;
    double XHI=DEF.XHI, XHeI=DEF.XHeI, XHeII=DEF.XHeII;

    //==============================================================================================
    // update time-dependent variables
    //==============================================================================================
    if(DEF.rho_pre!=Drho || DEF.z_pre!=z ||
       DEF.XHI_pre!=XHI || DEF.XHeI_pre!=XHeI || DEF.XHeII_pre!=XHeII)
    {
        DEF.rho_pre=Drho;
        DEF.z_pre=z;
        DEF.XHI_pre=XHI;
        DEF.XHeI_pre=XHeI;
        DEF.XHeII_pre=XHeII;

        DEF.update_densities(z);
        DEF.update_temperatures(z);
        DEF.update_Gaunt_factors();

        // scattering terms + matter emission processes
        if(mode.compare(0, 3, "PDE")==0) def_thermalization(z, DEF);
        else def_thermalization_CSpack(z, DEF);

        // external photon sources
        add_photon_sources(z, DEF, DEF.Csrc, DEF.Dsrc);
    }
    // A change in T_N alone affects the DC coefficient, leaving BR unchanged.
    else if(iV.emission_mode==5 && z>2.0e+3 && DEF.DCpack_TN_Tg!=1.0+DEF.Theta_N)
    {
        update_DCpack_emissivity(DEF, 1.0+DEF.Theta_N);
        if(iV.DCpack_equivalent()) def_thermalization_matter_emission(z, DEF, DEF.Cem, DEF.Dem);
    }

    //==============================================================================================
    // Clear both stencils since consecutive columns share f.
    //==============================================================================================
    if(band && col>0 && col<nx)
    {
        for(int i=max(0, col-1-band); i<=min(nx-1, col+band); i++) f[i]=0.0;
        for(int i=nx; i<neq; i++) f[i]=0.0; // These rows can be dense.
    }
    else for(int i=0; i<neq; i++) f[i]=0.0;
    
    // reset heating rates for outputs
    DEF.drhodz_low=DEF.drhodz_high_heat=0.0;
    
    //==============================================================================================
    // add all electron scattering terms first
    //==============================================================================================
    if(mode.compare(0, 3, "PDE")==0)
    {
        if(z>=iV.zlate) fcn_jac_electron_scattering_PDE(z, DEF, f, col);
        else fcn_jac_electron_scattering_PDE_late(z, DEF, f, col);
    }
    else fcn_jac_electron_scattering_CSpack_full(z, DEF, SD, f, col);
    //else fcn_jac_electron_scattering_CSpack(z, DEF, SD, f, col);

    //==============================================================================================
    // Double Compton emissivity without a pair matrix
    //==============================================================================================
    if(iV.emission_mode==5)
    {
        if(!DEF.DC_pairs) fcn_jac_DCpack(DEF, f, col, band);
    }
    else if(DEF.nOAE==1) fcn_jac_DC_emissivity(z, DEF, f, col);

    //==============================================================================================
    //
    // f evaluation mode
    //
    //==============================================================================================
    if(col==-1)
    {
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
        for(int i=nl; i<nu; i++)
        {
            // Csrc currently is only set for photon conversion cases with large distortions
            // the heat extraction is not part of the electron heating
            // TODO: possible changes to Csrc from changes in Xe are not propagated yet...
            f[i]+=(DEF.Cem[i]+DEF.Csrc[i])*DEF.Dnx[i];
            f[i]+= DEF.Dem[i]+DEF.Dsrc[i];
        }

        //------------------------------------------------------------------------------------------
        // update Ly-c terms [needed heating and Xe evolution]
        //------------------------------------------------------------------------------------------
        if(iV.include_Lyc_absorption) update_all_Lyc_net_rates(DEF, DEF.Dnx);

        //==========================================================================================
        // ODE for Drho
        //==========================================================================================
        def_drho_dz(z, DEF, DEF.Dnx, DEF.Cem, DEF.Dem, f[ind_Te]);

        //==========================================================================================
        // follow ground-state populations
        //==========================================================================================
        if(iV.evolve_Xe) evaluate_all_Xi_parts(z, XHI, XHeI, XHeII, DEF, &f[ind_Te]);

//        //==========================================================================================
//        // add atomic emission and absorption term
//        //==========================================================================================
//        if(iV.include_Atomic_Source_term && runflags.Atomic_approx==2 && z<runflags.z_crit_atomic)
//        {
//            cout << " adding atomic transistions " << endl;
//            vector<double> dnx_dz(nx);
//            compute_source_terms_atomic(z, *(DEF.cosm), iV.nShells, DEF.x, DEF.Dnx,
//                                        DEF.Tg, DEF.Te,
//                                        iV.bb_trans, iV.fb_trans,
//                                        DEF.x, dnx_dz, DEF.b1s_HI, DEF.b1s_HeII);
//
//            for(int i=1; i<nx-1; i++) f[i]+=dnx_dz[i];
//        }
    }

    //==============================================================================================
    //
    // f correction evaluation mode. This includes Integral equation parts that would make the
    // Jacobian matrix dense but can be treated as a perturbation.
    //
    //==============================================================================================
//    if(col==-2)
//    {
//        cout << " correction evaluation " << endl;
//        for(int i=0; i<neq; i++) f[i]=0.0;
//
//        if(iV.include_Atomic_Source_term && z<z_crit_atomic)
//        {
//            vector<double> dnx_dz(nx);
//
//            cout << nx << " " << neq << endl;
//            compute_source_terms_atomic(z, *(DEF.cosm), iV.nShells, DEF.x, DEF.Dnx,
//                                        DEF.Tg, DEF.Te,
//                                        iV.bb_trans, iV.fb_trans,
//                                        DEF.x, dnx_dz, DEF.b1s_HI, DEF.b1s_HeII);
//        }
//    }

    //==============================================================================================
    //
    // jacobian evaluation mode
    //
    //==============================================================================================
    else if(nl<=col && col<nu)
    {
        // scattering terms are set inside electron scattering setup
        // add emission terms still
        f[col]+=DEF.Cem[col]+DEF.Csrc[col];
    }
    //==============================================================================================
    // derivatives with respect to Drho
    //==============================================================================================
    else if(col==ind_Te)
    {
        if(runflags.emission)
        {
            // prepares terms for drho/dz/dDrho too but not evaluated here
            compute_rho_derivative_emission(z, DEF, Drho, DEF.Dnx, &f[ind_Xi]);

#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
            for(int ind=nl; ind<nu; ind++)
                f[ind]+=DEF.dCem_drho[ind]*DEF.Dnx[ind] + DEF.dDem_drho[ind];
        }

        //==========================================================================================
        // rhoe derivative itself
        //==========================================================================================
        def_d2rho_dzdrho(z, DEF, DEF.Dnx, DEF.dCem_drho, DEF.dDem_drho, f[ind_Te]);

        //==========================================================================================
        // do numerical derivative of Xi terms with respect to Drho
        //==========================================================================================
        if(iV.evolve_Xe)
            do_derivative_Recfast_part(z, DEF, 3, XHI, XHeI, XHeII, Drho, &f[ind_Te]);
    }
    //==============================================================================================
    // derivatives with respect to XHI, XHeI and XHeII
    //==============================================================================================
    else if(iV.evolve_Xe && (col==ind_Xi+0 || col==ind_Xi+1 || col==ind_Xi+2))
    {
        int iX=col-ind_Xi;

        //==========================================================================================
        // coupling terms Dn & Te <--> Xi
        //==========================================================================================
        compute_Xi_derivative_Dn_Te(z, DEF, iX, Drho, XHI, XHeI, XHeII, DEF.Dnx, &f[ind_Te]);

        if(runflags.emission)
        {
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
            for(int ind=nl; ind<nu; ind++) f[ind]+=DEF.dCem_dXi[ind]*DEF.Dnx[ind]+DEF.dDem_dXi[ind];
        }

        //==========================================================================================
        // do numerical derivative of Xi terms with respect to Xj
        //==========================================================================================
        do_derivative_Recfast_part(z, DEF, iX, XHI, XHeI, XHeII, Drho, &f[ind_Te]);
    }

    //==============================================================================================
    // include effect of distortions into temperature equation
    //==============================================================================================
    if(nl<=col && col<nu)
    {
        double Cemtot=0.0;

        if(runflags.include_H_DCBR)
        {
            Cemtot+=DEF.Cem[col];

            // virtual emission of Ly-c photons
            if(iV.include_Lyc_absorption && runflags.Lyc_cooling)
                Cemtot+=compute_dI_dzdyi_Lyc(DEF, col)/DEF.x[col];  // 1/x to allow w x3 to be used
        }

        // important not to overwrite the temperature equation
        f[ind_Te]+=Cemtot * DEF.Int_wx3[col] * DEF.convert_drhog_dz;

        // coupling of populations to distortions part
        if(iV.evolve_Xe && runflags.include_Xi_Dn_coupling)
        {
            double fac=compute_N_g(DEF.Tg, 1.0)/DEF.NH * DEF.Int_wx2[col];
            f[ind_Te+1]+= DEF.Cx_HI1s  [col] * fac;
            f[ind_Te+2]+= DEF.Cx_HeI1s [col] * fac;
            f[ind_Te+3]+=(DEF.Cx_HeII1s[col]-DEF.Cx_HeI1s[col]) * fac;
        }
    }

    //==============================================================================================
    // Add the pair terms last. The ordinary heating calculation resets drhodz_em and the
    // ionization derivatives above initialize the electron row for each population column.
    //==============================================================================================
    if(DEF.DC_pairs) fcn_jac_DCpack(DEF, f, col, band);

    return;
}

void PDE_CODE_def(int neq, double z, vars_PDE_def &DEF, double *f, int col)
{
    Solver_data_setup SD;
    PDE_CODE_def(neq, z, DEF, SD, f, col, "PDE");
    return;
}


//==================================================================================================
//
// to compute solution for total energetics of the problem
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_global_energetics.cpp"

//==================================================================================================
//==================================================================================================
