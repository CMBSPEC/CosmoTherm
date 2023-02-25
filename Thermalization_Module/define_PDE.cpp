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

//==================================================================================================
// for atomic source term
//==================================================================================================
#include "define_PDE_Atomic_Source_term.h"

//==================================================================================================
// Compton scattering Kernel corrections
//==================================================================================================
#include "Compton_Kernel.h"
#include "CSpack.h"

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
// cosmic string injection
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_cosmic_strings.cpp"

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
// follow HI, HeI and HeII
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_collisions.cpp"
#include "./define_PDE_Plugins/define_PDE_Xi.cpp"

//==================================================================================================
//
// electron scattering term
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
//
// photon emission and absorption term
//
//==================================================================================================
void add_photon_emission(double z,
                         const vars_PDE_def &V,
                         vector<double> &Ci, vector<double> &Di)
{
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<V.nx; k++)
    {
        double x=V.x[k];
        double D_x=V.dtau_C_dz*V.Gtot[k]/pow(x, 3);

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
// external sources of photons
//==================================================================================================
void def_thermalization_sources(double z, vars_PDE_def &DEF)
{
    const initial_def_PDE_vars &iV=DEF.inputs.initial;

    //----------------------------------------------------------------------------------------------
    // reset everything, if requested
    //----------------------------------------------------------------------------------------------
    for(int k=0; k<DEF.nx; k++) DEF.Dsrc[k]=0.0;

    //----------------------------------------------------------------------------------------------
    // add external photon injection for decaying particles (depends on lifetime and abundance)
    //----------------------------------------------------------------------------------------------
    if(iV.include_photon_injection_decay) add_photon_injection_decaying_particle(z, DEF, DEF.Dsrc);

    //----------------------------------------------------------------------------------------------
    // add soft photons from decay
    //----------------------------------------------------------------------------------------------
    if(iV.heating_mode==8) add_soft_photon_emission_decay(z, DEF, DEF.Dsrc);

    //----------------------------------------------------------------------------------------------
    // Activate cosmic string soft photon module
    //----------------------------------------------------------------------------------------------
    if(iV.heating_mode==9) add_photon_injection_cosmic_string(z, DEF, DEF.Dsrc);

    return;
}

//==================================================================================================
void def_thermalization(double z, vars_PDE_def &DEF)
{
    //==============================================================================================
    // electron scattering
    //==============================================================================================
    if(DEF.runflags.escattering)
        add_electron_scattering(z, DEF, DEF.Asc, DEF.Bsc, DEF.Csc, DEF.Dsc, DEF.Esc, DEF.Fsc);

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
// normal temperature equation (rho_e)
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
    // heating because of energy injection
    //==============================================================================================
    double drho_dt=compute_heating_term(z, DEF, DEF.CV, DEF.Th_g);

    //==============================================================================================
    // Hubble term
    //==============================================================================================
    if(iV.include_Hubble) drho_dt+=-DEF.Hz*DEF.rho*(1.0-DEF.lambda_h)/(1.0+DEF.lambda_h);

    //==============================================================================================
    // return result after converting to redshift
    //==============================================================================================
    drho_dz+= drho_dt * DEF.dt_dz;

    //==============================================================================================
    // photon emission cooling / heating
    //==============================================================================================
    if(runflags.include_H_DCBR)
    {
        // == int x^3 dn_dz dx
        double dDI_dz=compute_dDI_dz_emission(z, DEF, yi, Cem, Dem);

        //------------------------------------------------------------------------------------------
        // subtract terms from Lyc that are lost for ionization
        //------------------------------------------------------------------------------------------
        if(iV.include_Lyc_absorption && runflags.Lyc_cooling)
            dDI_dz+=compute_dI_dz_Lyc(DEF);

        //------------------------------------------------------------------------------------------
        // convert int x^3 dn_dt dx to drho/dz
        //------------------------------------------------------------------------------------------
        drho_dz+=DEF.convert_drhog_dz * dDI_dz;
    }

    //==============================================================================================
    // add reionization heating terms [no terms added if Recfast++ solution was not including them]
    //==============================================================================================
    double f_Te; //JDMOD: Added Te
    evaluate_reionization_Te_terms(z, DEF.Hz, DEF.Xe, DEF.XHI, DEF.XHeI, DEF.XHeII, DEF.Te, f_Te);
    drho_dz+=f_Te/DEF.Tg;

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
            double D_x=DEF.dtau_C_dz * (DEF.Gdc[i]/DEF.Idc) /pow(x, 3);

            double Delta=-D_x * ( one_minus_exp_mx(DEF.phi *x)*DEF.Dnx[i]
                                 +one_minus_exp_mx(DEF.Dphi*x)*DEF.Fx.n_plx[i] );
            f[i] = Delta;
        }

        // comment JC: the derivative of the The-equation with respect to DIdc is still missing...
        f[ind_DC]=1.0;
    }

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
        compute_derivatives(DEF.Dnx, PDE_D, PDE_D.dyi, PDE_D.ddyi);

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
        for(int i=nl; i<nu; i++)
        {
            //double dum=-DEF.Fx.Y[i]*(DEF.Dnx[i]-DEF.Drho*DEF.Fx.G[i]);
            double dum=DEF.Drho*(4.0*DEF.Dnx[i]+DEF.Fx.G[i])-DEF.Fx.Y[i]*DEF.Dnx[i];
            //double dum=4.0*DEF.Drho*(DEF.Dnx[i]+DEF.Fx.n_plx[i])-DEF.Fx.Y[i]*DEF.Dnx[i];
            // add non-linear term, if requested [SKA]
            if(runflags.add_nonlinear_terms) dum+=-DEF.x[i]*DEF.Dnx[i]*DEF.Dnx[i];
            // add to temperature equation integral
            f[ind_Te]+=dyg_dz*DEF.Int_wx3[i]*dum;
        }

        DEF.fe=f[ind_Te];     // save Compton term to evaluate dfe/dXi below
    }

    //==============================================================================================
    //
    // jacobian evaluation mode
    //
    //==============================================================================================
    else if(col==0)
    {
        // non-linear corrections seen to not matter here [JC]
        f[1]=DEF.Asc[1]*PDE_D.LG.d2li_d2x[1][0]
            +DEF.Bsc[1]*PDE_D.LG.dli_dx  [1][0];

        f[2]=DEF.Asc[2]*PDE_D.LG.d2li_d2x[2][0]
            +DEF.Bsc[2]*PDE_D.LG.dli_dx  [2][0];
    }
    //==============================================================================================
    else if(1<=col && col<=4)
    {
        // non-linear corrections seen to not matter here [JC]
        f[1]=DEF.Asc[1]*PDE_D.LG.d2li_d2x[1][col]
            +DEF.Bsc[1]*PDE_D.LG.dli_dx  [1][col];

        for(int k=2; k<=col+2; k++)
            f[k]=DEF.Asc[k]*PDE_D.LG.d2li_d2x[k][2-(k-col)]
                +DEF.Bsc[k]*PDE_D.LG.dli_dx  [k][2-(k-col)];

        f[col]+=DEF.Csc[col];
    }
    //==============================================================================================
    else if(4<col && col<nx-5)
    {
        for(int k=col-2; k<=col+2; k++)
            f[k]=DEF.Asc[k]*PDE_D.LG.d2li_d2x[k][2-(k-col)]
                +DEF.Bsc[k]*PDE_D.LG.dli_dx  [k][2-(k-col)];

        f[col]+=DEF.Csc[col];

        // add non-linear term, if requested [SKA]
        if(runflags.add_nonlinear_terms)
        {
            f[col]+=DEF.Esc[col]*PDE_D.dyi[col];
            f[col]+=DEF.Fsc[col]*2.0*DEF.Dnx[col];

            for(int k=col-2; k<=col+2; k++)
                f[k]+=DEF.Esc[k]*DEF.Dnx[k]*PDE_D.LG.dli_dx[k][2-(k-col)];
        }
    }
    //==============================================================================================
    else if(nx-5<=col && col<=nx-2)
    {
        // non-linear corrections irrelevant [JC]
        f[nx-2]=DEF.Asc[nx-2]*PDE_D.LG.d2li_d2x[nx-2][3-((nx-2)-col)]
               +DEF.Bsc[nx-2]*PDE_D.LG.dli_dx  [nx-2][3-((nx-2)-col)];

        for(int k=col-2; k<=nx-3; k++)
        {
            f[k]=DEF.Asc[k]*PDE_D.LG.d2li_d2x[k][2-(k-col)]
                +DEF.Bsc[k]*PDE_D.LG.dli_dx  [k][2-(k-col)];
        }

        f[col]+=DEF.Csc[col];
    }
    //==============================================================================================
    else if(col==nx-1)
    {
        // non-linear corrections irrelevant [JC]
        f[col-1]=DEF.Asc[col-1]*PDE_D.LG.d2li_d2x[col-1][4]
                +DEF.Bsc[col-1]*PDE_D.LG.dli_dx  [col-1][4];
        f[col-2]=DEF.Asc[col-2]*PDE_D.LG.d2li_d2x[col-2][4]
                +DEF.Bsc[col-2]*PDE_D.LG.dli_dx  [col-2][4];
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
            double D_xg=dyg_dz*pow(DEF.x[ind], 2);
            f[ind]+=D_xg               *PDE_D.ddyi[ind];
            f[ind]+=D_xg*4.0/DEF.x[ind]*PDE_D.dyi [ind];
            f[ind]+=D_xg*DEF.Fx.chi_x[ind]*(4.0/DEF.x[ind]-DEF.Fx.xi_x[ind]);
        }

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
        double d2Dn_dzdDni=4.0*DEF.Drho-DEF.Fx.Y[col];
        // non-linear term to temperature equation from Dn^2 [JC]
        if(runflags.add_nonlinear_terms) d2Dn_dzdDni+=-2.0*DEF.x[col]*DEF.Dnx[col];
        // add back to temperature equation
        f[ind_Te]+= dyg_dz * DEF.Int_wx3[col] * d2Dn_dzdDni;
    }

    f[ind_Te]*=DEF.convert_drhog_dz;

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

        // electron temperature equation [do in serial!]
        for(int i=nl; i<nu; i++)
        {
            double dum=DEF.Drho*(4.0*DEF.Dnx[i]+DEF.Fx.G[i])-DEF.Fx.Y[i]*DEF.Dnx[i];
            // add non-linear term, if requested [SKA]
            if(runflags.add_nonlinear_terms) dum+=-DEF.x[i]*DEF.Dnx[i]*DEF.Dnx[i];
            // add to temperature equation integral
            f[ind_Te]+=dyg_dz*DEF.Int_wx3[i]*dum;
        }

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
        {
            double D_xg=dyg_dz*pow(DEF.x[ind], 2);
            // source from Te != Tg
            f[ind]+=D_xg*DEF.Fx.chi_x[ind]*(4.0/DEF.x[ind]-DEF.Fx.xi_x[ind]);
        }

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
        double d2Dn_dzdDni=4.0*DEF.Drho-DEF.Fx.Y[col];
        // non-linear term to temperature equation from Dn^2 [JC]
        if(runflags.add_nonlinear_terms) d2Dn_dzdDni+=-2.0*DEF.x[col]*DEF.Dnx[col];
        // add back to temperature equation
        f[ind_Te]+= dyg_dz * DEF.Int_wx3[col] * d2Dn_dzdDni;
    }

    f[ind_Te]*=DEF.convert_drhog_dz;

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
                  double *f, int col, string mode)
{
    if(mode=="PDE-old") throw_error("PDE_CODE_def", "this should not happen...", 1);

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
        def_thermalization_sources(z, DEF);
    }

    //==============================================================================================
    // reset everything all the time just to be safe
    //==============================================================================================
    for(int i=0; i<neq; i++) f[i]=0.0;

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
    // double Compton emissivity update
    //==============================================================================================
    if(DEF.nOAE==1) fcn_jac_DC_emissivity(z, DEF, f, col);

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
            f[i]+=DEF.Cem[i]*DEF.Dnx[i];
            f[i]+=DEF.Dem[i]+DEF.Dsrc[i];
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
        f[col]+=DEF.Cem[col];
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
// old PDE setup (potentially buggy)
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_old.cpp"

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
//==================================================================================================
