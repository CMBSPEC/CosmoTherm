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

//==================================================================================================
using namespace std;

#ifdef OPENMP_ACTIVATED
//#define OPENMP_ACTIVATED_DEFPDE
#endif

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
                             PDE_Stepper_Data &PDE_D)
{
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)	
#endif	
    for(int k=0; k<V.nx; k++)
    {
        double x=V.x[k], xi_T=V.phi*V.Fx.xi_x[k];
        double D_x=V.dtau_C_dz*V.Th_e*x*x;

        PDE_D.Ai[k]+= D_x;
        PDE_D.Bi[k]+= D_x * (4.0/x+xi_T);
        PDE_D.Ci[k]+= D_x * xi_T * (4.0/x+V.Fx.dlnxi_dx[k]);
        PDE_D.Di[k]+=-D_x * V.Dphi * V.Fx.chi_x[k] * (4.0/x-V.Fx.xi_x[k]);

        //-------------------------------------------------------------
        // linearized terms for Bi and Ci; others are unchanged
        //-------------------------------------------------------------
        //PDE_D.Bi[k]+= D_x * (4.0/x+V.Fx.xi_x[k]);
        //PDE_D.Ci[k]+= D_x * V.Fx.xi_x[k] * (4.0/x+V.Fx.dlnxi_dx[k]);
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
        double K_x=V.Gaunt(x, V.Tg, V.Te, V.Np, V.NHeII, V.NHeIII);
        double D_x=V.dtau_C_dz*K_x/pow(x, 3);

        Ci[k]+= -D_x * one_minus_exp_mx(V.phi *x);
        Di[k]+= -D_x * one_minus_exp_mx(V.Dphi*x) * V.Fx.exp_mx[k] / V.Fx.one_m_exp_mx[k];

        //-------------------------------------------------------------
        // linearized
        //-------------------------------------------------------------
        //Ci[k]+= D_x * (-V.Fx.one_m_exp_mx[k]);
        //Di[k]+= D_x * (-V.Dphi*x) * V.Fx.exp_mx[k] / V.Fx.one_m_exp_mx[k];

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

    //----------------------------------------------------------------------------------------------
    // set emission coefficients ==0 in buffer region
    //----------------------------------------------------------------------------------------------
    Cem[0]=Dem[0]=0.0;
    Cem.back()=Dem.back()=0.0;

    return;
}

//==================================================================================================
void def_thermalization(double z, vars_PDE_def &DEF)
{
    const initial_def_PDE_vars &iV=DEF.inputs.initial;
    PDE_Stepper_Data &PDE_D=DEF.PDE_D;
    
    //==============================================================================================
    // reset everything
    //==============================================================================================
    for(int k=0; k<DEF.nx; k++) PDE_D.Ai[k]=PDE_D.Bi[k]=PDE_D.Ci[k]=PDE_D.Di[k]=0.0;

    //==============================================================================================
    // electron scattering
    //==============================================================================================
    if(DEF.runflags.escattering) add_electron_scattering(z, DEF, PDE_D);

    //==============================================================================================
    // matter-photon emission processes [separate info used to compute heating integrals]
    //==============================================================================================
    def_thermalization_matter_emission(z, DEF, DEF.Cem, DEF.Dem);

    //----------------------------------------------------------------------------------------------
    // add matter-photon emission processes back
    //----------------------------------------------------------------------------------------------
    for(int k=0; k<DEF.nx; k++){ PDE_D.Ci[k]+=DEF.Cem[k]; PDE_D.Di[k]+=DEF.Dem[k]; }

    //==============================================================================================
    // add external photon injection for decaying particles (depends on lifetime and abundance)
    //==============================================================================================
    if(iV.include_photon_injection_decay) add_photon_injection_decaying_particle(z, DEF, PDE_D.Di);
    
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
double compute_dDI_dz_emission(double z,
                               const vector<double> &xi, const vector<double> &yi,
                               const vector<double> &Int_wx3,
                               const vector<double> &Ci, const vector<double> &Di)
{
    double dDI_dz=0.0;

    for(int k=0; k<(int)xi.size(); k++) dDI_dz+= Int_wx3[k] * (Ci[k]*yi[k]+Di[k]);
    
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
    double drho_dt=compute_heating_term(z, DEF, DEF.alpha_h, DEF.Th_g);

    //==============================================================================================
    // Hubble term
    //==============================================================================================
    if(iV.include_Hubble) drho_dt+=-DEF.Hz*DEF.rho;
    
    //==============================================================================================
    // Compton term
    //==============================================================================================
    double rho_g=compute_rho_g(DEF.Tg), Drho_eq=0.0;

    if(runflags.include_distortion_Te_cooling)
    {
        double Teq;
        compute_Te_eq_and_Integrals(DEF.x, yi, DEF.Int_wx3, DEF.Fx.xi_x,
                                    DEF.Tg, DEF.G31, DEF.DG31, DEF.DG21,
                                    DEF.I4, DEF.DI4, Teq);

        rho_g=compute_rho_g(DEF.Tg, DEF.G31);
        Drho_eq=(0.25*DEF.DI4-DEF.DG31)/DEF.G31;
    }

    drho_dt+= 4.0*rho_g/DEF.alpha_h * DEF.dtau_C_dt * (Drho_eq-DEF.Drho);

    //==============================================================================================
    // return result after converting to redshift
    //==============================================================================================
    drho_dz= drho_dt * DEF.dt_dz;
    
    //==============================================================================================
    // photon emission cooling / heating
    //==============================================================================================
    if(runflags.include_H_DCBR)
    {
        // == int x^3 dn_dz dx
        double dDI_dz=compute_dDI_dz_emission(z, DEF.x, yi, DEF.Int_wx3, Cem, Dem);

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
    double f_Te;
    evaluate_reionization_Te_terms(z, DEF.Hz, DEF.Xe, DEF.XHI, DEF.XHeI, DEF.XHeII, f_Te);
    drho_dz+=f_Te/DEF.Tg;

    return;
}

//==================================================================================================
// derivative of the temperature equation with respect to rho_e
//==================================================================================================
void def_d2rho_dzdrho(double z,
                      vars_PDE_def &DEF,
                      const vector<double> &yi,
                      const vector<double> &dCem_drho,
                      const vector<double> &dDem_drho,
                      double &d2rho_dzdrho)
{
    const define_PDE_runflags &runflags=DEF.runflags;
    const initial_def_PDE_vars &iV=DEF.inputs.initial;

    //==============================================================================================
    // Compton term
    //==============================================================================================
    double rho_g=compute_rho_g(DEF.Tg);
    
    if(runflags.include_distortion_Te_cooling)
    {
        double Teq;
        compute_Te_eq_and_Integrals(DEF.x, yi, DEF.Int_wx3, DEF.Fx.xi_x,
                                    DEF.Tg, DEF.G31, DEF.DG31, DEF.DG21,
                                    DEF.I4, DEF.DI4, Teq);

        rho_g=compute_rho_g(DEF.Tg, DEF.G31);
    }
    
    double d2rho_dtdrho=-4.0*rho_g/DEF.alpha_h * DEF.dtau_C_dt;

    //==============================================================================================
    // Hubble term
    //==============================================================================================
    if(iV.include_Hubble) d2rho_dtdrho+=-DEF.Hz;
    
    //==============================================================================================
    // return result after converting to redshift
    //==============================================================================================
    d2rho_dzdrho= d2rho_dtdrho * DEF.dt_dz;

    //==============================================================================================
    // photon emission cooling / heating
    //==============================================================================================
    if(runflags.include_H_DCBR)
    {
        // == int x^3 dn_dzdrho dx
        double d2DI_dzdrho=compute_dDI_dz_emission(z, DEF.x, yi, DEF.Int_wx3, dCem_drho, dDem_drho);
        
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

    int nx=DEF.nx;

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
        for(int ind=1; ind<nx-1; ind++){ dCem[ind]=-DEF.dCemtemp[ind]; dDem[ind]=-DEF.dDemtemp[ind]; }

        //==========================================================================================
        // terms f(rho+Drho)
        //==========================================================================================
        DEF.update_temperatures(z, Drho+dDrho);
        for(int k=0; k<nx; k++) DEF.dCemtemp[k]=DEF.dDemtemp[k]=0.0;
        add_photon_emission(z, DEF, DEF.dCemtemp, DEF.dDemtemp);
        for(int ind=1; ind<nx-1; ind++){ dCem[ind]+=DEF.dCemtemp[ind]; dDem[ind]+=DEF.dDemtemp[ind]; }

        //==========================================================================================
        // reset all rho-dependent values that were affected
        //==========================================================================================
        DEF.update_temperatures(z, Drho);

        //==========================================================================================
        // convert to derivative
        //==========================================================================================
        for(int ind=1; ind<nx-1; ind++){ dCem[ind]/=2.0*dDrho; dDem[ind]/=2.0*dDrho;  }
    }

    //==============================================================================================
    // Ly-c terms
    //==============================================================================================
    if(iV.include_Lyc_absorption)
    {
        for(int ind=1; ind<nx-1; ind++)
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

    int nx=DEF.nx;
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

    for(int ind=1; ind<nx-1; ind++){ dCem[ind]=-DEF.dCemtemp[ind]; dDem[ind]=-DEF.dDemtemp[ind]; }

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

    for(int ind=1; ind<nx-1; ind++){ dCem[ind]+=DEF.dCemtemp[ind]; dDem[ind]+=DEF.dDemtemp[ind]; }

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
    for(int ind=1; ind<nx-1; ind++){ dCem[ind]/=2.0*DXi; dDem[ind]/=2.0*DXi;  }
    for(int k=0; k<4; k++) f_Te_Xi[k]/=2.0*DXi;

    //==========================================================================================
    // reset Xi-dependent values
    //==========================================================================================
    update_relevant_emission_terms(z, DEF, Drho, XHI0, XHeI0, XHeII0,
                                   yi, DEF.dCemtemp, DEF.dDemtemp, f);

    return;
}

//==================================================================================================
void fcn_jac_electron_scattering_PDE(double z,
                                     vars_PDE_def &DEF,
                                     Solver_data_setup &SD,
                                     double *f, int col)
{
    const define_PDE_runflags &runflags=DEF.runflags;
    const initial_def_PDE_vars &iV=DEF.inputs.initial;
    PDE_Stepper_Data &PDE_D=DEF.PDE_D;

    int nx=DEF.nx, ind_Te=nx, ind_Xi=nx+1;
    double dy_dz=DEF.Th_g*DEF.dtau_C_dz;

    //==============================================================================================
    //
    // choose which type of boundary condition
    //
    //==============================================================================================
    int l_bound_D=0;    // 0: n=ne; 1: Flux condition, 2: derivative-extrapolation
    int u_bound_D=1;    // 0: n=ne; 1: Flux condition, 2: derivative-extrapolation

    //if(!iV.include_photon_injection_decay)
    u_bound_D=(z<1200.0 && runflags.derivative_extrapolation ? 2 : u_bound_D);
    //u_bound_D=(iV.x_dec/(1.0+z)<DEF.x.back() ? 1 : 3);
    if(iV.include_photon_injection_decay && DEF.x.back()>500.0) u_bound_D=3;
    double y_up=1.0e-300;
    // late time evolution of lower boundary
    if(z<1.0e+3) l_bound_D=2;

    //==============================================================================================
    // set boundary condition [they are always required and only affect f[0] and f[nx-1]
    //==============================================================================================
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
        for(int i=1; i<nx-1; i++)
        {
            f[i] =PDE_D.Ai[i]*PDE_D.ddyi[i];
            f[i]+=PDE_D.Bi[i]*PDE_D.dyi [i];
            f[i]+=PDE_D.Ci[i]*DEF.Dnx[i];
            f[i]+=PDE_D.Di[i];
        }
    }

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
    else if(4<col && col<nx-5)
    {
        for(int k=col-2; k<=col+2; k++)
            f[k]=PDE_D.Ai[k]*PDE_D.LG.d2li_d2x[k][2-(k-col)]
                +PDE_D.Bi[k]*PDE_D.LG.dli_dx  [k][2-(k-col)];

        f[col]+=PDE_D.Ci[col];
    }
    //==============================================================================================
    else if(nx-5<=col && col<=nx-2)
    {
        f[nx-2]=PDE_D.Ai[nx-2]*PDE_D.LG.d2li_d2x[nx-2][3-((nx-2)-col)]
               +PDE_D.Bi[nx-2]*PDE_D.LG.dli_dx  [nx-2][3-((nx-2)-col)];

        for(int k=col-2; k<=nx-3; k++)
        {
            f[k]=PDE_D.Ai[k]*PDE_D.LG.d2li_d2x[k][2-(k-col)]
                +PDE_D.Bi[k]*PDE_D.LG.dli_dx  [k][2-(k-col)];
        }

        f[col]+=PDE_D.Ci[col];
    }
    //==============================================================================================
    else if(col==nx-1)
    {
        f[col-1]=PDE_D.Ai[col-1]*PDE_D.LG.d2li_d2x[col-1][4]
                +PDE_D.Bi[col-1]*PDE_D.LG.dli_dx  [col-1][4];
        f[col-2]=PDE_D.Ai[col-2]*PDE_D.LG.d2li_d2x[col-2][4]
                +PDE_D.Bi[col-2]*PDE_D.LG.dli_dx  [col-2][4];
    }
    //==============================================================================================
    // derivatives with respect to Drho
    //==============================================================================================
    else if(col==ind_Te)
    {
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
        for(int ind=1; ind<nx-1; ind++) // !! do not include boundary terms here !!
        {
            double D_xg=dy_dz*pow(DEF.x[ind], 2);
            f[ind]+=D_xg               *PDE_D.ddyi[ind];
            f[ind]+=D_xg*4.0/DEF.x[ind]*PDE_D.dyi [ind];
            f[ind]+=D_xg*DEF.Fx.chi_x[ind]*(4.0/DEF.x[ind]-DEF.Fx.xi_x[ind]);
        }

        // temperature equation part
        double Int=0.0;
        for(int row=1; row<nx-1; row++) Int+=DEF.Int_wx3[row]*(4.0*DEF.Dnx[row]+SD.G[row]);

        f[ind_Te]+=DEF.convert_drhog_dz*dy_dz*Int;
    }
    //==============================================================================================
    // derivatives with respect to XHI, XHeI and XHeII
    //==============================================================================================
    else if(col==ind_Xi+0 || col==ind_Xi+1 || col==ind_Xi+2)
    {
        if(!iV.evolve_Xe) throw_error("fcn_jac_electron_scattering_PDE", "something is wrong", 1);

        int iX=col-ind_Xi;
        // Xe = 1-XHI + XHeII + 2*(fHe-XHeI-XHeII)
        double dXe_dXi=(iX==1 ? -2.0 : -1.0)/DEF.Xe;

#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
        for(int ind=1; ind<nx-1; ind++) // !! do not include boundary terms here !!
        {
            f[ind]+= PDE_D.Ai[ind]*PDE_D.ddyi[ind]*dXe_dXi;
            f[ind]+= PDE_D.Bi[ind]*PDE_D.dyi [ind]*dXe_dXi;
            f[ind]+= PDE_D.Ci[ind]*  DEF.Dnx [ind]*dXe_dXi;
            f[ind]+= PDE_D.Di[ind]                *dXe_dXi;
        }
    }

    //==============================================================================================
    // include effect of distortions into temperature equation
    //==============================================================================================
    if(col>=1 && col<nx-1) // modified Dec 3rd, 2013
    {
        // did partial integration by hand assuming Dn/npl << 1
        f[ind_Te]+=4.0*DEF.rho-DEF.x[col]*DEF.Fx.xi_x[col];
        f[ind_Te]*=DEF.convert_drhog_dz * dy_dz * DEF.Int_wx3[col];
    }

    return;
}

//==================================================================================================
void PDE_CODE_def(int neq, double z, vars_PDE_def &DEF, double *f, int col)
{
    const define_PDE_runflags &runflags=DEF.runflags;
    const initial_def_PDE_vars &iV=DEF.inputs.initial;
    PDE_Stepper_Data &PDE_D=DEF.PDE_D;

    int nx=DEF.nx;
    int ind_Te=nx, ind_Xi=nx+1;

    double Drho=DEF.Drho;
    double XHI=DEF.XHI, XHeI=DEF.XHeI, XHeII=DEF.XHeII;

    //==============================================================================================
    // switch off DC emission at very late times
    //==============================================================================================
    if(z<2.0e+3 && (iV.emission_mode==0 || iV.emission_mode==2)) DEF.Gaunt=Gaunt_fac_BR;
    if(z<2.0e+3 &&  iV.emission_mode==4) DEF.Gaunt=Gaunt_fac_BR_brpack;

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
        
        def_thermalization(z, DEF);
    }
    
    //==============================================================================================
    // reset everything all the time just to be safe
    //==============================================================================================
    for(int i=0; i<neq; i++) f[i]=0.0;
    
    //==============================================================================================
    //
    // choose which type of boundary condition
    //
    //==============================================================================================
    int l_bound_D=0;    // 0: n=ne; 1: Flux condition, 2: derivative-extrapolation
    int u_bound_D=1;    // 0: n=ne; 1: Flux condition, 2: derivative-extrapolation
    
    //if(!iV.include_photon_injection_decay)
    u_bound_D=(z<1200.0 && runflags.derivative_extrapolation ? 2 : u_bound_D);
    //u_bound_D=(iV.x_dec/(1.0+z)<DEF.x.back() ? 1 : 3);
    if(iV.include_photon_injection_decay && DEF.x.back()>500.0) u_bound_D=3;
    double y_up=1.0e-300;
    // late time evolution of lower boundary
    if(z<1.0e+3) l_bound_D=2;
    
    //==============================================================================================
    // set boundary condition [they are always required and only affect f[0] and f[nx-1]
    //==============================================================================================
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
        for(int i=1; i<nx-1; i++)
        {
            f[i] =PDE_D.Ai[i]*PDE_D.ddyi[i];
            f[i]+=PDE_D.Bi[i]*PDE_D.dyi [i];
            f[i]+=PDE_D.Ci[i]*DEF.Dnx[i];
            f[i]+=PDE_D.Di[i];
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
    else if(4<col && col<nx-5)
    {
        for(int k=col-2; k<=col+2; k++)
            f[k]=PDE_D.Ai[k]*PDE_D.LG.d2li_d2x[k][2-(k-col)]
                +PDE_D.Bi[k]*PDE_D.LG.dli_dx  [k][2-(k-col)];

        f[col]+=PDE_D.Ci[col];

//        // non-linear terms
//        f[col]+=PDE_D.Ei[col]*PDE_D.dyi  [col];
//        f[col]+=PDE_D.Fi[col]*2.0*DEF.Dnx[col];
//
//        for(int k=col-2; k<=col+2; k++)
//            f[k]+=PDE_D.Ei[k]*DEF.Dnx[k]*PDE_D.LG.dli_dx[k][2-(k-col)];
    }
    //==============================================================================================
    else if(nx-5<=col && col<=nx-2)
    {
        f[nx-2]=PDE_D.Ai[nx-2]*PDE_D.LG.d2li_d2x[nx-2][3-((nx-2)-col)]
               +PDE_D.Bi[nx-2]*PDE_D.LG.dli_dx  [nx-2][3-((nx-2)-col)];
        
        for(int k=col-2; k<=nx-3; k++)
        {
            f[k]=PDE_D.Ai[k]*PDE_D.LG.d2li_d2x[k][2-(k-col)]
                +PDE_D.Bi[k]*PDE_D.LG.dli_dx  [k][2-(k-col)];
        }

        f[col]+=PDE_D.Ci[col];
    }
    //==============================================================================================
    else if(col==nx-1)
    {
        f[col-1]=PDE_D.Ai[col-1]*PDE_D.LG.d2li_d2x[col-1][4]
                +PDE_D.Bi[col-1]*PDE_D.LG.dli_dx  [col-1][4];
        f[col-2]=PDE_D.Ai[col-2]*PDE_D.LG.d2li_d2x[col-2][4]
                +PDE_D.Bi[col-2]*PDE_D.LG.dli_dx  [col-2][4];
    }
    //==============================================================================================
    // derivatives with respect to Drho
    //==============================================================================================
    else if(col==ind_Te)
    {
        // prepares terms for drho/dz/dDrho too but not evaluated here
        if(runflags.emission) compute_rho_derivative_emission(z, DEF, Drho, DEF.Dnx, &f[ind_Xi]);

#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)	
#endif
        for(int ind=1; ind<nx-1; ind++) // !! do not include boundary terms here !!
        {
            if(runflags.escattering)    // bug fixed, Feb 7th 2019, JC
            {
                double D_xg=DEF.Th_g*DEF.dtau_C_dz*pow(DEF.x[ind], 2);
                f[ind]+=D_xg               *PDE_D.ddyi[ind];
                f[ind]+=D_xg*4.0/DEF.x[ind]*PDE_D.dyi [ind];
                f[ind]+=D_xg*DEF.Fx.chi_x[ind]*(4.0/DEF.x[ind]-DEF.Fx.xi_x[ind]);
            }
            
            if(runflags.emission) f[ind]+=DEF.dCem_drho[ind]*DEF.Dnx[ind] + DEF.dDem_drho[ind];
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
    else if(col==ind_Xi+0 || col==ind_Xi+1 || col==ind_Xi+2)
    {
        if(!iV.evolve_Xe) throw_error("PDE_CODE_def", "something is wrong", 1);

        int iX=col-ind_Xi;
        // Xe = 1-XHI + XHeII + 2*(fHe-XHeI-XHeII)
        double dXe_dXi=(iX==1 ? -2.0 : -1.0)/DEF.Xe;

        //==========================================================================================
        // coupling terms Dn & Te <--> Xi
        //==========================================================================================
        compute_Xi_derivative_Dn_Te(z, DEF, iX, Drho, XHI, XHeI, XHeII, DEF.Dnx, &f[ind_Te]);

#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
        for(int ind=1; ind<nx-1; ind++) // !! do not include boundary terms here !!
        {
            if(runflags.escattering)
            {
                f[ind]+= PDE_D.Ai[ind]*PDE_D.ddyi[ind]*dXe_dXi;
                f[ind]+= PDE_D.Bi[ind]*PDE_D.dyi [ind]*dXe_dXi;
                f[ind]+= PDE_D.Ci[ind]*  DEF.Dnx [ind]*dXe_dXi;
                f[ind]+= PDE_D.Di[ind]                *dXe_dXi;

//                // non-linear terms
//                f[ind]+= PDE_D.Ei[ind]*DEF.Dnx[ind]*PDE_D.dyi [ind]*dXe_dXi;
//                f[ind]+= PDE_D.Fi[ind]*DEF.Dnx[ind]*DEF.Dnx   [ind]*dXe_dXi;
            }

            if(runflags.emission) f[ind]+=DEF.dCem_dXi[ind]*DEF.Dnx[ind]+DEF.dDem_dXi[ind];
        }

        //==========================================================================================
        // do numerical derivative of Xi terms with respect to Xj
        //==========================================================================================
        do_derivative_Recfast_part(z, DEF, iX, XHI, XHeI, XHeII, Drho, &f[ind_Te]);
    }

    //==============================================================================================
    // include effect of distortions into temperature equation
    //==============================================================================================    
    if(col>=1 && col<nx-1) // modified Dec 3rd, 2013
    {
        // did partial integration by hand assuming Dn/npl << 1
        if(runflags.include_distortion_Te_cooling)
            f[ind_Te]+= 4.0*DEF.rho-DEF.x[col]*DEF.Fx.xi_x[col];
        f[ind_Te]*=DEF.Th_g * DEF.dtau_C_dz;

        double Cemtot=0.0;
        if(runflags.include_H_DCBR)
        {
            Cemtot+=DEF.Cem[col];

            // virtual emission of Ly-c photons
            if(iV.include_Lyc_absorption && runflags.Lyc_cooling)
                Cemtot+=compute_dI_dzdyi_Lyc(DEF, col)/DEF.x[col];  // 1/x to allow w x3 to be used
        }

        f[ind_Te]+=Cemtot;
        f[ind_Te]*=DEF.convert_drhog_dz * DEF.Int_wx3[col];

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
// setup problem using full kernel
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_CSpack.cpp"

//==================================================================================================
//
// simple solver for late evolutions
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_late.cpp"

//==================================================================================================
//==================================================================================================
