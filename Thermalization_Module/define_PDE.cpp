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
#include "define_PDE.h"
#include "compute_Te.h"
#include "Spectral_functions.h"
#include "Integration_routines.h"
#include "Reionization.Recfast.h"
#include "Magnetic_fields.Recfast.h"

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
    bool include_distortion_Te_cooling, include_H_DCBR, rescale_Tg;
    bool coll_cooling;
    
    bool include_Xi_Dn_coupling;

    int indbuf_low, indbuf_high;

    // default setting
    define_PDE_runflags()
    {
        emission=1;
        escattering=1;
        
        derivative_extrapolation=1; // derivative extrapolation
        
        include_distortion_Te_cooling=1;
        include_H_DCBR=1;
        rescale_Tg=1;
        coll_cooling=0;
        
        // settings for Jacobian matrix and population coupling
        include_Xi_Dn_coupling=1;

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
void add_electron_scattering(double z, const vars_PDE_def &V, 
                             const vector<double> &xi, 
                             vector<double> &Ai, vector<double> &Bi, 
                             vector<double> &Ci, vector<double> &Di)
{
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(shared)	
#endif	
    for(int k=0; k<(int)xi.size(); k++) 
    {
        double x=xi[k], xi_T=V.phi*V.Fx.xi_x[k];
        double D_x=V.dtau_C_dz*V.Th_e*x*x;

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
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<(int)xi.size(); k++)
    {
        double x=xi[k], D_x=V.dtau_C_dz*V.Th_e*x*x;
        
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
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(shared)	
#endif	
    for(int k=0; k<(int)xi.size(); k++) 
    {
        double x=xi[k];
        double K_x=V.Gaunt(x, V.Tg, V.Te, V.Np, V.NHeII, V.NHeIII);
        double D_x=V.dtau_C_dz*K_x/pow(x, 3);

        Ci[k]+= -D_x * one_minus_exp_mx(V.phi *x);
        Di[k]+= -D_x * one_minus_exp_mx(V.Dphi*x) * V.Fx.exp_mx[k] / V.Fx.one_m_exp_mx[k];
        //-------------------------------------------------------------
        // alternative way of writing this for small Dxe/xe (CKS2012)
        //Di[k]+=-D_x * (-V.Fx.chi_x[k]*x) * one_minus_exp_mx(-xi[k]) * V.Drho;
    }

    return;
}

//==================================================================================================
void add_photon_emission_linearized(double z, vars_PDE_def &V,
                                    const vector<double> &xi,
                                    vector<double> &Ci, vector<double> &Di)
{
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<(int)xi.size(); k++)
    {
        double x=xi[k];
        double K_x=V.Gaunt(x, V.Tg, V.Tg, V.Np, V.NHeII, V.NHeIII);
        double D_x=V.dtau_C_dz*K_x/pow(x, 3);
        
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
    
    vector<double> sigma(xi.size());
    //compute_sigma_atomic(z, *(V.cosm), iV.nShells, xi, V.Tg, V.Te, iV.bb_trans, iV.initial.fb_trans, sigma, 1);
    compute_sigmaLyc_atomic(z, *(V.cosm), iV.nShells, xi, V.Tg, V.Te, sigma, 1);
    
    for(int k=0; k<(int)xi.size(); k++)
    {
        double x=xi[k];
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
void compute_boundary_condition_BB_Te(int i,
                                      const vars_PDE_def &DEF,
                                      const vector<double> &xi,
                                      const vector<double> &yi,
                                      double *f, int col)
{
    //==========================================================================================
    // boundary condition using blackbody at Te
    //==========================================================================================
    if(col==i) f[i]=-1.0;
    else if(col==xi.size())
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
void compute_boundary_condition_Flux(int i,
                                     const vars_PDE_def &DEF,
                                     const vector<double> &xi,
                                     const vector<double> &yi,
                                     const PDE_Stepper_Data &PDE_D,
                                     double *f, int col)
{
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
    else if(col==xi.size())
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
void compute_boundary_condition_derivative_extrapol_up(const vector<double> &xi,
                                                       const vector<double> &yi,
                                                       double *f, int col)
{
    //==========================================================================================
    // use derivative to smoothly extrapolate
    //==========================================================================================
    int nx=xi.size(), nr=nx-2;
    if(col==nx-1) f[nx-1]=-1.0;
    else if(col==nr  ) f[nx-1]=1.0+log(xi[nx-1]/xi[nr])/log(xi[nr]/xi[nr-1]);
    else if(col==nr-1) f[nx-1]=    log(xi[nx-1]/xi[nr])/log(xi[nr]/xi[nr-1]);
    else if(col<0)
    {
        double y_b=yi[nr]+(yi[nr]-yi[nr-1])*log(xi[nx-1]/xi[nr])/log(xi[nr]/xi[nr-1]);
        f[nx-1]=y_b-yi[nx-1];
    }

    return;
}

//==================================================================================================
void compute_boundary_condition_derivative_extrapol_low(const vector<double> &xi,
                                                        const vector<double> &yi,
                                                        double *f, int col)
{
    //==========================================================================================
    // use derivative to smoothly extrapolate
    //==========================================================================================
    if(col==0) f[0]=-1.0;
    else if(col==1) f[0]=1.0-log(xi[0]/xi[1])/log(xi[2]/xi[1]);
    else if(col==2) f[0]=    log(xi[0]/xi[1])/log(xi[2]/xi[1]);
    else if(col<0)
    {
        double y_b=yi[1]+(yi[2]-yi[1])*log(xi[0]/xi[1])/log(xi[2]/xi[1]);
        f[0]=y_b-yi[0];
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
void compute_boundary_condition_inner_y1(const vector<double> &xi,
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
                                        const vector<double> &xi,
                                        const vector<double> &Int_li,
                                        vector<double> &Cem, vector<double> &Dem, bool reset=1)
{
    vars_PDE_def &DEF=def_PDE_thermalization_Vars;
    const initial_def_PDE_vars &iV=Get_initial_def_PDE();
    
    //----------------------------------------------------------------------------------------------
    // reset everything, if requested
    //----------------------------------------------------------------------------------------------
    if(reset) for(int k=0; k<(int)xi.size(); k++) Cem[k]=Dem[k]=0.0;

    //----------------------------------------------------------------------------------------------
    // standard DC and ff terms
    //----------------------------------------------------------------------------------------------
    //if(defs_run.emission) add_photon_emission_linearized(z, DEF, xi, Cem, Dem);
    if(defs_run.emission) add_photon_emission(z, DEF, xi, Cem, Dem);
    
    //----------------------------------------------------------------------------------------------
    // add effect of Ly-c absorption only
    //----------------------------------------------------------------------------------------------
    if(iV.include_Lyc_absorption) add_Lyc_absorption(z, DEF, xi, Int_li, Cem, Dem);
    
    //----------------------------------------------------------------------------------------------
    // add effect of atomic transitions purely using Ne NH c sig_at [1-n {exp(xe)-1} ] term
    //----------------------------------------------------------------------------------------------
    if(iV.include_Atomic_Source_term && Atomic_approx==1 && z < z_crit_atomic)
        add_photon_emission_atomic(z, DEF, xi, Cem, Dem);
    
    return;
}

//==========================================================================================
// compute numerical derivatives of emission terms with respect to rho.
//==========================================================================================
void compute_rho_derivative_from_emission_terms(double z, double Drho,
                                                const vector<double> &xi,
                                                const vector<double> &Int_li,
                                                vector<double> &dCem, vector<double> &dDem,
                                                // will contain dDX_drho afterwards
                                                double f_Te[])
{
    vars_PDE_def &DEF=def_PDE_thermalization_Vars;
    const initial_def_PDE_vars &iV=Get_initial_def_PDE();

    int nx=xi.size();
    //double dDrho=DEF.rho*1.0e-9;
    double dDrho=Drho*1.0e-6+1.0e-15;
    
    update_temperatures(z, DEF, Drho-dDrho);
    def_thermalization_matter_emission(z, xi, Int_li, dCem, dDem, 1);  // dCem and dDem reset
    
    for(int ind=1; ind<nx-1; ind++){dCem[ind]*=-1.0; dDem[ind]*=-1.0;} // prepare derivative
    
    if(iV.evolve_Xe)
    {
        f_Te[1]=-define_PDE::Get_dXHI1s_dz_phot();
        f_Te[2]=-define_PDE::Get_dXHeI1s_dz_phot();
        f_Te[3]=-define_PDE::Get_dXHeII1s_dz_phot();
    }

    update_temperatures(z, DEF, Drho+dDrho);
    def_thermalization_matter_emission(z, xi, Int_li, dCem, dDem, 0);  // difference obtained

    // convert to rho derivative
    for(int ind=1; ind<nx-1; ind++)
    {
        dCem[ind]/=(2.0*dDrho);
        dDem[ind]/=(2.0*dDrho);
    }

    if(iV.evolve_Xe)
    {
        f_Te[1]+=define_PDE::Get_dXHI1s_dz_phot();
        f_Te[2]+=define_PDE::Get_dXHeI1s_dz_phot();
        f_Te[3]+=define_PDE::Get_dXHeII1s_dz_phot();
        
        for(int k=1; k<=3; k++) f_Te[k]/=(2.0*dDrho);
    }

    // reset rho-dependent values
    update_temperatures(z, DEF, Drho);
    
    return;
}

//==================================================================================================
void def_thermalization(double z,
                        const vector<double> &xi,
                        const vector<double> &Int_li,
                        vector<double> &Ai, vector<double> &Bi,
                        vector<double> &Ci, vector<double> &Di,
                        vector<double> &Cem, vector<double> &Dem)
{
    vars_PDE_def &DEF=def_PDE_thermalization_Vars;
    const initial_def_PDE_vars &iV=Get_initial_def_PDE();
    
    //==============================================================================================
    // reset everything
    //==============================================================================================
    for(int k=0; k<(int)xi.size(); k++) Ai[k]=Bi[k]=Ci[k]=Di[k]=0.0;

    //==============================================================================================
    // electron scattering
    //==============================================================================================
    //if(defs_run.escattering) add_electron_scattering_linearized(z, DEF, xi, Ai, Bi, Ci, Di);
    if(defs_run.escattering) add_electron_scattering(z, DEF, xi, Ai, Bi, Ci, Di);

    //==============================================================================================
    // matter-photon emission processes [separate info used to compute heating integrals]
    //==============================================================================================
    def_thermalization_matter_emission(z, xi, Int_li, Cem, Dem);

    //----------------------------------------------------------------------------------------------
    // add matter-photon emission processes back
    //----------------------------------------------------------------------------------------------
    for(int k=0; k<(int)xi.size(); k++){ Ci[k]+=Cem[k]; Di[k]+=Dem[k]; }

    //==============================================================================================
    // add external photon injection for decaying particles (depends on lifetime and abundance)
    //==============================================================================================
    if(iV.include_photon_injection_decay)
       add_photon_injection_decaying_particle(z, DEF, xi, Di);
    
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
                               const vector<double> &Int_li,
                               const vector<double> &Ci, const vector<double> &Di)
{
    double dDI_dz=0.0;

    for(int k=0+defs_run.indbuf_low; k<(int)xi.size()-defs_run.indbuf_high; k++)
        dDI_dz+= pow(xi[k], 3) * Int_li[k] * (Ci[k]*yi[k]+Di[k]);
    
    return dDI_dz;
}

//==================================================================================================
// normal temperature equation (rho_e)
//==================================================================================================
void def_drho_dz(double z,
                 const vector<double> &xi,
                 const vector<double> &yi,
                 const vector<double> &Int_li,
                 vars_PDE_def &DEF,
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
        compute_Te_eq_and_Integrals(xi, yi, Int_li, DEF.Fx.xi_x,
                                    DEF.Tg, DEF.G31, DEF.DG31, DEF.DG21,
                                    DEF.I4, DEF.DI4, Teq);
        
        rho_g=compute_rho_g(DEF.Tg, DEF.G31);
        Drho_eq=(0.25*DEF.DI4-DEF.DG31)/DEF.G31;
    }

    drho_dt+= 4.0*rho_g/DEF.alpha_h * DEF.dtau_C_dt * (Drho_eq-DEF.Drho);
    
    //==============================================================================================
    // Hubble term
    //==============================================================================================
    if(DEF.inputs.initial.include_Hubble) drho_dt+=-DEF.Hz*DEF.rho;
    
    //==============================================================================================
    // return result after converting to redshift
    //==============================================================================================
    drho_dz= drho_dt * DEF.dt_dz;
    
    //==============================================================================================
    // photon emission cooling / heating
    //==============================================================================================
    if(defs_run.include_H_DCBR)
    {
        // == int x^3 dn_dz dx
        double dDI_dz=compute_dDI_dz_emission(z, xi, yi, Int_li, DEF.Cem, DEF.Dem);

        //------------------------------------------------------------------------------------------
        // add virtual cooling term from fact that photons are recombing Ly-c heating term
        //------------------------------------------------------------------------------------------
        if(Get_initial_def_PDE().include_Lyc_absorption)
            dDI_dz+=compute_virtual_dDI_dz_Lyc_absorption(DEF, yi);
        
        //------------------------------------------------------------------------------------------
        // convert int x^3 dn_dt dx to drho/dz
        //------------------------------------------------------------------------------------------
        drho_dz+=-(rho_g/DEF.G31) * dDI_dz / (DEF.alpha_h*DEF.Th_g);
    }
    
    //==============================================================================================
    // add some heating terms like in Recfast++ module...
    //==============================================================================================
// JC: revisit
//    double fvec[3]={0,0,0};
//    evaluate_reionization_terms(z, DEF.Hz, DEF.Xp, DEF.XHeII, 0.0, 0.0, fvec);
//
//    if(z<1.5e+3 && defs_run.coll_cooling)
//        evaluate_magnetic_field_heating_RF_colls(z, DEF.Hz, DEF.cosm->fHe(),
//                                                 DEF.NH*1.0e+6, // RF in 1/m^3
//                                                 DEF.Xp, DEF.XHeII, DEF.Te, fvec);
//
//    drho_dz+=fvec[2]/DEF.Tg;
    //==============================================================================================

    return;
}

//==================================================================================================
// derivative of the temperature equation with respect to rho_e
//==================================================================================================
void def_d2rho_dzdrho(double z,
                      const vector<double> &xi,
                      const vector<double> &yi,
                      const vector<double> &Int_li,
                      vars_PDE_def &DEF,
                      double &d2rho_dzdrho)
{
    //==============================================================================================
    // Compton term
    //==============================================================================================
    double rho_g=compute_rho_g(DEF.Tg);
    
    if(defs_run.include_distortion_Te_cooling)
    {
        double Teq;
        compute_Te_eq_and_Integrals(xi, yi, Int_li, DEF.Fx.xi_x,
                                    DEF.Tg, DEF.G31, DEF.DG31, DEF.DG21,
                                    DEF.I4, DEF.DI4, Teq);

        rho_g=compute_rho_g(DEF.Tg, DEF.G31);
    }
    
    double d2rho_dtdrho=-4.0*rho_g/DEF.alpha_h * DEF.dtau_C_dt;

    //==============================================================================================
    // Hubble term
    //==============================================================================================
    if(DEF.inputs.initial.include_Hubble) d2rho_dtdrho+=-DEF.Hz;
    
    //==============================================================================================
    // return result after converting to redshift
    //==============================================================================================
    d2rho_dzdrho= d2rho_dtdrho * DEF.dt_dz;

    //==============================================================================================
    // photon emission cooling / heating
    //==============================================================================================
    if(defs_run.include_H_DCBR)
    {
        // == int x^3 dn_dzdrho dx
        double d2DI_dzdrho=compute_dDI_dz_emission(z, xi, yi, Int_li, DEF.dCem_drho, DEF.dDem_drho);
        
        //------------------------------------------------------------------------------------------
        // add virtual cooling term from fact that photons are recombing Ly-c heating term
        //------------------------------------------------------------------------------------------
        if(Get_initial_def_PDE().include_Lyc_absorption)
            d2DI_dzdrho+=compute_virtual_d2DI_dzdrho_Lyc_absorption(DEF, yi);
        
        //------------------------------------------------------------------------------------------
        // convert int x^3 dn_dt dx to d2rho/dzdrho
        //------------------------------------------------------------------------------------------
        d2rho_dzdrho+=-(rho_g/DEF.G31) * d2DI_dzdrho / (DEF.alpha_h*DEF.Th_g);
    }

    //==============================================================================================
    // add some heating terms like in Recfast++ module...
    //==============================================================================================
// JC: revisit
//    if(z<1.5e+3 && defs_run.coll_cooling)
//    {
//        double fvec[3];
//        evaluate_magnetic_field_heating_RF_colls(z, DEF.Hz, DEF.cosm->fHe(),
//                                                 DEF.NH*1.0e+6, // RF in 1/m^3
//                                                 DEF.Xp, DEF.XHeII,
//                                                 DEF.Te*(1.0-1.0e-8), fvec);
//
//        fvec[2]=-fvec[2];
//        evaluate_magnetic_field_heating_RF_colls(z, DEF.Hz, DEF.cosm->fHe(),
//                                                 DEF.NH*1.0e+6, // RF in 1/m^3
//                                                 DEF.Xp, DEF.XHeII,
//                                                 DEF.Te*(1.0+1.0e-8), fvec);
//        fvec[2]/=DEF.Te*(2.0e-8);
//
//        d2rho_dzdrho+=fvec[2];
//    }
    //==============================================================================================

    return;
}

void def_drho_dzdXe(double z,
                    const vector<double> &xi,
                    const vector<double> &yi,
                    const vector<double> &Int_li,
                    vars_PDE_def &DEF,
                    double &drho_dz_dXe)
{
    //==============================================================================================
    // Compton term
    //==============================================================================================
    double rho_g=compute_rho_g(DEF.Tg), Drho_eq=0.0;

    if(defs_run.include_distortion_Te_cooling)
    {
        double Teq;
        compute_Te_eq_and_Integrals(xi, yi, Int_li, DEF.Fx.xi_x,
                                    DEF.Tg, DEF.G31, DEF.DG31, DEF.DG21,
                                    DEF.I4, DEF.DI4, Teq);
        
        rho_g=compute_rho_g(DEF.Tg, DEF.G31);
        Drho_eq=(0.25*DEF.DI4-DEF.DG31)/DEF.G31;
    }
    
    drho_dz_dXe= 4.0*rho_g/1.5 * DEF.dtau_C_dz/DEF.Ne * (Drho_eq-DEF.Drho)
                    * (1.0+DEF.cosm->fHe())/pow(1.0+DEF.cosm->fHe()+DEF.Xe, 2);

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
                  double XHI, double XHeI, double XHeII,
                  PDE_Stepper_Data &PDE_D,
                  double *f, int col)
{
    vars_PDE_def &DEF=def_PDE_thermalization_Vars;
    const initial_def_PDE_vars iV=Get_initial_def_PDE();
    int nx=xi.size();
    int ind_Te=nx;

    //==============================================================================================
    // switch off DC emission at very late times
    //==============================================================================================
    if(z<2.0e+3 && (iV.emission_mode==0 || iV.emission_mode==2)) DEF.Gaunt=Gaunt_fac_BR;
    if(z<2.0e+3 &&  iV.emission_mode==4) DEF.Gaunt=Gaunt_fac_BR_brpack;

    //==============================================================================================
    // update time-dependent variables 
    //==============================================================================================
    if(DEF.rho_pre!=1.0+Drho || DEF.z_pre!=z ||
       DEF.XHI_pre!=XHI || DEF.XHeI_pre!=XHeI || DEF.XHeII_pre!=XHeII)
    {
        DEF.rho_pre=1.0+Drho;
        DEF.z_pre=z;
        DEF.XHI_pre=XHI;
        DEF.XHeI_pre=XHeI;
        DEF.XHeII_pre=XHeII;
        
        update_densities(z, DEF, XHI, XHeI, XHeII);
        update_temperatures(z, DEF, Drho);
        
        def_thermalization(z, xi, PDE_D.LG.Int_li, PDE_D.Ai, PDE_D.Bi,
                           PDE_D.Ci, PDE_D.Di, DEF.Cem, DEF.Dem);
    }
    
    //==============================================================================================
    // reset everything all the time just to be safe
    //==============================================================================================
    for(int i=0; i<neq; i++) f[i]=0.0;
    
    //==============================================================================================
    //
    // choose with type of boundary condition
    //
    //==============================================================================================
    int l_bound_D=0;    // 0: n=ne; 1: Flux condition, 2: derivative-extrapolation
    int u_bound_D=1;    // 0: n=ne; 1: Flux condition, 2: derivative-extrapolation
    
    //if(!Get_initial_def_PDE().include_photon_injection_decay)
    u_bound_D=(z<1200.0 && defs_run.derivative_extrapolation ? 2 : u_bound_D);
    //u_bound_D=(iV.x_dec/(1.0+z)<xi.back() ? 1 : 3);
    if(iV.include_photon_injection_decay && xi.back()>500.0) u_bound_D=3;
    double y_up=1.0e-300;
    // late time evolution of lower boundary
    if(z<1.0e+3) l_bound_D=2;
    
    //==============================================================================================
    // set boundary condition [they are always required and only affect f[0] and f[nx-1]
    //==============================================================================================
    if(l_bound_D==0) compute_boundary_condition_BB_Te(0, DEF, xi, yi, f, col);
    else if(l_bound_D==1) compute_boundary_condition_Flux(0, DEF, xi, yi, PDE_D, f, col);
    else if(l_bound_D==2) compute_boundary_condition_derivative_extrapol_low(xi, yi, f, col);
    else if(l_bound_D==3) compute_boundary_condition_inner_y1(xi, yi, f, col);
    else throw_error("PDE_CODE_def", "lower boundary condition invalid", -1);
    
    if(u_bound_D==0) compute_boundary_condition_BB_Te(nx-1, DEF, xi, yi, f, col);
    else if(u_bound_D==1) compute_boundary_condition_Flux(nx-1, DEF, xi, yi, PDE_D, f, col);
    else if(u_bound_D==2) compute_boundary_condition_derivative_extrapol_up(xi, yi, f, col);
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
        compute_derivatives(yi, PDE_D, PDE_D.dyi, PDE_D.ddyi);
        
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
        for(int i=1; i<nx-1; i++)
        {
            f[i] =PDE_D.Ai[i]*PDE_D.ddyi[i];
            f[i]+=PDE_D.Bi[i]*PDE_D.dyi [i];
            f[i]+=PDE_D.Ci[i]*yi[i];
            f[i]+=PDE_D.Di[i];
        }
        
        //==========================================================================================
        // ODE for Drho
        //==========================================================================================
        def_drho_dz(z, xi, yi, PDE_D.LG.Int_li, DEF, f[ind_Te]);

        //==========================================================================================
        // follow ground-state populations
        //==========================================================================================
        if(iV.evolve_Xe)
        {
            //--------------------------------------------------------------------------------------
            // add Ly-c terms
            //--------------------------------------------------------------------------------------
            if(Get_initial_def_PDE().include_Lyc_absorption)
            {
                DEF.dXHI1s_dz_phot  =compute_DXHI1s_Lyc_absorption(DEF, yi);
                DEF.dXHeI1s_dz_phot =compute_DXHeI1s_Lyc_absorption(DEF, yi);
                DEF.dXHeII1s_dz_phot=compute_DXHeII1s_Lyc_absorption(DEF, yi);
            }

            evaluate_all_Xi_parts(z, XHI, XHeI, XHeII, DEF.Te, &f[ind_Te]);
        }
        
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
            cout << corr_v[sel] << " "
                 << PDE_D.Ai[sel]*PDE_D.ddyi[sel]+PDE_D.Bi[sel]*PDE_D.dyi[sel]
                   +PDE_D.Ci[sel]*yi[sel]+PDE_D.Di[sel] << endl;
            
            // add Kernel description and remove Kompaneetz terms
            for(int i=1; i<nx-1; i++)
                if(xi[i]>xKmin && xi[i]<xKmax)
                    f[i]+=corr_v[i];
                    //-(PDE_D.Ai[i]*PDE_D.ddyi[i]+PDE_D.Bi[i]*PDE_D.dyi[i]+PDE_D.Ci[i]*yi[i]+PDE_D.Di[i]);

            // restore state of A, B, C, D arrays
            //def_thermalization(z, xi, PDE_D.Ai, PDE_D.Bi, PDE_D.Ci, PDE_D.Di, DEF.Cem, DEF.Dem);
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
    else if(col==ind_Te)
    {
        compute_rho_derivative_from_emission_terms(z, Drho, xi, PDE_D.LG.Int_li,
                                                   DEF.dCem_drho, DEF.dDem_drho,
                                                   &f[ind_Te]);
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(shared)	
#endif
        for(int ind=1; ind<nx-1; ind++) // !! do not include boundary terms here !!
        {
            if(defs_run.escattering)    // bug fixed, Feb 7th 2019, JC
            {
                double D_xg=DEF.Th_g*DEF.dtau_C_dz*pow(xi[ind], 2);
                f[ind]+=D_xg            *PDE_D.ddyi[ind];
                f[ind]+=D_xg*4.0/xi[ind]*PDE_D.dyi [ind];
                f[ind]+=D_xg*DEF.Fx.chi_x[ind]*(4.0/xi[ind]-DEF.Fx.xi_x[ind]);
            }
            
            f[ind]+=DEF.dCem_drho[ind]*yi[ind] + DEF.dDem_drho[ind];
        }

        //==========================================================================================
        // rhoe derivative itself
        //==========================================================================================
        def_d2rho_dzdrho(z, xi, yi, PDE_D.LG.Int_li, DEF, f[ind_Te]);
        
        //==========================================================================================
        // do numerical derivative with respect to Drho for populations
        //==========================================================================================
        if(Get_initial_def_PDE().evolve_Xe)
            do_derivative_Recfast_part(z, 3, XHI, XHeI, XHeII, DEF.Te, Drho, &f[ind_Te+1]);
    }
    //==============================================================================================
    else if(col==ind_Te+1 || col==ind_Te+2 || col==ind_Te+3)
    {
        int iX=col-(ind_Te+1);
        // Xe = 1-XHI + XHeII + 2*(fHe-XHeI-XHeII)
        double dXe_dXi=(iX==1 ? -2.0 : -1.0)*DEF.NH/DEF.Ne;

        //==========================================================================================
        // do numerical derivatives with respect to XHI, XHeI and XHeII
        //==========================================================================================
        if(Get_initial_def_PDE().evolve_Xe)
        {
            do_derivative_Recfast_part(z, iX, XHI, XHeI, XHeII, DEF.Te, Drho, &f[ind_Te+1]);
            
        #ifdef OPENMP_ACTIVATED
        #pragma omp parallel for default(shared)
        #endif
            for(int ind=1; ind<nx-1; ind++) // !! do not include boundary terms here !!
            {
                if(defs_run.escattering)
                {
                    double x=xi[ind], xi_T=DEF.phi*DEF.Fx.xi_x[ind];
                    double D_x=dXe_dXi*DEF.dtau_C_dz*DEF.Th_e*x*x;

                    f[ind]+= D_x                *PDE_D.ddyi[ind];
                    f[ind]+= D_x * (4.0/x+xi_T) *PDE_D.dyi [ind];
                    f[ind]+= D_x * xi_T * (4.0/x+DEF.Fx.dlnxi_dx[ind]) * yi[ind];
                    f[ind]+=-D_x * DEF.Dphi * DEF.Fx.chi_x[ind] * (4.0/x-DEF.Fx.xi_x[ind]);
                }
            }
        
            double dum=0.0;
            def_drho_dzdXe(z, xi, yi, PDE_D.LG.Int_li, DEF, dum);
            
            f[ind_Te]+=dum*dXe_dXi;
        }
    }

    //==============================================================================================
    // include effect of distortions into temperature equation
    //==============================================================================================    
    if(col>=defs_run.indbuf_low && col<nx-1-defs_run.indbuf_high) // modified Dec 3rd, 2013
    {
        f[ind_Te]=0.0;
        
        // did partial integration by hand assuming Dn/npl << 1
        if(defs_run.include_distortion_Te_cooling)
            f[ind_Te]+= xi[col]*DEF.Fx.xi_x[col]-4.0*DEF.rho;
        
        if(defs_run.include_H_DCBR)
            f[ind_Te]+=-DEF.Cem[col] / DEF.Th_g / DEF.dtau_C_dz;

        f[ind_Te]*=DEF.kappa_g_h * pow(xi[col], 3) * PDE_D.LG.Int_li[col];

        // virtual emission of Ly-c photons
        if(Get_initial_def_PDE().include_Lyc_absorption)
            f[ind_Te]+=-DEF.kappa_g_h * DEF.K_Lyc_x[col] / DEF.Th_g / DEF.dtau_C_dz;
        
        // coupling of populations to distortions part
        if(Get_initial_def_PDE().evolve_Xe && defs_run.include_Xi_Dn_coupling)
        {
            f[ind_Te+1]+=define_PDE::Get_ddXHI1s_dzdyi_phot(col);
            f[ind_Te+2]+=define_PDE::Get_ddXHeI1s_dzdyi_phot(col);
            f[ind_Te+3]+=define_PDE::Get_ddXHeII1s_dzdyi_phot(col);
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



