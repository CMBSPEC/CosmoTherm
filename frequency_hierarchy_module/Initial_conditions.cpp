//==================================================================================================
// Author: Jens Chluba (Dec 2025)
//
// following https://ui.adsabs.harvard.edu/abs/2013MNRAS.434.1619C/abstract
//==================================================================================================
// variables relative to Ma and Bertschinger:
//
// psi --> psi
// phi --> - phi
// Theta_l = F_l/4
// Theta_0 = delta/4
// Theta_1 = theta/3/k
// Theta_2 = sigma/2 (== F_2/4)
//
//==================================================================================================

#include <iostream>
#include <iomanip>
#include <string>
#include <fstream>
#include <cmath>

#include "Definitions.h"
#include "physical_consts.h"
#include "routines.h"
#include "Cosmos.h"
#include "Initial_conditions.h"

using namespace std;

//==================================================================================================
// adiabatic initial conditions
//==================================================================================================
void set_adiabatic_FH(double keta, double A_zeta,
                      double z, Cosmos *cosm,
                      int index_phi,
                      int index_delta_dm, int index_v_dm,
                      int index_delta_b, int index_v_b,
                      int index_theta, int index_neutrino,
                      double* state)
{
    // cosmology parts
    double R_Nu    =  cosm->R_Nu(z);
    
    // main variables
    double psi     =  10.0/(15.0+4.0*R_Nu)*A_zeta;
    double phi     = -(1.0+2.0/5.0*R_Nu)*psi;        // '-' relative to Chluba & Grin 2013
    double delta_g = -2.0*psi;
    double v_b     =  keta*psi/2.0;                  // v_b = theta_b / k

    state[index_phi     ] = phi;                     // phi
    
    state[index_delta_dm] = 3.0/4.0*delta_g;         // delta_dm
    state[index_v_dm    ] = v_b;                     // v_dm
    state[index_delta_b ] = 3.0/4.0*delta_g;         // delta_b
    state[index_v_b     ] = v_b;                     // v_b
    
    state[index_neutrino+0] = delta_g/4.0;           // neutrino_0
    state[index_neutrino+1] = v_b/3.0;               // neutrino_1
    state[index_neutrino+2] = keta*v_b/15.0;         // neutrino_2

    state[index_theta+0] = delta_g/4.0;              // theta_0
    state[index_theta+1] = v_b/3.0;                  // theta_1
}

//==================================================================================================
// baryon isocurvature initial conditions
//==================================================================================================
void set_baryon_iso_FH(double keta, double A_zeta,
                       double z, Cosmos *cosm,
                       int index_phi,
                       int index_delta_dm, int index_v_dm,
                       int index_delta_b, int index_v_b,
                       int index_theta, int index_neutrino,
                       double* state)
{
    // cosmology parts
    double R_Nu=cosm->R_Nu(z);
    double R_b =cosm->R_b(z);
    double C_dg=cosm->Get_H0()*cosm->Get_O_m()/sqrt(cosm->Get_O_r())/4.0/const_cl;
    double tau =C_dg*cosm->eta(z);

    // main variables
    double psi     =-0.5*R_b*tau*(15.0-4.0*R_Nu)/(15.0+2.0*R_Nu)*A_zeta;
    double phi     = 0.5*R_b*tau*(15.0+4.0*R_Nu)/(15.0+2.0*R_Nu)*A_zeta;
    double delta_g =-4.0*phi;
    double v_b     = 15.0*keta*psi/(15.0-4.0*R_Nu);

    state[index_phi     ] = phi;                     // phi
    state[index_delta_dm] = 3.0/4.0*delta_g;         // delta_dm
    state[index_v_dm    ] = psi*keta/3.0;            // v_dm
    state[index_delta_b ] = A_zeta+3.0/4.0*delta_g;  // delta_b
    state[index_v_b     ] = v_b;                     // v_b
    
    state[index_neutrino+0] = delta_g/4.0;           // neutrino_0
    state[index_neutrino+1] = v_b/3.0;               // neutrino_1
    state[index_neutrino+2] = 2.0/45.0*keta*v_b;     // neutrino_2
    
    state[index_theta+0] = delta_g/4.0;              // theta_0
    state[index_theta+1] = v_b/3.0;                  // theta_1
}

//==================================================================================================
// cdm isocurvature initial conditions
//==================================================================================================
void set_CDM_iso_FH(double keta, double A_zeta,
                   double z, Cosmos *cosm,
                   int index_phi,
                   int index_delta_dm, int index_v_dm,
                   int index_delta_b, int index_v_b,
                   int index_theta, int index_neutrino,
                   double* state)
{
    // cosmology parts
    double R_Nu=cosm->R_Nu(z);
    double R_c =cosm->R_c(z);
    double C_dg=cosm->Get_H0()*cosm->Get_O_m()/sqrt(cosm->Get_O_r())/4.0/const_cl;
    double tau =C_dg*cosm->eta(z);

    // main variables
    double psi     =-0.5*R_c*tau*(15.0-4.0*R_Nu)/(15.0+2.0*R_Nu)*A_zeta;
    double phi     = 0.5*R_c*tau*(15.0+4.0*R_Nu)/(15.0+2.0*R_Nu)*A_zeta;
    double delta_g =-4.0*phi;
    double v_b     = 15.0*keta*psi/(15.0-4.0*R_Nu);

    state[index_phi     ] = phi;                     // phi
    state[index_delta_dm] = A_zeta+3.0/4.0*delta_g;  // delta_dm
    state[index_v_dm    ] = psi*keta/3.0;            // v_dm
    state[index_delta_b ] = 3.0/4.0*delta_g;         // delta_b
    state[index_v_b     ] = v_b;                     // v_b

    state[index_neutrino+0] = delta_g/4.0;           // neutrino_0
    state[index_neutrino+1] = v_b/3.0;               // neutrino_1
    state[index_neutrino+2] = 2.0/45.0*keta*v_b;     // neutrino_2
    
    state[index_theta+0] = delta_g/4.0;              // theta_0
    state[index_theta+1] = v_b/3.0;                  // theta_1
}

//==================================================================================================
// nu density isocurvature initial conditions
//==================================================================================================
void set_nu_iso_FH(double keta, double A_zeta,
                   double z, Cosmos *cosm,
                   int index_phi,
                   int index_delta_dm, int index_v_dm,
                   int index_delta_b, int index_v_b,
                   int index_theta, int index_neutrino,
                   double* state)
{
    // cosmology parts
    double R_Nu=cosm->R_Nu(z);
    double R_g =1.0-R_Nu;
    
    // main variables
    double psi     = -2.0*R_Nu/(15.0+4.0*R_Nu)*A_zeta;
    double phi     = psi/2.0;
    double delta_g = (11.0+8.0*R_Nu)*phi/R_g;
    double delta_nu=-(15.0+8.0*R_Nu)*phi/R_Nu;
    double v_b     = 19.0/4.0*phi*keta/R_g;
    double v_nu    =-15.0/4.0*phi*keta/R_Nu;
    
    state[index_phi     ] = phi;                     // phi
    state[index_delta_dm] =-3.0*phi;                 // delta_dm
    state[index_v_dm    ] = phi*keta;                // v_dm
    state[index_delta_b ] =-3.0*phi;                 // delta_b
    state[index_v_b     ] = v_b;                     // v_b
    
    state[index_neutrino+0] = delta_nu/4.0;          // neutrino_0
    state[index_neutrino+1] = v_nu/3.0;              // neutrino_1
    state[index_neutrino+2] = keta*v_nu/15.0;        // neutrino_2
    
    state[index_theta+0] = delta_g/4.0;              // theta_0
    state[index_theta+1] = v_b/3.0;                  // theta_1
}

//==================================================================================================
// nu velocity isocurvature initial conditions
//==================================================================================================
void set_nuv_iso_FH(double keta, double A_zeta,
                    double z, Cosmos *cosm,
                    int index_phi,
                    int index_delta_dm, int index_v_dm,
                    int index_delta_b, int index_v_b,
                    int index_theta, int index_neutrino,
                    double* state)
{
    // cosmology parts
    double R_Nu=cosm->R_Nu(z);
    double R_g =1.0-R_Nu;
    
    // main variables
    double psi     = -4.0*R_Nu/(5.0+4.0*R_Nu)/keta*A_zeta;
    double phi     = psi;
    double delta_g =-4.0*phi;
    double v_b     = 9.0/4.0*psi*keta/R_g;
    double v_nu    = A_zeta+psi*keta;

    state[index_phi     ] = phi;                     // phi
    state[index_delta_dm] = 3.0/4.0*delta_g;         // delta_dm
    state[index_v_dm    ] = phi*keta;                // v_dm
    state[index_delta_b ] = 3.0/4.0*delta_g;         // delta_b
    state[index_v_b     ] = v_b;                     // v_b
    
    state[index_neutrino+0] = delta_g/4.0;           // neutrino_0
    state[index_neutrino+1] = v_nu/3.0;              // neutrino_1
    state[index_neutrino+2] =-psi*keta*keta/6.0/R_Nu;// neutrino_2
    
    state[index_theta+0] = delta_g/4.0;              // theta_0
    state[index_theta+1] = v_b/3.0;                  // theta_1
}

//==================================================================================================
void set_initial_conditions_all(double keta, double z, Cosmos *cosm,
                                int index_phi,
                                int index_delta_dm, int index_v_dm,
                                int index_delta_b, int index_v_b,
                                int index_theta, int index_neutrino,
                                double* state, int neq, string pert_mode)
{
    cout << pert_mode << endl;
    
    // Ma & Bertschinger -> C = 0.5
    double A_zeta=1.0;   // to set amplitude of P_zeta(k)

    // reset everything
    for (int i{0}; i<neq; ++i) state[i] = 0.0;
    
    void (*fun)(double keta, double A_zeta, double z, Cosmos *cosm,
                int index_phi, int index_delta_dm, int index_v_dm, int index_delta_b,
                int index_v_b, int index_theta, int index_neutrino, double* state)=NULL;
    
    if(pert_mode=="adiabatic") fun=set_adiabatic_FH;
    else if(pert_mode=="baryon-iso") fun=set_baryon_iso_FH;
    else if(pert_mode=="CDM-iso") fun=set_CDM_iso_FH;
    else if(pert_mode=="nu-iso") fun=set_nu_iso_FH;
    else if(pert_mode=="nuv-iso") fun=set_nuv_iso_FH;
    else throw_error("set_initial_conditions_all", "pert_mode = "+pert_mode+" unknown", 1);
    
    fun(keta, A_zeta, z, cosm,
        index_phi, index_delta_dm, index_v_dm, index_delta_b,
        index_v_b, index_theta, index_neutrino, state);
    
    return;
}


//==================================================================================================
//==================================================================================================
