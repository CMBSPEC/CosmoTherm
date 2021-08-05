//==================================================================================================
// Author: Jens ; (Oct 2011)
// Last modification: Oct 2011
// CITA, University of Toronto
// All rights reserved.
//==================================================================================================
// variables relative to Ma and Bertschinger:
//
// psi --> psi
// phi --> - phi
// Theta_l = F_l/4
// Theta_0 = delta/4
// Theta_1 = theta/3/k
// Theta_2 = sigma/2
//
//==================================================================================================

#include <iostream>
#include <iomanip>
#include <string>
#include <fstream>
#include <cmath>

#include "Anisotropies.h"
#include "Cosmos.h"
#include "Anisotropies_ancillary_functions.h"
#include "evalode_perturbed_Rec.h"
#include "Definitions.h"
#include "physical_consts.h"
#include "routines.h"
#include "Integration_routines.h"
#include "ODE_solver.h"
#include <gsl/gsl_sort_double.h>

using namespace std;
using namespace ODE_solver;

//==================================================================================================
// initial conditions
//==================================================================================================
void Anisotropies::define_initial_conditions_adiabatic(double z, double ktau, double *y, int neq)
{
    double R_Nu=cosm_ptr->R_Nu(z);
    double Psi=10.0/(15.0+4.0*R_Nu);
    double delta_g=-2.0*Psi;
    double theta_c=0.5*ktau*Psi;

    y[0]+=-(1.0+0.4*R_Nu)*Psi*P_zeta.A_zeta;
    //
    y[1]+=0.75*delta_g*P_zeta.A_zeta;
    y[2]+=theta_c*P_zeta.A_zeta;
    //
    y[3]+=0.75*delta_g*P_zeta.A_zeta;
    y[4]+=theta_c*P_zeta.A_zeta;
    //
    y[index_Nu+0]+=delta_g/4.0*P_zeta.A_zeta;
    y[index_Nu+1]+=theta_c/3.0*P_zeta.A_zeta;
    y[index_Nu+2]+=ktau*theta_c/15.0*P_zeta.A_zeta; // old (equivalent) defintion was: 4.0/15.0*ktau*theta_c/4.0

    //
    y[index_gamma+0]+=delta_g/4.0*P_zeta.A_zeta;
    y[index_gamma+1]+=theta_c/3.0*P_zeta.A_zeta;

    z_data.Psi_m_Phi=Psi-y[0]; //[TKITE] added this for psi updates without full ODE evolution
    // MUST ADD PSI EVOLUTION IN OTHER INITIAL CONDITIONS

    return;
}

void Anisotropies::define_initial_conditions_isobaryon(double z, double ktau, double *y, int neq)
{
    double C_dg=cosm_ptr->Get_H0()*cosm_ptr->Get_O_m()/sqrt(cosm_ptr->Get_O_r())/4.0/const_cl;

    double R_Nu=cosm_ptr->R_Nu(z);
    double R_b=cosm_ptr->R_b(z);
    double tau=C_dg*eta_loc(z);
    //
    double Psi=0.5*R_b*tau*(4.0*R_Nu-15.0)/(15.0+2.0*R_Nu);
    double phi=0.5*R_b*tau*(4.0*R_Nu+15.0)/(15.0+2.0*R_Nu);
    //
    double theta_c= Psi*ktau/3.0;
    double theta_g=-15.0*ktau*Psi/(4.0*R_Nu-15.0);
    //
    double delta_g=-4.0*phi;

    y[0]+=phi*P_zeta.A_zeta;                                           // phi
    //
    y[1]+=0.75*delta_g*P_zeta.A_zeta;                                  // delta_c
    y[2]+=theta_c*P_zeta.A_zeta;                                       // theta_c
    //
    y[3]+=(1.0+0.75*delta_g)*P_zeta.A_zeta;                            // delta_b
    y[4]+=theta_g*P_zeta.A_zeta;                                       // theta_b
    //
    y[index_Nu+0]+=delta_g/4.0*P_zeta.A_zeta;                          // nu_0
    y[index_Nu+1]+=theta_g/3.0*P_zeta.A_zeta;                          // nu_1
    y[index_Nu+2]+=2.0/45.0*ktau*theta_g*P_zeta.A_zeta;                // nu_2
    //
    y[index_gamma+0]+=delta_g/4.0*P_zeta.A_zeta;                       // gamma_0
    y[index_gamma+1]+=theta_g/3.0*P_zeta.A_zeta;                       // gamma_1

    return;
}

void Anisotropies::define_initial_conditions_isoCDM(double z, double ktau, double *y, int neq)
{
    double C_dg=cosm_ptr->Get_H0()*cosm_ptr->Get_O_m()/sqrt(cosm_ptr->Get_O_r())/4.0/const_cl;

    double R_Nu=cosm_ptr->R_Nu(z);
    double R_c=cosm_ptr->R_c(z);
    double tau=C_dg*eta_loc(z);
    //
    double Psi=0.5*R_c*tau*(4.0*R_Nu-15.0)/(15.0+2.0*R_Nu);
    double phi=0.5*R_c*tau*(4.0*R_Nu+15.0)/(15.0+2.0*R_Nu);
    //
    double theta_c= Psi*ktau/3.0;
    double theta_g=-15.0*ktau*Psi/(4.0*R_Nu-15.0);
    //
    double delta_g=-4.0*phi;

    y[0]+=phi*P_zeta.A_zeta;                                           // phi
    //
    y[1]+=(1.0+0.75*delta_g)*P_zeta.A_zeta;                            // delta_c
    y[2]+=theta_c*P_zeta.A_zeta;                                       // theta_c
    //
    y[3]+=0.75*delta_g*P_zeta.A_zeta;                                  // delta_b
    y[4]+=theta_g*P_zeta.A_zeta;                                       // theta_b
    //
    y[index_Nu+0]+=delta_g/4.0*P_zeta.A_zeta;                          // nu_0
    y[index_Nu+1]+=theta_g/3.0*P_zeta.A_zeta;                          // nu_1
    y[index_Nu+2]+=2.0/45.0*ktau*theta_g*P_zeta.A_zeta;                // nu_2
    //
    y[index_gamma+0]+=delta_g/4.0*P_zeta.A_zeta;                       // gamma_0
    y[index_gamma+1]+=theta_g/3.0*P_zeta.A_zeta;                       // gamma_1

    return;
}

void Anisotropies::define_initial_conditions_isoNu(double z, double ktau, double *y, int neq)
{
    double R_Nu=cosm_ptr->R_Nu(z);
    double R_g=1.0-R_Nu;
    double phi=-R_Nu/(15.0+4.0*R_Nu);
    //
    double theta_c=phi*ktau;
    double theta_nu=-15.0/4.0*phi*ktau/R_Nu;
    double theta_g=19.0/4.0*phi*ktau/R_g;
    //
    double delta_c=-3.0*phi, delta_b=delta_c;
    double delta_g=phi*(11.0+8.0*R_Nu)/R_g;
    double delta_nu=(15.0+8.0*R_Nu)/(15.0+4.0*R_Nu);
    //
    double sig_nu=0.5*ktau*ktau/(15.0+4.0*R_Nu);

    y[0]+=phi*P_zeta.A_zeta;                                           // phi
    //
    y[1]+=delta_c*P_zeta.A_zeta;                                       // delta_c
    y[2]+=theta_c*P_zeta.A_zeta;                                       // theta_c
    //
    y[3]+=delta_b*P_zeta.A_zeta;                                       // delta_b
    y[4]+=theta_g*P_zeta.A_zeta;                                       // theta_b
    //
    y[index_Nu+0]+=delta_nu/4.0*P_zeta.A_zeta;                         // nu_0
    y[index_Nu+1]+=theta_nu/3.0*P_zeta.A_zeta;                         // nu_1
    y[index_Nu+2]+=sig_nu/2.0*P_zeta.A_zeta;                           // nu_2
    //
    y[index_gamma+0]+=delta_g/4.0*P_zeta.A_zeta;                       // gamma_0
    y[index_gamma+1]+=theta_g/3.0*P_zeta.A_zeta;                       // gamma_1

    return;
}

void Anisotropies::define_initial_conditions_isoNuv(double z, double ktau, double *y, int neq)
{
    double R_Nu=cosm_ptr->R_Nu(z);
    double R_g=1.0-R_Nu;
    double Psi=-4.0*R_Nu/(5.0+4.0*R_Nu)/ktau;
    double phi=Psi;
    //
    double theta_c =Psi*ktau;
    double theta_nu=1.0+Psi*ktau;
    double theta_g =9.0/4.0*Psi*ktau/R_g;
    //
    double delta_c=-3.0*phi;
    double delta_g=-4.0*phi;
    //
    double sig_nu=-Psi*ktau*ktau/3.0/R_Nu;

    y[0]+=phi;                                           // phi
    //
    y[1]+=delta_c;                                       // delta_c
    y[2]+=theta_c;                                       // theta_c
    //
    y[3]+=delta_c;                                       // delta_b
    y[4]+=theta_g;                                       // theta_b
    //
    y[index_Nu+0]+=delta_g/4.0;                          // nu_0
    y[index_Nu+1]+=theta_nu/3.0;                         // nu_1
    y[index_Nu+2]+=sig_nu/2.0;                           // nu_2
    //
    y[index_gamma+0]+=delta_g/4.0;                       // gamma_0
    y[index_gamma+1]+=theta_g/3.0;                       // gamma_1

    return;
}

void Anisotropies::define_initial_conditions_initial_velocity(double z, double ktau, double *y, int neq)
{
    y[4]+=1.0;
    y[index_gamma+1]+=1.0;

    return;
}

//==================================================================================================
void Anisotropies::define_initial_conditions(double z, double ktau, double *y, int neq)
{
    for(int k=0; k<neq; k++) y[k]=0;

    // test some initial velocity perturbation
    //define_initial_conditions_initial_velocity(z, ktau, y, neq);
    //return;

    if(pert_mode==0)      define_initial_conditions_adiabatic(z, ktau, y, neq-n_rec);
    else if(pert_mode==1) define_initial_conditions_isobaryon(z, ktau, y, neq-n_rec);
    else if(pert_mode==2) define_initial_conditions_isoCDM(z, ktau, y, neq-n_rec);
    else if(pert_mode==3) define_initial_conditions_isoNu(z, ktau, y, neq-n_rec);
    else if(pert_mode==4) define_initial_conditions_isoNuv(z, ktau, y, neq-n_rec);
    else if(pert_mode==5)
    {
        define_initial_conditions_isoCDM(z, ktau, y, neq-n_rec);

        P_zeta.A_zeta=-cosm_ptr->Get_O_DM()/cosm_ptr->Get_O_b();

        define_initial_conditions_isobaryon(z, ktau, y, neq-n_rec);
    }

    else if(pert_mode==6)
    {
        define_initial_conditions_adiabatic(z, ktau, y, neq-n_rec);

        P_zeta.A_zeta=4.07;

        define_initial_conditions_isoNu(z, ktau, y, neq-n_rec);
    }

    // initial conditions for recombination
    if(n_rec>0)
    {
        y[index_rec+0]=cosm_ptr->fHe();   // XeHe
        y[index_rec+1]=1.0;           // XeH
        y[index_rec+2]=cosm_ptr->TCMB(z); // Te
        //
        y[index_rec+3+0]=cosm_ptr->fHe();   // XeHe
        y[index_rec+3+1]=1.0;           // XeH
        y[index_rec+3+2]=cosm_ptr->TCMB(z); // Te
    }

    return;
}


//==================================================================================================
//==================================================================================================
