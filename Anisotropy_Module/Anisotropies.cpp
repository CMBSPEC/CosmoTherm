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
#include "evalode_perturbed_Rec.h"
#include "Definitions.h"
#include "physical_consts.h"
#include "routines.h"
#include "Integration_routines.h"
#include "ODE_solver_Rec.h"
#include <gsl/gsl_sort_double.h>

using namespace std;
using namespace ODE_solver_Rec;

bool num_jac=1;
bool include_Pol=1;

int pert_mode=0;  // 0: adiabatic
                  // 1: baryon isocurvature
                  // 2: CDM isocurvature
                  // 3: Neutrino isocurvature density mode
                  // 4: Neutrino isocurvature velocity mode
                  // 5: compensated isocurvature mode
                  // 6: compensated adiabatic and neutrino-isocurvature mode

//==================================================================================================
// set name
//==================================================================================================
void Anisotropies::set_perturbation_mode(int mode)
{ 
    if(mode<0 || mode>6){ cerr << " set_perturbation_mode:: check mode type. " << endl; exit(0); }
    
    pert_mode=mode; 
        
    return; 
}

string Anisotropies::define_name(string add)
{
    string r;
    
    if(pert_mode==0) r=".adiabatic";
    else if(pert_mode==1) r=".isobaryon";
    else if(pert_mode==2) r=".isoCDM";
    else if(pert_mode==3) r=".isoNu";
    else if(pert_mode==4) r=".isoNuv";
    else if(pert_mode==5) r=".isocomp";
    else if(pert_mode==6) r=".isoNug";
    else{ cerr << " Mode does not exist. Exiting." << endl; exit(0); }

    if(include_Pol) r+=".w_Pol";
    
    r+=add;
    
    return r;
}

//==================================================================================================
// to point towards object
//==================================================================================================
Anisotropies *Anisotropies_ptr;

double eta_loc(double z)
{
    return Anisotropies_ptr->eta_spl(z);
//    return Anisotropies_ptr->cosm->eta(z);
}

double kD_loc(double z)
{
    return Anisotropies_ptr->kD_spl(z);
//    return Anisotropies_ptr->cosm->k_D(z);
}

//==================================================================================================
// Constructors and Destructors
//==================================================================================================
Anisotropies :: Anisotropies(){}
Anisotropies :: Anisotropies(double nSv, double n_runv, Cosmos &cosmos)
{ 
    nS=nSv;
    n_run=n_runv;
    cosm=&cosmos;
    
    // setup splines for eta and kD
    int n_spline=10000;
    vector<double> loga(n_spline);
    vector<double> eta(n_spline);
    vector<double> kD(n_spline);
    
    init_xarr(log(1.0e-15), log(1.0), &loga[0], n_spline, 0, 0);
    
    for(int i=0; i<n_spline; i++)
    {
        double z=1.0/exp(loga[i])-1.0;
        kD[i]=log(cosm->k_D(z));
        eta[i]=log(cosm->eta(z));
    }
     
    mem_index_kD=calc_spline_coeffies_JC(n_spline, &loga[0], &kD[0], "Anisotropies::kD");
    mem_index_eta=calc_spline_coeffies_JC(n_spline, &loga[0], &eta[0], "Anisotropies::eta");
    
    loga.clear();
    eta.clear();
    kD.clear();
}

Anisotropies :: ~Anisotropies(){ n_rec=0; }

//==================================================================================================
// some cosmological functions
//==================================================================================================
double Anisotropies::eta_spl(double z){ return exp(calc_spline_JC(log(1.0/(1.0+z)), mem_index_eta)); }
double Anisotropies::kD_spl(double z){ return exp(calc_spline_JC(log(1.0/(1.0+z)), mem_index_kD)); }

double Anisotropies::Phi_f(double z, double k)
{
    double keta3=k*eta_spl(z)/sqrt(3.0);

    double C=0.5; // 2*C==xi in WMAP papers
    double R_Nu=cosm->R_Nu(1.0e+16);
    double Psi=20.0*C/(15.0+4.0*R_Nu);
    double Phi0=-(1.0+0.4*R_Nu)*Psi;
 
    if(fabs(keta3)<5.0e-5) return Phi0*(1.0-keta3*keta3/10.0*(1.0-keta3*keta3/28.0));
    return 3.0*Phi0*(sin(keta3)-keta3*cos(keta3))/keta3/keta3/keta3;
}

double Anisotropies::Theta0_f(double z, double k)
{
    double rs=cosm->r_s(z), Diff=exp(-pow(k/kD_spl(z), 2)); 

    if(pert_mode==0)
    {
        double C=0.5; // 2*C==xi in WMAP papers
        double R_Nu=cosm->R_Nu(z);
        double Psi=20.0*C/(15.0+4.0*R_Nu);
        double Theta0_0=fabs(Psi/2.0);
        
        return 3.0*Theta0_0*cos(k*rs)*Diff;
    }
    else if(pert_mode==1 || pert_mode==2)
    {
        double R_Nu=cosm->R_Nu(z);
        double k_eq=cosm->k_eq();
        double fac=cosm->Get_O_b()/cosm->Get_O_m();
        if(pert_mode==2) fac=cosm->Get_O_DM()/cosm->Get_O_m();
        
        return -fac*sqrt(6.0)/4.0*(k_eq/k)*(1.0-4.0/15.0*R_Nu)*sin(k*rs)*Diff;
    }
    else if(pert_mode==3)
    {
        double R_Nu=cosm->R_Nu(z);

        return -2.0/5.0*R_Nu/(1.0-R_Nu)/(1.0+3.0/5.0*R_Nu)*cos(k*rs)*Diff;
    }
    
    return 0;
}
    
double Anisotropies::Theta1_f(double z, double k)
{
    double rs=cosm->r_s(z), Diff=exp(-pow(k/kD_spl(z), 2)); 
    
    double C=0.5; // 2*C==xi in WMAP papers
    double R_Nu=cosm->R_Nu(1.0e+16);
    double Psi=20.0*C/(15.0+4.0*R_Nu);
    double Theta0_0=fabs(Psi/2.0);
    
    return sqrt(3.0)*Theta0_0*sin(k*rs)*Diff;
}
    
double Anisotropies::Theta2_f(double z, double k)
{
    double taud=cosm->dtau_deta(z);
    
    return 4.0/9.0*k/taud*Theta1_f(z, k);
}

double Anisotropies::P_zeta(double k)
{
    double A_zeta=1.0;
    double k0=0.002/const_Mpc;
    
    //if(k<=1.0/const_Mpc) return 2.0*PI2*1.0e-20*pow(k/k0, nS-1.0+n_run*0.5*log(k/k0))/k/k/k;
    
    return 2.0*PI2*A_zeta*pow(k/k0, nS-1.0+n_run*0.5*log(k/k0))/k/k/k;
}

//==================================================================================================
// initial conditions
//==================================================================================================
double Amplitude=1.0;

void Anisotropies::define_initial_conditions_adiabatic(double z, double ktau, double *y, int neq)
{
    double R_Nu=cosm->R_Nu(z);
    double Psi=10.0/(15.0+4.0*R_Nu);
    double delta_g=-2.0*Psi;
    double theta_c=0.5*ktau*Psi;
    
    y[0]+=-(1.0+0.4*R_Nu)*Psi*Amplitude;
    //
    y[1]+=0.75*delta_g*Amplitude;
    y[2]+=theta_c*Amplitude;
    //
    y[3]+=0.75*delta_g*Amplitude;
    y[4]+=theta_c*Amplitude;
    //
    y[index_Nu+0]+=delta_g/4.0*Amplitude;
    y[index_Nu+1]+=theta_c/3.0*Amplitude;
    y[index_Nu+2]+=ktau*theta_c/15.0*Amplitude; // old (equivalent) defintion was: 4.0/15.0*ktau*theta_c/4.0
    //
    y[index_gamma+0]+=delta_g/4.0*Amplitude;
    y[index_gamma+1]+=theta_c/3.0*Amplitude;
    
    return;
}

void Anisotropies::define_initial_conditions_isobaryon(double z, double ktau, double *y, int neq)
{
    double C_dg=cosm->Get_H0()*cosm->Get_O_m()/sqrt(cosm->Get_O_r())/4.0/const_cl;
    
    double R_Nu=cosm->R_Nu(z);
    double R_b=cosm->R_b(z);
    double tau=C_dg*eta_loc(z); 
    //
    double Psi=0.5*R_b*tau*(4.0*R_Nu-15.0)/(15.0+2.0*R_Nu);
    double phi=0.5*R_b*tau*(4.0*R_Nu+15.0)/(15.0+2.0*R_Nu);
    //
    double theta_c= Psi*ktau/3.0;
    double theta_g=-15.0*ktau*Psi/(4.0*R_Nu-15.0);
    //
    double delta_g=-4.0*phi; 
 
    y[0]+=phi*Amplitude;                                           // phi
    //
    y[1]+=0.75*delta_g*Amplitude;                                  // delta_c
    y[2]+=theta_c*Amplitude;                                       // theta_c
    //
    y[3]+=(1.0+0.75*delta_g)*Amplitude;                            // delta_b
    y[4]+=theta_g*Amplitude;                                       // theta_b
    //
    y[index_Nu+0]+=delta_g/4.0*Amplitude;                          // nu_0
    y[index_Nu+1]+=theta_g/3.0*Amplitude;                          // nu_1
    y[index_Nu+2]+=2.0/45.0*ktau*theta_g*Amplitude;                // nu_2
    //      
    y[index_gamma+0]+=delta_g/4.0*Amplitude;                       // gamma_0
    y[index_gamma+1]+=theta_g/3.0*Amplitude;                       // gamma_1
    
    return;
}

void Anisotropies::define_initial_conditions_isoCDM(double z, double ktau, double *y, int neq)
{
    double C_dg=cosm->Get_H0()*cosm->Get_O_m()/sqrt(cosm->Get_O_r())/4.0/const_cl;
    
    double R_Nu=cosm->R_Nu(z);
    double R_c=cosm->R_c(z);
    double tau=C_dg*eta_loc(z); 
    //
    double Psi=0.5*R_c*tau*(4.0*R_Nu-15.0)/(15.0+2.0*R_Nu);
    double phi=0.5*R_c*tau*(4.0*R_Nu+15.0)/(15.0+2.0*R_Nu);
    //
    double theta_c= Psi*ktau/3.0;
    double theta_g=-15.0*ktau*Psi/(4.0*R_Nu-15.0);
    //
    double delta_g=-4.0*phi; 
    
    y[0]+=phi*Amplitude;                                           // phi
    //
    y[1]+=(1.0+0.75*delta_g)*Amplitude;                            // delta_c
    y[2]+=theta_c*Amplitude;                                       // theta_c
    //
    y[3]+=0.75*delta_g*Amplitude;                                  // delta_b
    y[4]+=theta_g*Amplitude;                                       // theta_b
    //
    y[index_Nu+0]+=delta_g/4.0*Amplitude;                          // nu_0
    y[index_Nu+1]+=theta_g/3.0*Amplitude;                          // nu_1
    y[index_Nu+2]+=2.0/45.0*ktau*theta_g*Amplitude;                // nu_2
    //      
    y[index_gamma+0]+=delta_g/4.0*Amplitude;                       // gamma_0
    y[index_gamma+1]+=theta_g/3.0*Amplitude;                       // gamma_1
    
    return;
}

void Anisotropies::define_initial_conditions_isoNu(double z, double ktau, double *y, int neq)
{
    double R_Nu=cosm->R_Nu(z);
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
   
    y[0]+=phi*Amplitude;                                           // phi
    //
    y[1]+=delta_c*Amplitude;                                       // delta_c
    y[2]+=theta_c*Amplitude;                                       // theta_c
    //
    y[3]+=delta_b*Amplitude;                                       // delta_b
    y[4]+=theta_g*Amplitude;                                       // theta_b
    //
    y[index_Nu+0]+=delta_nu/4.0*Amplitude;                         // nu_0
    y[index_Nu+1]+=theta_nu/3.0*Amplitude;                         // nu_1
    y[index_Nu+2]+=sig_nu/2.0*Amplitude;                           // nu_2
    //      
    y[index_gamma+0]+=delta_g/4.0*Amplitude;                       // gamma_0
    y[index_gamma+1]+=theta_g/3.0*Amplitude;                       // gamma_1
    
    return;
}

void Anisotropies::define_initial_conditions_isoNuv(double z, double ktau, double *y, int neq)
{
    double R_Nu=cosm->R_Nu(z);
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
    Amplitude=1.0;
    Amplitude=1.0e-3;
    
    for(int k=0; k<neq; k++) y[k]=0;
    
    // test some initial velocity perturbation
    //define_initial_conditions_initial_velocity(z, ktau, y, neq);
    //return;
    
    if(pert_mode==0) define_initial_conditions_adiabatic(z, ktau, y, neq-n_rec);
    else if(pert_mode==1) define_initial_conditions_isobaryon(z, ktau, y, neq-n_rec);
    else if(pert_mode==2) define_initial_conditions_isoCDM(z, ktau, y, neq-n_rec);
    else if(pert_mode==3) define_initial_conditions_isoNu(z, ktau, y, neq-n_rec);
    else if(pert_mode==4) define_initial_conditions_isoNuv(z, ktau, y, neq-n_rec);
    else if(pert_mode==5) 
    {
        define_initial_conditions_isoCDM(z, ktau, y, neq-n_rec);
        
        Amplitude=-cosm->Get_O_DM()/cosm->Get_O_b();
        Amplitude=1.0e-3;
        
        define_initial_conditions_isobaryon(z, ktau, y, neq-n_rec);
    }
   
    else if(pert_mode==6)
    {
        define_initial_conditions_adiabatic(z, ktau, y, neq-n_rec);
        
        Amplitude=4.07;
        
        define_initial_conditions_isoNu(z, ktau, y, neq-n_rec);
    }

    // initial conditions for recombination
    if(n_rec>0)
    {
        y[index_rec+0]=cosm->fHe();   // XeHe
        y[index_rec+1]=1.0;           // XeH
        y[index_rec+2]=cosm->TCMB(z); // Te
        //
        y[index_rec+3+0]=cosm->fHe();   // XeHe
        y[index_rec+3+1]=1.0;           // XeH
        y[index_rec+3+2]=cosm->TCMB(z); // Te
    }
    
    return;
}

//==================================================================================================
// definition of ODE system
//==================================================================================================
void glob_ODEdef_anisotropies(int *neq, double *z, double *y, double *f, int col, void *p)
{
    Anisotropy_z_data_ODE_Solver *d=(Anisotropy_z_data_ODE_Solver *)p;
    Anisotropies_ptr->ODEdef_anisotropies(neq,  z,  y,  f, col, d->kv, d->Az);
    return;
}

//==================================================================================================
void Anisotropies::update_Anisotropy_z_data(double z, Anisotropy_z_data &Az)
{
    if(Az.zv!=z)
    {
        Az.zv=z;
        Az.Hz=cosm->H(z);
        Az.a=1.0/(1.0+z);
        Az.Hc=Az.a*Az.Hz/const_cl;
        Az.kappa=FOURPI*const_G*pow(Az.a/const_cl, 2);
        Az.R=cosm->R_bg(z);
        Az.dtau_deta=-cosm->dtau_deta(z);
        Az.eta=eta_loc(z);
        Az.deta_dz=cosm->deta_dz(z);
        
        Az.rho_dm=cosm->rho_dm(z);
        Az.rho_b=cosm->rho_baryon(z);
        Az.rho_g=cosm->rho_gamma(z);
        Az.rho_Nu=cosm->rho_Nu(z);
        Az.sig_s2=pow(cosm->c_sb(z), 2);        
        
        Az.TCMB=cosm->TCMB(z);
        Az.NH=cosm->NH(z);
    }
    
    return;
}

//==================================================================================================
void Anisotropies::compute_jacobian(int *neq, double *z, double *y, double *f, int col, 
                                    double kv, Anisotropy_z_data &Az)
{
    if(col==0)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[0]=-kv*kv;
        f[0]/=3.0*Az.Hc;
        f[0]+=-Az.Hc;
        
        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[1]=-3.0*f[0];
        f[2]=-kv;
        
        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[3]=-3.0*f[0];
        f[4]=-kv;
        
        //==========================================================================================
        // Neutrino moments (massless) 
        //==========================================================================================
        f[index_Nu+0]=-f[0];
        f[index_Nu+1]=-kv/3.0;
        
        //==========================================================================================
        // Photon moments 
        //==========================================================================================
        f[index_gamma+0]=-f[0];
        f[index_gamma+1]=-kv/3.0;        
    }
    else if(col==1)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[0]=Az.kappa*Az.rho_dm;
        f[0]/=3.0*Az.Hc;
        
        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[1]=-3.0*f[0];
        
        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[3]=-3.0*f[0];
        
        //==========================================================================================
        // Neutrino moments (massless) 
        //==========================================================================================
        f[index_Nu+0]=-f[0];
        
        //==========================================================================================
        // Photon moments 
        //==========================================================================================
        f[index_gamma+0]=-f[0];
    }
    else if(col==2)
    {
        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[1]=-kv;
        f[2]=-Az.Hc;
    }
    else if(col==3)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[0]=Az.kappa*Az.rho_b;
        f[0]/=3.0*Az.Hc;
        
        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[1]=-3.0*f[0];
        
        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[3]=-3.0*f[0];
        f[4]=kv*Az.sig_s2;
        
        //==========================================================================================
        // Neutrino moments (massless) 
        //==========================================================================================
        f[index_Nu+0]=-f[0];
        
        //==========================================================================================
        // Photon moments 
        //==========================================================================================
        f[index_gamma+0]=-f[0];
    }
    else if(col==4)
    {
        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[3]=-kv;
        f[4]=-Az.Hc+Az.dtau_deta/Az.R;
        
        //==========================================================================================
        // Photon moments 
        //==========================================================================================
        f[index_gamma+1]=-Az.dtau_deta/3.0;
    }
    else if(col==index_Nu+0)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[0]=Az.kappa*4.0*Az.rho_Nu;
        f[0]/=3.0*Az.Hc;
        
        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[1]=-3.0*f[0];
        
        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[3]=-3.0*f[0];
        
        //==========================================================================================
        // Neutrino moments (massless) 
        //==========================================================================================
        f[index_Nu+0]=-f[0];
        f[index_Nu+1]=kv/3.0;
        
        //==========================================================================================
        // Photon moments 
        //==========================================================================================
        f[index_gamma+0]=-f[0];
    }
    else if(col==index_Nu+1)
    {
        //==========================================================================================
        // Neutrino moments (massless) 
        //==========================================================================================
        f[index_Nu+0]=-kv;
        f[index_Nu+2]=0.4*kv;
    }
    else if(col==index_Nu+2)
    {
        double Psi=-8.0*Az.kappa/kv/kv*Az.rho_Nu;
        
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[0]+=Az.Hc*Psi;
        
        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[1]=-3.0*f[0];
        f[2]=kv*Psi;
        
        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[3]=-3.0*f[0];
        f[4]=kv*Psi;
        
        //==========================================================================================
        // Neutrino moments (massless) 
        //==========================================================================================
        f[index_Nu+0]=-f[0];
        f[index_Nu+1]=kv*(Psi-2.0)/3.0;
        
        if(index_Nu+3<index_gamma)
            f[index_Nu+3] =kv/(2.0+1.0/3.0);
        
        //==========================================================================================
        // Photon moments 
        //==========================================================================================
        f[index_gamma+0]=-f[0];
        f[index_gamma+1]=kv*Psi/3.0;
    }
    else if(col>index_Nu+2 && col<index_gamma)
    {
        //==========================================================================================
        // Neutrino moments (massless) 
        //==========================================================================================
        int l=col-index_Nu-1;
        f[index_Nu+l] =-(1.0+1.0/l)*kv/(2.0+1.0/l);
        
        l=col-index_Nu+1;
        if(index_Nu+l<index_gamma) f[index_Nu+l]=kv/(2.0+1.0/l);
        
        if(col+1==index_gamma) f[col]=-(1.0+l)/Az.eta;
        if(col+2==index_gamma) f[col+1]=kv;
    }
    else if(col==index_gamma)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[0]=Az.kappa*4.0*Az.rho_g;
        f[0]/=3.0*Az.Hc;
        
        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[1]=-3.0*f[0];
        
        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[3]=-3.0*f[0];
        
        //==========================================================================================
        // Neutrino moments (massless) 
        //==========================================================================================
        f[index_Nu+0]=-f[0];
        
        //==========================================================================================
        // Photon moments 
        //==========================================================================================
        f[index_gamma+0]=-f[0];
        f[index_gamma+1]=kv/3.0;
    }
    else if(col==index_gamma+1)
    {
        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[4]=-3.0*Az.dtau_deta/Az.R;
        
        //==========================================================================================
        // Photon moments 
        //==========================================================================================
        f[index_gamma+0]=-kv;
        f[index_gamma+1]=Az.dtau_deta;
        f[index_gamma+2]=0.4*kv;
    }    
    else if(col==index_gamma+2)
    {
        double Psi=-8.0*Az.kappa/kv/kv*Az.rho_g;
        
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[0]+=Az.Hc*Psi;
        
        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[1]=-3.0*f[0];
        f[2]=kv*Psi;
        
        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[3]=-3.0*f[0];
        f[4]=kv*Psi;
        
        //==========================================================================================
        // Neutrino moments (massless) 
        //==========================================================================================
        f[index_Nu+0]=-f[0];
        f[index_Nu+1]=kv*Psi/3.0;
        
        //==========================================================================================
        // Photon moments 
        //==========================================================================================
        f[index_gamma+0]=-f[0];
        f[index_gamma+1]=kv*(Psi-2.0)/3.0;
        f[index_gamma+2]=0.9*Az.dtau_deta;
        f[index_gamma+3] =kv/(2.0+1.0/3.0);
        
        //==========================================================================================
        // Polarization moments 
        //==========================================================================================
        if(include_Pol)
        {
            f[index_gamma_P+0]=-0.5*Az.dtau_deta;
            f[index_gamma_P+2]=-0.1*Az.dtau_deta;   
        }
    }    
    else if(col>index_gamma+2 && col<index_gamma_P)
    {
        //==========================================================================================
        // Photon moments 
        //==========================================================================================
        int l=col-index_gamma-1;
        f[index_gamma+l] =-(1.0+1.0/l)*kv/(2.0+1.0/l);
        
        l=col-index_gamma;
        f[index_gamma+l]+=Az.dtau_deta;
        
        l=col-index_gamma+1;
        if(index_gamma+l<index_gamma_P) f[index_gamma+l] =kv/(2.0+1.0/l);
        
        if(col+1==index_gamma_P) f[col]=-(1.0+l)/Az.eta+Az.dtau_deta;
        if(col+2==index_gamma_P) f[col+1]=kv;
    }
    else if(col==index_gamma_P && include_Pol)
    {
        //==========================================================================================
        // Photon moments 
        //==========================================================================================
        f[index_gamma+2]=-0.1*Az.dtau_deta;

        //==========================================================================================
        // Polarization moments 
        //==========================================================================================
        f[index_gamma_P+0]=0.5*Az.dtau_deta;
        f[index_gamma_P+1]=kv;
        f[index_gamma_P+2]=-0.1*Az.dtau_deta;
    }
    else if(col==index_gamma_P+1 && include_Pol)
    {
        //==========================================================================================
        // Polarization moments 
        //==========================================================================================
        f[index_gamma_P+0]=-kv;
        f[index_gamma_P+1]=Az.dtau_deta;
        f[index_gamma_P+2]=0.4*kv;
    }    
    else if(col==index_gamma_P+2 && include_Pol)
    {
        //==========================================================================================
        // Photon moments 
        //==========================================================================================
        f[index_gamma+2]=-0.1*Az.dtau_deta;

        //==========================================================================================
        // Polarization moments 
        //==========================================================================================
        f[index_gamma_P+0]=-0.5*Az.dtau_deta;
        f[index_gamma_P+1]=-2.0*kv/3.0;
        f[index_gamma_P+2]= 0.9*Az.dtau_deta;
        f[index_gamma_P+3] =kv/(2.0+1.0/3.0);
    }    
    else if(col>index_gamma_P+2 && col<index_rec && include_Pol)
    {
        //==========================================================================================
        // Polarization moments 
        //==========================================================================================
        int l=col-index_gamma_P-1;
        f[index_gamma_P+l] =-(1.0+1.0/l)*kv/(2.0+1.0/l);
        
        l=col-index_gamma_P;
        f[index_gamma_P+l]+=Az.dtau_deta;
        
        l=col-index_gamma_P+1;
        if(index_gamma_P+l<*neq) f[index_gamma_P+l] =kv/(2.0+1.0/l);
        
        if(col+1==index_gamma_P) f[col]=-(1.0+l)/Az.eta+Az.dtau_deta;
        if(col+2==index_gamma_P) f[col+1]=kv;
    }
    else if(col>=index_rec && n_rec>0)
    {
        int rec_col=col-index_rec;

        if(rec_col<3)
            evaluate_Recfast_System_dyi(rec_col, Az.zv, Az.Hz, Az.NH,
                                        cosm->fHe(), Az.TCMB,
                                        &y[index_rec], &f[index_rec], 3);

        if(rec_col>=3 && rec_col<6 )
            evaluate_Recfast_System_dyi(rec_col, Az.zv, Az.Hz, Az.NH*(1.0+y[3]),
                                        cosm->fHe(), Az.TCMB*(1.0+y[index_gamma+0]),
                                        &y[index_rec+3], &f[index_rec+3], 3);

        throw_error("Anisotropies::compute_jacobian", "analytic jacobian not working yet", -1);
        
        for(int k=0; k<n_rec; k++) f[index_rec+k]/=Az.deta_dz;
    }

    return;
}

//==================================================================================================
void Anisotropies::ODE_evaluation(int *neq, double *z, double *y, double *f, int col,
                                  double kv, Anisotropy_z_data &Az)
{
    //==========================================================================================
    // solutions
    //==========================================================================================
    double Phi=y[0];
    //
    double delta_dm=y[1];
    double vt_dm=y[2];
    //
    double delta_b=y[3];
    double vt_b=y[4];     // vt == i*v
    
    double Nu0=y[index_Nu+0];
    double Nu1=y[index_Nu+1];
    double Nu2=y[index_Nu+2];
    
    double Theta0=y[index_gamma+0];
    double Theta1=y[index_gamma+1];
    double Theta2=y[index_gamma+2];
    
    double G0=y[index_gamma_P+0];
    double G1=y[index_gamma_P+1];
    double G2=y[index_gamma_P+2];
    
    //==========================================================================================
    // derived variables
    //==========================================================================================
    double del_rho_m0=Az.rho_dm*delta_dm+Az.rho_b*delta_b;
    double del_rho_r0=Az.rho_g*Theta0+Az.rho_Nu*Nu0;
    double del_rho_r2=Az.rho_g*Theta2+Az.rho_Nu*Nu2;
    
    double Psi=-8.0*Az.kappa/kv/kv*del_rho_r2-Phi;
    
    Az.Psi_m_Phi=Psi-Phi;
    
    //==========================================================================================
    // potential Phi (after this step f[0] is still derivative with respect to conformal time)
    //==========================================================================================
    f[0]=Az.kappa*(del_rho_m0+4.0*del_rho_r0)-kv*kv*Phi;
    f[0]/=3.0*Az.Hc;
    f[0]+=Az.Hc*Psi;
    
    //==========================================================================================
    // dark matter density and velocity (velocities are in units of c)
    //==========================================================================================
    f[1]=-3.0*f[0]-kv*vt_dm;
    f[2]=kv*Psi-Az.Hc*vt_dm;
    
    //==========================================================================================
    // baryon density and velocity
    //==========================================================================================
    f[3]=-3.0*f[0]-kv*vt_b;
    f[4]=kv*Psi-Az.Hc*vt_b+kv*Az.sig_s2*delta_b+Az.dtau_deta/Az.R*(vt_b-3.0*Theta1);
    
    // add a velocity driving term and see what happens...
    //if(Az.zv<1.0e+4) f[4]+=Az.dtau_deta/Az.R*1.0e+0*cos(Az.eta*kv);
    
    //==========================================================================================
    // Neutrino moments (massless)
    //==========================================================================================
    f[index_Nu+0]=-f[0]-kv*Nu1;
    f[index_Nu+1]=kv*(Psi+Nu0-2.0*Nu2)/3.0;
    
    int l;
    for(l=2; l<n_Nu-1; l++)
        f[index_Nu+l] =kv/(2.0+1.0/l)*(y[index_Nu+l-1]-(1.0+1.0/l)*y[index_Nu+l+1]);
    
    double Nulmaxp1=(2.0*l+1.0)/kv/Az.eta*y[index_Nu+l]-y[index_Nu+l-1];
    //
    f[index_Nu+l] =kv/(2.0+1.0/l)*(y[index_Nu+l-1]-(1.0+1.0/l)*Nulmaxp1);
    
    //==========================================================================================
    // Photon moments
    //==========================================================================================
    f[index_gamma+0]=-f[0]-kv*Theta1;
    f[index_gamma+1]=kv*(Psi+Theta0-2.0*Theta2)/3.0+Az.dtau_deta*(Theta1-vt_b/3.0);
    f[index_gamma+2] =0.4*kv*(Theta1-1.5*y[index_gamma+3]) + 0.9*Az.dtau_deta*Theta2;
    if(include_Pol) f[index_gamma+2]+=-0.1*Az.dtau_deta*(G0+G2);
    
    for(l=3; l<n_gamma-1; l++)
    {
        f[index_gamma+l] =kv/(2.0+1.0/l)*(y[index_gamma+l-1]-(1.0+1.0/l)*y[index_gamma+l+1]);
        f[index_gamma+l]+=Az.dtau_deta*y[index_gamma+l];
    }
    
    f[index_gamma+l]=kv*y[index_gamma+l-1]-( (1.0+l)/Az.eta-Az.dtau_deta )*y[index_gamma+l];
    
    //==========================================================================================
    // Photon polarization moments
    //==========================================================================================
    if(include_Pol)
    {
        f[index_gamma_P+0]=-kv*G1+Az.dtau_deta*(G0-0.5*(Theta2+G0+G2));
        f[index_gamma_P+1]=kv*(G0-2.0*G2)/3.0+Az.dtau_deta*G1;
        f[index_gamma_P+2]=0.4*kv*(G1-1.5*y[index_gamma_P+3]) +Az.dtau_deta*(G2-0.1*(Theta2+G0+G2));
        
        for(l=3; l<n_gamma_P-1; l++)
        {
            f[index_gamma_P+l] =kv/(2.0+1.0/l)*(y[index_gamma_P+l-1]-(1.0+1.0/l)*y[index_gamma_P+l+1]);
            f[index_gamma_P+l]+=Az.dtau_deta*y[index_gamma_P+l];
        }
        
        f[index_gamma_P+l]=kv*y[index_gamma_P+l-1]-( (1.0+l)/Az.eta-Az.dtau_deta )*y[index_gamma_P+l];
    }
    
    //==========================================================================================
    // recombination equations
    //==========================================================================================
    if(n_rec>0)
    {
        evaluate_Recfast_System(Az.zv, Az.Hz, Az.NH, cosm->fHe(), Az.TCMB,
                                &y[index_rec], &f[index_rec], 3);

        double delta_H=Psi-f[3]/3.0/Az.Hc;
        evaluate_Recfast_System(Az.zv, Az.Hz*(1.0+delta_H), Az.NH*(1.0+delta_b),
                                cosm->fHe(), Az.TCMB*(1.0+Theta0),
                                &y[index_rec+3], &f[index_rec+3], 3);

        for(int k=0; k<n_rec; k++) f[index_rec+k]/=Az.deta_dz;
    }

    return;
}

//==================================================================================================
void Anisotropies::ODEdef_anisotropies(int *neq, double *z, double *y, double *f, int col, 
                                       double kv, Anisotropy_z_data &Az)
{
    update_Anisotropy_z_data(*z, Az);
    
    //==============================================================================================
    // reset everything
    //==============================================================================================
    for(int i=0; i< *neq; i++) f[i]=0.0;
    
    //==============================================================================================
    // compute jacobian
    //==============================================================================================
    if(col>=0 && !num_jac) compute_jacobian(neq, z, y, f, col, kv, Az);

    //==============================================================================================
    // normal ODE evalutaion
    //==============================================================================================
    else ODE_evaluation(neq, z, y, f, col, kv, Az);
    
    //==============================================================================================
    // convert from conformal time to redshift
    //==============================================================================================
    for(int i=0; i<*neq; i++) f[i]*=Az.deta_dz; // recombination equations already dX/dz

    return;
}

//==================================================================================================
void Anisotropies::solve_anisotropy(string path, double zs, double ze, 
                                    double k_inv_Mpc, int n_g, int n_N)
{
    cout << " Computing solution for k= " << k_inv_Mpc << " Mpc^-1 " << endl; 
    
    double kv=k_inv_Mpc/const_Mpc;
    
    Anisotropies_ptr=this;

    //==============================================================================================
    // array dimensions
    //==============================================================================================
    index_Nu=5;
    n_Nu=(int)max(n_N, 4);
    
    index_gamma=index_Nu+n_Nu;        
    n_gamma=(int)max(n_g, 4);
    
    //if(include_Pol) n_gamma_P=n_gamma;
    //else n_gamma_P=4;
    n_gamma_P=n_gamma;
    index_gamma_P=index_gamma+n_gamma;

    // recombination equations
    n_rec=6; // XeHe, XeH, Te + same but perturbed
    index_rec=index_gamma_P+n_gamma_P;
    
    // total number of equations
    int neq=index_rec+n_rec;
    
    string end=define_name(".dat");

    //==============================================================================================
    // solver structures
    //==============================================================================================
    ODE_solver_Solution Sz; 
    ODE_solver_accuracies tols; 
    ODE_Solver_data ODE_Solver_info;
    Anisotropy_z_data_ODE_Solver D;

    D.Az.zv=-1.0;
    D.kv=kv;
    ODE_Solver_info.p=&D;
    
    //==============================================================================================
    // allocate memory & set tols
    //==============================================================================================
    Sz.y .resize(neq, 1.0e-50);
    Sz.dy.resize(neq, 0.0);
    
    tols.rel.resize(neq, 1.0e-4);
    tols.abs.resize(neq, 1.0e-40);
    for(int k=0; k<n_rec; k++) tols.rel[index_rec+k]=1.0e-6;
     
    //==============================================================================================
    // output files
    //==============================================================================================
    string fname=path+end;
    ofstream ofile(fname.c_str());
    ofile.precision(16);

    fname=path+".Nu"+end;
    ofstream ofileNu(fname.c_str());
    ofileNu.precision(16);

    fname=path+".gamma"+end;
    ofstream ofileg(fname.c_str());
    ofileg.precision(16);

    fname=path+".recombination"+end;
    ofstream ofiler(fname.c_str());
    ofiler.precision(16);

    //==============================================================================================
    // initial condition & memory
    //==============================================================================================
    Sz.z=zs;
    double ktau=kv*eta_loc(zs);
    
    define_initial_conditions(zs, ktau, &Sz.y[0], neq);

    ODE_Solver_set_up_solution_and_memory_Anisotropies(Sz, tols, ODE_Solver_info,
                                                       glob_ODEdef_anisotropies, num_jac);
    
    //==============================================================================================
    // redshift loop
    //==============================================================================================
    double dz_z=2.0e-3;
    double zin=zs, zout, dz;
    do
    {
        //================================================================================
        // set step-size
        //================================================================================
        dz=-dz_z*zin;
        zout=max(ze, zin+dz);
        
        //================================================================================
        // do time-step
        //================================================================================
        ODE_Solver_Solve_history_Anisotropies(zin, zout, 
                                              1.0e-6*fabs(zout-zin), 
                                              1.0e-1*fabs(zout-zin), 
                                              Sz, ODE_Solver_info, n_Nu);
 
        cout << zout << " " << Sz.y[0]
             << " rec: " << Sz.y[index_rec+0] << " "
                         << Sz.y[index_rec+1] << " "
                         << Sz.y[index_rec+2] << endl;
        
        //================================================================================
        // output phi, dark matter & baryon
        //================================================================================
        ofile << 1.0/(1.0+zout) << " " << zout;
        for(int i=0; i<5; i++) ofile << " " << Sz.y[i];
        
        //================================================================================
        // approximation for potential
        //================================================================================
        ofile << " " << Phi_f(zout, kv);
        
        //================================================================================
        // approximation for monopole and dipole
        //================================================================================
        ofile << " " << Theta0_f(zout, kv) 
              << " " << Theta1_f(zout, kv) 
              << " " << Theta2_f(zout, kv);

        vector<double> dyn(neq);
        define_initial_conditions(zout, kv*eta_loc(zout), &dyn[0], neq);

        for(int i=0; i<5; i++) ofile << " " << dyn[i];        

        ofile << " " << D.Az.Psi_m_Phi;
        
        ofile << endl;

        //================================================================================
        // output neutrinos
        //================================================================================
        ofileNu << 1.0/(1.0+zout) << " " << zout;
        for(int i=0; i<n_Nu; i++) ofileNu << " " << Sz.y[index_Nu+i];

        for(int i=0; i<3; i++) ofileNu << " " << dyn[index_Nu+i];        
                
        ofileNu << endl;
        
        //================================================================================
        // check scaling
        //================================================================================
        double scale=1.0;
        
        if(pert_mode==0) scale=1.0/(1.0+4.0/15.0*cosm->R_Nu(zout));
        
        else if(pert_mode==1) 
        {
            double k_eq=cosm->k_eq();
            double fac=cosm->Get_O_b()/cosm->Get_O_m();

            scale=-fac*sqrt(6.0)/4.0*(k_eq/kv)*(1.0-4.0/15.0*cosm->R_Nu(zout));
            //scale=-fac*sqrt(6.0)/4.0*(k_eq/kv)/(1.0+2.0/5.0*cosm->R_Nu(zout)); 
        }
        
        else if(pert_mode==2 || pert_mode==5)
        {
            double k_eq=cosm->k_eq();
            double fac=cosm->Get_O_DM()/cosm->Get_O_m();
        
            scale=-fac*sqrt(6.0)/4.0*(k_eq/kv)*(1.0-4.0/15.0*cosm->R_Nu(zout));
            //scale=-fac*sqrt(6.0)/4.0*(k_eq/kv)/(1.0+2.0/5.0*cosm->R_Nu(zout)); 
        }     
        
        else if(pert_mode==3) 
            scale=-2.0/5.0*cosm->R_Nu(zout)/(1.0-cosm->R_Nu(zout))/(1.0+3.0/5.0*cosm->R_Nu(zout));
//            scale=-2.0/5.0*cosm->R_Nu(zout)/(1.0-cosm->R_Nu(zout))/(1.0+8.0/15.0*cosm->R_Nu(zout));

        else if(pert_mode==4) 
            scale=-cosm->R_Nu(zout)/(1.0-cosm->R_Nu(zout))*sqrt(3.0)*3.0/5.0/(1.0+6.0/5.0*cosm->R_Nu(zout));
        
        scale*=1.0e-20+exp(-pow(kv/kD_spl(zout), 2));

        //================================================================================
        // no scaling
        //================================================================================
        scale=1.0;
        
        //================================================================================
        // output photons
        //================================================================================
        ofileg << 1.0/(1.0+zout) << " " << zout;
        for(int i=0; i<n_gamma; i++) ofileg << " " << Sz.y[index_gamma+i]/scale*pow(-1.0, i)*sqrt(2.0*i+1.0);

        for(int i=0; i<2; i++) ofileg << " " << dyn[index_gamma+i];        

        ofileg << " " << Sz.y[index_gamma]/(1.0e-20+exp(-pow(kv/kD_spl(zout), 2))) << " "
               << cos(cosm->r_s(zout)*kv) << " " << sin(cosm->r_s(zout)*kv) << endl;
        
        //================================================================================
        // output recombination
        //================================================================================
        if(zout>=3500.0)
        {
            double fHe=cosm->fHe();
            Sz.y[index_rec+0]=SahaBoltz_Xe_HeI(D.Az.TCMB, fHe, 1.0+fHe, D.Az.NH);
            Sz.y[index_rec+1]=SahaBoltz_Xe_HI (D.Az.TCMB, fHe, 1.0+fHe, D.Az.NH);
            Sz.y[index_rec+3+0]=SahaBoltz_Xe_HeI(D.Az.TCMB, fHe, 1.0+fHe, D.Az.NH);
            Sz.y[index_rec+3+1]=SahaBoltz_Xe_HI (D.Az.TCMB, fHe, 1.0+fHe, D.Az.NH);
        }
        
        ofiler << 1.0/(1.0+zout) << " " << zout;
        for(int i=0; i<n_rec; i++) ofiler << " " << Sz.y[index_rec+i];
        double Xe_ref=Sz.y[index_rec+0] + Sz.y[index_rec+1];
        double Te_ref=Sz.y[index_rec+2];
        double Xe_pert=Sz.y[index_rec+3+0] + Sz.y[index_rec+3+1];
        double Te_pert=Sz.y[index_rec+3+2];

        ofiler << " " << Xe_ref << " " << Te_ref/D.Az.TCMB
               << " " << Xe_pert-Xe_ref << " " << Xe_pert/Xe_ref-1.0
               << " " << (Te_pert-Te_ref)/D.Az.TCMB << " " << Te_pert/Te_ref-1.0
               << " " << -Sz.y[index_gamma]/Amplitude << " " << -Sz.y[3]/Amplitude
               << " " << -(Xe_pert/Xe_ref-1.0)/Amplitude << " " << -(Te_pert/Te_ref-1.0)/Amplitude;
        ofiler << endl;
        
        //================================================================================
        zin=zout;
    }
    while(zout>ze);
    
    ofile.close();
    ofileNu.close();
    ofileg.close();
    
    clear_SolverData(ODE_Solver_info);
    
    cout << "\n Done. " << endl << endl; 

    return;
}

//==================================================================================================
vector<double> kvals;

double func_kval(double logkv)
{
    kvals.push_back(exp(logkv));
    
    return 1.0;
}

double func_kval_inv(double log_1_kv)
{
    kvals.push_back(1.0/exp(log_1_kv));
    
    return 1.0;
}

//==================================================================================================
ODE_solver_Solution *Sz_glob;
int nk_glob, index_rho_gamma, index_v_b, n_gamma_glob, index_pol;
unsigned long start_index=0;

//==================================================================================================
// effective heating rate dQ/dtau (per 4 rho_gamma)
//==================================================================================================
double heat_approx(double z, double nS, Cosmos &cosm)
{
    double A_zeta=1.0;
    double k0=0.002/const_Mpc;
    double kD=kD_loc(z);
    double dkD=cosm.dkm2_D_dz(z);
    double Gamma=Gamma_JC((1.0+nS)*0.5);
    
    double fac=1.0/cosm.dtau_C_dz(z)/sqrt(1.0+cosm.R_bg(z));
    double alpha=1.0/pow(1.0+4.0/15.0*cosm.R_Nu(z), 2);
    
    return A_zeta*alpha*pow(2.0,-(nS+3.0)/2.0)*pow(kD/k0, nS-1.0)*kD*kD*fabs(fac*dkD)*Gamma;
}

//==================================================================================================
// effective source function for E
//==================================================================================================
double source_E_approx(double z, double nS, double kcut, Cosmos &cosm)
{
    double A_zeta=1.0;
    double k0=0.002/const_Mpc;
    double kD=kD_loc(z);
    double Gamma=Gamma_JC(2.0*pow(kcut/kD, 2), (nS-1.0)*0.5);
    
    double R=cosm.R_bg(z);
    double fac=3.0/5.0*cosm.ThetaCMB(z)*(1.0+5.0/3.0*R)/(1.0+R);
    double alpha=1.0/pow(1.0+4.0/15.0*cosm.R_Nu(z), 2);
    
    return fac*A_zeta*alpha*pow(2.0,-(nS+1.0)/2.0)*pow(kD/k0, nS-1.0)*Gamma;
}

//==================================================================================================
// effective source function for H
//==================================================================================================
double source_H_approx(double z, double nS, double kcut, Cosmos &cosm)
{
    double A_zeta=1.0;
    double k0=0.002/const_Mpc;
    double kD=kD_loc(z);
    double Gamma=Gamma_JC(2.0*pow(kcut/kD, 2), (nS-1.0)*0.5);
        
    double R=cosm.R_bg(z);
    double fac=cosm.ThetaCMB(z)*(1.0+0.5*R)/(1.0+R);
    double alpha=1.0/pow(1.0+4.0/15.0*cosm.R_Nu(z), 2);
    
    return fac*A_zeta*alpha*pow(2.0,-(nS+1.0)/2.0)*pow(kD/k0, nS-1.0)*Gamma;
}

//==================================================================================================
// effective source function for H
//==================================================================================================
double y_av_approx_sub(double z, double nS, Cosmos &cosm)
{
    double A_zeta=1.0;
    double k0=0.002/const_Mpc;
    double kD=kD_loc(z);
    double kh=1.0/eta_loc(z);
    double Gamma=Gamma_JC(2.0*pow(kh/kD, 2), (nS-1.0)*0.5);
    
    double R=cosm.R_bg(z);
    double fac=(1.0+0.5*R)/(1.0+R);
    double alpha=1.0/pow(1.0+4.0/15.0*cosm.R_Nu(z), 2);
    
    return fac*A_zeta*alpha*pow(2.0,-(nS+1.0)/2.0)*pow(kD/k0, nS-1.0)*Gamma;
}

double y_av_approx_sup(double z, double nS, double kcut, Cosmos &cosm)
{
    double A_zeta=1.0;
    double k0=0.002/const_Mpc;
    double kh=1.0/eta_loc(z);
    double Gamma=(1.0-pow(kh/kcut, nS-1.0))/(1.0-nS);
    
    double fac=1.0/9.0;
    double alpha=1.0/pow(1.0+4.0/15.0*cosm.R_Nu(z), 2);
    
    return fac*A_zeta*alpha*pow(kcut/k0, nS-1.0)*Gamma;
}

//==================================================================================================
// power spectrum
//==================================================================================================
double P_zeta(double k){ return Anisotropies_ptr->P_zeta(k); }

//==================================================================================================
double interpolate_power_betac2(double logkv)
{
    double kv=exp(logkv);
    locate_JC(&kvals[0], nk_glob, kv, &start_index);
    
    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);
    
    return pow(Sz_glob[start_index].y[index_v_b], 2)*fac;
}

//==================================================================================================
double interpolate_power_betacTheta_1(double logkv)
{
    double kv=exp(logkv);
    locate_JC(&kvals[0], nk_glob, kv, &start_index);
    
    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);
    
    return fabs(Sz_glob[start_index].y[index_v_b]*Sz_glob[start_index].y[index_rho_gamma+1])*fac;
}

//==================================================================================================
double interpolate_power_betac3Theta_1(double logkv)
{
    double kv=exp(logkv);
    locate_JC(&kvals[0], nk_glob, kv, &start_index);
    
    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);
    
    return pow(3.0*Sz_glob[start_index].y[index_rho_gamma+1]
               -Sz_glob[start_index].y[index_v_b], 2)*fac;
}

//==================================================================================================
double interpolate_power_betacTheta_g_1(double logkv)
{
    double kv=exp(logkv);
    locate_JC(&kvals[0], nk_glob, kv, &start_index);
    
    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);
    
    return Sz_glob[start_index].y[index_v_b]*(Sz_glob[start_index].y[index_rho_gamma+1]
                                             -Sz_glob[start_index].y[index_v_b]/3.0)*fac;
}

//==================================================================================================
double interpolate_power_Theta2_0(double logkv)
{
    double kv=exp(logkv);
    locate_JC(&kvals[0], nk_glob, kv, &start_index);
    
    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);
    
    return pow(Sz_glob[start_index].y[index_rho_gamma], 2)*fac;
}

//==================================================================================================
double interpolate_power_Theta2_1(double logkv)
{
    double kv=exp(logkv);
    locate_JC(&kvals[0], nk_glob, kv, &start_index);
    
    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);
    
    return pow(Sz_glob[start_index].y[index_rho_gamma+1], 2)*fac;
}

//==================================================================================================
double interpolate_power_Theta2_2(double logkv)
{
    double kv=exp(logkv);
    locate_JC(&kvals[0], nk_glob, kv, &start_index);
    
    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);
    
    return pow(Sz_glob[start_index].y[index_rho_gamma+2], 2)*fac;
}

//==================================================================================================
double interpolate_power_Theta2_3(double logkv)
{
    double kv=exp(logkv);
    locate_JC(&kvals[0], nk_glob, kv, &start_index);
    
    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);
    
    return pow(Sz_glob[start_index].y[index_rho_gamma+3], 2)*fac;
}

//==================================================================================================
double interpolate_power_Theta2_high(double logkv)
{
    double kv=exp(logkv);
    locate_JC(&kvals[0], nk_glob, kv, &start_index);
    
    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);
    
    double dum=0.0; 
    for(int l=index_rho_gamma+3; l<index_rho_gamma+n_gamma_glob; l++) 
        dum+=(2.0*(l-index_rho_gamma)+1.0)*pow(Sz_glob[start_index].y[l], 2);
    
    return dum*fac;
}

//==================================================================================================
double interpolate_power_Sac(double logkv)
{
    double kv=exp(logkv);
    locate_JC(&kvals[0], nk_glob, kv, &start_index);
    
    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);
    
    double dum=3.0*pow(Sz_glob[start_index].y[index_rho_gamma+1]
                      -Sz_glob[start_index].y[index_v_b]/3.0, 2);
    
    dum+=4.5*pow(Sz_glob[start_index].y[index_rho_gamma+2], 2);
    
    for(int l=index_rho_gamma+3; l<index_rho_gamma+n_gamma_glob; l++) 
        dum+=(2.0*(l-index_rho_gamma)+1.0)*pow(Sz_glob[start_index].y[l], 2);
    
    return dum*fac;
}

//==================================================================================================
double interpolate_power_yg1(double logkv)
{
    double kv=exp(logkv);
    locate_JC(&kvals[0], nk_glob, kv, &start_index);
    
    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);
    
    double dum=3.0*pow(Sz_glob[start_index].y[index_rho_gamma+1]
                       -Sz_glob[start_index].y[index_v_b]/3.0, 2);
    
    for(int l=index_rho_gamma+2; l<index_rho_gamma+n_gamma_glob; l++) 
        dum+=(2.0*(l-index_rho_gamma)+1.0)*pow(Sz_glob[start_index].y[l], 2);
    
    return dum*fac;
}

//==================================================================================================
double interpolate_power_polarization(double logkv)
{
    if(!include_Pol) return 1.0e-300;
    
    double kv=exp(logkv);
    locate_JC(&kvals[0], nk_glob, kv, &start_index);
    
    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3);
    
    return Sz_glob[start_index].y[index_rho_gamma+2]
         *(Sz_glob[start_index].y[index_pol]+Sz_glob[start_index].y[index_pol+2])*fac;
}

//==================================================================================================
// approximation for partial heating rate taking the integral explicitly
//==================================================================================================
double kD_partial_int;
double rs_partial_int;
double dkD_partial_int;

double int_partial_heating_rate(double logkv)
{
    double rs=rs_partial_int;
    double kD=kD_partial_int;
    double kv=exp(logkv);
    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3)*dkD_partial_int;

    return 2.0*pow(sin(kv*rs)*kv*exp(-kv*kv/kD/kD), 2)*fac;
//    return pow(kv*exp(-kv*kv/kD/kD), 2)*fac;
}

double compute_partial_heating_rate(double z, double lgkmin, double lgkmax)
{
    rs_partial_int=Anisotropies_ptr->cosm->r_s(z);
    kD_partial_int=kD_loc(z);
    dkD_partial_int=Anisotropies_ptr->cosm->dkm2_D_dz(z);
    
    int neval=0;
    double r=0.0;
    double alpha_nu=1.0/pow(1.0+4.0/15.0*Anisotropies_ptr->cosm->R_Nu(1.0e+16), 2);
    
    Integrate_using_Chebyshev(lgkmin, lgkmax, 16, 1.0e-5, 1.0e-80, 
                              int_partial_heating_rate, &neval, &r);
    
    return alpha_nu*r;
}

//==================================================================================================
double z_partial_int;
double R_partial_int;
double cs_partial_int;
double taudot_partial_int;

double int_heating_rate_higher_order(double logkv)
{
    double rs=rs_partial_int;
    double kD=kD_partial_int;
    double kv=exp(logkv);
    double fac=FOURPI*P_zeta(kv)*pow(kv/TWOPI, 3)*dkD_partial_int/sqrt(1.0+R_partial_int);
    
    double xi=R_partial_int*R_partial_int/(1.0+R_partial_int);
    double beta=kv*const_cl*cs_partial_int*R_partial_int/taudot_partial_int;
    
    fac*=(xi/(1.0+beta*beta)+8.0/9.0)/(xi+8.0/9.0);
//    fac*=(xi/(1.0+beta*beta)+16.0/15.0)/(xi+16.0/15.0);
    
    if(z_partial_int>=2e+4) return pow(kv*exp(-kv*kv/kD/kD), 2)*fac;
    else return 2.0*pow(sin(kv*rs)*kv*exp(-kv*kv/kD/kD), 2)*fac;
}

double compute_heating_rate_higher_order(double z, double kmin_inv_Mpc=1.0e-6)
{
    z_partial_int=z;
    rs_partial_int=Anisotropies_ptr->cosm->r_s(z);
    kD_partial_int=kD_loc(z);
    dkD_partial_int=Anisotropies_ptr->cosm->dkm2_D_dz(z);
    R_partial_int=Anisotropies_ptr->cosm->R_bg(z);
    taudot_partial_int=Anisotropies_ptr->cosm->dtau_deta(z);
    cs_partial_int=Anisotropies_ptr->cosm->c_s(z);
    
    int neval=0;
    double r, r1=0.0;
    double alpha_nu=1.0/pow(1.0+4.0/15.0*Anisotropies_ptr->cosm->R_Nu(1.0e+16), 2);
    
    Integrate_using_Chebyshev(log(max(1.0e-6, kmin_inv_Mpc)/const_Mpc), 
                              log(max(1.0e-4, kmin_inv_Mpc)/const_Mpc), 
                              16, 1.0e-5, 1.0e-60, 
                              int_heating_rate_higher_order, &neval, &r);
    r1+=r;
    
    Integrate_using_Chebyshev(log(max(1.0e-4, kmin_inv_Mpc)/const_Mpc), 
                              log(max(1.0e+0, kmin_inv_Mpc)/const_Mpc), 
                              16, 1.0e-5, 1.0e-60, 
                              int_heating_rate_higher_order, &neval, &r);
    r1+=r;
    
    Integrate_using_Chebyshev(log(max(1.0e+0, kmin_inv_Mpc)/const_Mpc), 
                              log(max(1.0e+2, kmin_inv_Mpc)/const_Mpc), 
                              16, 1.0e-5, 1.0e-60, 
                              int_heating_rate_higher_order, &neval, &r);
    r1+=r;
    
    Integrate_using_Chebyshev(log(max(1.0e+2, kmin_inv_Mpc)/const_Mpc), 
                              log(max(1.0e+4, kmin_inv_Mpc)/const_Mpc), 
                              16, 1.0e-5, 1.0e-60, 
                              int_heating_rate_higher_order, &neval, &r);
    r1+=r;
    
    Integrate_using_Chebyshev(log(max(1.0e+4, kmin_inv_Mpc)/const_Mpc), 
                              log(max(1.0e+5, kmin_inv_Mpc)/const_Mpc), 
                              16, 1.0e-5, 1.0e-60, 
                              int_heating_rate_higher_order, &neval, &r);
    r1+=r;
    
    Integrate_using_Chebyshev(log(max(1.0e+5, kmin_inv_Mpc)/const_Mpc), 
                              log(max(1.0e+6, kmin_inv_Mpc)/const_Mpc), 
                              16, 1.0e-5, 1.0e-60, 
                              int_heating_rate_higher_order, &neval, &r);
    r1+=r;
    
    return alpha_nu*r1;
}

//==================================================================================================
// (rho_g)^-1 dQ/dz 
//==================================================================================================
double dcompute_integrated_rate_dz(double logz)
{
    double z=exp(logz);    
    return z*compute_heating_rate_higher_order(z)*exp(-pow(z/1.98e+6, 2.5));
}

//==================================================================================================
double compute_integrated_rate(double ze, double zs, double nS, double nrun, double Ax)
{
    Anisotropies_ptr->Set_nS(nS);
    Anisotropies_ptr->Set_nrun(nrun);
    
    double f=4.0*Ax;
    return f*Integrate_using_Patterson_adaptive(log(ze), log(zs), 1.0e-4, 1.0e-20, 
                                                dcompute_integrated_rate_dz);
}

//==================================================================================================
double dcompute_integrated_rate_dz_full(double logz)
{
    double z=exp(logz);    
    return z*compute_heating_rate_higher_order(z);
}

//==================================================================================================
double compute_integrated_rate_full(double ze, double zs, double nS, double nrun, double Ax)
{
    Anisotropies_ptr->Set_nS(nS);
    Anisotropies_ptr->Set_nrun(nrun);
    
    double f=4.0*Ax;
    return f*Integrate_using_Patterson_adaptive(log(ze), log(zs), 1.0e-4, 1.0e-20, 
                                                dcompute_integrated_rate_dz_full);
}

//==================================================================================================
double func_for_brent(double *n_run, void *p)
{
    double *d=(double *)p;
    
    return compute_integrated_rate(d[0], d[1], d[2], *n_run, d[3])-5.6e-10*log(d[1]/d[0]);
//    return compute_integrated_rate(d[0], d[1], d[2], *n_run, d[3])-1.936e-9;
}

void compute_integrated_balanced_rate(string path, string end, 
                                      double ze, double zs, 
                                      double nS_l, double nS_u, double Ax)
{
    double dd[4], r;
    
    dd[0]=ze;
    dd[1]=zs;
    dd[3]=Ax;
    
    string name=path+".balanced"+end;
    ofstream f(name.c_str());
    f.precision(16);
    
    int npts=50;
    vector<double> nSarr(npts);
    vector<double> nrunarr(npts);
    
    init_xarr(nS_l, nS_u, &nSarr[0], npts, 0, 1);
    init_xarr(-0.1, 0.1, &nrunarr[0], npts, 0, 1);
    
    for(int k=0; k<npts; k++)
    {
        dd[2]=nSarr[k];
        void *p=&dd;
        
        r=find_root_brent(func_for_brent, p, -0.5, 0.5, 1.0e-3);
        
        cout << dd[2] << " " << r 
                      << " " << log(compute_integrated_rate(ze, zs, dd[2], 0.0, 1.0)) 
                      << " " << nrunarr[k]
                      << " " << log(compute_integrated_rate(ze, zs, 1.0, nrunarr[k], 1.0)) 
                      << endl;
        
        f << dd[2] << " " << r 
                   << " " << log(compute_integrated_rate(ze, zs, dd[2], 0.0, 1.0))
                   << " " << nrunarr[k]
                   << " " << log(compute_integrated_rate(ze, zs, 1.0, nrunarr[k], 1.0)) 
                   << endl;
    }        
    
    cout << 
    ((log(compute_integrated_rate(ze, zs, 1.0+0.01, 0.01, 1.0))-
      log(compute_integrated_rate(ze, zs, 1.0+0.01, -0.01, 1.0)))
    -(log(compute_integrated_rate(ze, zs, 1.0-0.01, 0.01, 1.0))-
      log(compute_integrated_rate(ze, zs, 1.0-0.01, -0.01, 1.0))))/4.0/0.01/0.01 << endl << endl;
    
    cout << (compute_integrated_rate(ze, zs, 1.0, -0.03, 1.0)) << endl;
    cout << (compute_integrated_rate(ze, zs, 1.0, +0.03, 1.0)) << endl;
    cout << (compute_integrated_rate(ze, zs, 0.96, -0.03, 1.0)) << endl;
    cout << (compute_integrated_rate(ze, zs, 0.96, -0.01, 1.0)) << endl;
    cout << (compute_integrated_rate(ze, zs, 0.9, 0.05, 1.0)) << endl;
    cout << (compute_integrated_rate(ze, zs, 0.9, -0.05, 1.0)) << endl;
    
    wait_f_r();
    
    return;
}
    
//==================================================================================================
void compute_mu_y_parts(string path, string end, double zmuy, double nS_l, double nS_u, double Ax)
{
    double rmu, ry;
    
    string name=path+".mu_estimates"+end;
    ofstream fmu(name.c_str());
    fmu.precision(16);
    
    name=path+".y_estimates"+end;
    ofstream fy(name.c_str());
    fy.precision(16);

    cout << name << endl;
    
    int npts=50;
    vector<double> nSarr(npts);
    
    init_xarr(nS_l, nS_u, &nSarr[0], npts, 0, 1);
    
    zmuy=5.0e+4;
/*
    cout << 2.0*const_h/const_cl/const_cl*pow(const_kB*2.725/const_h, 3) << endl;
//    exit(0);
    double nSv=0.96;
    double n_runv=-0.0265;
    cout <<  compute_integrated_rate(200.0, zmuy, nSv, n_runv, Ax)/4.0 << endl;
    cout << (compute_integrated_rate(zmuy, 4.0e+7, nSv, n_runv, Ax)-2.7e-9)/2.2 << endl;
    cout << 1.4*compute_integrated_rate(zmuy, 4.0e+7, nSv, n_runv, Ax)-2.7e-9 << endl;
    cout << 0.25*compute_integrated_rate(200.0, zmuy, nSv, n_runv, Ax)-7.3e-10 << endl;
    cout << compute_integrated_rate_full(200.0, 4.0e+7, nSv, n_runv, Ax)-6.348e-9 << endl;
    exit(0);
*/    
    for(int k=0; k<npts; k++)
    {
        double nS=nSarr[k];
        double nrun=-0.06;
        
        fmu << nS << " ";
        fy << nS << " "; 
        cout << nS << endl;

        do
        {
            rmu=compute_integrated_rate(zmuy, 4.0e+7, nS, nrun, Ax);
            ry=compute_integrated_rate(200.0, zmuy, nS, nrun, Ax);
        
            fmu << 1.4*rmu << " ";
            fy  << 0.25*ry << " ";
            cout << nrun << endl;
            
            nrun+=0.01;
        }
        while(nrun<0.07);
        
        fmu << 2.7e-9 << endl;
        fy << 7.3e-10 << endl;
    }        
    
    fmu.close();
    fy.close();
    wait_f_r();
    
    return;
}

//==================================================================================================
void output_photon_solution(ofstream &of, int index_g, int n_gamma, ODE_solver_Solution &Sz)
{
    //[ARAVE] in my opinion the output format might be rethought
    of << "# solutions for the theta_l of the photon field as a function redshift.\n" 
       << "# The first few mode functions are shown.\n#" << endl; 
    
    of << 1.0/(1.0+Sz.z) << " " << Sz.z; 

    for(int l=0; l<n_gamma; l++) of << " " << Sz.y[index_g+l];
    
    of << endl;
    
    return;
}    

//==================================================================================================
void Anisotropies::solve_anisotropy(string path, double zs, double ze, 
                                    double k_inv_Mpc_min, double k_inv_Mpc_max, 
                                    int nk, int n_g, int n_N)
{
    cout << " Computing solution for k= " << k_inv_Mpc_min << " Mpc^-1 " 
         << " to " << k_inv_Mpc_max << " Mpc^-1 with nk= " << nk << endl; 
    
    Anisotropies_ptr=this;
    
    //[ARAVE]
    
    //==============================================================================================
    // array dimensions
    //==============================================================================================
    index_Nu=5;
    n_Nu=(int)max(n_N, 4);
    
    index_gamma=index_Nu+n_Nu;        
    n_gamma=(int)max(n_g, 4);
    
    //if(include_Pol) n_gamma_P=n_gamma;
    //else n_gamma_P=10;
    n_gamma_P=n_gamma;
    index_gamma_P=index_gamma+n_gamma_P;
    
    int neq=index_gamma+n_gamma+n_gamma_P;
    
    index_v_b=index_Nu-1;
    index_rho_gamma=index_gamma;
    index_pol=index_gamma_P;
    n_gamma_glob=n_gamma;
    
    string end=define_name(".dat");
    
    //==============================================================================================
    // setup array in k
    //==============================================================================================
    kvals.clear();
    
    int pmax=(int)(log(1.0*nk)/log(2.0)+1), neval;
    double res;
    double lgkmin=log(k_inv_Mpc_min/const_Mpc);
    double lgkmax=log(k_inv_Mpc_max/const_Mpc);
    
    cout << " will need refinement level ~ " << pmax << endl;
    
    Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, func_kval, &neval, &res);
    
    nk=(int)kvals.size();
    
    //==============================================================================================
    // sort vector
    //==============================================================================================
    gsl_sort (&kvals[0], 1, nk);
        
    //==============================================================================================
    // allocate memory
    //==============================================================================================
    set_verbosity(0);
    ODE_solver_Solution *Sz=new ODE_solver_Solution[nk]; 
    ODE_solver_accuracies *tols=new ODE_solver_accuracies[nk]; 
    ODE_Solver_data *ODE_Solver_info=new ODE_Solver_data[nk];
    Anisotropy_z_data_ODE_Solver *D=new Anisotropy_z_data_ODE_Solver[nk];
    
    for(int l=0; l<nk; l++) 
    {
        Sz[l].y .resize(neq, 1.0e-40);
        Sz[l].dy.resize(neq, 0.0);
        
        tols[l].rel.resize(neq, 1.0e-4);
        tols[l].abs.resize(neq, 1.0e-40);
        
        D[l].Az.zv=-1.0;
        D[l].kv=kvals[l];
        ODE_Solver_info[l].p=&D[l];
    }
    
    Sz_glob=Sz;
    nk_glob=nk;
    
    //==============================================================================================
    // output files
    //==============================================================================================
    string fname=path+".heat.z"+end;
    ofstream ofilez(fname.c_str());
    ofilez.precision(16);
    
    fname=path+".ensemble.z"+end;
    ofstream ofileen(fname.c_str());
    ofileen.precision(16);

    ofstream ofilezg[6];
    for(int i=0; i<6; i++)
    {
        fname=path+".gamma.z.selected_k."+int_to_string(i, 2)+end;
        ofilezg[i].open(fname.c_str());
        ofilezg[i].precision(16);
    }
    
    double dz_z=1.0e-2, dzmax_fac=1.0e-1;
    double zin=zs, zout, dz, k_horizon, kD;
    int lmin=nk-1, lmax=nk-1;
    int outcount=0, outstep=20;
    int outcount_k=0, outstep_k=1000;
    do
    {
        //================================================================================
        // set step-size
        //================================================================================
        dz=-dz_z*zin;
        zout=max(ze, zin+dz);
        
        //================================================================================
        // switch between evolving and not evolving
        //================================================================================
        k_horizon=1.0/cosm->r_s(zout);
        kD=kD_loc(zout);
 
        //================================================================================
        // initial condition & memory when mode will be evolved
        //================================================================================
        double eta=eta_loc(zin);
        
        for(int l=lmin; l>=0 && (kvals[l]>0.0001*k_horizon || zout<=1.0e+4); l--)
        {
            Sz[l].z=zin;
            define_initial_conditions(zin, kvals[l]*eta, &Sz[l].y[0], neq);

            ODE_Solver_info[l].reset_Solver_Info();
            ODE_Solver_set_up_solution_and_memory_Anisotropies(Sz[l], tols[l],
                                                               ODE_Solver_info[l], 
                                                               glob_ODEdef_anisotropies, 
                                                               num_jac);
            lmin--;
        }

        for(int l=lmax; l>=0 && kvals[l]>4.0*kD && zout>1.0e+4; l--) lmax--;
       
        eta=eta_loc(zout);
        
        if(!(outcount%outstep)) 
            cout << " redshift= " << zin 
                 << " sound horizon scale= " << k_horizon*const_Mpc
                 << " Mpc^-1 and damping scale kD= " << kD*const_Mpc << " Mpc^-1 " 
                 << " ( kmin= " << kvals[(int)max(lmin,0)]*const_Mpc << " lmin = " << lmin+1 
                 << " | kmax= " << kvals[(int)max(lmax,0)]*const_Mpc << " lmax = " << lmax+1 
                 << " ) " << endl;
        
        //================================================================================
        // do time-step
        //================================================================================
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
        for(int l=lmin+1; l<=lmax; l++)
            ODE_Solver_Solve_history_Anisotropies(zin, zout, 
                                                  1.0e-6*fabs(zout-zin), 
                                                  dzmax_fac*fabs(zout-zin), 
                                                  Sz[l], ODE_Solver_info[l], n_Nu);

#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
        for(int l=0; l<=lmin; l++)
        {
            Sz[l].z=zout;
            define_initial_conditions(zout, kvals[l]*eta, &Sz[l].y[0], neq); 
        }
        
        //================================================================================
        // photon solution as function of k
        //================================================================================
        if(!(outcount%outstep_k))
        {
            //============================================================================
            // phi, delta_dm, v_dm, delta_b, v_b
            //============================================================================
            fname=path+".phi_etc.k."+int_to_string(outcount_k, 3)+end;
            ofstream ofile(fname.c_str());
            ofile.precision(16);

            ofile << "# solutions for phi, delta_dm, v_dm, delta_b, v_b at z= " 
                  << scientific << zout 
                  << "\n#" << endl; 
            
            for(int l=0; l<nk; l++) 
            {
                ofile << kvals[l]*const_Mpc;
                for(int m=0; m<=4; m++) ofile << " " << Sz[l].y[m];
                ofile << endl;
            }
            
            ofile.close();
            
            //============================================================================
            // Nu
            //============================================================================
            fname=path+".Nu.k."+int_to_string(outcount_k, 3)+end;
            ofile.open(fname.c_str());
            ofile.precision(16);
            
            ofile << "# solutions for the Nu_l at z= " 
            << scientific << zout 
            << "\n# first ~10 mode functions for Nu are shown.\n#" << endl; 
            
            for(int l=0; l<nk; l++) 
            {
                ofile << kvals[l]*const_Mpc;
                for(int m=0; m<=10; m++) ofile << " " << Sz[l].y[index_Nu+m];
                ofile << endl;
            }
            
            ofile.close();

            //============================================================================
            // gamma
            //============================================================================
            fname=path+".gamma.k."+int_to_string(outcount_k, 3)+end;
            ofile.open(fname.c_str());
            ofile.precision(16);
            
            ofile << "# solutions for the theta_l of the photon field at z= " 
                  << scientific << zout 
                  << "\n# first ~10 mode functions for gamma are shown.\n#" << endl; 

            for(int l=0; l<nk; l++) 
            {
                ofile << kvals[l]*const_Mpc;
                for(int m=0; m<=10; m++) ofile << " " << Sz[l].y[index_gamma+m];
                ofile << endl;
            }
            
            ofile.close();

            //============================================================================
            // Pol
            //============================================================================
            fname=path+".Pol.k."+int_to_string(outcount_k, 3)+end;
            ofile.open(fname.c_str());
            ofile.precision(16);
            
            ofile << "# solutions for the Pol_l of the photon field at z= " 
            << scientific << zout 
            << "\n# first ~10 mode functions for Pol are shown.\n#" << endl; 
            
            for(int l=0; l<nk; l++) 
            {
                ofile << kvals[l]*const_Mpc;
                for(int m=0; m<=10; m++) ofile << " " << Sz[l].y[index_gamma_P+m];
                ofile << endl;
            }
            
            ofile.close();
            outcount_k++;
        }            

        //================================================================================
        // photon solution as function of z for selected k-modes
        //================================================================================
        if(!(outcount%outstep))
        {
            output_photon_solution(ofilezg[0], index_gamma, n_gamma, Sz[(nk-1)/5]);
            output_photon_solution(ofilezg[1], index_gamma, n_gamma, Sz[(nk-1)/4]);
            output_photon_solution(ofilezg[2], index_gamma, n_gamma, Sz[(nk-1)/3]);
            output_photon_solution(ofilezg[3], index_gamma, n_gamma, Sz[(nk-1)/2]);
            output_photon_solution(ofilezg[4], index_gamma, n_gamma, Sz[(nk-1)*3/4]);
            output_photon_solution(ofilezg[5], index_gamma, n_gamma, Sz[nk-1]);
        }
        
        //================================================================================
        // compute power
        //================================================================================
        if(!(outcount%outstep))
        {
            ofileen << 1.0/(1.0+zout) << " " << zout;
            cout << endl;

            //============================================================================
            // monopole -- octupole
            //============================================================================
            double T0=0;
            Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                      interpolate_power_Theta2_0, &neval, &T0);
            
            ofileen << " " << T0;
            cout << " Theta0^2 = " << T0 << endl;
            
            double T1=0;
            Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                      interpolate_power_Theta2_1, &neval, &T1);
            
            ofileen << " " << T1;
            cout << " Theta1^2 = " << T1 << endl;
            
            double T2=0;
            Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                      interpolate_power_Theta2_2, &neval, &T2);
            
            ofileen << " " << T2;
            cout << " Theta2^2 = " << T2 << endl;
            
            double T3=0;
            Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                      interpolate_power_Theta2_3, &neval, &T3);
            
            ofileen << " " << T3;
            cout << " Theta3^2 = " << T3 << endl;
            
            //============================================================================
            // total Theta^2 sum
            //============================================================================
            double Thigh=0;
            Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                      interpolate_power_Theta2_high, &neval, &Thigh);
            
            ofileen << " " << Thigh;
            cout << " Theta^2_up = " << Thigh << endl;
                        
            double TPol=0;
            Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                      interpolate_power_polarization, &neval, &TPol);
            
            ofileen << " " << TPol;
            cout << " T2Pol = " << TPol << endl;

            cout << endl;
            
            //============================================================================
            // velocity terms
            //============================================================================
            res=0;
            Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                      interpolate_power_betac2, &neval, &res);
            
            ofileen << " " << res;
            cout << " betac^2 " << res << endl;
            
            res=0;
            Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                      interpolate_power_betacTheta_1, &neval, &res);
            
            ofileen << " " << res;
            cout << " betac*Theta1 " << res << endl;
            
            res=0;
            Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                      interpolate_power_betac3Theta_1, &neval, &res);
            
            ofileen << " " << res;
            cout << " (betac- 3 Theta1)^2 " << res << endl;
            double Theta2_g_1=res/3.0;
            
            res=0;
            Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                      interpolate_power_betacTheta_g_1, &neval, &res);
            
            ofileen << " " << res;
            cout << " betac*Theta1^g_1 " << res << endl;
//            double betac_Theta_g_1=res;
            
            //============================================================================
            // total heating rate
            //============================================================================
            double heat_appr=heat_approx(zout, nS, *cosm);
            double dtau_fac=fabs(cosm->dtau_C_dz(zout));
                        
            ofilez << 1.0/(1.0+zout) << " " << zout;
            cout << endl;

            ofilez << " " << Theta2_g_1+9.0/2.0*T2-0.5*TPol;
            cout << " total heating: " << Theta2_g_1+9.0/2.0*T2-0.5*TPol << endl;

            ofilez << " " << Theta2_g_1+9.0/2.0*T2-0.5*TPol+Thigh;
            cout << " total heating all(!): " << Theta2_g_1+9.0/2.0*T2-0.5*TPol+Thigh << endl;
            cout << " total heating approx: " << heat_appr << endl;

            
            ofilez << " " << (Theta2_g_1+9.0/2.0*T2-0.5*TPol)*dtau_fac;
            cout << " total heating (dz): " << (Theta2_g_1+9.0/2.0*T2-0.5*TPol)*dtau_fac << endl;
            
            ofilez << " " << (Theta2_g_1+9.0/2.0*T2-0.5*TPol+Thigh)*dtau_fac;
            cout << " total heating all(!): " << (Theta2_g_1+9.0/2.0*T2-0.5*TPol+Thigh)*dtau_fac << endl;
            cout << " total heating approx (dz): " << heat_appr*dtau_fac << endl;
            cout << endl;
            
            //============================================================================
            // source terms
            //============================================================================
            double Tz_fac=2.0*cosm->ThetaCMB(zout);
            double kcut=0.001/const_Mpc;
            double E_appr=source_E_approx(zout, nS, kcut, *cosm);
            double H_appr=source_H_approx(zout, nS, kcut, *cosm);
            
            ofilez << " " << Tz_fac*(-6.0/5.0*Theta2_g_1+T2/2.0-0.3*T3);
            cout << " total source E: " << Tz_fac*(-6.0/5.0*Theta2_g_1+T2/2.0-0.3*T3) << endl;
            cout << " total source E approx: " << E_appr << endl;
            cout << " total source E approx (dz): " << E_appr*dtau_fac << endl;
            cout << endl;
            
            ofilez << " " << Tz_fac*(3.0*Theta2_g_1+5.0*T2);
            cout << " total source H: " << Tz_fac*(3.0*Theta2_g_1+5.0*T2) << endl;

            ofilez << " " << Tz_fac*(3.0*Theta2_g_1+5.0*T2+Thigh);
            cout << " total source H all (!): " << Tz_fac*(3.0*Theta2_g_1+5.0*T2+Thigh) << endl;
            cout << " total source H approx: " << H_appr << endl;
            cout << endl;
                        
            ofilez << " " << Tz_fac*(3.0*Theta2_g_1+5.0*T2)*dtau_fac;
            cout << " total source H (dz): " << Tz_fac*(3.0*Theta2_g_1+5.0*T2)*dtau_fac << endl;
            
            ofilez << " " << Tz_fac*(3.0*Theta2_g_1+5.0*T2+Thigh)*dtau_fac;
            cout << " total source H all (dz): " << Tz_fac*(3.0*Theta2_g_1+5.0*T2+Thigh)*dtau_fac << endl;
            cout << " total source H approx (dz): " << H_appr*dtau_fac << endl;
            
            //============================================================================
            // averaged spectrum
            //============================================================================
            ofilez << " " << T0+3.0*T1+5.0*T2;
            cout << " averaged spectrum: " << T0+3.0*T1+5.0*T2 << endl;
            
            ofilez << " " << T0+3.0*T1+5.0*T2+Thigh;
            cout << " averaged spectrum all (!): " << T0+3.0*T1+5.0*T2+Thigh << endl;
            
            ofilez << " " << 5.0*T2+Thigh;
            cout << " averaged spectrum no mono/dipole (!): " << 5.0*T2+Thigh << endl;
            cout << " averaged spectrum approx: " << H_appr/Tz_fac << endl;
            
            //============================================================================
            //============================================================================
            cout << endl;
            ofileen << endl;
            ofilez << endl;
        }

        //================================================================================
        //================================================================================
        
        zin=zout;
        outcount++;
    }
    while(zout>ze);
    
    ofilez.close();
    ofileen.close();
    for(int i=0; i<6; i++) ofilezg[i].close();
    
    for(int l=0; l<nk; l++) clear_memory(Sz[l], tols[l]);
    for(int l=lmin+1; l<nk; l++) clear_SolverData(ODE_Solver_info[l]);
    
    delete [] Sz;
    delete [] tols;
    delete [] ODE_Solver_info;
    delete [] D;
    
    cout << "\n Done. " << endl << endl; 
    
    return;
}

//==================================================================================================
void Anisotropies::solve_anisotropy_fast(string path, double zs, double ze, 
                                         double k_inv_Mpc_min, double k_inv_Mpc_max, 
                                         string &end, 
                                         int nk, int n_g, int n_N)
{
    cout << " Computing solution for k= " << k_inv_Mpc_min << " Mpc^-1 " 
         << " to " << k_inv_Mpc_max << " Mpc^-1 with nk= " << nk << endl; 
    
    Anisotropies_ptr=this;
    
    //==============================================================================================
    // array dimensions
    //==============================================================================================
    index_Nu=5;
    n_Nu=(int)max(n_N, 4);
    
    index_gamma=index_Nu+n_Nu;        
    n_gamma=(int)max(n_g, 4);
    
    n_gamma_P=n_gamma;
    index_gamma_P=index_gamma+n_gamma_P;        
    
    int neq=index_gamma+n_gamma+n_gamma_P;
    
    index_v_b=index_Nu-1;
    index_rho_gamma=index_gamma;
    index_pol=index_gamma_P;
    n_gamma_glob=n_gamma;
    
    end=define_name(".fast.dat");
    
    //==============================================================================================
    // setup array in k
    //==============================================================================================
    kvals.clear();
    
    int pmax=(int)(log(1.0*nk)/log(2.0)+1), neval;
    double res;
    double lgkmin=log(k_inv_Mpc_min/const_Mpc);
    double lgkmax=log(k_inv_Mpc_max/const_Mpc);
    
    cout << " will need refinement level ~ " << pmax << endl;
    
    Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, func_kval, &neval, &res);
    
    nk=(int)kvals.size();
    
    //==============================================================================================
    // sort vector
    //==============================================================================================
    gsl_sort (&kvals[0], 1, nk);
    
    //==============================================================================================
    // allocate memory
    //==============================================================================================
    set_verbosity(0);
    ODE_solver_Solution *Sz=new ODE_solver_Solution[nk]; 
    ODE_solver_accuracies *tols=new ODE_solver_accuracies[nk]; 
    ODE_Solver_data *ODE_Solver_info=new ODE_Solver_data[nk];
    Anisotropy_z_data_ODE_Solver *D=new Anisotropy_z_data_ODE_Solver[nk];
    
    for(int l=0; l<nk; l++) 
    {
        Sz[l].y .resize(neq, 1.0e-40);
        Sz[l].dy.resize(neq, 0.0);
        
        tols[l].rel.resize(neq, 1.0e-4);
        tols[l].abs.resize(neq, 1.0e-30);
        
        D[l].Az.zv=-1.0;
        D[l].kv=kvals[l];
        ODE_Solver_info[l].p=&D[l];
    }
    
    Sz_glob=Sz;
    nk_glob=nk;
    
    //==============================================================================================
    // output files
    //==============================================================================================
    string fname=path+".sources.z"+end;
    ofstream ofilezsource(fname.c_str());
    ofilezsource.precision(16);
    
    //==============================================================================================
    fname=path+".heating.var_nS"+end;
    ofstream ofilenS(fname.c_str());
    ofilenS.precision(16);

    double nSmin=-2.0, nSmax=5.0, Dn=0.05;
    vector<double> nvec;
    for(double nval=nSmin; nval<=nSmax; nval+=Dn) nvec.push_back(nval); 
    
    ofilenS << "# heating rates for nS= " << nSmin << " to " << nSmax << " in steps " << Dn << endl; 
    ofilenS << "# " << nvec.size()+2 << endl;
    ofilenS << "# ";
    for(int c=0; c<(int)nvec.size(); c++) ofilenS << nvec[c] << " ";
    ofilenS << endl;
    
    //==============================================================================================
//    double dz_z=5.0e-3, dzmax_fac=5.0e-3;
    double dz_z=5.0e-3, dzmax_fac=5.0e-1;
    double zin=zs, zout, dz, k_horizon, kD;
    int lmin=nk-1, lmax=nk-1, lzero=nk-1;
    int outcount=0, outstep=5;
    do
    {
        //================================================================================
        // set step-size
        //================================================================================
        dz=-dz_z*zin;
        zout=max(ze, zin+dz);
        
        //================================================================================
        // switch between evolving and not evolving
        //================================================================================
        k_horizon=1.0/cosm->r_s(zout);
        kD=kD_loc(zout);
        
        //================================================================================
        // initial condition & memory when mode will be evolved
        //================================================================================
        double eta=eta_loc(zin);
        for(int l=lmin; l>=0 && (kvals[l]>0.005*k_horizon || zout<=1.0e+4); l--)
        {
            Sz[l].z=zin;
            define_initial_conditions(zin, kvals[l]*eta, &Sz[l].y[0], neq);
            
            ODE_Solver_info[l].reset_Solver_Info();
            ODE_Solver_set_up_solution_and_memory_Anisotropies(Sz[l], tols[l], 
                                                               ODE_Solver_info[l], 
                                                               glob_ODEdef_anisotropies, 
                                                               num_jac);
            lmin--;
        }
                
        //for(int l=lmax; l>=0 && kvals[l]>3.5*kD && zout>1.0e+4; l--) lmax--;
        
        eta=eta_loc(zout);
        
        if(!(outcount%outstep)) 
            cout << " redshift= " << zin 
                 << " sound horizon scale= " << k_horizon*const_Mpc
                 << " Mpc^-1 and damping scale kD= " << kD*const_Mpc << " Mpc^-1 " 
                 << " ( kmin= " << kvals[(int)max(lmin,0)]*const_Mpc << " lmin = " << lmin+1
                 << " | kmax= " << kvals[(int)max(lmax,0)]*const_Mpc << " lmax = " << lmax+1
                 << " ) " << endl;
                         
        //================================================================================
        // do time-step
        //================================================================================
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
        for(int l=lmin+1; l<=lmax; l++)
            ODE_Solver_Solve_history_Anisotropies(zin, zout, 
                                                  1.0e-6*fabs(zout-zin), 
                                                  dzmax_fac*fabs(zout-zin), 
                                                  Sz[l], ODE_Solver_info[l], n_Nu);
                    
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
        for(int l=0; l<=lmin; l++)
        {
            Sz[l].z=zout;
            define_initial_conditions(zout, kvals[l]*eta, &Sz[l].y[0], neq); 
        }
        
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
        for(int l=lmax+1; l<lzero; l++)
        {
            Sz[l].z=zout;
            for(int s=0; s<neq; s++) Sz[l].y[s]=Sz[l].dy[s]=1.0e-300;
        }
        
        lzero=lmax+1;


        //ofilez << " # Source functions " << endl;
        //ofilez << " z, taudot*Sav, taudot*SH, taudot*SE, taudot*Sea," <<;
        //ofilez << " taudot*SYSZ, taudot*Sav, taudot*yg1" << endl;
        
        //================================================================================
        // compute power
        //================================================================================
        if(!(outcount%outstep))
        {
            //============================================================================
            // total heating rate
            //============================================================================
            double dtau_fac=fabs(cosm->dtau_C_dz(zout));
            
            ofilezsource << 1.0/(1.0+zout);
            cout << endl;
            
            double Sac=0;
            Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                      interpolate_power_Sac, &neval, &Sac);

            //============================================================================
            // high redshift contribution
            //============================================================================
//            if(pert_mode==0) // only for adiabatic modes the analytic solution works ok...
//                Sac+=compute_heating_rate_higher_order(zout, k_inv_Mpc_max)/dtau_fac;

            //============================================================================
            // polarization term
            //============================================================================
            double TPol=0;
            Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                      interpolate_power_polarization, &neval, &TPol);

            Sac+=-0.5*TPol;
            Sac*=(1.0+zout);
            
            //============================================================================
            // output of source terms
            //============================================================================
            ofilezsource << " " << Sac*dtau_fac;
            cout << " total heating all(!): " << Sac*dtau_fac << endl;
            cout << endl;
            
            // just set S = 0 at low redshifts... 
            Sac*=exp(-pow(5.0e+3/zout, 2));
            
            double csR=cosm->c_s(zout)*cosm->R_bg(zout);
            //
            double yg1=(10.0/9.0+27.0/8.0*csR*csR)/(1.0+27.0/8.0*csR*csR)*dtau_fac*Sac;
            double betaThetag1=27.0/8.0*csR/(1.0+27.0/8.0*csR*csR)*dtau_fac*Sac;
            //
            double SH=(10.0/9.0-54.0/8.0*csR+27.0/8.0*csR*csR)/(1.0+27.0/8.0*csR*csR)*dtau_fac*Sac;
            double SE=(1.0/9.0-27.0/20.0*csR+54.0/25.0*csR*csR)/(1.0+27.0/8.0*csR*csR)*dtau_fac*Sac;
            //
            double Sea =0.3*SE +2.70*yg1 +0.12 *betaThetag1;
            double SYSZ=0.3*SE +2.70*SH  +12.16*betaThetag1;
            
            ofilezsource << " " << SH << " " << SE;
            cout << " SH: " << SH << " SE: " << SE << endl;
            
            ofilezsource << " " << Sea << " " << SYSZ;
            cout << " Sea: " << Sea << " SYSZ: " << SYSZ << endl;
            
            ofilezsource << " " << yg1;
            cout << " yg1: " << yg1 << endl;
            
            //============================================================================
            //============================================================================
            cout << endl;
            ofilezsource << endl;
            
            //============================================================================
            // gamma
            //============================================================================
            fname=path+".gamma.k"+end;
            ofstream ofile(fname.c_str());
            ofile.precision(16);
            
            ofile << "# solutions for the theta_l of the photon field at z= " 
                  << scientific << zout 
                  << "\n# first ~10 mode functions for gamma are shown.\n#" << endl; 
            
            for(int l=0; l<nk; l++) 
            {
                ofile << kvals[l]*const_Mpc;
                for(int m=0; m<=5; m++) ofile << " " << Sz[l].y[index_gamma+m];
                ofile << endl;
            }
            
            ofile.close();   
            
            //============================================================================
            // output heating rate, Sav, for several values of nS
            //============================================================================
            ofilenS << 1.0/(1.0+zout) << " " << zout << " ";

            double save_ns=this->Get_nS();
            double save_nrun=this->Get_nrun();
            this->Set_nrun(0.0);
 
            for(double nval=nSmin; nval<=nSmax; nval+=Dn)
            {
                this->Set_nS(nval);

                //========================================================================
                // temperature term
                //========================================================================
                double Sac=0;
                Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                          interpolate_power_Sac, &neval, &Sac);
                
                //========================================================================
                // polarization term
                //========================================================================
                double TPol=0;
                Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                          interpolate_power_polarization, &neval, &TPol);
                
                Sac+=-0.5*TPol;
                Sac*=(1.0+zout);

                ofilenS << " " << 4.0*Sac*dtau_fac;
            }
            
            this->Set_nS(save_ns);
            this->Set_nrun(save_nrun);
           
            ofilenS << endl;
 
            //============================================================================
            //============================================================================
        }
        
        //================================================================================
        //================================================================================
        
        zin=zout;
        outcount++;
    }
    while(zout>ze);
    
    ofilezsource.close();
    ofilenS.close();
    
    for(int l=0; l<nk; l++) clear_memory(Sz[l], tols[l]);
    for(int l=lmin+1; l<nk; l++) clear_SolverData(ODE_Solver_info[l]);
    
    delete [] Sz;
    delete [] tols;
    delete [] ODE_Solver_info;
    delete [] D;
    
    cout << "\n Done. " << endl << endl; 
    
    return;
}

//==================================================================================================
void Anisotropies::solve_anisotropy_rework(string path, double zs, double ze, 
                                    vector<double> k_inv_Mpc,
                                    int nk, int n_g, int n_N, bool is_fast)
{
    if( (k_inv_Mpc.size() == 1) && nk != 1 ){
//         [TODO] print_error should be a global function
        cerr << " PLACEHOLDER ERROR MESSAGE: In solve_anisotropy_rework: nk does not match k vector size\n\n";
        exit(1);
    }
    
    cout << " Computing solution for k= " << k_inv_Mpc[0] << " Mpc^-1 ";
    if(nk != 1) cout << " to " << k_inv_Mpc[1] << " Mpc^-1 with nk= " << nk;
    cout << endl;
    
    Anisotropies_ptr=this;
    
    //==============================================================================================
    // array dimensions
    //==============================================================================================
    // total number of equations
    int neq= 5; //Before one could not comment out one of the species without breaking the subsequent one. [ARAVE] REMOVE COMMENT AFTER PULL
    
    // Neutrino equations
    index_Nu= neq;
    n_Nu= (int)max(n_N, 4);
    neq += n_Nu;
    
    // Photons equations
    index_gamma= neq;        
    n_gamma= (int)max(n_g, 4);
    neq += n_gamma;
    
    // Polarization recombination equations
    //if(include_Pol) n_gamma_P=n_gamma; //[ARAVE] to be removed?
    //else n_gamma_P=10;
    index_gamma_P= neq;
    n_gamma_P= n_gamma;
    neq += n_gamma_P;

    // Recombination (homogeneous + perturbations) equations
//     index_rec= neq;
//     n_rec= 6; // XeHe, XeH, Te + same but perturbed
//     neq += n_rec;
//     
//     // mu-distortions equations
//     index_mu= neq;
//     n_mu= 4; //[ARAVE] random stuff here
//     neq += n_mu;
//     
//     // y-distortions equations
//     index_y= neq;
//     n_y= 4; //[ARAVE] random stuff here
//     neq += n_y;
    
    //[ARAVE] why are the following lines missing in the single k implementation?    
    index_v_b=index_Nu-1;
    index_rho_gamma=index_gamma;
    index_pol=index_gamma_P;
    n_gamma_glob=n_gamma;
    
    string end= is_fast? define_name(".fast.dat") : define_name(".dat");
    
    //==============================================================================================
    // setup array in k
    //==============================================================================================
    kvals.clear();
    
    int pmax, neval;
    double res;
    double lgkmin, lgkmax;
    
    if(nk == 1) kvals.push_back(k_inv_Mpc[0]/const_Mpc);// if run for single wavelenght there is no need to set the array of k's.
    else
    {
        pmax=(int)(log(1.0*nk)/log(2.0)+1);
        lgkmin=log(k_inv_Mpc[0]/const_Mpc);
        lgkmax=log(k_inv_Mpc[1]/const_Mpc);
        
        cout << " will need refinement level ~ " << pmax << endl;
        
        // define vector of momenta choosing the optimal ones for Chebyshev integration
        Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, func_kval, &neval, &res);
        
        nk=(int)kvals.size();
        
        // sort vector //[ARAVE] it still is kinda part of the setting up... no need for big titles...
        gsl_sort (&kvals[0], 1, nk);
        
//         //==============================================================================================
//         // sort vector
//         //==============================================================================================
//         gsl_sort (&kvals[0], 1, nk);
    }
            
    //==============================================================================================
    // allocate memory
    //==============================================================================================
    set_verbosity(0);
    ODE_solver_Solution *Sz=new ODE_solver_Solution[nk];
    ODE_solver_accuracies *tols=new ODE_solver_accuracies[nk]; 
    ODE_Solver_data *ODE_Solver_info=new ODE_Solver_data[nk];
    Anisotropy_z_data_ODE_Solver *D=new Anisotropy_z_data_ODE_Solver[nk];
    
    for(int l=0; l<nk; l++)
    {
        //Initialize solutions and derivatives
        Sz[l].y .resize(neq, 1.0e-40); //[ARAVE] This is initialized to 1.0e-50 in single wavelenght.  check if it is irrelevant or not
        Sz[l].dy.resize(neq, 0.0);
        
        //Initialize standard tollerance
        tols[l].rel.resize(neq, 1.0e-4);//[TODO] should we remove the hardcoded precision parameters?
        tols[l].abs.resize(neq, 1.0e-30);
        
        //Increased precision is needed for the recombination part. Hardcoded here
        for(int k=0; k<n_rec; k++) tols[l].rel[index_rec+k]=1.0e-6;
        
        D[l].Az.zv=-1.0;
        D[l].kv=kvals[l];
        ODE_Solver_info[l].p=&D[l];
    }
    
    Sz_glob=Sz;
    nk_glob=nk;
    
    //==============================================================================================
    // output files
    //==============================================================================================
    
    string fname;
    //[ARAVE] this is a temporary workaround because I want the new function to produce exactly the same output for comparison
    // It will need to be cleaned a bit when we'll decide exactly what info we want to print
    
    //single mode
    ofstream ofile;
    
    //multiple modes
    ofstream ofilez;
    ofstream ofileen;
    
    //fast
    ofstream ofilezsource;
    ofstream ofilenS;
    
    if(nk == 1){
        fname=path+end;
        ofile.open(fname.c_str());
        if(!ofile){
//         [TODO] print_error should be a global function
            cerr << " PLACEHOLDER ERROR MESSAGE: In solve_anisotropy_rework: unable to open output file \"" << fname << "\"\n\n";
            exit(1);
        }
        ofile.precision(16);
    }
    else if(is_fast){
        fname=path+".sources.z"+end;
        ofilezsource.open(fname.c_str());
        if(!ofilezsource){
//         [TODO] print_error should be a global function
            cerr << " PLACEHOLDER ERROR MESSAGE: In solve_anisotropy_rework: unable to open output file \"" << fname << "\"\n\n";
            exit(1);
        }
        ofilezsource.precision(16);
        
        fname=path+".heating.var_nS"+end;
        ofilenS.open(fname.c_str());
        if(!ofilenS){
//         [TODO] print_error should be a global function
            cerr << " PLACEHOLDER ERROR MESSAGE: In solve_anisotropy_rework: unable to open output file \"" << fname << "\"\n\n";
            exit(1);
        }
        ofilenS.precision(16);
    }
    else{
        fname=path+".heat.z"+end;
        ofilez.open(fname.c_str());
        if(!ofilez){
//         [TODO] print_error should be a global function
            cerr << " PLACEHOLDER ERROR MESSAGE: In solve_anisotropy_rework: unable to open output file \"" << fname << "\"\n\n";
            exit(1);
        }
        ofilez.precision(16);
    
        fname=path+".ensemble.z"+end;
        ofileen.open(fname.c_str());
        if(!ofileen){
//         [TODO] print_error should be a global function
            cerr << " PLACEHOLDER ERROR MESSAGE: In solve_anisotropy_rework: unable to open output file \"" << fname << "\"\n\n";
            exit(1);
        }
        ofileen.precision(16);
    }

//     ofstream ofilezg[6];
    const int num_output_k= 6; //[ARAVE] this *has* to go in the .ini file

    vector<ofstream> ofilezg (num_output_k);
    prepare_output_files(ofilezg, path+".gamma.z", end, nk);
    
    vector<ofstream> ofileznu (num_output_k);
    prepare_output_files(ofileznu, path+".Nu.z", end, nk);
    
    vector<ofstream> ofilezrec (num_output_k);
    prepare_output_files(ofilezrec, path+".recombination.z", end, nk);
    
    //==============================================================================================
    // nS vector for mode fast
    //==============================================================================================
    double nSmin=-2.0, nSmax=5.0, Dn=0.05;
    vector<double> nvec;
    
    if(is_fast){
        for(double nval=nSmin; nval<=nSmax; nval+=Dn) nvec.push_back(nval); 
        
        ofilenS << "# heating rates for nS= " << nSmin << " to " << nSmax << " in steps " << Dn << endl; 
        ofilenS << "# " << nvec.size()+2 << endl;
        ofilenS << "# ";
        for(int c=0; c<(int)nvec.size(); c++) ofilenS << nvec[c] << " ";
        ofilenS << endl;
    }
    
    //==============================================================================================
    // redshift loop
    //==============================================================================================
    
    double dz_z=5.0e-3, dzmax_fac=5.0e-1;//[TODO] put these in precision ifile!
    double zin=zs, zout, dz, k_horizon, kD;
    int lmin=nk-1, lmax=nk-1, lzero=nk-1;
    int outcount=0, outstep=5;
    int outcount_k=0, outstep_k=1000;
    do
    {
        //================================================================================
        // set step-size
        //================================================================================
        dz=-dz_z*zin;
        zout=max(ze, zin+dz);
        
        //================================================================================
        // switch between evolving and not evolving
        //================================================================================
        k_horizon=1.0/cosm->r_s(zout);
        kD=kD_loc(zout);
 
        //================================================================================
        // initial condition & memory when mode will be evolved
        //================================================================================
        double eta=eta_loc(zin);
        
        for(int l=lmin; l>=0 && (kvals[l]>0.0001*k_horizon || zout<=1.0e+4); l--)
        {
            Sz[l].z=zin;
            define_initial_conditions(zin, kvals[l]*eta, &Sz[l].y[0], neq);

            ODE_Solver_info[l].reset_Solver_Info();
            ODE_Solver_set_up_solution_and_memory_Anisotropies(Sz[l], tols[l],
                                                               ODE_Solver_info[l], 
                                                               glob_ODEdef_anisotropies, 
                                                               num_jac);
            lmin--;
        }
        
        //[ARAVE] why is this commented out in fast mode?
        if(!is_fast){
            for(int l=lmax; l>=0 && kvals[l]>4.0*kD && zout>1.0e+4; l--) lmax--;
        }
        //[ARAVE] to improve readability maybe replace with
        // while(lmax >=0 && kvals[lmax]>4.0*kD && zout>1.0e+4) lmax--;
        // also, zout is not a function of lmax, are we sure the condition is needed?
       
        eta=eta_loc(zout);
        
        if(!(outcount%outstep)) 
            cout << " redshift= " << zin 
                 << " sound horizon scale= " << k_horizon*const_Mpc
                 << " Mpc^-1 and damping scale kD= " << kD*const_Mpc << " Mpc^-1 " 
                 << " ( kmin= " << kvals[(int)max(lmin,0)]*const_Mpc << " lmin = " << lmin+1 
                 << " | kmax= " << kvals[(int)max(lmax,0)]*const_Mpc << " lmax = " << lmax+1 
                 << " ) " << endl;

        //================================================================================
        // do time-step
        //================================================================================
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
        for(int l=lmin+1; l<=lmax; l++)
            ODE_Solver_Solve_history_Anisotropies(zin, zout, 
                                                  1.0e-6*fabs(zout-zin), 
                                                  dzmax_fac*fabs(zout-zin), 
                                                  Sz[l], ODE_Solver_info[l], n_Nu);

        if(nk == 1)
        {
            cout << zout << " " << Sz[0].y[0]
                 << " rec: " << Sz[0].y[index_rec+0] << " "
                         << Sz[0].y[index_rec+1] << " "
                         << Sz[0].y[index_rec+2] << endl;
        }

        if(nk == 1)
        {
            //================================================================================
            // output phi, dark matter & baryon
            //================================================================================
            ofile << 1.0/(1.0+zout) << " " << zout;
            for(int i=0; i<5; i++) ofile << " " << Sz[0].y[i];
            
            //================================================================================
            // approximation for potential
            //================================================================================
            ofile << " " << Phi_f(zout, kvals[0]);
            
            //================================================================================
            // approximation for monopole and dipole
            //================================================================================
            ofile << " " << Theta0_f(zout, kvals[0]) 
                << " " << Theta1_f(zout, kvals[0]) 
                << " " << Theta2_f(zout, kvals[0]);
        }
            
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
        for(int l=0; l<=lmin; l++)
        {
            Sz[l].z=zout;
            define_initial_conditions(zout, kvals[l]*eta, &Sz[l].y[0], neq); 
        }
               
        if(is_fast)
        {
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
            //[ARAVE] what is this thing doing?
            for(int l=lmax+1; l<lzero; l++)
            {
                Sz[l].z=zout;
                for(int s=0; s<neq; s++) Sz[l].y[s]=Sz[l].dy[s]=1.0e-300;
            }
            
            lzero=lmax+1;
        }
        
        //================================================================================
        // Set Output
        //================================================================================
        //[ARAVE] write a nice function that take care of all the output
        
        //================================================================================
        // photon solution as function of k
        //================================================================================
        
        if(!(outcount%outstep_k) && nk != 1)
        {
            //============================================================================
            // phi, delta_dm, v_dm, delta_b, v_b
            //============================================================================
            fname=path+".phi_etc.k."+int_to_string(outcount_k, 3)+end;
            ofstream ofile(fname.c_str());
            ofile.precision(16);

            ofile << "# solutions for phi, delta_dm, v_dm, delta_b, v_b at z= " 
                  << scientific << zout 
                  << "\n#" << endl; 
            
            for(int l=0; l<nk; l++) 
            {
                ofile << kvals[l]*const_Mpc;
                for(int m=0; m<=4; m++) ofile << " " << Sz[l].y[m];
                ofile << endl;
            }
            
            ofile.close();
            
            //============================================================================
            // Nu
            //============================================================================
            fname=path+".Nu.k."+int_to_string(outcount_k, 3)+end;
            ofile.open(fname.c_str());
            ofile.precision(16);
            
            ofile << "# solutions for the Nu_l at z= " 
            << scientific << zout 
            << "\n# first ~10 mode functions for Nu are shown.\n#" << endl; 
            
            for(int l=0; l<nk; l++) 
            {
                ofile << kvals[l]*const_Mpc;
                for(int m=0; m<=10; m++) ofile << " " << Sz[l].y[index_Nu+m];
                ofile << endl;
            }
            
            ofile.close();

            //============================================================================
            // gamma
            //============================================================================
            fname=path+".gamma.k."+int_to_string(outcount_k, 3)+end;
            ofile.open(fname.c_str());
            ofile.precision(16);
            
            ofile << "# solutions for the theta_l of the photon field at z= " 
                  << scientific << zout 
                  << "\n# first ~10 mode functions for gamma are shown.\n#" << endl; 

            for(int l=0; l<nk; l++) 
            {
                ofile << kvals[l]*const_Mpc;
                for(int m=0; m<=10; m++) ofile << " " << Sz[l].y[index_gamma+m];
                ofile << endl;
            }
            
            ofile.close();

            //============================================================================
            // Pol
            //============================================================================
            fname=path+".Pol.k."+int_to_string(outcount_k, 3)+end;
            ofile.open(fname.c_str());
            ofile.precision(16);
            
            ofile << "# solutions for the Pol_l of the photon field at z= " 
            << scientific << zout 
            << "\n# first ~10 mode functions for Pol are shown.\n#" << endl; 
            
            for(int l=0; l<nk; l++) 
            {
                ofile << kvals[l]*const_Mpc;
                for(int m=0; m<=10; m++) ofile << " " << Sz[l].y[index_gamma_P+m];
                ofile << endl;
            }
            
            ofile.close();
            outcount_k++;
        }            

        //================================================================================
        // solutions as function of z for selected k-modes
        //================================================================================
        if(nk == 1)
        {                
            //================================================================================
            // [ARAVE] what is this? We already printed it before...
            //================================================================================
            for(int i=0; i<5; i++) ofile << " " << Sz[0].y[i];        

            ofile << " " << D[0].Az.Psi_m_Phi;
        
            ofile << endl;
            
            //================================================================================
            // output neutrinos
            //================================================================================
            ofileznu[0] << 1.0/(1.0+zout) << " " << zout;
            for(int i=0; i<n_Nu; i++) ofileznu[0] << " " << Sz[0].y[index_Nu+i];

            for(int i=0; i<3; i++) ofileznu[0] << " " << "pippo" /*dyn[index_Nu+i]*/;        
                    
            ofileznu[0] << endl;
            
            //================================================================================
            // check scaling [ARAVE] what's all this? do we want to maintain it? note that it's set to 1 in the end regardless of the pert_mode
            //================================================================================
            double scale=1.0;
            
            if(pert_mode==0) scale=1.0/(1.0+4.0/15.0*cosm->R_Nu(zout));
            
            else if(pert_mode==1) 
            {
                double k_eq=cosm->k_eq();
                double fac=cosm->Get_O_b()/cosm->Get_O_m();

                scale=-fac*sqrt(6.0)/4.0*(k_eq/kvals[0])*(1.0-4.0/15.0*cosm->R_Nu(zout));
                //scale=-fac*sqrt(6.0)/4.0*(k_eq/kv)/(1.0+2.0/5.0*cosm->R_Nu(zout)); 
            }
            
            else if(pert_mode==2 || pert_mode==5)
            {
                double k_eq=cosm->k_eq();
                double fac=cosm->Get_O_DM()/cosm->Get_O_m();
            
                scale=-fac*sqrt(6.0)/4.0*(k_eq/kvals[0])*(1.0-4.0/15.0*cosm->R_Nu(zout));
                //scale=-fac*sqrt(6.0)/4.0*(k_eq/kv)/(1.0+2.0/5.0*cosm->R_Nu(zout)); 
            }     
            
            else if(pert_mode==3) 
                scale=-2.0/5.0*cosm->R_Nu(zout)/(1.0-cosm->R_Nu(zout))/(1.0+3.0/5.0*cosm->R_Nu(zout));
    //            scale=-2.0/5.0*cosm->R_Nu(zout)/(1.0-cosm->R_Nu(zout))/(1.0+8.0/15.0*cosm->R_Nu(zout));

            else if(pert_mode==4) 
                scale=-cosm->R_Nu(zout)/(1.0-cosm->R_Nu(zout))*sqrt(3.0)*3.0/5.0/(1.0+6.0/5.0*cosm->R_Nu(zout));
            
            scale*=1.0e-20+exp(-pow(kvals[0]/kD_spl(zout), 2));

            //================================================================================
            // no scaling
            //================================================================================
            scale=1.0;
            
            //================================================================================
            // output photons
            //================================================================================
            ofilezg[0] << 1.0/(1.0+zout) << " " << zout;
            for(int i=0; i<n_gamma; i++) ofilezg[0] << " " << Sz[0].y[index_gamma+i]/scale*pow(-1.0, i)*sqrt(2.0*i+1.0);

            for(int i=0; i<2; i++) ofilezg[0] << " " << "pippo" /*dyn[index_gamma+i]*/;        

            ofilezg[0] << " " << Sz[0].y[index_gamma]/(1.0e-20+exp(-pow(kvals[0]/kD_spl(zout), 2))) << " "
                << cos(cosm->r_s(zout)*kvals[0]) << " " << sin(cosm->r_s(zout)*kvals[0]) << endl;
            
            //================================================================================
            // output recombination
            //================================================================================
            if(zout>=3500.0)
            {
                double fHe=cosm->fHe();
                Sz[0].y[index_rec+0]=SahaBoltz_Xe_HeI(D[0].Az.TCMB, fHe, 1.0+fHe, D[0].Az.NH);
                Sz[0].y[index_rec+1]=SahaBoltz_Xe_HI (D[0].Az.TCMB, fHe, 1.0+fHe, D[0].Az.NH);
                Sz[0].y[index_rec+3+0]=SahaBoltz_Xe_HeI(D[0].Az.TCMB, fHe, 1.0+fHe, D[0].Az.NH);
                Sz[0].y[index_rec+3+1]=SahaBoltz_Xe_HI (D[0].Az.TCMB, fHe, 1.0+fHe, D[0].Az.NH);
            }
            
            ofilezrec[0] << 1.0/(1.0+zout) << " " << zout;
            for(int i=0; i<n_rec; i++) ofilezrec[0] << " " << Sz[0].y[index_rec+i];
            double Xe_ref=Sz[0].y[index_rec+0] + Sz[0].y[index_rec+1];
            double Te_ref=Sz[0].y[index_rec+2];
            double Xe_pert=Sz[0].y[index_rec+3+0] + Sz[0].y[index_rec+3+1];
            double Te_pert=Sz[0].y[index_rec+3+2];

            ofilezrec[0] << " " << Xe_ref << " " << Te_ref/D[0].Az.TCMB
                << " " << Xe_pert-Xe_ref << " " << Xe_pert/Xe_ref-1.0
                << " " << (Te_pert-Te_ref)/D[0].Az.TCMB << " " << Te_pert/Te_ref-1.0
                << " " << -Sz[0].y[index_gamma]/Amplitude << " " << -Sz[0].y[3]/Amplitude
                << " " << -(Xe_pert/Xe_ref-1.0)/Amplitude << " " << -(Te_pert/Te_ref-1.0)/Amplitude;
            ofilezrec[0] << endl;
            
            //================================================================================
            
        }
        else if(!(outcount%outstep) && !is_fast)
        {
            output_photon_solution(ofilezg[0], index_gamma, n_gamma, Sz[(nk-1)/5]);
            output_photon_solution(ofilezg[1], index_gamma, n_gamma, Sz[(nk-1)/4]);
            output_photon_solution(ofilezg[2], index_gamma, n_gamma, Sz[(nk-1)/3]);
            output_photon_solution(ofilezg[3], index_gamma, n_gamma, Sz[(nk-1)/2]);
            output_photon_solution(ofilezg[4], index_gamma, n_gamma, Sz[(nk-1)*3/4]);
            output_photon_solution(ofilezg[5], index_gamma, n_gamma, Sz[nk-1]);
        }
        
        //================================================================================
        // compute power
        //================================================================================
        if(!(outcount%outstep) && nk != 1)
        {
            if(is_fast)
            {
                //============================================================================
                // total heating rate
                //============================================================================
                double dtau_fac=fabs(cosm->dtau_C_dz(zout));
                
                ofilezsource << 1.0/(1.0+zout);
                cout << endl;
                
                double Sac=0;
                Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                        interpolate_power_Sac, &neval, &Sac);

                //============================================================================
                // high redshift contribution
                //============================================================================
    //            if(pert_mode==0) // only for adiabatic modes the analytic solution works ok...
    //                Sac+=compute_heating_rate_higher_order(zout, k_inv_Mpc_max)/dtau_fac;

                //============================================================================
                // polarization term
                //============================================================================
                double TPol=0;
                Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                        interpolate_power_polarization, &neval, &TPol);

                Sac+=-0.5*TPol;
                Sac*=(1.0+zout);
                
                //============================================================================
                // output of source terms
                //============================================================================
                ofilezsource << " " << Sac*dtau_fac;
                cout << " total heating all(!): " << Sac*dtau_fac << endl;
                cout << endl;
                
                // just set S = 0 at low redshifts... 
                Sac*=exp(-pow(5.0e+3/zout, 2));
                
                double csR=cosm->c_s(zout)*cosm->R_bg(zout);
                //
                double yg1=(10.0/9.0+27.0/8.0*csR*csR)/(1.0+27.0/8.0*csR*csR)*dtau_fac*Sac;
                double betaThetag1=27.0/8.0*csR/(1.0+27.0/8.0*csR*csR)*dtau_fac*Sac;
                //
                double SH=(10.0/9.0-54.0/8.0*csR+27.0/8.0*csR*csR)/(1.0+27.0/8.0*csR*csR)*dtau_fac*Sac;
                double SE=(1.0/9.0-27.0/20.0*csR+54.0/25.0*csR*csR)/(1.0+27.0/8.0*csR*csR)*dtau_fac*Sac;
                //
                double Sea =0.3*SE +2.70*yg1 +0.12 *betaThetag1;
                double SYSZ=0.3*SE +2.70*SH  +12.16*betaThetag1;
                
                ofilezsource << " " << SH << " " << SE;
                cout << " SH: " << SH << " SE: " << SE << endl;
                
                ofilezsource << " " << Sea << " " << SYSZ;
                cout << " Sea: " << Sea << " SYSZ: " << SYSZ << endl;
                
                ofilezsource << " " << yg1;
                cout << " yg1: " << yg1 << endl;
                
                //============================================================================
                //============================================================================
                cout << endl;
                ofilezsource << endl;
                
                //============================================================================
                // output heating rate, Sav, for several values of nS
                //============================================================================
                ofilenS << 1.0/(1.0+zout) << " " << zout << " ";

                double save_ns=this->Get_nS();
                double save_nrun=this->Get_nrun();
                this->Set_nrun(0.0);
    
                for(double nval=nSmin; nval<=nSmax; nval+=Dn)
                {
                    this->Set_nS(nval);

                    //========================================================================
                    // temperature term
                    //========================================================================
                    double Sac=0;
                    Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                            interpolate_power_Sac, &neval, &Sac);
                    
                    //========================================================================
                    // polarization term
                    //========================================================================
                    double TPol=0;
                    Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                            interpolate_power_polarization, &neval, &TPol);
                    
                    Sac+=-0.5*TPol;
                    Sac*=(1.0+zout);

                    ofilenS << " " << 4.0*Sac*dtau_fac;
                }
                
                this->Set_nS(save_ns);
                this->Set_nrun(save_nrun);
            
                ofilenS << endl;
    
                //============================================================================
                //============================================================================
            }
            else
            {
                ofileen << 1.0/(1.0+zout) << " " << zout;
                cout << endl;

                //============================================================================
                // monopole -- octupole
                //============================================================================
                double T0=0;
                Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                        interpolate_power_Theta2_0, &neval, &T0);
                
                ofileen << " " << T0;
                cout << " Theta0^2 = " << T0 << endl;
                
                double T1=0;
                Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                        interpolate_power_Theta2_1, &neval, &T1);
                
                ofileen << " " << T1;
                cout << " Theta1^2 = " << T1 << endl;
                
                double T2=0;
                Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                        interpolate_power_Theta2_2, &neval, &T2);
                
                ofileen << " " << T2;
                cout << " Theta2^2 = " << T2 << endl;
                
                double T3=0;
                Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                        interpolate_power_Theta2_3, &neval, &T3);
                
                ofileen << " " << T3;
                cout << " Theta3^2 = " << T3 << endl;
                
                //============================================================================
                // total Theta^2 sum
                //============================================================================
                double Thigh=0;
                Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                        interpolate_power_Theta2_high, &neval, &Thigh);
                
                ofileen << " " << Thigh;
                cout << " Theta^2_up = " << Thigh << endl;
                            
                double TPol=0;
                Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                        interpolate_power_polarization, &neval, &TPol);
                
                ofileen << " " << TPol;
                cout << " T2Pol = " << TPol << endl;

                cout << endl;
                
                //============================================================================
                // velocity terms
                //============================================================================
                res=0;
                Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                        interpolate_power_betac2, &neval, &res);
                
                ofileen << " " << res;
                cout << " betac^2 " << res << endl;
                
                res=0;
                Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                        interpolate_power_betacTheta_1, &neval, &res);
                
                ofileen << " " << res;
                cout << " betac*Theta1 " << res << endl;
                
                res=0;
                Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                        interpolate_power_betac3Theta_1, &neval, &res);
                
                ofileen << " " << res;
                cout << " (betac- 3 Theta1)^2 " << res << endl;
                double Theta2_g_1=res/3.0;
                
                res=0;
                Integrate_using_Chebyshev(lgkmin, lgkmax, -pmax, 1.0, 1.0, 
                                        interpolate_power_betacTheta_g_1, &neval, &res);
                
                ofileen << " " << res;
                cout << " betac*Theta1^g_1 " << res << endl;
    //            double betac_Theta_g_1=res;
                
                //============================================================================
                // total heating rate
                //============================================================================
                double heat_appr=heat_approx(zout, nS, *cosm);
                double dtau_fac=fabs(cosm->dtau_C_dz(zout));
                            
                ofilez << 1.0/(1.0+zout) << " " << zout;
                cout << endl;

                ofilez << " " << Theta2_g_1+9.0/2.0*T2-0.5*TPol;
                cout << " total heating: " << Theta2_g_1+9.0/2.0*T2-0.5*TPol << endl;

                ofilez << " " << Theta2_g_1+9.0/2.0*T2-0.5*TPol+Thigh;
                cout << " total heating all(!): " << Theta2_g_1+9.0/2.0*T2-0.5*TPol+Thigh << endl;
                cout << " total heating approx: " << heat_appr << endl;

                
                ofilez << " " << (Theta2_g_1+9.0/2.0*T2-0.5*TPol)*dtau_fac;
                cout << " total heating (dz): " << (Theta2_g_1+9.0/2.0*T2-0.5*TPol)*dtau_fac << endl;
                
                ofilez << " " << (Theta2_g_1+9.0/2.0*T2-0.5*TPol+Thigh)*dtau_fac;
                cout << " total heating all(!): " << (Theta2_g_1+9.0/2.0*T2-0.5*TPol+Thigh)*dtau_fac << endl;
                cout << " total heating approx (dz): " << heat_appr*dtau_fac << endl;
                cout << endl;
                
                //============================================================================
                // source terms
                //============================================================================
                double Tz_fac=2.0*cosm->ThetaCMB(zout);
                double kcut=0.001/const_Mpc;
                double E_appr=source_E_approx(zout, nS, kcut, *cosm);
                double H_appr=source_H_approx(zout, nS, kcut, *cosm);
                
                ofilez << " " << Tz_fac*(-6.0/5.0*Theta2_g_1+T2/2.0-0.3*T3);
                cout << " total source E: " << Tz_fac*(-6.0/5.0*Theta2_g_1+T2/2.0-0.3*T3) << endl;
                cout << " total source E approx: " << E_appr << endl;
                cout << " total source E approx (dz): " << E_appr*dtau_fac << endl;
                cout << endl;
                
                ofilez << " " << Tz_fac*(3.0*Theta2_g_1+5.0*T2);
                cout << " total source H: " << Tz_fac*(3.0*Theta2_g_1+5.0*T2) << endl;

                ofilez << " " << Tz_fac*(3.0*Theta2_g_1+5.0*T2+Thigh);
                cout << " total source H all (!): " << Tz_fac*(3.0*Theta2_g_1+5.0*T2+Thigh) << endl;
                cout << " total source H approx: " << H_appr << endl;
                cout << endl;
                            
                ofilez << " " << Tz_fac*(3.0*Theta2_g_1+5.0*T2)*dtau_fac;
                cout << " total source H (dz): " << Tz_fac*(3.0*Theta2_g_1+5.0*T2)*dtau_fac << endl;
                
                ofilez << " " << Tz_fac*(3.0*Theta2_g_1+5.0*T2+Thigh)*dtau_fac;
                cout << " total source H all (dz): " << Tz_fac*(3.0*Theta2_g_1+5.0*T2+Thigh)*dtau_fac << endl;
                cout << " total source H approx (dz): " << H_appr*dtau_fac << endl;
                
                //============================================================================
                // averaged spectrum
                //============================================================================
                ofilez << " " << T0+3.0*T1+5.0*T2;
                cout << " averaged spectrum: " << T0+3.0*T1+5.0*T2 << endl;
                
                ofilez << " " << T0+3.0*T1+5.0*T2+Thigh;
                cout << " averaged spectrum all (!): " << T0+3.0*T1+5.0*T2+Thigh << endl;
                
                ofilez << " " << 5.0*T2+Thigh;
                cout << " averaged spectrum no mono/dipole (!): " << 5.0*T2+Thigh << endl;
                cout << " averaged spectrum approx: " << H_appr/Tz_fac << endl;
                
                //============================================================================
                //============================================================================
                cout << endl;
                ofileen << endl;
                ofilez << endl;
            }
        }

        //================================================================================
        //================================================================================
        
        zin=zout;
        outcount++;
    }
    while(zout>ze);
    
    //==============================================================================================
    // close all output files
    //==============================================================================================

    if(nk == 1) ofile.close();
    else if(is_fast){
        ofilezsource.close();
        ofilenS.close();
    }
    else{
        ofilez.close();
        ofileen.close();
    }
    for(int i=0; i<num_output_k; i++) ofilezg[i].close();//[TODO] implement a function that closes everything in one go
    for(int i=0; i<num_output_k; i++) ofileznu[i].close();// that way if we put more output files in the future we don't have to bother closing them one by one
    for(int i=0; i<num_output_k; i++) ofilezrec[i].close();
    
    for(int l=0; l<nk; l++) clear_memory(Sz[l], tols[l]);
    for(int l=lmin+1; l<nk; l++) clear_SolverData(ODE_Solver_info[l]);
    
    //==============================================================================================
    // free structures
    //==============================================================================================

    delete [] Sz;
    delete [] tols;
    delete [] ODE_Solver_info;
    delete [] D;
    
    cout << "\n Done. " << endl << endl; 
    
    return;
}

//==================================================================================================
void Anisotropies::compute_approximations(string path, double zs, double ze)
{
    cout << " Computing approximations " << endl; 

    Anisotropies_ptr=this;

    string end=".Dod.dat";
    
    //==============================================================================================
    // output files
    //==============================================================================================
    string fname=path+".heat_appr.z"+end;
    ofstream ofilez(fname.c_str());
    ofilez.precision(16);
    
/*    solve_anisotropy_fast("./temp/Source", 1.0e+14, 200.0, 
                          1.0e-4, 1.0e+0, 200, 10, 10);            
    double mu, y, Drho_rho;
    compute_mu_y_rho(5.0e+4, 2.4e-9, mu, y, Drho_rho);
    
    cout << mu << " " << y << endl;
    exit(0);
*/
    //==============================================================================================
    // compute nS <--> n_run relation
    //==============================================================================================
/*    compute_mu_y_parts(path, end, 9.1e+4, 0.5, 1.5, 2.4e-9);
    exit(0);
    
    compute_integrated_balanced_rate(path, end, 5.0e+4, 2.0e+6, 0.5, 1.5, 2.4e-9);
//    compute_integrated_balanced_rate(path, end, 5.0e+4, 4.0e+7, 0.5, 1.5, 2.4e-9);
    
    cout << compute_integrated_rate(5.0e+4, 2.0e+6, 0.96, -0.0265, 2.4e-9) << " " 
         << 5.6e-10*log(2.0e+6/5.0e+4)<< endl;
    wait_f_r();
*/    

    //==============================================================================================
    // simple integral approximations
    //==============================================================================================
    double dz_z=1.0e-4;
    double zin=zs, zout, dz, k_horizon, kD, eta, rs, R;
    int outcount=0, outstep=40;
    do
    {
        //================================================================================
        // set step-size
        //================================================================================
        dz=-dz_z*zin;
        zout=max(ze, zin+dz);
        
        //================================================================================
        // switch between evolving and not evolving
        //================================================================================
        //================================================================================
        // compute power
        //================================================================================
        if(!(outcount%outstep))
        {
            k_horizon=1.0/cosm->r_s(zout);
            kD=cosm->k_D(zout);
            eta=cosm->eta(zout); 
            rs=cosm->r_s(zout);
            R=cosm->R_bg(zout);
            
            //============================================================================
            // total heating rate
            //============================================================================
            double heat_appr=heat_approx(zout, nS, *cosm);
            double heat_appr_higher=compute_heating_rate_higher_order(zout);
            double dtau_fac=fabs(cosm->dtau_C_dz(zout));
            
            double heat_appr_part=compute_partial_heating_rate(zout, log(1.0e+5/const_Mpc), 
                                                               log(1.0e+6/const_Mpc));
            
            heat_appr_part+=compute_partial_heating_rate(zout, log(1.0e+4/const_Mpc), 
                                                               log(1.0e+5/const_Mpc));
            
            heat_appr_part+=compute_partial_heating_rate(zout, log(1.0e+1/const_Mpc), 
                                                               log(1.0e+4/const_Mpc));
                        
            //============================================================================
            ofilez << 1.0/(1.0+zout) << " " << zout;
            ofilez << " " << k_horizon*const_Mpc << " " << kD*const_Mpc << " " << eta/const_Mpc;
            ofilez << " " << cosm->c_s(zout) << " " << cosm->c_sb(zout);
            ofilez << " " << rs /const_Mpc << " " << R;
            cout << " z= " << zout << endl;
            
            ofilez << " " << heat_appr;
            cout << " total heating approx: " << heat_appr << endl;

            ofilez << " " << heat_appr*dtau_fac;
            cout << " total heating approx (dz): " << heat_appr*dtau_fac << endl;
            
            ofilez << " " << heat_appr_part;
            cout << " partial rate above some k1: " << heat_appr_part << endl;
            
            //============================================================================
            ofilez << " " << heat_appr_higher;
            cout << " total heating II approx (dz): " << heat_appr_higher << endl;
            
            ofilez << " " << dtau_fac;
            cout << endl;
            
            //============================================================================
            // source terms
            //============================================================================
            double Tz_fac=2.0*cosm->ThetaCMB(zout);
            double kcut=0.001/const_Mpc;
            double E_appr=source_E_approx(zout, nS, kcut, *cosm);
            double H_appr=source_H_approx(zout, nS, kcut, *cosm);
            
            ofilez << " " << E_appr;
            cout << " total source E approx: " << E_appr << endl;
            
            ofilez << " " << E_appr*dtau_fac;
            cout << " total source E approx (dz): " << E_appr*dtau_fac << endl;
            
            ofilez << " " << H_appr;
            cout << " total source H approx: " << H_appr << endl;
            
            ofilez << " " << H_appr*dtau_fac;
            cout << " total source H approx (dz): " << H_appr*dtau_fac << endl;
            
            ofilez << " " << H_appr/Tz_fac;
            cout << " averaged spectrum approx: " << H_appr/Tz_fac << endl;
            
            //============================================================================
            //============================================================================
            cout << endl;
            ofilez << endl;
        }
        
        //================================================================================
        //================================================================================
        
        zin=zout;
        outcount++;
    }
    while(zout>ze);
    
    ofilez.close();
    
    cout << "\n Done. " << endl << endl; 
    
    return;
}

//==================================================================================================
void Anisotropies::prepare_output_files(vector<ofstream> &ofile, string sspecie, string end, int numk)
{
    string fname;
    if(numk == 1)
    {
        fname= sspecie+end;
        ofile[0].open(fname.c_str());
        ofile[0].precision(16);
        if(!ofile[0]){
//         [TODO] print_error should be a global function
            cerr << " PLACEHOLDER ERROR MESSAGE: In solve_anisotropy_rework: unable to open output file \"" << fname << "\"\n\n";
            exit(1);
        }
    }
    else{
        for(int i=0; i<ofile.size(); i++)
        {
            fname= sspecie+".selected_k."+int_to_string(i, 2)+end;
            ofile[i].open(fname.c_str());
            ofile[i].precision(16);            
            if(!ofile[i]){
        //         [TODO] print_error should be a global function
                cerr << " PLACEHOLDER ERROR MESSAGE: In solve_anisotropy_rework: unable to open output file \"" << fname << "\"\n\n";
                exit(1);
            }
        }
    }
}



//==================================================================================================
// approximate description of mu/y distortion
//==================================================================================================
int source_mem_index;

void load_source_func(string sources)
{
    vector<int> def_spline_mem_indices;

    load_data_from_file_loglin(sources, 7, def_spline_mem_indices);
    
    source_mem_index=def_spline_mem_indices[0];
    
    return;
}

double source_Sac_spline(double z)
{ return calc_spline_JC(log(1.0/(1.0+z)), source_mem_index)/(1.0+z); }

//==================================================================================================
// (rho_g)^-1 dQ/dz 
//==================================================================================================
double dcompute_integrated_rate_dz_spline(double logz)
{
    double z=exp(logz);    
    return z*source_Sac_spline(z)*exp(-pow(z/1.98e+6, 2.5));
}

double compute_integrated_rate_num(double ze, double zs, double Ax)
{
    double f=4.0*Ax;
    return f*Integrate_using_Patterson_adaptive(log(ze), log(zs), 1.0e-4, 1.0e-20, 
                                                dcompute_integrated_rate_dz_spline);
}

//==================================================================================================
double dcompute_integrated_rate_dz_spline_full(double logz)
{
    double z=exp(logz);    
    return z*source_Sac_spline(z);
}

double compute_integrated_rate_num_full(double ze, double zs, double Ax)
{
    double f=4.0*Ax;
    return f*Integrate_using_Patterson_adaptive(log(ze), log(zs), 1.0e-4, 1.0e-20, 
                                                dcompute_integrated_rate_dz_spline_full);
}

//==================================================================================================
void Anisotropies :: compute_mu_y_rho(double zmuy, double Ax, 
                                      double &mu, double &y, double &Drho_rho)
{
    string path=THERMALIZEPATH;
    load_source_func(path+"./temp/Source.sources.z.Dod.fast.dat");
    
    mu=1.4*compute_integrated_rate_num(zmuy, 4.0e+7, Ax);
    y=0.25*compute_integrated_rate_num(200.0, zmuy, Ax);
    Drho_rho=compute_integrated_rate_num_full(200.0, 4.0e+7, Ax);
                
    return;
}

//==================================================================================================
void Anisotropies :: compute_mu_y_estimates(double zmuy, double nS_l, double nS_u, double Ax)
{
    string path_f=THERMALIZEPATH, ending;
    double rmu, ry, rrho;
    
    string name=path_f+"/outputs/mu_estimates.full.dat";
    ofstream fmu(name.c_str());
    fmu.precision(16);
    
    name=path_f+"/outputs/y_estimates.full.dat";
    ofstream fy(name.c_str());
    fy.precision(16);
    
    name=path_f+"/outputs/Drho_estimates.full.dat";
    ofstream frho(name.c_str());
    frho.precision(16);
    
    int npts=13;
    vector<double> nSarr(npts);
    
    init_xarr(nS_l, nS_u, &nSarr[0], npts, 0, 1);
    
    for(int k=0; k<npts; k++)
    {
        double nS=nSarr[k];
        double nrun=-0.06;
        
        fmu << nS << " ";
        fy << nS << " "; 
        frho << nS << " "; 
        cout << nS << endl;
        
        do
        {
            Set_nS(nS);
            Set_nrun(nrun);
            
            solve_anisotropy_fast(path_f+"./temp/Source", 1.0e+14, 200.0, 
                                  1.0e-4, 1.0e+0, ending, 200, 10, 10);            
            
            compute_mu_y_rho(zmuy, Ax, rmu, ry, rrho);
            
            fmu << rmu << " ";
            fy  << ry << " ";
            frho  << rrho << " ";
            cout << nrun << endl;
            
            nrun+=0.01;
        }
        while(nrun<0.07);
        
        fmu << 2.7e-9 << endl;
        fy << 7.3e-10 << endl;
        frho << 6.4e-9 << endl;
    }        
    
    fmu.close();
    fy.close();
    frho.close();
    
    return;
}


//==================================================================================================
//==================================================================================================
