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
#include <algorithm>

#include "Anisotropies.h"
#include "Cosmos.h"
#include "evalode_perturbed_Rec.h"
#include "Definitions.h"
#include "physical_consts.h"
#include "routines.h"
#include "Integration_routines.h"
#include "ODE_solver.h"
#include <gsl/gsl_sort_double.h>
#include "Anisotropies_ancillary_functions.h"

using namespace std;
using namespace ODE_solver;

int nk_glob, index_rho_gamma, index_v_b, n_gamma_glob, index_pol;

//==================================================================================================
// to point towards object
//==================================================================================================
Anisotropies *Anisotropies_ptr; // [ARAVE] Global pointer???

ODE_solver_Solution *Sz_glob; // [ARAVE] check if thread safe ...

//==================================================================================================
// set name
//==================================================================================================
void Anisotropies::set_perturbation_mode(int mode)
{
    if(mode<0 || mode>6){ throw_error("Anisotropies::set_perturbation_mode",
                                      "Invalid perturbation mode"); }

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
// Constructors and Destructors
//==================================================================================================
Anisotropies::Anisotropies(){}

Anisotropies::Anisotropies(double k_in, Cosmos cosmos)
{
    kv = k_in;

    mem_index_kD = set_trivial_spline("Anisotropies::kD");
    mem_index_eta = set_trivial_spline("Anisotropies::eta");

    // [TODO] [TKITE] Fix this absolute nonesense
    local_cosm_copy = cosmos;
    cosm = &local_cosm_copy;

    // setup splines for eta and kD
    int n_spline = 10000;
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

    update_spline_coeffies_JC(mem_index_kD, n_spline, &loga[0], &kD[0], "Anisotropies::kD");
    update_spline_coeffies_JC(mem_index_eta, n_spline, &loga[0], &eta[0], "Anisotropies::eta");

    loga.clear();
    eta.clear();
    kD.clear();
}

Anisotropies::~Anisotropies()
{
    free_spline_JC(mem_index_kD);
    free_spline_JC(mem_index_eta);
}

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

double Anisotropies::dphi_f_dz(double z, double k)
{
    double keta3 = k*eta_spl(z)/sqrt(3.0);
    double keta = k*eta_spl(z);

    double C=0.5; // 2*C==xi in WMAP papers
    double R_Nu=cosm->R_Nu(1.0e+16);
    double Psi=20.0*C/(15.0+4.0*R_Nu);
    double Phi0=-(1.0+0.4*R_Nu)*Psi;

    return cosm->deta_dz(z)*3.0*k*Phi0*(9.0*keta*cos(keta3)+sqrt(3.0)*(-9+keta*keta)*sin(keta3))/keta/keta/keta/keta;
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

double Anisotropies::Theta0_f_crossing(double z, double k)
{
     return -2.0*10.0/(15.0+4.0*cosm->R_Nu(1e10))/4.0 - Phi_f(z,k) + Phi_f(1e10,k);
}

double Anisotropies::P_zeta(double k)
{
    //if(k<=1.0/const_Mpc) return 2.0*PI2*1.0e-20*pow(k/k0, nS-1.0+n_run*0.5*log(k/k0))/k/k/k;

    return 2.0*PI2*A_zeta*pow(k/k0, nS-1.0+n_run*0.5*log(k/k0))/k/k/k;
}

void Anisotropies::set_power_spectrum(double nS_in, double nrun_in,
                                      double k0_in, double A_zeta_in)
{
    nS = nS_in;
    n_run = nrun_in;
    k0 = k0_in/const_Mpc;
    A_zeta = A_zeta_in;
    return;
}

double Anisotropies::Snew_approx(double z, double k)
{
    return 4*Theta0_f_crossing(z,k)*dphi_f_dz(z,k);
}

//==================================================================================================
// definition of ODE system
//==================================================================================================
void glob_ODEdef_anisotropies(int *neq, double *z, double *y, double *f, int col, void *p)
{
    Anisotropies *d=(Anisotropies *)p;
    d->ODEdef_anisotropies(neq,  z,  y,  f, col, d->kv, d->Az);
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
        Az.eta=eta_spl(z);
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
// [TODO] [TKITE] Better place for this?
double func_kval(double logkv, void *pars)
{
    Integral_data_k *d=(Integral_data_k *)pars;
    d->kvals.push_back(exp(logkv));

    return 1.0;
}

//==================================================================================================
// New solver that works a single kmode, and just updates a solver info (no output here)
//==================================================================================================
void Anisotropies::solve_anisotropy(vector<double> zoutput,
                                    vector<Aniso_solution_data> &data_out,
                                    int n_g, int n_N,
                                    bool is_fast)
{
    double k_Mpc = kv*const_Mpc;
    cout << " Computing solution for k= " << k_Mpc << " Mpc^-1 " << endl;

    //==============================================================================================
    // array dimensions
    //==============================================================================================
    // [TODO] Could move somewhere better?!
    // Total number of equations
    int neq= 5;

    // Neutrino equations
    index_Nu = neq;
    n_Nu = (int)max(n_N, 4);
    neq += n_Nu;

    // Photons equations
    index_gamma = neq;
    n_gamma = (int)max(n_g, 4);
    neq += n_gamma;

    // Polarization recombination equations
    index_gamma_P= neq;
    n_gamma_P= n_gamma;
    neq += n_gamma_P;

    // Recombination (homogeneous + perturbations) equations
    index_rec = neq;
    n_rec = 0;

    //==============================================================================================
    // allocate memory
    //==============================================================================================
    ODE_solver_Solution Sz;
    ODE_solver_accuracies tols;
    ODE_Solver_data ODE_Solver_info;

    Sz.neq = neq;

    //Initialize solutions and derivatives
    Sz.y .resize(neq, 0.0);
    Sz.dy.resize(neq, 0.0);

    //Initialize standard tolerance
    tols.rel.resize(neq, 1.0e-4); //[TODO] should we remove the hardcoded precision parameters?
    tols.abs.resize(neq, 1.0e-30);

    Az.zv=-1.0;
    ODE_Solver_info.p=this;

    //==============================================================================================
    // redshift loop variables
    //==============================================================================================
    double dzmax_fac=0.2, dzmin_fac=1.0e-5; //[TODO] put these in precision ifile!
    double zin=zoutput[0];
    int maxorder=6;
    // This integer is 0 for superhorizon modes, 1 for active evolution, and 2 for fully damped
    int evolution_stage = 0;

    //==============================================================================================
    // Initialise perturbation
    //==============================================================================================
    Sz.z=zin;
    define_initial_conditions(zin, kv*eta_spl(zin), &(Sz.y[0]), neq);
    update_Anisotropy_z_data(zin, Az);

    data_out.push_back( Aniso_solution_data(Sz, *this) );

    //==============================================================================================
    // Start main loop
    //==============================================================================================
    for (int z_counter=1; z_counter<(int)zoutput.size(); z_counter++){
        double ze = zoutput[z_counter];
        if (verbosity > 0) cout << "Starting loop with ze=" << ze << "." << endl;

        //================================================================================
        // do time-step
        //================================================================================
        if (evolution_stage == 0)
        {
            Sz.z=ze;
            define_initial_conditions(ze, kv*eta_spl(ze), &(Sz.y[0]), neq);
            update_Anisotropy_z_data(ze, Az);

            if (true)//(kv*cosm->r_s(ze) > 0.005)
            {
                evolution_stage++;
                ODE_Solver_info.reset_Solver_Info();
                ODE_Solver_set_up_solution_and_memory(Sz, tols,
                                                      ODE_Solver_info,
                                                      glob_ODEdef_anisotropies,
                                                      num_jac);
                if (verbosity > 0) cout << "Mode entered at z=" << ze << endl;
            }
        }
        else if (evolution_stage == 1)
        {
            ODE_Solver_Solve_history_PDE_ODE_OAE(zin, ze,
                                                 dzmin_fac*fabs(ze-zin),
                                                 dzmax_fac*fabs(ze-zin),
                                                 Sz, ODE_Solver_info,
                                                 neq, 0, maxorder);

            if (false)//(ze>2000 && kv > 3*cosm->k_D(ze))
            {
                evolution_stage++;
                Sz.y[index_gamma+0] = 0;
                if (verbosity > 0) cout << "Mode fully damped at z=" << ze << endl;
            }
        }
        else
        {
            Sz.z=ze;
            update_Anisotropy_z_data(ze, Az);
        }

        data_out.push_back( Aniso_solution_data(Sz, *this) );

        //================================================================================
        // Print information to screen
        //================================================================================
        if(verbosity > 0)
        {
            double k_horizon=1.0/cosm->r_s(ze);
            double kD=cosm->k_D(ze);
            cout << " redshift= " << ze
                 << " sound horizon scale= " << k_horizon*const_Mpc
                 << " Mpc^-1 and damping scale kD= " << kD*const_Mpc << " Mpc^-1 "
                 << " ( k= " << k_Mpc  << " Mpc^-1 ) "
                 << " phi= " << Sz.y[0]
                 << endl;
        }

        zin=ze;
    }


    // Clear memory and free structures
    Sz.clear();
    tols.clear();
    ODE_Solver_info.clear();

    cout << " Done." << endl << endl;

    return;
}


//==================================================================================================
/*
void Anisotropies::compute_approximations(string path, double zs, double ze)
{
    cout << " Computing approximations " << endl;

    Anisotropies_ptr=this;
    verbosity = Anisotropies_ptr->verbosity;

    string end=".Dod.dat";

    //==============================================================================================
    // output files
    //==============================================================================================
    string fname=path+".heat_appr.z"+end;
    ofstream ofilez(fname.c_str());
    ofilez.precision(16);

    solve_anisotropy_fast("./temp/Source", 1.0e+14, 200.0,
                          1.0e-4, 1.0e+0, 200, 10, 10);
    double mu, y, Drho_rho;
    compute_mu_y_rho(5.0e+4, 2.4e-9, mu, y, Drho_rho);

    cout << mu << " " << y << endl;
    exit(0);

    //==============================================================================================
    // compute nS <--> n_run relation
    //==============================================================================================
    compute_mu_y_parts(path, end, 9.1e+4, 0.5, 1.5, 2.4e-9);
    exit(0);

    compute_integrated_balanced_rate(path, end, 5.0e+4, 2.0e+6, 0.5, 1.5, 2.4e-9);
//    compute_integrated_balanced_rate(path, end, 5.0e+4, 4.0e+7, 0.5, 1.5, 2.4e-9);

    cout << compute_integrated_rate(5.0e+4, 2.0e+6, 0.96, -0.0265, 2.4e-9) << " "
         << 5.6e-10*log(2.0e+6/5.0e+4)<< endl;
    wait_f_r();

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
            ofilez << " " << heat_appr;
            ofilez << " " << heat_appr*dtau_fac;
            ofilez << " " << heat_appr_part;
            ofilez << " " << heat_appr_higher;
            ofilez << " " << dtau_fac;

            if (verbosity > 0)
            {
              cout << " z= " << zout << endl;
              cout << " total heating approx: " << heat_appr << endl;
              cout << " total heating approx (dz): " << heat_appr*dtau_fac << endl;
              cout << " partial rate above some k1: " << heat_appr_part << endl;
              cout << " total heating II approx (dz): " << heat_appr_higher << endl;
              cout << endl;
            }

            //============================================================================
            // source terms
            //============================================================================
            double Tz_fac=2.0*cosm->ThetaCMB(zout);
            double kcut=0.001/const_Mpc;
            double E_appr=source_E_approx(zout, nS, kcut, *cosm);
            double H_appr=source_H_approx(zout, nS, kcut, *cosm);

            ofilez << " " << E_appr;
            ofilez << " " << E_appr*dtau_fac;
            ofilez << " " << H_appr;
            ofilez << " " << H_appr*dtau_fac;
            ofilez << " " << H_appr/Tz_fac;
            ofilez << endl;

            if (verbosity > 1)
            {
              cout << " total source E approx: " << E_appr << endl;
              cout << " total source E approx (dz): " << E_appr*dtau_fac << endl;
              cout << " total source H approx: " << H_appr << endl;
              cout << " total source H approx (dz): " << H_appr*dtau_fac << endl;
              cout << " averaged spectrum approx: " << H_appr/Tz_fac << endl;
              cout << endl;
            }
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
*/
//==================================================================================================
// approximate description of mu/y distortion
//==================================================================================================
/*
void Anisotropies::compute_mu_y_rho(double zmuy, double Ax,
                                      double &mu, double &y, double &Drho_rho)
{
    string path=THERMALIZEPATH;

    string end=define_name(".fast.dat");
    load_source_func(path+"./temp/Source.sources.z"+end);

    mu=1.4*compute_integrated_rate_num(zmuy, 4.0e+7, Ax);
    y=0.25*compute_integrated_rate_num(200.0, zmuy, Ax);
    Drho_rho=compute_integrated_rate_num_full(200.0, 4.0e+7, Ax);

    return;
}
*/
//==================================================================================================
/*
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
        if (verbosity > 0) cout << nS << endl;

        do
        {
            Set_nS(nS);
            Set_nrun(nrun);

            vector<double> k_vector;
            k_vector.push_back(1.0e-4);
            k_vector.push_back(1.0e+0);

            solve_anisotropy(path_f+"./temp/Source", 1.0e+14, 200.0,
                                    k_vector, 200, 10, 10, true);

            ending=define_name(".fast.dat");

            compute_mu_y_rho(zmuy, Ax, rmu, ry, rrho);

            fmu << rmu << " ";
            fy  << ry << " ";
            frho  << rrho << " ";
            if (verbosity > 0) cout << nrun << endl;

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
*/

//==================================================================================================
// Functions for Aniso_solution_data
//==================================================================================================
Aniso_solution_data::Aniso_solution_data(const ODE_solver_Solution &S_sol, Anisotropies &Aniso)
{
    k = Aniso.kv;
    z = S_sol.z;
    phi = S_sol.y[0];
    delta_dm = S_sol.y[1];
    v_dm = S_sol.y[2];
    delta_b = S_sol.y[3];
    v_b = S_sol.y[4];

    for (int i=0; i<Aniso.get_n_gamma(); i++)
                    Theta.push_back(S_sol.y[Aniso.get_index_gamma()+i]);
    for (int i=0; i<Aniso.get_n_gamma_P(); i++)
                    Theta_P.push_back(S_sol.y[Aniso.get_index_gamma_P()+i]);
    for (int i=0; i<Aniso.get_n_Nu(); i++)
                    Nu.push_back(S_sol.y[Aniso.get_index_Nu()+i]);

    psi = Aniso.Az.Psi_m_Phi + phi;

    ns = Aniso.Get_nS();
    nrun = Aniso.Get_nrun();

    // Phi' from Jacobian
    double del_rho_m0 = Aniso.Az.rho_dm*delta_dm + Aniso.Az.rho_b*delta_b;
    double del_rho_r0 = Aniso.Az.rho_g*Theta[0] + Aniso.Az.rho_Nu*Nu[0];

    new_source_term = Aniso.Az.kappa*(del_rho_m0+4.0*del_rho_r0)-k*k*phi;
    new_source_term /= 3.0*Aniso.Az.Hc;
    new_source_term += Aniso.Az.Hc*psi;

    // S_new = 4*Theta[0]*phi'/H/dtaudz
    //new_source_term *= Theta[0]/Aniso.Az.Hc;///Aniso.cosm->dtau_C_dz(z);
    new_source_term *= -Theta[0]*Aniso.cosm->deta_dz(z);
    // /*Aniso.cosm->dz_dt(z);
    new_source_term_approx = Aniso.Snew_approx(z,k);

    return;
}

vector<double> Aniso_solution_data::get_data_vec(int mult_to_show)
{
    // Predefined format vector of outputs:
    // z k phi delta_dm v_dm delta_b v_b Theta Theta_P Nu Psi
    vector<double> rVec;
    rVec.push_back(z);
    rVec.push_back(get_a());
    rVec.push_back(k);
    rVec.push_back(phi);
    rVec.push_back(delta_dm);
    rVec.push_back(v_dm);
    rVec.push_back(delta_b);
    rVec.push_back(v_b);

    for (int k=0; k<(int)min(mult_to_show,Theta.size()); k++)
                                                        rVec.push_back(Theta[k]);
    for (int k=0; k<(int)min(mult_to_show,Theta_P.size()); k++)
                                                        rVec.push_back(Theta_P[k]);
    for (int k=0; k<(int)min(mult_to_show,Nu.size()); k++)
                                                        rVec.push_back(Nu[k]);

    rVec.push_back(psi);
    rVec.push_back(Sac());
    rVec.push_back(new_source_term);
    rVec.push_back(new_source_term_approx);

    return rVec;
}

void Aniso_solution_data::show()
{
    cout << "z = " << z << "\t"
         << "k = " << z << "\t"
         << "phi = " << z << "\t"
         << "delta_dm = " << delta_dm << "\t"
         << "v_dm = " << v_dm << "\t"
         << "delta_b = " << delta_b << "\t"
         << "v_b = " << v_b << "\t"
         << "Psi = " << psi << endl;

    cout << "Theta: ";
    for (int k=0; k<(int)Theta.size(); k++) cout << "\t" << Theta[k];
    cout << "\nTheta_P: ";
    for (int k=0; k<(int)Theta_P.size(); k++) cout << "\t" << Theta_P[k];
    cout << "\nNu: ";
    for (int k=0; k<(int)Nu.size(); k++) cout << "\t" << Nu[k];
    cout << endl;

    return;
}

string Aniso_solution_data::get_data_sstream(int mult_to_show)
{
    stringstream rVal;
    vector<double> data_vec = this->get_data_vec(mult_to_show);
    for (int k=0; k<(int)data_vec.size(); k++)
                            rVal << data_vec[k] << " ";

    return rVal.str();
}

// This function creates a header that will make axis labels in python much easier
// The code is laid out in many lines to later add true/false flags easily
string Aniso_solution_data::generate_header(int mult_to_show)
{
    stringstream rVal;
    rVal << "#";
    rVal << " z";
    rVal << " a";
    rVal << " k";
    rVal << " \\Phi";
    rVal << " \\delta_{dm}";
    rVal << " v_{dm}";
    rVal << " \\delta_{b}";
    rVal << " v_{b}";

    for (int k=0; k<(int)min(mult_to_show,Theta.size()); k++)
                                                rVal << " \\Theta_{" << k << "}";
    for (int k=0; k<(int)min(mult_to_show,Theta_P.size()); k++)
                                                rVal << " \\Theta^P_{" << k << "}";
    for (int k=0; k<(int)min(mult_to_show,Nu.size()); k++)
                                                rVal << " \\mathcal{N}_{" << k << "}";

    rVal << " \\Psi";
    rVal << " \\mathcal{S}_{ac\\rm}";
    rVal << " \\mathcal{S}_{new\\rm}";
    rVal << " \\mathcal{S}_{new,approx\\rm}";

    return rVal.str();
}

// Returns the Sac at a given z for a given k
double Aniso_solution_data::Sac()
{
    double dum = 3.0*pow(Theta[1]-v_b/3.0, 2);
    dum += 4.5*pow(Theta[2], 2);
    dum -= 0.5*Theta[2]*(Theta_P[0]+Theta_P[2]);
    for (int l=3; l<get_n_gamma(); l++) dum += (2.0*l+1.0)*pow(Theta[l], 2);

    double Tpol = 3*pow(Theta_P[1],2) + 4.5*pow(Theta_P[2],2) - 0.5*Theta[2]*(Theta_P[0]+Theta_P[2]);
    Tpol += 0.5*Theta_P[0]*(Theta_P[0]-2*Theta_P[2]);
    for(int l=3; l<get_n_gamma_P(); l++) Tpol+=(2.0*l+1.0)*pow(Theta_P[l], 2);
    Tpol *=2;

    return (dum+Tpol);
}

//==================================================================================================
// Functions for Aniso_heating_controller
//==================================================================================================
integrated_quantity_base::integrated_quantity_base(vector<double> zvec_in,
                                                   Integral_data_k IDk_in,
                                                   Cosmos cosm_in)
{
    zvec = zvec_in;
    IDk = IDk_in;
    raw_vals = vector<vector<double> >(IDk.kvals.size());
    k_integrated_vals = vector<double>(zvec.size());
    z_integrated_vals = vector<double>(IDk.kvals.size());
    cosm = cosm_in;
}

double integrated_quantity_base::P_zeta(double k_in)
{
    return 2.0*PI2*A_zeta*pow(k_in/k0, ns-1.0+nrun*0.5*log(k_in/k0))/k_in/k_in/k_in;
}

void integrated_quantity_base::set_power_spectrum(double ns_in, double nrun_in,
                                                  double k0_in, double A_zeta_in)
{
    ns = ns_in;
    nrun = nrun_in;
    k0 = k0_in/const_Mpc;
    A_zeta = A_zeta_in;
    return;
}

void integrated_quantity_base::add_run(vector<Aniso_solution_data> entry, int index)
{
    for (int i=0; i<(int)entry.size(); i++)
        raw_vals[index].push_back(raw_val_from_solution_data(entry[i]));
    return;
}

void integrated_quantity_base::add_run(vector<double> entry, int index)
{
    for (int i=0; i<(int)entry.size(); i++)
        raw_vals[index].push_back(entry[i]);
    return;
}

void integrated_quantity_base::perform_k_integration()
{
    static bool integrated_k = false;
    if (integrated_k || raw_vals.empty()) return;
    integrated_k = true;

    for (z_ind=0; z_ind<(int)zvec.size(); z_ind++)
    {
        double temp_val;
        k_ind=0;
        // Integarate using a lambda function, which passes in this object as optional void *pars
        Integrate_using_Chebyshev(IDk.lgkmin, IDk.lgkmax, -IDk.pmax, 1.0, 1.0,
                                  [](double k_search, void *pars) -> double
                                  {
                                      integrated_quantity_base *d = (integrated_quantity_base *)pars;
                                      double k = d->IDk.kvals[d->k_ind];
                                      double rVal = d->raw_vals[d->k_ind][d->z_ind];
                                      rVal *= FOURPI*d->P_zeta(k)*pow(k/TWOPI, 3);
                                      d->k_ind++;
                                      return rVal;
                                  },
                                  this,
                                  &IDk.neval, &temp_val);
        k_integrated_vals[z_ind] = temp_val;
    }

    return;
}

void integrated_quantity_base::perform_z_integration()
{
    static bool integrated_z = false;
    if (integrated_z || raw_vals.empty()) return;
    integrated_z = true;

    for (k_ind=0; k_ind<(int)raw_vals.size(); k_ind++)
    {
        double temp_val;
        int throw_away;
        // Integarate using a lambda function, which passes in this object as optional void *pars
        Integrate_using_Chebyshev(log(zvec[zvec.size()-1]), log(zvec[0]), -13, 1.0, 1.0,
                                  [](double z_search, void *pars) -> double
                                  {
                                      integrated_quantity_base *d = (integrated_quantity_base *)pars;
                                      unsigned long index = 0;
                                      locate_JC(&d->zvec[0], d->zvec.size(), exp(z_search), &index);
                                      double rVal = d->raw_vals[d->k_ind][index];
                                      rVal *= d->zvec[index];
                                      return rVal;
                                  },
                                  this,
                                  &throw_away, &temp_val);

        z_integrated_vals[k_ind] = temp_val;
    }

    return;
}

vector<double> integrated_quantity_base::y_amplitude()
{
    perform_k_integration();
    vector<double> rVec;

    for (z_ind=0; z_ind<(int)zvec.size(); z_ind++)
        rVec.push_back( 0.25*4.0*k_integrated_vals[z_ind]
                            *SD_branching_ratio_y(zvec[z_ind])
                            *fabs(cosm.dtau_C_dz(zvec[z_ind])) );

    return rVec;
}

vector<double> integrated_quantity_base::mu_amplitude()
{
    perform_k_integration();
    vector<double> rVec;

    for (z_ind=0; z_ind<(int)zvec.size(); z_ind++)
        rVec.push_back( 1.401*4.0*k_integrated_vals[z_ind]
                                 *SD_branching_ratio_mu(zvec[z_ind])
                                 *fabs(cosm.dtau_C_dz(zvec[z_ind])) );

    return rVec;
}

double integrated_quantity_base::total_y()
{
    perform_k_integration();
    double rval;
    int throw_away;
    // Integarate using a lambda function, which passes in this object as optional void *pars
    Integrate_using_Chebyshev(log(zvec[zvec.size()-1]), log(zvec[0]), -13, 1e-10, 1e-15,
                              [](double z_search, void *pars) -> double
                              {
                                  integrated_quantity_base *d = (integrated_quantity_base *)pars;
                                  unsigned long index = 0;
                                  locate_JC(&d->zvec[0], d->zvec.size(), exp(z_search), &index);
                                  double rVal = 0.25*4.0*d->k_integrated_vals[index]
                                                *SD_branching_ratio_y(d->zvec[index])
                                                *fabs(d->cosm.dtau_C_dz(d->zvec[index]))
                                                *d->zvec[index];
                                                ///d->cosm.dz_dt(d->zvec[index]);
                                  return rVal;
                              },
                              this,
                              &throw_away, &rval);
    return rval;
}

double integrated_quantity_base::total_mu()
{
    perform_k_integration();
    double rval;
    int throw_away;
    // Integarate using a lambda function, which passes in this object as optional void *pars
    Integrate_using_Chebyshev(log(zvec[zvec.size()-1]), log(zvec[0]), -13, 1.0, 1.0,
                              [](double z_search, void *pars) -> double
                              {
                                  integrated_quantity_base *d = (integrated_quantity_base *)pars;
                                  unsigned long index = 0;
                                  locate_JC(&d->zvec[0], d->zvec.size(), exp(z_search), &index);
                                  double rVal = 1.401*4.0*d->k_integrated_vals[index]
                                                *SD_branching_ratio_mu(d->zvec[index])
                                                *fabs(d->cosm.dtau_C_dz(d->zvec[index]))
                                                *d->zvec[index];
                                                ///d->cosm.dz_dt(d->zvec[index]);
                                  return rVal;
                              },
                              this,
                              &throw_away, &rval);
    return rval;
}

string integrated_quantity_base::output_header()
{
    return "# z a Source \\frac{\\dot{\\tau}}{HA_\\zeta}\\times\\,Source ";
}

// Output function that returns data integrated over kmodes
void integrated_quantity_base::integrated_outputs(string name)
{
    ofstream ofile;
    string fname = name + ".dat";
    ofile.open(fname.c_str());
    if(!ofile) throw_error("Aniso_heating_controller::integrated_outputs", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    perform_k_integration();

    ofile << output_header() << endl;
    for (z_ind=0; z_ind<(int)zvec.size(); z_ind++)
    {
        double zz = zvec[z_ind];
        ofile << zz << " "
        << 1.0/(1.0+zz) << " "
        << k_integrated_vals[z_ind] << " "
        << k_integrated_vals[z_ind]*fabs(cosm.dtau_C_dz(zz))*(1+zz) << " "
        << endl;
    }

    ofile.close();
    return;
}

void integrated_quantity_base::output_z_integrated_vals(string name)
{
    ofstream ofile;
    string fname = name + ".dat";
    ofile.open(fname.c_str());
    if(!ofile) throw_error("Aniso_heating_controller::output_z_integrated_vals", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    perform_z_integration();

    // Find indices for correct order of data
    vector<int> indices(IDk.kvals.size());
    //iota(indices.begin(), indices.end(), 0);

    sort(indices.begin(), indices.end(), [this](int x, int y){ return IDk.kvals[x] < IDk.kvals[y]; } );

    ofile << "# k\\,[{Mpc\\rm}^{-1}] {k-space-window-function\\rm}" << endl;
    for (int i=0; i<(int)indices.size(); i++)
    {
        double kk = IDk.kvals[indices[i]];
        ofile << kk*const_Mpc << " "
              << z_integrated_vals[indices[i]] << " "
              << endl;
    }

    ofile.close();
    return;
}

//==================================================================================================
// Functions for Aniso_heating_controller
//==================================================================================================
Aniso_heating_controller::Aniso_heating_controller(vector<double> zvec_in,
                                                   Integral_data_k IDk_in,
                                                   Cosmos cosm_in)
:integrated_quantity_base{zvec_in, IDk_in, cosm_in}
{}

// Accessor functions
double Aniso_heating_controller::raw_val_from_solution_data(Aniso_solution_data entry)
{
    return entry.Sac();
}

void Aniso_heating_controller::fill_with_TC(double zmin)
{
    if (zmin < 0) return;

    z_ind=0;
    while(zvec[z_ind] > zmin && z_ind < (int)zvec.size())
    {
        k_integrated_vals[z_ind] = A_zeta*heat_approx(zvec[z_ind], ns, cosm);
        z_ind++;
    }

    return;
}

// Output function that returns data integrated over kmodes
void Aniso_heating_controller::integrated_outputs(string name)
{
    ofstream ofile;
    string fname = name + ".dat";
    ofile.open(fname.c_str());
    if(!ofile) throw_error("Aniso_heating_controller::integrated_outputs", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    perform_k_integration();
    vector<double> y_vec = y_amplitude();
    vector<double> mu_vec = mu_amplitude();

    ofile << "# "
          << "z "
          << "a "
          << "S_{ac\\rm} "
          << "\\frac{\\dot{\\tau}}{HA_\\zeta}\\,\\,S_{ac} "
          << "\\frac{d}{dz}(Q/\\rho_\\gamma) "
          << "(1+z)\\frac{d}{dz}(Q/\\rho_\\gamma) "
          << "y "
          << "\\mu "
          << endl;
    for (z_ind=0; z_ind<(int)zvec.size(); z_ind++)
    {
        double zz = zvec[z_ind];
        ofile << zz << " "
        << 1.0/(1.0+zz) << " "
        << k_integrated_vals[z_ind] << " "
        << k_integrated_vals[z_ind]*fabs(cosm.dtau_C_dz(zz))*(1+zz) << " "
        << 4.0*k_integrated_vals[z_ind]*fabs(cosm.dtau_C_dz(zz)) << " "
        << (1+zz)*4.0*k_integrated_vals[z_ind]*fabs(cosm.dtau_C_dz(zz)) << " "
        << y_vec[z_ind] << " "
        << mu_vec[z_ind] << " "
        << endl;
    }

    ofile.close();
    return;
}

void Aniso_heating_controller::dQ_dz_table(string name)
{
    perform_k_integration();

    ofstream ofile;
    string fname = name + ".dat";
    ofile.open(fname.c_str());
    if(!ofile) throw_error("Aniso_heating_controller::dQ_dz_table", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    for (z_ind=(int)zvec.size()-1; z_ind>=0; z_ind--)
    {
        double zz = zvec[z_ind];
        ofile << zz << " "
              << 4.0*k_integrated_vals[z_ind]*fabs(cosm.dtau_C_dz(zz))
              << endl;

    }

    ofile.close();
    return;
}

//==================================================================================================
// Functions for Aniso_heating_controller
//==================================================================================================

Aniso_Snew_controller::Aniso_Snew_controller(vector<double> zvec_in,
                                             Integral_data_k IDk_in,
                                             Cosmos cosm_in)
:integrated_quantity_base{zvec_in, IDk_in, cosm_in}
{}

double Aniso_Snew_controller::raw_val_from_solution_data(Aniso_solution_data entry)
{
    return entry.get_new_source_term();
}

void Aniso_Snew_controller::fill_with_TC(double zmin)
{
    if (zmin < 0) return;

    z_ind=0;
    while(zvec[z_ind] > zmin && z_ind < (int)zvec.size())
    {
        k_integrated_vals[z_ind] = A_zeta*Snew_approx(zvec[z_ind], ns, cosm);
        //k_integrated_vals[z_ind] = 1.0*Snew_approx(zvec[z_ind], ns, cosm);
        z_ind++;
    }

    return;
}

string Aniso_Snew_controller::output_header()
{
    return "# z a S_{new\\rm} \\frac{\\dot{\\tau}}{HA_\\zeta}\\,\\,S_{new\\rm} ";
}

// Output function that returns data integrated over kmodes
void Aniso_Snew_controller::integrated_outputs(string name)
{
    ofstream ofile;
    string fname = name + ".dat";
    ofile.open(fname.c_str());
    if(!ofile) throw_error("Aniso_heating_controller::integrated_outputs", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    perform_k_integration();
    vector<double> y_vec = y_amplitude();
    vector<double> mu_vec = mu_amplitude();

    ofile << "# "
          << "z "
          << "a "
          << "S_{ac\\rm} "
          << "\\frac{\\dot{\\tau}}{HA_\\zeta}\\,\\,S_{ac} "
          << "\\frac{d}{dz}(Q/\\rho_\\gamma) "
          << "(1+z)\\frac{d}{dz}(Q/\\rho_\\gamma) "
          << "y "
          << "\\mu "
          << endl;
    for (z_ind=0; z_ind<(int)zvec.size(); z_ind++)
    {
        double zz = zvec[z_ind];
        ofile << zz << " "
        << 1.0/(1.0+zz) << " "
        << k_integrated_vals[z_ind] << " "
        << k_integrated_vals[z_ind]*fabs(cosm.dtau_C_dz(zz))*(1+zz) << " "
        << 4*k_integrated_vals[z_ind]*fabs(cosm.dtau_C_dz(zz)) << " "
        << (1+zz)*4*k_integrated_vals[z_ind]*fabs(cosm.dtau_C_dz(zz)) << " "
        << y_vec[z_ind] << " "
        << mu_vec[z_ind] << " "
        << endl;
    }

    ofile.close();
    return;
}

//==================================================================================================
// Functions for Aniso_sing_controller
//==================================================================================================
Aniso_sing_controller::Aniso_sing_controller(vector<double> zvec_in, Cosmos cosmos, int mult_to_show)
{
    zvec = zvec_in;
    multipoles_to_show = mult_to_show;
    local_cosm_copy = cosmos;
    cosm = &local_cosm_copy;
}

void Aniso_sing_controller::add_run(vector<Aniso_solution_data> entry, int index)
{
    solution_data = entry;
    return;
}

void Aniso_sing_controller::show()
{
    cout << " Aniso_sing_controller object with 1 run, of length " << zvec.size() << ":"
         << " k=" << solution_data[0].get_k()*const_Mpc << " Mpc^-1";
    return;
}

string Aniso_sing_controller::get_data_sstream()
{
    stringstream rVal;
    rVal << "# k = " << solution_data[0].get_k() << " #" << endl;
    for (int j=0; j<(int)solution_data.size(); j++)
            rVal << solution_data[j].get_data_sstream(multipoles_to_show);

    return rVal.str();
}

// Output function that returns all data for all k modes
void Aniso_sing_controller::create_output_file(string name)
{
    ofstream ofile;
    string fname = name + ".dat";
    ofile.open(fname.c_str());
    if(!ofile) throw_error("CosmoTherm(Aniso_TKite)", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    ofile << solution_data[0].generate_header(multipoles_to_show) << endl;
    for (int j=0; j<(int)solution_data.size(); j++)
            ofile << solution_data[j].get_data_sstream(multipoles_to_show) << endl;

    ofile.close();
    return;
}

// Output file to test validity of analytic approximations
void Aniso_sing_controller::analytic_approx_comp(string name)
{

    // Create Anisotropies object (contains analytic approx methods)
    Cosmos cosm = Cosmos();
    Anisotropies Aniso(solution_data[0].get_k(), local_cosm_copy);
    Aniso.set_power_spectrum(0.96, 0, 0.05, 2.1e-9);
    Aniso.set_perturbation_mode(0);
    Aniso.set_verbosity_anisotropy(-1);
    Aniso.kv = solution_data[0].get_k();

    ofstream ofile;
    string fname = name + ".dat";
    ofile.open(fname.c_str());
    if(!ofile) throw_error("CosmoTherm(Aniso_TKite)", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    ofile << "# z"
          << " $\\Theta_0$ $\\Theta^{\\rm\\,approx}_0$"
          << " $\\Theta_0$ $\\Theta^{\\rm\\,crossing}_0$"
          << " $\\Theta_1$ $\\Theta^{\\rm\\,approx}_1$"
          << " $\\Theta_2$ $\\Theta^{\\rm\\,approx}_2$"
          << " $\\Phi$ $\\Phi^{\\rm\\,approx}$"
          << " $\\mathcal{S}_{new\\rm}$ $\\mathcal{S}_{new,approx\\rm}$"
          << endl;
    for (int j=0; j<(int)solution_data.size(); j++)
            ofile << solution_data[j].get_z()
                  << " " << solution_data[j].get_Theta(0)
                  << " " << Aniso.Theta0_f(solution_data[j].get_z(), solution_data[j].get_k())
                  << " " << solution_data[j].get_Theta(0)
                  << " " << Aniso.Theta0_f_crossing(solution_data[j].get_z(), solution_data[j].get_k())
                  << " " << solution_data[j].get_Theta(1)
                  << " " << Aniso.Theta1_f(solution_data[j].get_z(), solution_data[j].get_k())
                  << " " << solution_data[j].get_Theta(2)
                  << " " << Aniso.Theta2_f(solution_data[j].get_z(), solution_data[j].get_k())
                  << " " << solution_data[j].get_phi()
                  << " " << Aniso.Phi_f(solution_data[j].get_z(), solution_data[j].get_k())
                  << " " << solution_data[j].get_new_source_term()
                  << " " << Aniso.Snew_approx(solution_data[j].get_z(), solution_data[j].get_k())
                  << endl;

    ofile.close();
    return;
}
