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
// last modification   : Oct   2013
///
//==================================================================================================
// 11.07.2011: cleaned code up and checked the whole implementation again.
// 03.04.2012: added runmode that starts with mu=const
// 08.04.2013: separated heating methods; added possibility to reset reference temperature
// 13.10.2013: added temperature shift term to avoid noisy contribution caused by this
// 14.10.2013: - added function to get temperature different from number integral
//             - replaced all rho-1 --> Drho terms
// 15.10.2013: added yg-function + fixed bugs for y-function
// 16.10.2013: added DG31_G31 and density access functions

#ifndef DEFINE_PDE_H
#define DEFINE_PDE_H

#include "PDE_solver.h"

//==================================================================================================
struct vars_PDE_def
{
    double Hz, Ne, NH, NHe, t_cos;
    double Np, NHI;
    double NHeI, NHeII, NHeIII;
    double Tz, Tg, Te, Tg_in, Tg_N_in, Tg_rho_in, rho, phi, rho_old;
    double DTg_Tz_in, DTg_N_Tz_in, DTg_rho_Tz_in;
    double Drho, Dphi;
    double ye, Dye, ye_temp, Dye_temp, yg, yg_temp;
    double G31, DG31, G21, DG21, I4, DI4;
    double H_DCBR, dH_DCBR_drho, rho_eq;
    double tau_C, alpha_h, kappa_g_h, dyg_dlnz;
    double Th_g, Th_e, Th_z;
    double Tg_fac, DT_Tg_shift_tot;
    double zs, ze, zdum;
    //
    vector<double> exp_mx;
    vector<double> one_m_exp_mx;
    vector<double> n_plx;
    vector<double> chi_x;    // == -n_pl(n_pl+1)
    vector<double> xi_x;     // ==  2n_pl+1
    vector<double> dlnxi_dx; // == -2 n_pl(n_pl+1)/(2n_pl+1)
    vector<double> K_x;      // == Gaunt-factor
    //
    Cosmos *C;
    //
    double (*Gaunt)(double x, double exp_x, double exp_x_phi, 
                    double Tg, double Te, 
                    double Np, double NHeII, double NHeIII);
    
    double f_ann, f_delta;
    double f_X, Gamma_X;
    double z_h, nS, nrun, sig_h, t_h, dzh;
    double xinj, DN_N_in, Drho_rho_in;
    int Te_mode;
    bool include_distortion, include_H_DCBR, include_dH_DCBR;
    bool include_Hubble;
    
    double rho_pre, z_pre;
    double drho_dy_l, drho_dy_u;

    //==============================================================================================
    // for acoustic damping problem (Jan 2012)
    //==============================================================================================
    double Sac, SYSZ, SH, Sea, SE, yg1;
    vector<double> Gx, YSZx, Hx, Ex; 
    
    int mem_index;
};

//==================================================================================================
//
// access to PDE data
//
//==================================================================================================
double def_PDE_thermalization_Get_Te();
double def_PDE_thermalization_Get_Tz();
double def_PDE_thermalization_Get_Tg();
double def_PDE_thermalization_Get_Tg_fac();
double def_PDE_thermalization_Get_Tg_eff_rho();
double def_PDE_thermalization_Get_Tg_eff_N();
double def_PDE_thermalization_Get_DTg_eff_N();   // JC mod Oct 14th, 2013
double def_PDE_thermalization_Get_DG21_G21();    // fractional number density in current distortion
double def_PDE_thermalization_Get_DG31_G31();    // fractional energy density in current distortion
double def_PDE_thermalization_Get_Drho_rho_d();  // fractional energy density in current distortion ONLY
double def_PDE_thermalization_Get_mueff();       // effective chemical potential mu=(3 DE_E-4DN_N)/kappa^c
double def_PDE_thermalization_Get_ye();          // == int The * Ne sigT c dt
double def_PDE_thermalization_Get_Dye();         // == int (The-Thg) * Ne sigT c dt
double def_PDE_thermalization_Get_yg();          // == int Thg * Ne sigT c dt
double def_PDE_thermalization_Get_dyg_dlnz();    // == Thg * Ne sigT c / H
double def_PDE_thermalization_Get_Drhoe();

double def_PDE_thermalization_Get_Np();          // access densities
double def_PDE_thermalization_Get_NHeII();
double def_PDE_thermalization_Get_NHeIII();

double def_PDE_thermalization_Get_DN_N_i();      // initial energy and number densities of photons
double def_PDE_thermalization_Get_Drho_rho_i();
double def_PDE_thermalization_Get_Tg_i();
double def_PDE_thermalization_Get_Tg_rho_i();
double def_PDE_thermalization_Get_Tg_N_i();
double def_PDE_thermalization_Get_DTg_Tz_i();
double def_PDE_thermalization_Get_DTg_rho_Tz_i();
double def_PDE_thermalization_Get_DTg_N_Tz_i();
double def_PDE_thermalization_Get_DT_Tg_shift_tot();
double def_PDE_thermalization_Get_x0();

vector<double> & def_PDE_thermalization_Get_Kx();

const vars_PDE_def& Get_def_PDE_Data();

//==================================================================================================
//
// compute approximate y-parameter
//
//==================================================================================================
void update_ye(double z, double Dz);
double compute_Drho_rho(double ze, double z);
double compute_DHz_Hz(double ze, double z);
void update_DGi_Integrals(const vector<double> &xarr,
                          const vector<double> &yarr,
                          const vector<double> Int_li);

//==================================================================================================
//
// Define PDE with CODE for thermalization problem
//
//==================================================================================================

//==================================================================================================
// set initial data and functions and initial condition for Te
//==================================================================================================
void initialze_PDE_def_vars(int mode, 
                            const vector<double> &xa, 
                            vector<double> &ya,
                            Cosmos &cosm, double zs, double ze, 
                            int Te_mode, double f_ann, double z_h,
                            double &Drho_rho, int mem_index, bool Sac_on,
                            bool show_mess=1);

void reinitialize_PDE_def_vars(const vector<double> &xa,
                               vector<double> &ya, double zrein,
                               bool show_mess);

void PDE_CODE_def(int neq, double z,
                  const vector<double> &xi, 
                  vector<double> &yi, 
                  double Drho,
                  PDE_Stepper_Data &PDE_D,
                  double *f, int col);

//==================================================================================================
//
// PDE setup with Drho not coupling back on photons (useful for photon injection calculations)
//
//==================================================================================================
void PDE_CODE_def_no_Drho(int neq, double z,
                          const vector<double> &xi,
                          vector<double> &yi,
                          double Drho,
                          PDE_Stepper_Data &PDE_D,
                          double *f, int col);

//==================================================================================================
//
// Define PDE with CODE for thermalization problem of acoustic modes in the early Universe
//
//==================================================================================================

//==================================================================================================
// set initial data and functions
//==================================================================================================
void load_source_functions(double Axi, vector<string> &sources);
void load_source_functions_all(double Axi, string sources);

void initialze_PDE_def_vars_CKS(int mode, 
                                const vector<double> &xa, 
                                vector<double> &ya, 
                                Cosmos &cosm, double zs, double ze,
                                double nS, double n_run, 
                                double Drho_rho, bool show_mess=1);

void PDE_CODE_def_CKS(int neq, double z, 
                      const vector<double> &xi, 
                      vector<double> &yi, 
                      double Drho,
                      PDE_Stepper_Data &PDE_D,
                      double *f, int col);

void PDE_CODE_def_CKS_II(int neq, double z, 
                         const vector<double> &xi, 
                         vector<double> &yi, 
                         PDE_Stepper_Data &PDE_D,
                         double *f, int col);

//==================================================================================================
//
// Define ODE for problem of global energetics
//
//==================================================================================================
void fcn_jac_energy(int *neq, double *z, double *y, double *f, int col);

#endif

//==================================================================================================
//==================================================================================================
