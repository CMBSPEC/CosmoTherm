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
#include "Solve_PDE.h"

//==================================================================================================
struct inputs_PDE_def : common_Solve_PDE_def_PDE_vars
{
    // extra parameters for delta function energy release
    double sig_h, t_h, dzh;
    
    // derived parameter decaying particle cases
    double Gamma_X;
    
    // derived parameter photon injection problems
    double Drho_rho_inj, sig_inj;
    
    // to pass on interpolation function for heating rate from file
    int mem_index_heating;
    
    //================================================================================
    // default values set through constructors. This will do adiabatic heating case
    //================================================================================
    inputs_PDE_def() : common_Solve_PDE_def_PDE_vars()
    {
        sig_h=t_h=dzh=0.0;
        Gamma_X=0.0;
        Drho_rho_inj=sig_inj=0.0;
        mem_index_heating=10001;
    }
    
    //================================================================================
    // copy values from base class
    //================================================================================
    inputs_PDE_def(const inputs_Solve_PDE &D) : inputs_PDE_def()
    {
        heating_mode=D.heating_mode;
        zs=D.zs; ze=D.ze;
        f_h=D.f_h; z_h=D.z_h;
        f_ann=D.f_ann;
        f_X=D.f_X; z_X=D.z_X;
        A0=D.A0; k0=D.k0;
        nS=D.nS; nrun=D.nrun;
        xinj=D.xinj; DN_N_inj=D.DN_N_inj;
        mu_in=D.mu_in;
    }
    
    //================================================================================
    void show_inputs_PDE_def()
    {
        show_common_Solve_PDE_def_PDE_vars();
        cout << " inputs_PDE_def :: show_inputs_PDE_def()"
             << " derived parameters " << endl;
        cout << " sig_h= " << sig_h << " t_h=" << t_h << " dzh= " << dzh << endl;
        cout << " Gamma_X= " << Gamma_X << endl;
        cout << " Drho_rho_inj= " << Drho_rho_inj << " sig_inj= " << sig_inj << endl;
        cout << " mem_index_heating= " << mem_index_heating << endl;
        cout << endl;

        return;
    }
};

//==================================================================================================
struct vars_PDE_def
{
    inputs_PDE_def inputs;
    
    // information about background cosmology
    Cosmos *cosm;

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
    double zdum;
    //
    vector<double> exp_mx;
    vector<double> one_m_exp_mx;
    vector<double> n_plx;
    vector<double> chi_x;    // == -n_pl(n_pl+1)
    vector<double> xi_x;     // ==  2n_pl+1
    vector<double> dlnxi_dx; // == -2 n_pl(n_pl+1)/(2n_pl+1)
    vector<double> K_x;      // == Gaunt-factor
    //
    double (*Gaunt)(double x, double exp_x, double exp_x_phi,
                    double Tg, double Te,
                    double Np, double NHeII, double NHeIII);
    
    bool include_distortion, include_H_DCBR, include_dH_DCBR;
    bool include_Hubble;
    
    double rho_pre, z_pre;
    double drho_dy_l, drho_dy_u;
    
    //==============================================================================================
    // for acoustic damping problem (Jan 2012)
    //==============================================================================================
    double Sac, SYSZ, SH, Sea, SE, yg1;
    vector<double> Gx, YSZx, Hx, Ex;
};

//==================================================================================================
//
// to directly access computational settings from structures
//
//==================================================================================================
const inputs_PDE_def& Get_inputs_PDE_Data();

//==================================================================================================
//
// access to PDE data
//
//==================================================================================================
namespace define_PDE
{
    double Get_Te();
    double Get_Tz();
    double Get_Tg();
    double Get_Te_Tg();       // == Te/Tg
    double Get_Tg_fac();
    double Get_Tg_eff_rho();
    double Get_Tg_eff_N();
    double Get_DTg_eff_N();   // JC mod Oct 14th, 2013
    double Get_DG21_G21();    // fractional number density in current distortion
    double Get_DG31_G31();    // fractional energy density in current distortion
    double Get_Drho_rho_d();  // fractional energy density in current distortion ONLY
    double Get_mueff();       // effective chemical potential mu=(3 DE_E-4DN_N)/kappa^c
    double Get_ye();          // == int The * Ne sigT c dt
    double Get_Dye();         // == int (The-Thg) * Ne sigT c dt
    double Get_yg();          // == int Thg * Ne sigT c dt
    double Get_dyg_dlnz();    // == Thg * Ne sigT c / H
    double Get_Drhoe();
    
    double Get_Np();          // access densities
    double Get_NHeII();
    double Get_NHeIII();
    
    double Get_Tg_i();
    double Get_Tg_rho_i();
    double Get_Tg_N_i();
    double Get_DTg_Tz_i();
    double Get_DTg_rho_Tz_i();
    double Get_DTg_N_Tz_i();
    double Get_DT_Tg_shift_tot();
    
    vector<double> & Get_Kx();
}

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
void initialze_PDE_def_vars(int emission_mode,
                            const vector<double> &xa, vector<double> &ya,
                            Cosmos &cosm, inputs_PDE_def &startup,
                            double &Drho_rho, bool Sac_on, bool show_mess=1);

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
