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

#ifndef DEFINE_PDE_H
#define DEFINE_PDE_H

#include <sstream>
#include <iomanip>
#include "PDE_solver.h"
#include "Solution_handling.h"
#include "Spectral_functions.h"
#include "CSpack.h"
#include "routines.h"

using namespace CSpack_scattering_matrix;

//==================================================================================================
// these structure are used to pass on all the starting parameters to the PDE-problem setup. It is
// then converted to parameters in the 'inputs_def_PDE' structure that contains copies of the
// startup parameters but also additional derived parameters.
//==================================================================================================
struct initial_def_PDE_vars
{
    //==================================================================================
    // common settings for physics
    //==================================================================================
    int heating_mode;            // selected heating mode (see parameter.ini for cases)
    bool include_Hubble;         // switch Hubble cooling term on / off [default on]
    int emission_mode;           // <0: emission off [default]
                                 //  0: DC+BR
                                 //  1: DC
                                 //  2: BR
    bool exclude_CMB;            //  0: include CMB blackbody for evolution [default]
                                 //  1: switch off CMB blackbody for evolution
    bool include_Lyc_absorption; // include HI, HeI and HeII Lyc absorption
                                 //
    bool evolve_Xe;              //  0: no; 1: evolve XHI & XHeII;
                                 //
    int include_collisions;      // include collisional processes from ground-state
                                 // 0: no collisions
                                 // 1: with collisions
                                 // [comment: not active if evolve_Xe=0]
    bool solve_Idc_integral;     // to explicitly solve int x^4 n(1+n) dx for DC
    
    double zlate;                // switch to late treatment of electron scattering
    //==================================================================================

    // DN_N and Drho_rho which can be used to fix normalizations in various cases
    double DN_N, Drho_rho;

    // annihilation cases
    double f_ann;

    // decaying particle cases
    double f_X, z_X;
    bool include_hubble_change;  // explicitly treat effect on Hubble from injection process
    double eps_soft, gamma;      // soft photon spectra settings

    // delta-function energy release around heating redshift z_h (in time or redshift)
    double f_h, z_h;
    string variable;             // 'time': delta in t; 'redshift': delta in z

    // acoustic heating cases using approximations
    double A0, k0, nS, nrun;
    string treatment;            // 'CKS': CKS2012 approximation
                                 // 'Hu' : for Hu et al. 1996 approximation

    // file for external heating rate
    string heating_file_name;

    // photon injection problems
    double xinj;

    // constant initialization for mu
    double mu_in;

    // to pass on interpolation function for heating rate from file
    int mem_index_heating;

    // atomic transitions
    bool include_Atomic_Source_term;
    int nptsx, nShells;
    bool bb_trans, fb_trans;
    bool include_HeII;

    // photon injection by decaying particle
    int type_dec, HFdens;
    int pi_energy_norm; // 0: Drho_rho_tot estimate simple;
                        // 1: Drho_rho_tot estimate jens
                        // 2: uses 'solve energetics' to get Drho_rho_tot estimate
                        //    (stimulated terms can be included there)

    bool pi_stim;       // 0: vacuum decay; 1: include CMB stimulated decay
    bool include_photon_injection_decay;
    double f_dec, x_dec, Gamma_dec, sig_dec, eps;

    // Cosmic string parameters
    double def_cs_injection;

    double Gmu;
    double cur;
    double cs_alpha;
    double gamma_grav;
    double gamma_gamma;

    //==================================================================================
    // default values set through constructor. This will do adiabatic heating case
    //==================================================================================
    initial_def_PDE_vars()
    {
        heating_mode=0;
        include_Hubble=1;
        emission_mode=0;
        exclude_CMB=0;
        include_Lyc_absorption=0;
        evolve_Xe=0;
        include_collisions=0;
        solve_Idc_integral=0;
        include_hubble_change=0;
        zlate=-1.0;
        //
        DN_N=Drho_rho=0.0;
        //
        f_ann=0.0;
        f_X=z_X=0.0;
        eps_soft=0.0;
        gamma=3.0;
        f_h=z_h=0; variable="redshift";
        //
        A0=2.207e-9, k0=0.05; nS=0.96; nrun=0.0; treatment="CKS";
        heating_file_name="./dQdz.dat";
        xinj=0.0;
        mu_in=0.0;
        mem_index_heating=-109;
        //
        include_Atomic_Source_term=0;
        nptsx=0; nShells=0;
        bb_trans=0; fb_trans=0;
        include_HeII=0;
        //
        include_photon_injection_decay=0;
        f_dec=x_dec=Gamma_dec=sig_dec=eps=0.0;
        type_dec = 0; HFdens=100;
        pi_energy_norm = 0;
        pi_stim = 0;
        //
        def_cs_injection=0.0;
        Gmu=0.0;
        cur=0.0;
        cs_alpha=0.0;
        gamma_grav=0.0;
        gamma_gamma=0.0;
    }

    //==================================================================================
    void create_sstring(std::ostringstream &str) const
    {
        //==============================================================================
        str << setfill('=') << setw(80) << "=" << endl;
        str << " initial_def_PDE_vars :: show()" << endl;
        str << setfill('=') << setw(80) << "=" << endl;
        //==============================================================================
        str << " heating_mode= " << heating_mode << endl;
        str << " include Hubble term= " << include_Hubble << endl;
        str << " emission/absorption mode= " << emission_mode << endl;
        str << " include Lyc absorption = " << include_Lyc_absorption << endl;
        str << " evolve Xe = " << evolve_Xe << endl;
        str << " include collisions = " << include_collisions << endl;
        str << " solve Idc integral = " << solve_Idc_integral << endl;
        str << " zlate = " << zlate << endl;
        //==============================================================================
        str << " f_h= " << f_h << " z_h= " << z_h << endl;
        str << " f_ann= " << f_ann << endl;
        str << " f_X= " << f_X << " z_X= " << z_X << endl;

        str << " A0= " << A0 << " k0= " << k0
            << " nS= " << nS << " nrun= " << nrun << endl;
        str << " treatment = " << treatment << endl;
        str << " heating_file_name = " << heating_file_name << endl;
        str << " xinj= " << xinj << " DN_N_inj= " << DN_N << endl;
        str << " mu_in= " << mu_in << endl;
        str << " mem_index_heating= " << mem_index_heating << endl;
        str << " eps_soft = " << eps_soft << endl;
        str << " gamma = " << gamma << endl;
        //==============================================================================
        str << " include Atomic Source term= " << include_Atomic_Source_term << endl;
        str << " nptsx= " << nptsx << " nShells= " << nShells << endl;
        str << " add bound-bound =" << bb_trans
            << " add free-bound =" << fb_trans << endl;
        str << " include He II =" << include_HeII << endl;
        //==============================================================================
        str << " include photon injection from decay = " << include_photon_injection_decay << endl;
        str << " photon injection type = " << type_dec << endl;
        str << " photon injection HFdens = " << HFdens << endl;
        str << " f_dec = " << f_dec << " x_dec = " << x_dec << " eps = " << eps << endl;
        str << " DN_N_dec = " << DN_N << " Drho_rho_dec = " << Drho_rho << endl;
        str << " Gamma_dec = " << Gamma_dec << " sig_dec = " << sig_dec << endl;
        str << " pi_energy_norm = " << pi_energy_norm << " pi_stim = " << pi_stim << endl;
        //==============================================================================
        str << " cosmic-string: module active = " << def_cs_injection << endl;
        str << " cosmic-string: Gmu = " << Gmu << endl;
        str << " cosmic-string: cur = " << cur << endl;
        str << " cosmic-string: cs_alpha = " << cs_alpha << endl;
        str << " cosmic-string: gamma_grav = " << gamma_grav << endl;
        str << " cosmic-string: gamma_gamma = " << gamma_gamma << endl;
        //==============================================================================
        str << endl;
    }

    //==================================================================================
    void show() const
    { std::ostringstream str; create_sstring(str); cout << str.str() << endl; }
};

//==================================================================================================
// structure with information relevant only to the def_PDE-part
//==================================================================================================
struct derived_def_PDE_vars
{
    // extra parameters for delta function energy release
    double sig_h, t_h, dz_h;

    // derived parameter decaying particle cases
    double t_X, Gamma_X;

    // derived parameter photon injection problems
    double Drho_rho_inj, sig_inj;

    // derived parameters for decaying particle photon injection
    double t_cosmic_in;   // cosmic time at starting redshift
    double t_cosmic_end;  // cosmic time at ending redshift
    double x_crit;        // critical frequency for following injection with PDE
    double z_crit;        // redshift at which x_dec_max == x_crit
    double finj, f_dm;
    double Dlnrho_finj1;  // Drho/rho|tot computed with solve energetics and finj=1
    double Gamma_norm;    // soft photon integral norm factor

    // for large distortion cases
    int mem_DH_H, mem_tz; // spline interpolation memory index (if set)
    double zu, zl;

    // Cosmic string derived params
    double zeta_rho_CS;
    double zeta_N_CS;
    double gamma_tot;
    double crit_cur;
    double omega_c_coef;

    RecPars RF_Settings;

    //================================================================================
    // default values set through constructors. This will do adiabatic heating case
    //================================================================================
    derived_def_PDE_vars()
    {
        sig_h=t_h=dz_h=0.0;
        t_X=Gamma_X=0.0;
        Drho_rho_inj=sig_inj=0.0;
        t_cosmic_in=0.0;
        t_cosmic_end=0.0;
        x_crit=1.0e-4;
        finj=f_dm=0.0;
        Dlnrho_finj1=1.0;
        Gamma_norm=1.0;
        mem_DH_H=mem_tz=-19;
        zu=zl=-1.0;

        zeta_rho_CS=0.0;
        zeta_N_CS=0.0;
        gamma_tot=0.0;
        crit_cur=0.0;
        omega_c_coef=0.0;
    }

    //================================================================================
    void create_sstring(std::ostringstream &str) const
    {
        str << setfill('=') << setw(80) << "=" << endl;
        str << " derived_def_PDE_vars :: show() derived parameters " << endl;
        str << setfill('=') << setw(80) << "=" << endl;
        str << " sig_h= " << sig_h << " t_h=" << t_h << " dz_h= " << dz_h << endl;
        str << " t_X= " << t_X << " Gamma_X= " << Gamma_X << endl;
        str << " Drho_rho_inj= " << Drho_rho_inj << " sig_inj= " << sig_inj << endl;
        str << " initial cosmic time = " << t_cosmic_in << endl;
        str << " ending cosmic time = " << t_cosmic_end << endl;
        str << " finj = " << finj << " f_dm = " << f_dm << endl;
        str << " Dlnrho_finj1 = " << Dlnrho_finj1 << endl;
        str << " Gamma_norm = " << Gamma_norm << endl;
        str << " x_crit= " << x_crit << " z_crit= " << z_crit << endl;
        str << " zeta_rho_CS= " << zeta_rho_CS << " zeta_N_CS= " << zeta_N_CS << endl;
        str << " gamma_tot= " << gamma_tot << " crit_cur= " << crit_cur << endl;
        str << " omega_c_coef= " << omega_c_coef << endl;
        RF_Settings.create_sstring(str);
        str << endl;
    }

    //================================================================================
    void show() const
    { std::ostringstream str; create_sstring(str); cout << str.str() << endl; }
};

//==================================================================================================
//
// structure with information relevant only to the def_PDE-part
//
//==================================================================================================
struct inputs_def_PDE
{
    initial_def_PDE_vars initial;
    derived_def_PDE_vars derived;

    //================================================================================
    void create_sstring(std::ostringstream &str) const
    {
        str << setfill('=') << setw(80) << "=" << endl;
        str << " inputs_def_PDE :: show()" << endl;
        str << setfill('=') << setw(80) << "=" << endl << endl;
        initial.create_sstring(str);
        derived.create_sstring(str);
        str << setfill('=') << setw(80) << "=" << endl << endl;
    }

    //================================================================================
    void show() const
    { std::ostringstream str; create_sstring(str); cout << str.str() << endl; }
};

//==================================================================================================
struct Frequency_functions_on_grid
{
    vector<double> exp_mx;         // == exp(-x)
    vector<double> one_m_exp_mx;   // == 1 - exp(-x)
    vector<double> n_plx;          // == n_pl(x) = 1/[exp(x)-1]
    vector<double> chi_x;          // == -n_pl(n_pl+1) = - exp(x)/[exp(x)-1]^2
    vector<double> xi_x;           // ==  2n_pl+1 = [exp(x)+1]/[exp(x)-1] = coth(x/2)
    vector<double> dlnxi_dx;       // == -2 n_pl(n_pl+1)/(2n_pl+1) = - 2 exp(-x)/[1-exp(-2x)]
    vector<double> Y;              // == x coth(x/2) - 4 == x xi_x - 4
    vector<double> G;              // == x exp(x)/[exp(x)-1]^2 == - x * chi_x

    Frequency_functions_on_grid(){}

    Frequency_functions_on_grid(const vector<double> &xa, bool exclude_CMB=0)
    {
        int np=xa.size();
        exp_mx  .resize(np);
        one_m_exp_mx.resize(np);
        n_plx   .resize(np);
        chi_x   .resize(np);
        xi_x    .resize(np);
        dlnxi_dx.resize(np);
        Y.resize(np);
        G.resize(np);

        //==========================================================================================
        // these are x-dependent functions that will remain the same for the whole computation
        //==========================================================================================
        for(int i=0; i<np; i++)
        {
            exp_mx  [i]=exp(-xa[i]);
            one_m_exp_mx[i]=one_minus_exp_mx(xa[i]);
            n_plx   [i]= exp_mx[i]/one_m_exp_mx[i];
            chi_x   [i]=-n_plx [i]/one_m_exp_mx[i];
            xi_x    [i]=(1.0+exp_mx[i])/one_m_exp_mx[i];
            dlnxi_dx[i]=-2.0*exp_mx[i] /one_minus_exp_mx(2.0*xa[i]);
            Y       [i]= xa[i] * xi_x[i] - 4.0;
            G       [i]=-xa[i] * chi_x[i];

            if(exclude_CMB) {
                chi_x[i]=dlnxi_dx[i]=0.0;
                xi_x[i]=1.0;
            }
        }
    }
};

//==================================================================================================
//
// run-flags
//
//==================================================================================================
struct define_PDE_runflags
{
    bool emission;
    bool escattering;
    bool add_nonlinear_terms;  // for non-linear terms in Dnx [SKA]

    //----------------------------------------------------------------------------------------------
    // use derivative extrapolation for upper boundary condition at low z [JC, Nov 2017]
    //----------------------------------------------------------------------------------------------
    bool derivative_extrapolation;

    //----------------------------------------------------------------------------------------------
    // these are settings for temperature evolution equation
    //----------------------------------------------------------------------------------------------
    bool include_distortion_Te_cooling, include_H_DCBR, rescale_Tg;
    bool coll_cooling;
    bool Lyc_cooling;

    bool include_Xi_Dn_coupling;

    // do not include boundary terms when doing PDE setup
    int buf;

    //----------------------------------------------------------------------------------------------
    // Atomic transition module parameters
    //----------------------------------------------------------------------------------------------
    int Atomic_approx;
    double z_crit_atomic;
    bool use_Xi_solutions;

    //----------------------------------------------------------------------------------------------
    // relativistic correction to electron temperature equation
    //----------------------------------------------------------------------------------------------
    bool include_rel_corrs;

    // default setting
    define_PDE_runflags()
    {
        emission=1;
        escattering=1;
        add_nonlinear_terms=0;

        derivative_extrapolation=1; // derivative extrapolation

        include_distortion_Te_cooling=1;
        include_H_DCBR=1;
        rescale_Tg=1;
        coll_cooling=0;
        Lyc_cooling=1;

        // settings for Jacobian matrix and population coupling
        include_Xi_Dn_coupling=1;

        // for compton scattering integrals
        buf=1;

        // Atomic transition module parameters
        Atomic_approx=1;
        z_crit_atomic=1.0e+6;
        use_Xi_solutions=0;

        // relativistic correction to electron temperature equation
        include_rel_corrs=0;
    }
};

//==================================================================================================
struct vars_PDE_def : Solution_Data
{
    bool inputs_set;
    inputs_def_PDE inputs;
    define_PDE_runflags runflags;

    //==============================================================================================
    // background cosmology object
    //==============================================================================================
    Cosmos *cosm;

    //==============================================================================================
    // information about state of the solution
    //==============================================================================================
    int nODE, nOAE, neq;                    // number of ODEs. Usually this is 1 or 4
    double Hz, Ne, NH, NHe, t_cos, dt_dz;
    double Np, NHI, Nb;
    double NHeI, NHeII, NHeIII;
    double Xe, Xp, XHeIII;            // XHI, XHeI & XHeII already available in Solution_Data
    double dtau_C_dt, dtau_C_dz, dyg_dlnz;
    double alpha_h, CV, lambda_h, dlambda_h_dThe;
    double convert_drhog_dz;
    double t_dec;                     // total elapsed time for decay (can include stimulated terms)

    // temperature variables
    double Tz, Tg, Te;                // Tz == TCMB(z) = T0*(1+z)
                                      // Tg == reference blackbody with Tref0 * (1+z)
                                      // Te == electron temperature
    double Tg_in, Tg_N_in, Tg_rho_in;
    double DTg_Tz_N_in, DTg_Tz_rho_in;
    double Th_z, Th_g, Th_e;
    double Tg_Tz, DT_Tg_shift_tot;

    // rho = Te/Tg and phi = 1/rho; Dphi = phi-1
    double rho, phi, Dphi, fe;        // Drho = rho - 1 available in Solution_Data
    double ye, Dye, ye_temp, Dye_temp, yg, yg_temp;

    double G31, DG31, G21, DG21, I4, DI4, Idc, DIdc;
    double H_DCBR, dH_DCBR_drho, rho_eq;

    //==============================================================================================
    // n_pl(x), exp(-x) etc
    //==============================================================================================
    Frequency_functions_on_grid Fx;

    //==============================================================================================
    // PDE discretization
    //==============================================================================================
    PDE_Stepper_Data PDE_D;

    //==============================================================================================
    // add Ci, Di for matter-photon emission processes to handle derivatives and integrals better
    //==============================================================================================
    vector<double> Asc, Bsc, Csc, Dsc, Esc, Fsc, fsc, Dsrc;
    vector<double> Gdc, Gbr, Gtot;
    vector<double> Cem, Dem, dCem_drho, dDem_drho, dCem_dXi, dDem_dXi, dCemtemp, dDemtemp;
    vector<double> Int_w, Int_wx2, Int_wx3;  // weights for energy and number density integrals

    //==============================================================================================
    // Gaunt factor data for passing on and avoiding updates
    //==============================================================================================
    vector<double> Cx_HI1s, Cx_HeI1s, Cx_HeII1s;
    vector<double> Dx_HI1s, Dx_HeI1s, Dx_HeII1s;

    // derivative terms with respect to Drho
    vector<double> dCx_HI1s_Drho, dCx_HeI1s_Drho, dCx_HeII1s_Drho;
    vector<double> dDx_HI1s_Drho, dDx_HeI1s_Drho, dDx_HeII1s_Drho;

    double dXHI1s_dz_phot, dXHeI1s_dz_phot, dXHeII1s_dz_phot;
    double dXHI1s_dz_phot_Drho, dXHeI1s_dz_phot_Drho, dXHeII1s_dz_phot_Drho;

    //==============================================================================================
    // for acoustic damping problem (Jan 2012)
    //==============================================================================================
    double Sac, SYSZ, SH, Sea, SE, yg1;
    vector<double> Gx, YSZx, Hx, Ex;

    //==============================================================================================
    // temporary data used in computation
    //==============================================================================================
    double rho_pre, z_pre, zdum, XHI_pre, XHeI_pre, XHeII_pre;
    double drho_dy_l, drho_dy_u;
    double b1s_HI, b1s_HeII;

    //==============================================================================================
    // default values
    //==============================================================================================
    vars_PDE_def() : Solution_Data()
    {
        nODE=nOAE=0;
        rho_pre=-1.0e+300;
        z_pre=XHI_pre=XHeI_pre=XHeII_pre=-1.0;
        inputs_set=0;
        dXHI1s_dz_phot=dXHeI1s_dz_phot=dXHeII1s_dz_phot=0.0;
        dXHI1s_dz_phot_Drho=dXHeI1s_dz_phot_Drho=dXHeII1s_dz_phot_Drho=0.0;
        Idc=I4_Int_pl; DIdc=0.0;
    }

    //==============================================================================================
    // initialization
    //==============================================================================================
    void init(double zs, double ze,
              Cosmos &cosm, inputs_def_PDE startup,
              double &Drho_rho, bool Sac_on, bool show_mess=0);

    vars_PDE_def(double zs, double ze,
                 Cosmos &cosm, inputs_def_PDE startup,
                 double &Drho_rho, bool Sac_on, bool show_mess=0)
    {
        vars_PDE_def();
        init(zs, ze, cosm, startup, Drho_rho, Sac_on, show_mess);
    }

    void init(const vector<double> &xa){ Solution_Data::init(xa); return; }
    void update_Solution(double z, const double *y);

    void initialize_x_vars(string mode, bool show_mess);
    void initialize_distortion();
    void reinitialize_vars_PDE_def_old(string mode, double zrein, vector<double> &ya, bool show_mess);
    void reinitialize_vars_PDE_def(string mode, double zrein, vector<double> &ya, bool show_mess);

    //==============================================================================================
    // interpolation functions (used in large energy release case)
    //==============================================================================================
    double calc_tz(double z);
    double calc_Hz(double z);

    //==============================================================================================
    // important functions for update
    //==============================================================================================
    void update_densities(double z, double XHI, double XHeI, double XHeII);
    void update_densities(double z);      // use internal XHI, XHeI & XHeII or cosmos if nODE==1
    void update_densities_cosm(double z); // use cosmology object to update
    void update_temperatures(double z, double Drho);
    void update_temperatures(double z);   // use stored Drho
    void update_ye(double z, double Dz);
    void update_DGi_Integrals();          // energy and number integrals
    void update_Grace_info();             // to pass on info to Grace
    void update_Gaunt_factors();

    //==============================================================================================
    // access some variables
    //==============================================================================================
    double Get_Te() const { return Te; }
    double Get_Tz() const { return Tz; }
    double Get_Tg() const { return Tg; }
    double Get_Te_Tg() const { return Get_Te()/Get_Tg(); } // == Te/Tg
    double Get_Tg_Tz() const { return Tg_Tz; }

    //==============================================================================================
    // integrals over numerical solution
    //==============================================================================================
    // fractional number density in current Dnx
    double Get_DG21_G21() const { return DG21/G21_Int_pl; }

    // fractional energy density in current Dnx
    double Get_DG31_G31() const { return DG31/G31_Int_pl; }

    //==============================================================================================
    // energy density contributions
    //==============================================================================================
    // total fractional energy density in current Dnx relative to final CMB
    double Get_Drho_rho() const
    { return pow(Get_Tg_Tz(), 4)*Get_DG31_G31(); }

    // fractional energy density in current distortion part relative to final CMB
    double Get_Drho_rho_d() const
    {
        double r=0.0;
        if(fabs(Get_DG21_G21())<1.0e-8) r=pow(Get_Tg_Tz(), 4)*(Get_DG31_G31()-4.0/3.0*Get_DG21_G21());
        else r=pow(Get_Tg_Tz(), 4)*(Get_DG31_G31()+1.0-pow(1.0+Get_DG21_G21(), 4.0/3.0));
        return r;
    }

    // fractional energy density in current temperature part relative to final CMB
    double Get_Drho_rho_T() const
    {
        double r=0.0;
        if(fabs(Get_DG21_G21())<1.0e-8) r=pow(Get_Tg_Tz(), 4)*4.0/3.0*Get_DG21_G21();
        else r=pow(Get_Tg_Tz(), 4)*(pow(1.0+Get_DG21_G21(), 4.0/3.0)-1.0);
        return r;
    }

    // effective chemical potential mu=(3 DE_E-4DN_N)/kappa^c
    double Get_mueff() const { return (3.0*Get_DG31_G31()-4.0*Get_DG21_G21())/kappa_Int_pl; }

    //==============================================================================================
    // effective temperature with respect to rho
    //==============================================================================================
    double Get_Tg_eff_rho() const { return Get_Tg()*pow(1.0+Get_DG31_G31(), 0.25); }

    double Get_DTg_Tg_eff_rho() const
    {
        double del=Get_DG31_G31();

        if(fabs(del) < 1.0e-4)
            return del/4.0*( 1.0-3.0/8.0*del*(1.0-7.0/12.0*del*(1.0-11.0/16.0*del)) );

        return pow(1.0+del, 0.25)-1.0;
    }

    double Get_DTg_eff_rho() const // JC mod May, 2015
    { return Get_Tg()*Get_DTg_Tg_eff_rho(); }

    //==============================================================================================
    // effective temperature with respect to N
    //==============================================================================================
    double Get_Tg_eff_N() const { return Get_Tg()*pow(1.0+Get_DG21_G21(), 1.0/3.0); }

    double Get_DTg_Tg_eff_N() const // JC mod May, 2015
    {
        double del=Get_DG21_G21();

        if(fabs(del) < 1.0e-4)
            return del/3.0*( 1.0-del/3.0*(1.0-5.0/9.0*del*(1.0-2.0/3.0*del)) );

        return pow(1.0+del, 1.0/3.0)-1.0;
    }

    double Get_DTg_eff_N() const // JC mod May, 2015
    { return Get_Tg()*Get_DTg_Tg_eff_N(); }

    //==============================================================================================
    // y-parameters
    //==============================================================================================
    double Get_ye() const { return ye; }             // == int The * Ne sigT c dt
    double Get_Dye() const { return Dye; }           // == int (The-Thg) * Ne sigT c dt
    double Get_yg() const { return yg; }             // == int Thg * Ne sigT c dt
    double Get_dyg_dlnz() const { return dyg_dlnz; } // == Thg * Ne sigT c / H
    double Get_Drhoe() const { return Drho; }        // JC mod Oct 14th, 2013: this is more accurate

    //==============================================================================================
    // densities
    //==============================================================================================
    double Get_Xe() const { return Xe; }
    double Get_Xp() const { return Xp; }
    double Get_XHI() const { return XHI; }
    double Get_XHeI() const { return XHeI; }
    double Get_XHeII() const { return XHeII; }
    double Get_XHeIII() const { return XHeIII; }

    double Get_Ne() const { return Ne; }
    double Get_Np() const { return Np; }
    double Get_NHI() const { return NHI; }
    double Get_NHeI() const { return NHeI; }
    double Get_NHeII() const { return NHeII; }
    double Get_NHeIII() const { return NHeIII; }

    double Get_XHI1s() const { return XHI; }
    double Get_XHeI1s() const { return XHeI; }
    double Get_XHeII1s() const { return XHeII; }
    double Get_NHI1s() const { return NHI; }
    double Get_NHeI1s() const { return NHeI; }
    double Get_NHeII1s() const { return NHeII; }

    //==============================================================================================
    // initial energy and number densities of photons etc
    //==============================================================================================
    double Get_Tg_in() const { return Tg_in; }
    double Get_Tg_rho_in() const { return Tg_rho_in; }
    double Get_Tg_N_in() const { return Tg_N_in; }
    double Get_DTg_Tz_rho_in() const { return DTg_Tz_rho_in; }
    double Get_DTg_Tz_N_in() const { return DTg_Tz_N_in; }
    double Get_DT_Tg_shift_tot() const { return DT_Tg_shift_tot; }

    double Get_DN_N_shift() const { return 3.0*Get_DT_Tg_shift_tot(); }
    double Get_Drho_rho_shift() const { return 4.0*Get_DT_Tg_shift_tot(); }
    double Get_DN_N_tot() const { return 3.0*Get_DT_Tg_shift_tot()+Get_DG21_G21(); }
    double Get_Drho_rho_tot() const { return 4.0*Get_DT_Tg_shift_tot()+Get_DG31_G31(); }

    // Ly-c net rate correction
    double Get_dXHI1s_dz_phot() const { return dXHI1s_dz_phot; }
    double Get_dXHeI1s_dz_phot() const { return dXHeI1s_dz_phot; }
    double Get_dXHeII1s_dz_phot() const { return dXHeII1s_dz_phot; }

    void show()
    {
        cout << " Densities at z= " << z << endl;
        cout << " XHI = " << XHI << " Xp = " << Xp << endl;
        cout << " XHeI = " << XHeI << " XHeII = " << XHeII << " XHeIII = " << XHeIII << endl;
        return;
    }
};

//==================================================================================================
//
// compute approximate y-parameter
//
//==================================================================================================
double compute_N_g(double Tg, double G21=2.404113806319189);
double compute_rho_g(double Tg, double G31=6.493939402266829);
double compute_Drho_rho(vars_PDE_def &DEF, double ze, double z);
// estimated change in Hubble. A more precise treatment is obtained using the energetics solver
double compute_DHz_Hz(vars_PDE_def &DEF, double ze, double z);

//==================================================================================================
// set initial data and functions and initial condition for Te
//==================================================================================================
void PDE_CODE_def_old(int neq, double z, vars_PDE_def &DEF, double *f, int col);
void PDE_CODE_def(int neq, double z, vars_PDE_def &DEF, double *f, int col);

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

void initialze_PDE_def_vars_CKS(vars_PDE_def &DEF, int mode,
                                const vector<double> &xa,
                                vector<double> &ya,
                                Cosmos &cosm, double zs, double ze,
                                double nS, double n_run,
                                double Drho_rho, bool show_mess=1);

void PDE_CODE_def_CKS(int neq, double z,
                      const vector<double> &xi,
                      vector<double> &yi,
                      double Drho,
                      vars_PDE_def &DEF,
                      double *f, int col);

//==================================================================================================
//
// Define ODE for problem of global energetics
//
//==================================================================================================
void fcn_jac_energy(int *neq, double *z, double *y, double *f, int col, void *p);
void fcn_jac_large_energy(int *neq, double *z, double *y, double *f, int col, void *p);
double compute_DH_H(double zn, const double *y, const vars_PDE_def &DEF, int i=-1);

//==================================================================================================
//
// For atomic emission routines
//
//==================================================================================================
void include_level_departure_on();
void include_level_departure_off();
void include_departure_BB_on();
void include_departure_BB_off();

namespace add_Lyc_absorption_functions
{
    double nu_ion_Lyc_HI();
    double nu_ion_Lyc_HeI();
    double nu_ion_Lyc_HeII();
}

void output_Lyc_info(ofstream &file, double z, const vars_PDE_def &V);

// decay times with stimulated terms
double t_dec_stim(double z, double xinj0, Cosmos &cosm);

//==================================================================================================
//
// solver for late evolution
//
//==================================================================================================
struct Distortion_solution
{
    double z;
    int nx;
    vector<double> x, Dn;

    void init(int nxv)
    {
        nx=nxv;
        x.resize(nx); Dn.resize(nx);
    }
};

//==================================================================================================
struct Solver_data_setup
{
    int npx;
    vector<double> x, npl, fsc;
    vector<double> G, Y, Bv;
    vector<vector<double> > fstim, expf, B;
    double wx3B, wx3YG, fe;

    string kernel;
    string tag;
    double kernel_eps;
    double znonrel;                 // use non-relativistic limit of temperature equation below

    Msc_representation_Te Msc_The;  // representation of scattering matrix for exact kernel

    vector<double> sigarr;

    double Th_old, Thg_old;         // to define thresholds for updating the matrix

    // scattering matrix (npx, npx) in explicit form
    vector<vector<double> > Msc;
    vector<Kernel_representation> KR;

    void allocate(int npx)
    {
        this->npx=npx;
        kernel="";

        x.resize(npx);
        npl.resize(npx);
        fsc.resize(npx);

        G.resize(npx); Y.resize(npx); Bv.resize(npx);
        fstim.resize(npx, vector<double>(npx, 0.0));
        expf.resize(npx, vector<double>(npx, 0.0));
        B.resize(npx, vector<double>(npx, 0.0));
        sigarr.resize(npx);
        Msc.resize(npx, vector<double>(npx, 0.0));

        Th_old=Thg_old=1.0e+30;
        kernel_eps=1.0e-8;
        znonrel=1.0e+4;
    }

    //================================================================================================
    // initialize structures
    //================================================================================================
    void init(const vector<double> &x,
              string kernel="SS_C",
              string tag="solution")
    {
        allocate(x.size());

        this->kernel=kernel;
        this->tag=tag;
        this->x=x;

        for(int i=0; i<npx; i++)
        {
            npl[i]=nbb_func(x[i]); // uses numerically stable version for 1/[exp(x)-1]

            double n1=nbbp1_func(x[i]); // == 1+npl
            G[i]=x[i]*npl[i]*n1;
            Y[i]=x[i]*(1.0+exp(-x[i]))/one_minus_exp_mx(x[i])-4.0;

            for(int j=0; j<npx; j++)
            {
                fstim[i][j]=nbbp1_func(x[j])/n1; // == (1+nplp)/(1+npl)
                expf[i][j]=exp(x[i]-x[j]);
                B[i][j]=G[i]*fstim[i][j]*(x[j]/x[i]-1.0);
            }
        }
    }

    Solver_data_setup(const vector<double> &x,
                      string kernel="SS_C",
                      string tag="solution")
    {
        init(x, kernel, tag);
    }

    Solver_data_setup(){};

    //================================================================================================
    // setup scattering matrix representation for exact kernel if requested
    //================================================================================================
    void prepare_Msc(double Themin, double Themax, const vector<double> &Int_wi)
    {
        return;
//
//        if(kernel!="exact-Msc") return;
//
//        cout << " prepare_Msc : setting up scattering matrix representation. " << endl;
//
//        Msc_The.init(x, Int_wi, Themin/1.01, Themax*1.01, 20, kernel_eps, 1.0e-6, -1, 0);
//
//        cout << " prepare_Msc : done. " << endl;
    }
};

void PDE_CODE_def(int neq, double z,
                  vars_PDE_def &DEF, Solver_data_setup &SD,
                  double *f, int col, string mode="PDE");
#endif

//==================================================================================================
//==================================================================================================
