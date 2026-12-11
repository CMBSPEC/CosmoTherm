//========================================================================================
// Author: Jens Chluba (May 2003)
// Last modification: March 2020
// CITA, University of Toronto
// All rights reserved.
//========================================================================================
// 03.03.2020: setup with Recfast++ v2.2 added. Functionality more limited though [JC]
// 19.05.2018: updated Recfast++ part with better parameter control [JC]
// 09.02.2018: initialization parameters now passed on as structure [JC]
// 10.01.2018: added DTe-function for high redshifts
// 04.12.2017: restructured Saha solution parts
// 16.05.2017: added sigT(z) to explicitly account for variations of fundamental constants
// 06.05.2017: added several useful cosmology functions [JC & Luke Hart]
// 22.07.2015: fixed Saha populations for helium (not used before...)
// 20.10.2014: added y-parameter of photon and electron temperature
// 18.06.2012: added possibility to set Hubble factor using external function pointer
// 08.06.2012: added possibility to load Hubble factor from some external table
// 15.10.2011: added simple routines needed to describe acoustic damping of modes
// 28.05.2008: set fac_mHemH in physical_consts.h to account for helium mass not being 4*mH (Wong et al 2008); only recombination-relevant variables changed

/**
 * @file Cosmos.h
 * @brief The background cosmological model that every physics module evolves against.
 *
 * Declares @ref Cosmos, the central object describing the homogeneous expanding
 * universe: its expansion rate H(z), energy densities, temperatures, and
 * (via a vendored Recfast++ tree) its recombination and ionization history. Nearly
 * every calculation in CosmoTherm takes @ref Cosmos by reference to ask "what is
 * the universe doing at redshift z?". Also declares @ref Cosmos_parameters, the
 * plain-value struct used to configure one, and @ref Hubble, a small helper for
 * supplying a non-standard expansion history.
 */

#ifndef COSMOS_H
#define COSMOS_H

#include <sstream>
#include <iomanip>
#include <iostream>
#include <cmath>
#include <string>
#include <vector>

#include "physical_consts.h"
#include "Recfast++.h"

using namespace std;

/**
 * @brief Holds a user-supplied H(z), used in place of the standard formula
 *        where one has been loaded into @ref Cosmos.
 *
 * By default @ref Cosmos works out H(z) from its density parameters. This small
 * helper lets you give it your own H(z) instead, either as a table of (z, H)
 * values (which it interpolates between) or as a function pointer. @ref Cosmos only
 * uses it where a value has been loaded and z is in range (checked by
 * check_limits()); outside that range it goes back to the standard formula.
 */
class Hubble
{

private:

    int mem_index_Hz;
    double zmax, zmin;
    double (* ext_Hptr)(const double *);

    bool loaded;
    bool pointer;

public:

    Hubble();                                                     ///< Construct empty: no H(z) supplied.
    Hubble(const vector<double> &z, const vector<double> &Hz);    ///< Construct from a table of (z, H) values (builds the interpolating spline).
    Hubble(double (* Hptr)(const double *));                      ///< Construct from a function pointer that returns H(z) directly.
    ~Hubble();                                                    ///< Destructor; frees the spline if one was built.

    void init(const vector<double> &z, const vector<double> &Hz); ///< Load an H(z) table (std::vector inputs) and build its interpolating spline.
    void init(const double *z, const double *Hz, const int nz);   ///< Load an H(z) table (raw arrays, length nz) and build its interpolating spline.
    void init(double (*Hptr)(const double *));                    ///< Set H(z) from a function pointer.
    void clear();                                                 ///< Discard any loaded H(z) and free the spline.

    bool check_limits(double z);                                  ///< True if a usable H(z) is available at redshift z (function pointer: any z; table: only within its range).

    double H(double z);                                           ///< Return the supplied H(z) at redshift z (spline interpolation, or the function pointer).
};


/**
 * @brief The cosmological parameters used to build a @ref Cosmos object.
 *
 * These are the inputs a user sets (typically from the `.ini` parameter file); the
 * constructor fills them with a standard flat-LCDM set. Everything else a
 * @ref Cosmos object provides (densities, temperatures, expansion rate) is worked out
 * from these. Recombination options live in the @c Rec member.
 */
struct Cosmos_parameters
{
    //================================================================================
    // usual cosmological parameters
    //================================================================================
    double h100;             ///< Hubble constant H0 in units of 100 km/s/Mpc.
    double T0;               ///< CMB temperature today [K].
    double Yp;               ///< Primordial helium mass fraction.
    double Nnu;              ///< Effective number of neutrino species.
    double Omega_m;          ///< Total-matter density parameter (Omega_cdm + Omega_b).
    double Omega_b;          ///< Baryon density parameter.
    double Omega_L;          ///< Dark-energy density parameter (if <= 0, set internally for a flat universe).
    double Omega_k;          ///< Curvature density parameter.
    double Fb;               ///< Baryon density enhancement factor.
    double sigma_b;          ///< Baryon density variance.
    bool Saha_recombination; ///< Use the Saha solution for the ionization history throughout, instead of solving the recombination problem (off by default; not set from a runfile key).

    //================================================================================
    // recombination specific for Recfast++
    //================================================================================
    RecPars Rec; ///< Recfast++ recombination settings (some are overwritten during @ref Cosmos initialisation).
    
    //================================================================================
    // default values set through constructor
    //================================================================================
    Cosmos_parameters()
    {
        h100=0.71; T0=2.726; Yp=0.24, Nnu=3.046;
        Omega_m=0.30, Omega_b=0.0224/(h100*h100), Omega_L=0.0; Omega_k=0.0;
        Fb=1.0; sigma_b=0.0;
        Saha_recombination=0;
    }
    
    //================================================================================
    // show parameters
    //================================================================================
    /// Append a human-readable summary of these parameters to @p str.
    void create_sstring(std::ostringstream &str, bool show_dPDE=1) const
    {
        str << setfill('=') << setw(80) << "=" << endl;
        str << " Cosmos_parameters :: show()" << endl;
        str << setfill('=') << setw(80) << "=" << endl;
        str << " Yp= " << Yp << " T0= " << T0 << endl;
        str << " Omega_m= " << Omega_m   << " Omega_b= " << Omega_b
            << " Omega_L= " << Omega_L   << " Omega_k= " << Omega_k
            << " Fb= " << Fb << " Neff= " << Nnu
            << " sigma_b = " << sigma_b << endl;
        if(Saha_recombination) str << " Will use Saha recombination history " << endl;
        str << " Hubble constant in units of 100 km s^-1 Mpc^-1: " << h100 << endl;
        
        Rec.create_sstring(str);
    }

    //================================================================================
    /// Print these parameters to the terminal.
    void show() const
    { std::ostringstream str; create_sstring(str); cout << str.str() << endl; }
};

/**
 * @brief The background (homogeneous, isotropic) cosmological model: CosmoTherm's
 *        description of the expanding universe.
 *
 * @ref Cosmos is built once from a @ref Cosmos_parameters set and then asked
 * throughout a run for the state of the universe at any redshift @c z. It provides:
 *
 * - **Expansion & time**: the Hubble rate H(), cosmological time t(), and expansion
 *   time t_exp(). A non-standard history can be supplied via init_Hubble().
 * - **Temperatures**: the CMB temperature TCMB() and its dimensionless form
 *   ThetaCMB() = k*Tg / (m_e c^2), plus the electron temperature Te().
 * - **Densities**: photon, baryon, matter and total energy densities, and the number
 *   densities of hydrogen, helium and free electrons (NH(), Ne(), Np(), ...).
 * - **Ionization history**: the free-electron fraction Xe() and level populations,
 *   worked out by a copied-in Recfast++ recombination code and stored as splines.
 *
 * Build one directly from parameters, or make an empty one and call init() later.
 * Because it is passed by reference into the physics modules (e.g.
 * Solve_Thermalization_Problem()), a single @ref Cosmos object defines the universe
 * the whole calculation shares.
 *
 * @note Values are stored in CosmoTherm's internal (mostly CGS) unit system; see the
 *       individual comments for the units they return.
 */
class Cosmos
{

private:
// --------------- Cosmology constants ------------

    double Nnu;                                 // number of neutrino species: 3
    double g_rel;                               // 1.0+3.0*(7.0/8.0)*pow(4.0/11.0, 4.0/3.0)
    double zsRe;                                // start recombination

    //====================================================================================
    // initial data to be set
    //====================================================================================
    double h100;                                // h=H0/100 km s^-1 Mpc^-1
    double T_CMB0;                              // Temperature of the CMB today in [K]
    double Y_p;                                 // Helium energy density
    double O_T;                                 // total energy density
    double O_mh2;                               // matter energy density
    double O_bh2;                               // baryon energy density
    double O_L;                                 // cosmological constant
    double Fb;                                  // baryon density enhancement
    double sigma_b;                             // baryon variance
    bool Saha_recombination;                    // use Saha solution

    //====================================================================================
    // dependent consts
    //====================================================================================
    double h2, H0;                              // Hubble constant today
    double rho_c, rho_g, rho_g_gr;              // gr cm^-3
    double O_Th2, O_kh2, O_Lh2, O_m, O_b, O_k;
    double T27, Theta_CMB0, Theta27;
    double O_g, O_gh2;                          // photon density
    double O_rel, O_relh2;                      // relativistic particle density
    double z_eq, t_eq;                          // Matter radiation equality (Wu 1995)
    double Nb0;                                 // Baryon number density today

    //====================================================================================
    // auxilliary variables
    //====================================================================================
    void set_initials(double Nnuval);

    //====================================================================================
    // auxilliary functions
    //====================================================================================
    void calc_dependent_consts();

    //====================================================================================
    // setup for Xe & X1s etc
    //====================================================================================
    CosmoPars CosmoRF;
    RecPars RecRF;

    int recombination_history(int nzpts, double zstart, double zend, RFSolution &RFSol);

    //====================================================================================
    // spline setup
    //====================================================================================
    int set_spline(int &memindex, int M,
                   const vector<double> &zGSL,
                   const vector<double> &YGSL,
                   string tag, bool preserve_shape=false);

    int calc_coeff_X_spline(int M, double zstart, double zend);

    int n_Xe;
    int memindex_Xe, memindex_dXe;
    int memindex_XHI, memindex_dXHI;
    int memindex_XHeI, memindex_XHeII;
    int memindex_rho;
    bool splines_are_charged;

    void check_splines();
    void clear_splines();
    double calc_spline(double z, int memindex);
    double calc_spline_log(double z, int memindex);
    //====================================================================================

    double RF_hPlanck, RF_kBoltz, RF_mElect; // local physical constants

    //====================================================================================
    // to load an external hubble function from a table (08.06.2012)
    //====================================================================================
    Hubble loaded_Hz;

    //====================================================================================
    // to set models for varying consts [JC]
    //====================================================================================
    double ascale, mscale, pval;

public:

    //====================================================================================
    // show cosmology parameters
    //====================================================================================
    void create_sstring(std::ostringstream &str) const
    {
        str << setfill('=') << setw(80) << "=" << endl;
        str << " Cosmos :: show()" << endl;
        str << setfill('=') << setw(80) << "=" << endl << endl;
        CosmoRF.create_sstring(str);
        RecRF.create_sstring(str);
        str << setfill('=') << setw(80) << "=" << endl << endl;
    }

    //================================================================================
    void show() const
    { std::ostringstream str; create_sstring(str); cout << str.str() << endl; }

    //====================================================================================
    // Constructors and Destructors
    //====================================================================================
    Cosmos();                               ///< Default constructor; call init() before use.
    Cosmos(const Cosmos_parameters &pars);  ///< Construct and fully initialise from a parameter set.

    ~Cosmos();

    void init(const Cosmos_parameters &pars); ///< (Re)initialise the model from @p pars, computing all derived constants and recombination splines.

    void init_splines();                    ///< Build the cached ionization/temperature history splines (called by init()).

    //====================================================================================
    // to load an external hubble function from a table (08.06.2012)
    //====================================================================================
    void init_Hubble(const vector<double> &z, const vector<double> &Hz);
    void init_Hubble(const double *z, const double *Hz, const int nz);
    void init_Hubble(double (* Hptr)(const double *));
    void clear_Hubble(){ loaded_Hz.clear(); }

    //====================================================================================
    void display_cosmology();
    void dump_cosmology(string filename);

    const CosmoPars& Get_CosmoRF(){ return CosmoRF; }
    const RecPars& Get_RecRF(){ return RecRF; }

    double Get_h100() const { return h100;}
    double Get_Y_p() const { return Y_p;}
    double Get_Nnu() const { return Nnu;}
    //
    double Get_O_bh2() const { return O_bh2;}
    double Get_O_b() const   { return O_b;  }
    //
    double Get_O_DMh2() const { return O_mh2-O_bh2;}
    double Get_O_DM() const   { return O_m-O_b;    }
    //
    double Get_O_mh2() const { return O_mh2;}
    double Get_O_m() const   { return O_m;  }
    //
    double Get_O_Lh2() const { return O_Lh2;  }
    double Get_O_L() const   { return O_L;    }
    //
    double Get_O_g() const  { return O_g;   }
    double Get_O_rel() const  { return O_rel;   }
    double Get_rho_c() const { return rho_c; }
    double Get_rho_g() const { return rho_g; }
    double Get_T27()   const { return T27;   }
    double Get_T_CMB0() const{ return T_CMB0;}
    double Get_T_CMB0_eV() const{ return T_CMB0*const_kB/const_e;}

    //====================================================================================
    // CMB temperature
    //====================================================================================
    double TCMB(double z)    {return T_CMB0*(1.0+z);}   ///< CMB temperature at redshift @p z [K].
    double Ttoz(double T_g)  {return T_g/T_CMB0-1.0;}   ///< Inverse of TCMB(): redshift at which the CMB has temperature @p T_g.
    double Get_T_CMB_eV(double z) {return TCMB(z)*const_kB/const_e;}

    //====================================================================================
    // CMB temperature Theta = k Tg / me c^2
    //====================================================================================
    double ThetaCMB(double z){return Theta_CMB0*(1.0+z);}
    double Thetatoz(double Theta_g){return Theta_g/Theta_CMB0-1.0;}

    //====================================================================================
    // conversion Theta <--> Tg
    //====================================================================================
    double TtoTheta(double T_g)    {return const_kb_mec2*T_g;}
    double ThetatoT(double Theta_g){return Theta_g/const_kb_mec2;}

    double calc_Orel(double TCMB0, double Nnu, double h100)
    {
        double H0=100.0*h100*(1.0e+3*1.0e+2)/const_Mpc;
        double a=PI*PI/15.0*const_kB*TCMB0*pow(const_kB*TCMB0/(const_hbar*const_cl), 3)
                      /pow(const_cl, 2);          //photon energy density
        double b=3.0*pow(H0, 2)/(8.0*PI*const_G); //critical density
        return a/b*(1.0+Nnu*(7.0/8.0)*pow(4.0/11.0, 4.0/3.0));
    }

    //====================================================================================
    // compute Recfast system with a given initial solution at low z
    //====================================================================================
    int recombine_using_Recfast_system(int nzpts, double zi, double ze,
                                       double fDM, RFSolution &RFSol);

    //====================================================================================
    // Xe & X1s
    //====================================================================================
    double Xe_b(double z)              // this is Ne/Nb/[Ne(inf)/Nb(inf)] ~ Ne/Nb/(1-Yp/2)
    {
        if(z>=zsRe) return 1.0;
        // --- Xe (1-Y_p/2) =ne/nb ! but in recombination Xe=ne/nh
        // --> factor of (1.0-Y_p)/(1.0-Y_p/2.0)
        return (1.0-Y_p)/(1.0-Y_p/2.0*(2.0-1.0/fac_mHemH))*calc_spline_log(z, memindex_Xe);
    }

    double Xe_Seager(double z)
    {                                              // xe as given by Seager 2000. Xe=ne/nh
        if(z>=zsRe) return (1.0-Y_p/2.0*(2.0-1.0/fac_mHemH))/(1.0-Y_p);
        return calc_spline_log(z, memindex_Xe);
    }

    double dXe_dz_Seager(double z)
    {                                              // xe as given by Seager 2000. Xe=ne/nh
        if(z>=zsRe) return 0.0;
        return calc_spline(z, memindex_dXe);
    }

    double dXe_dt_Seager(double z)
    {                                              // xe as given by Seager 2000. Xe=ne/nh
        if(z>=zsRe) return 0.0;
        return -H(z)*(1.0+z)*calc_spline(z, memindex_dXe);
    }

    //====================================================================================
    // X1s = NH1s/NH
    //====================================================================================
    double dX1s_dz(double z)
    {
        if(z>=zsRe) return 0.0;
        return calc_spline(z, memindex_dXHI);
    }

    double dX1s_dt(double z)
    {
        if(z>=zsRe) return 0.0;
        return -H(z)*(1.0+z)*calc_spline(z, memindex_dXHI);
    }

    //====================================================================================
    // 30.06.2009 & Dec 2017 [JC]
    //====================================================================================
    // Xe^Saha during HeIII --> HeII recombination
    double SahaBoltz_HeIII(double T, double fE=1.0, double fm=1.0);
    // Xe^Saha during HeII  --> HeI  recombination
    double SahaBoltz_HeII(double T, double fE=1.0, double fm=1.0);

    double SahaBoltz_HeII1s(double T, double fE=1.0, double fm=1.0);
    double SahaBoltz_HeI1s(double T, double fE=1.0, double fm=1.0);
    double SahaBoltz_HI1s(double T, double fE=1.0, double fm=1.0);

    double XHeII1s(double z);
    double XHeI1s(double z);
    double X1s(double z);
    // correction to Saha problem
    double XeSaha_corr(double z, double fE=1.0, double fm=1.0);

    //====================================================================================
    // (approximate) free proton fraction from Recfast
    //====================================================================================
    double Xe(double z){ return Xe_Seager(z); }   ///< Free-electron fraction Ne/NH at redshift @p z (from the recombination history).
    double Xp(double z){ return 1.0-X1s(z);}      ///< Free-proton fraction (1 minus the fraction of hydrogen in the ground state).

    //====================================================================================
    // Te_Tg from Recfast
    //====================================================================================
    double Te_Tg(double z){ return z>=zsRe ? 1.0/(1.0+1.0/kappa_cool(z)):calc_spline(z, memindex_rho); }
    double Te(double z){return TCMB(z)*Te_Tg(z);}
    double dTe_dz(double z);
    // added 10.01.2018 [JC]
    double Ntot(double z){ return NH(z)*(1.0+fHe()+Xe(z)); } // Ntot = Ne + Np + NHI + helium
    double kappa_cool(double z){ return 8.0/3.0*sigT(z)*const_cl/H(z)*rho_g_1_cm3(z)*Ne(z)/Ntot(z); }
    double DTe_high(double z){return -TCMB(z)/(1.0+kappa_cool(z));}

    //====================================================================================
    // different number densities
    //====================================================================================
    double Nb(double z);                                                            // Nb==rho_b/mH
    double Ne(double z){return Xe_b(z)*(1.0-Y_p/2.0*(2.0-1.0/fac_mHemH))*Nb(z);}
    double N1s(double z){return X1s(z)*NH(z);}
    double NHeI1s(double z){return XHeI1s(z)*NH(z);}
    double NHeII1s(double z){return XHeII1s(z)*NH(z);}
    double NH(double z);                                                            // number density of hydrogen nuclei 1/cm^3
    double Np(double z){return Xp(z)*NH(z); }                                       // number density of free protons    1/cm^3
    //
    double NHe(double z){return Y_p/(4.0*fac_mHemH)*Nb(z);}                         // number density of helium nuclei   1/cm^3
    double NHeI(double z);                                                          // number density of HeI    1/cm^3
    double NHeII(double z);                                                         // number density of HeII   1/cm^3
    double NHeIII(double z);                                                        // number density of HeIII  1/cm^3
    double XHeIII(double z) { return NHeIII(z)/NH(z); }
    //
    double fHe(double Ypv){ return Ypv/(4.0*fac_mHemH)/(1.0-Ypv); }                 // nHe/nH
    double fHe()          { return fHe(Y_p); }                                      // nHe/nH
    //
    double rho_g_g_cm3(double zz){return rho_g*pow(1.0+zz, 4);}                     // photon energy density g/cm^3
    double rho_g_1_cm3(double zz){return rho_g_gr*pow(1.0+zz, 4);}                  // photon energy density 1/cm^3 (mec2)
    double n_gamma(double zz){return 2.0*1.20206*1.7595e+30*pow(ThetaCMB(zz), 3);}  // photon number density in 1/cm^3

    double rho_tot(double z){ return 3.0*pow(H(z), 2)/(8.0*PI*const_G); }           // total energy density g/cm^3
    double rho_tot_eV(double z){ return rho_tot(z)*const_me*1.0e+3/const_me_gr; }   // total energy density eV/cm^3

    //====================================================================================
    // Hubble parameter
    //====================================================================================
    double H(double z);   ///< Hubble expansion rate at redshift @p z [1/s], using an injected history if one was set via init_Hubble().

    //====================================================================================
    // different derivatives
    //====================================================================================
    double dt_dz(double z){ return -1.0/H(z)/(1.0+z);}
    double dz_dt(double z){ return -H(z)*(1.0+z);}

    //====================================================================================
    // expansion time
    //====================================================================================
    double t_exp(double z){ return  1.0/H(z); }

    //====================================================================================
    // cosmological time
    //====================================================================================
    double t(double z);
    double t_to_z(double t);

    //====================================================================================
    // times for energy exchange
    //====================================================================================
    double t_eg(double z){ return 1.0/(sigT(z)*const_cl*Ne(z));}                      // 1/(sigT ne c)
    double t_C(double z){ return t_eg(z);}                                            // 1/(sigT ne c)
    double t_K(double z){return t_eg(z)/(4.0*ThetaCMB(z));}                           // 1/(4 Theta sigT ne c)
    double dtau_C_dz(double z){ return dt_dz(z)/t_eg(z);}                             // dtau_C/dz
    double t_ep(double z);                                                            // Spitzer formula
    double tau_C(double z);                                                           // Thomson optical depth
    double g_visi(double z);                                                          // Thomson visibility fcn (LH 2017)
    double y_sc(double z);                                                            // Y scattering time measure (TK2022)

    //-----------------------------------------------------------------------------------
    // 16.05.2017: JC
    //-----------------------------------------------------------------------------------
    double sigT(double z);                                                            // to allow Thomson cross sec to vary
    void reset_sigT_function();                                                       // sigT(z)=sigT_0=const
    void set_sigT_function(double aS, double mS, double p);                           // to set models for varying consts

    //-----------------------------------------------------------------------------------
    // visibility with electron density fluctuations [05.01.2025: JC]
    //-----------------------------------------------------------------------------------
    /// Parameters of the small-scale electron-density fluctuations. (to be checked by Jens)
    struct Lambda_c_data
    {
        double zr;        ///< Reionization redshift.
        double Detac_kpc; ///< Coherence length of the fluctuations [kpc].
        double sigmae;    ///< RMS amplitude of the electron-density fluctuations.
    } Lambda_c_pars{0, 0, 0};
    void Set_Detac_sigmae2(double zr, double Detac_kpc, double sigmae);

    double Gamma_b(double z);
    double Detac_rs(double zr, double Detac_kpc);
    double Lambda_c(double zr, double Detac_kpc, double sigmae);
    double Lambda_c(double z, double zr, double Detac_kpc, double sigmae);
    double zeta_e(double z, double zr, double Detac_kpc, double sigmae);
    double Gamma_b_zeta_e(double z, double zr, double Detac_kpc, double sigmae);
    
    double dtau_e_dz(double z, double zr, double Detac_kpc, double sigmae);
    double tau_e(double z, double zr, double Detac_kpc, double sigmae);
    double g_visi_e(double z, double zr, double Detac_kpc, double sigmae);

    //====================================================================================
    // Integral^zh_z (1+z)^pow |dt_dz| dz
    //====================================================================================
    double E_Int(double zh, double z, double pow);

    //====================================================================================
    // functions to compute energy release caused by acoustic damping (added 06.05.2017, JC)
    //====================================================================================
    double eta(double z){ return const_cl*E_Int(1.0e+20, z, 1); }                     // conformal time
    double deta_dz(double z){ return -const_cl/H(z); }                                // d eta/ dz

    double Get_O_r() const  { return O_g*g_rel;   }
    double Get_H0() const  { return H0;   }

    double rho_rel(double z){return rho_c*O_g*g_rel*pow(1.0+z, 4); }                  // energy density of relativistic species g/cm^3
    double rho_gamma(double z){return rho_c*O_g*pow(1.0+z, 4); }                      // photon energy density g/cm^3
    double rho_Nu(double z){return rho_c*O_g*(g_rel-1.0)*pow(1.0+z, 4); }             // Neutrino energy density g/cm^3
    double rho_baryon(double z){return rho_c*O_b*pow(1.0+z,3); }                      // baryon energy density g/cm^3
    double rho_dm(double z){return rho_c*(O_m-O_b)*pow(1.0+z,3); }                    // dark matter energy density g/cm^3
    double rho_m(double z){return rho_c*O_m*pow(1.0+z,3); }                           // matter energy density g/cm^3

    double R_bg(double z){ return 3.0*rho_baryon(z)/4.0/rho_gamma(z); }               // 'baryon loading'
    double R_Nu(double z){ return rho_Nu(z)/rho_rel(z); }                             // 'Neutrino loading'
    double R_b(double z){ return rho_baryon(z)/rho_m(z); }                            // 'baryon fraction'
    double R_c(double z){ return rho_dm(z)/rho_m(z); }                                // 'CDM fraction'
    double c_s(double z){ return 1.0/sqrt(3.0*(1.0+R_bg(z))); }                       // 'sound speed' of photon + baryon fluid
    double c_sb(double z);                                                            // 'sound speed' of baryons
    double r_s(double z);                                                             // 'sound horizon'
    double r_s_kpc(double z) { return r_s(z)*1.0e+3/const_Mpc; }                      // 'sound horizon' in kpc
    double Nnu_func(double Rnu){ return 11.0/7.0*pow(22.0, 1.0/3.0)*Rnu/(1.0-Rnu); }  // 'Neff'

    double dtau_deta(double z){ return sigT(z)*Ne(z)/(1.0+z); }                       // 'dtau_deta'
    double k_D(double z);                                                             // 'damping wavenumber'
    double k_D_nopol(double z);                                                       // 'damping wavenumber'
    double k_lambda(double z);                                                        // 'damping wavenumber' for magnetic heating
    double dkm2_D_deta(double z);                                                     // eta-derivative of 1/kD^2
    double dkm2_D_dz(double z);                                                       // z-derivative of 1/kD^2
    double k_mfp(double z){ return sigT(z)*Ne(z)/(1.0+z); }                           // scale of comoving 'mean free path'
    double k_eq();                                                                    // k_eq=(2 Om H0^2 a0/aeq)^0.5
    double get_z_eq(){ return z_eq; }
    double get_t_eq(){ return t_eq; }
    double get_eta_eq(){ return eta(z_eq); }
    double get_eta_star(){ return 4.0/H0*pow(O_rel, 0.5)/O_m*const_cl; }
    double get_eta_lambda(){ return eta( pow(O_L/O_m, 1.0/3.0) - 1.0 ); }

    //====================================================================================
    // y-parameters && free-free functions
    //====================================================================================
    double y_gamma(double zlow, double zup);
    double y_elect(double zlow, double zup);
    double tau_ff(double x, double z);
    double tau_Lyc(double x, double z, double zs);  // between z and zs>z
    double tau_Lyc(double x, double z);             // between from z until z=0
    double tau_KN(double x, double z);
    double tau_KN_all(double x, double z);          // includes also bound electrons
    double compute_z_for_given_y(double y_val);
    double compute_x_abs(double z, double tauval=1.0);
    double compute_x_abs(double z, double xmin, double xmax, double tauval=1.0);
    double compute_z_abs(double x, double tauval=1.0);
    double compute_z_abs(double x, double zmin, double zmax, double tauval=1.0);
    double compute_x_h_low(double z);
    double compute_x_h_high(double z);
    // energy loss rates
    double compute_loss_Compton_Coll_ion(double z, double Emin, double Emax);
    double compute_photon_energy_non_thermal(double z, double Emin, double Emax);

    //====================================================================================
    // important integrals for photon injection and decay scenarios
    //====================================================================================
    double Drho_rho_dec_tot_int(double Gamma_dec, double zs, double ze);
    double Drho_rho_dec_tot_int(double Gamma_dec, double ze);
    double Drho_rho_dec_int(double Gamma_dec, double zs, double ze);
    double Drho_rho_dec_int(double Gamma_dec, double ze);

    //====================================================================================
    // plasma frequency and effective photon mass
    //====================================================================================
    double omega_Plasma_eV(double z);
    double x_Plasma(double z);
    double x_gamma(double z);

    double m_gamma_eV(double z);
    double m_gamma_eV(double z, double omega_phot_eV);
    double m2_gamma_eV(double z, double omega_phot_eV);
    
    double x_gamma_crit_H(double z);
    double x_gamma_crit(double z);
    double x_gamma_crit_res(double z, string selection="");
    
    double dm2_gamma_eV_dz(double z);
    double dm2_gamma_eV_dz(double z, double omega_phot_eV);
    double dln_m_gamma_eV_2_dz(double z);
    double dln_m_gamma_eV_2_dz(double z, double omega_phot_eV);

    double xi_e (double z);
    double lambda_0 (double z);
    double gamma_con_0 (double z, double eps, double md);
    double dlngamma_con_0_dlnz (double z, bool include_Xe_terms=1, bool include_He_terms=1, bool include_T_terms=1);

    vector<double> m_X_to_zcon  (double m_X, double omega_phot_eV);
    vector<double> m_X_to_zcon_x(double m_X, double x);
    double m_X_to_zcon(double m_X);

    //====================================================================================
    // Output function for ease of plotting
    //====================================================================================
    void output_json(string name);
};

#endif
