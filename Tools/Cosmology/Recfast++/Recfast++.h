//====================================================================================================================
// Author: Jens Chluba & Luke Hart
// First implementation: Oct 2010
// CITA, University of Toronto
// All rights reserved.
//====================================================================================================================
// 03.03.2020: fixed Saha solution with correct reduced mass
// 20.05.2018: all recombination settings are now centrally controlled (JC)
// 23.04.2018: added structures to controll all the parameters and data passed on
// 21.02.2018: added cosmic time setup for internal use and decaying particles
// 10.01.2018: compute better high-z Te solution (JC)
// 03.04.2017: added switches using Saha and changed redshift grid (JC)
// 04.01.2017: added new routines for separate H and HeI correction functions (LH)
// 05.12.2016: added dependence of Saha_HeIII on fundamental constants

//====================================================================================================================
//
// Main Recfast++ header with all required function to access recombination problem as standalone code or from
// CosmoRec. the solution to the RECFAST ODE-system is computed. Different driver routines are provided.
//
//--------------------------------------------------------------------------------------------------------------------
// important note: all free particle fractions are relative to the number oh hydrogen
// nuclei. I.e. xe=ne/nH, xp=np/nH etc.
//====================================================================================================================

#ifndef RECFAST_PP_H
#define RECFAST_PP_H

#define RECFASTPP_VERSION "Recfast++ v2.2"

#include <stdlib.h>
#include <iostream>
#include <vector>
#include <string>
#include <sstream>
#include <iomanip>

//#include "constants.Recfast.h"
#include "constants.CosmoRec.h" // atomic and physical constants consistent with CosmoRec/CosmoSpec

using namespace std;
using namespace RECFAST_physical_constants;
using namespace RECFAST_atomic_constants;

//====================================================================================================================
struct CosmoPars
{
    double Yp;               // Helium mass fraction
    double T0;               // Temperature of CMB at z=0
    double Omega_m;          // Omega matter
    double Omega_b;          // Omega Baryons
    double Omega_k;          // Omega Curvature
    double Omega_L;          // Omega Lambda
    double h100;             // Hubble constant in units of 100 km s^-1 Mpc^-1
    double Neff;             // effective number of neutrinos

    double Fb;               // baryon density enhancement
    double sigma_b;          // baryon density variance
    
    //========================================================================================
    // set default parameters
    //========================================================================================
    CosmoPars()
    {
        h100=0.71; T0=2.726; Yp=0.24, Neff=3.046;
        Omega_m=0.26, Omega_b=0.044, Omega_L=0.0; Omega_k=0.0;
        Fb=1.0; sigma_b=0.0;
    }
    
    //========================================================================================
    // show variables
    //========================================================================================
    void create_sstring(std::ostringstream &str, bool show_dPDE=1) const
    {
        str << setfill('=') << setw(80) << "=" << endl;
        str << " CosmoPars :: show()" << endl;
        str << setfill('=') << setw(80) << "=" << endl;
        str << " Yp= " << Yp << " T0= " << T0 << endl;
        str << " Omega_m= " << Omega_m   << " Omega_b= " << Omega_b
             << " Omega_L= " << Omega_L   << " Omega_k= " << Omega_k
             << " Neff= " << Neff << endl;
        str << " Hubble constant in units of 100 km s^-1 Mpc^-1: " << h100 << endl;
        str << " Fb = " << Fb << " sigma_b = " << sigma_b << endl;
        str << endl;
    }

    //========================================================================================
    void show() const
    { std::ostringstream str; create_sstring(str); cout << str.str() << endl; }
};

//====================================================================================================================
struct RecPars
{
    int verbosity;             // level of messages you will see
    int npts;                  // number of redshift points
    double zstart, zend;       // redshift range
    
    double A2s1s;              // Hydrogen 2gamma rate
    double F;                  // Recfast fudge factor
    bool include_CF;           // correction function switch
    double f_ann;              // annihilation cases
    double f_dec, Gamma_dec;   // decay cases
    double xinj0;              // injection frequency for estimate of heating efficiency

    string decay_scenario;     // "standard", "heating", "heating-stim" 
    
    double B0, nB;             // primordial magnetic fields
    bool turb, ambi;           // add turbulent decay and / or ambipolar diffusion
    bool KK_or_PF_Lorentz;     // KK or PF integral for Lorentz force
    
    double aS, mS, pS;         // alp/alp_r, me/me_r, power for (1+z)^p
    int RM;                    // mode
    
    //========================================================================================
    // reionization parameters
    //========================================================================================
    int reion_model;           // 0: none; 1: Poulin et al.; 2: JC
    int collisions;            // 0: none; 1: using JPFRM2015 rates; 2: Bell 1983

    //========================================================================================
    // parameters that are set internally (depending on runmode)
    //========================================================================================
    bool do_separate_H_He;     // boolean parameter for correction function settings
                               // 0 for the f_h+f_he [default]
                               // 1 for the new individual correction functions
                               // for variation of fundamental constants should set ==1

    bool eval_ion_Tr;          // boolean parameter for temperature evaluation of beta_phot
                               // 0: Photo-ionization with T=Te (Recfast default, incorrect)
                               // 1: T=Tg (phys.correct)
                               // for large heating (e.g., PMF and Decaying particles) set 1

    //========================================================================================
    // set default parameters
    //========================================================================================
    RecPars()
    {
        verbosity=0;
        npts=10000; zstart=2.5e+4; zend=0.001;
        A2s1s=8.22458;         // Recfast default value
        F=1.14;
        include_CF=1;
        f_ann=0.0;
        f_dec=0.0; Gamma_dec=0.0; xinj0=1.0;
        decay_scenario="standard";
        B0=nB=0.0; turb=ambi=0; KK_or_PF_Lorentz=0;
        aS=mS=1.0; pS=0.0; RM=0;
        do_separate_H_He=eval_ion_Tr=0;
        reion_model=0;
        collisions=0;
    }
    
    //========================================================================================
    // show variables
    //========================================================================================
    void create_sstring(std::ostringstream &str, bool show_dPDE=1) const
    {
        str << setfill('=') << setw(80) << "=" << endl;
        str << " RecPars :: show()" << endl;
        str << setfill('=') << setw(80) << "=" << endl;
        str << " Recombination verbosity = " << verbosity << endl;
        str << " zstart = " << zstart << " zend = " << zend << " npts= " << npts << endl;
        str << " Hydrogen 2gamma rate = " << A2s1s << endl;
        str << " Recfast fudge F = " << F << endl;
        str << " Include correction function: " << include_CF << endl;
        str << " f_ann = " << f_ann << endl;
        str << " f_dec = " << f_dec << " Gamma_dec = " << Gamma_dec << " xinj0= " << xinj0 << endl;
        str << " scenario = " << decay_scenario << endl;
        str << " B0 = " << B0 << " nB = " << nB << endl;
        str << " turb = " << turb << " ambi = " << ambi << endl;
        str << " KK_or_PF_Lorentz = " << KK_or_PF_Lorentz << endl;
        str << " alp/alp_r = " << aS << " me/me_r = " << mS << " power for (1+z)^p = " << pS << endl;
        str << " mode for variation of constants: " << RM << endl;
        str << " do separate H and He correction function: " << do_separate_H_He << endl;
        str << " evaluate beta(T=Tr): " << eval_ion_Tr << endl;
        str << " reion_model= " << reion_model << " collisions = " << collisions << endl;
        str << endl;
    }

    //========================================================================================
    void show() const
    { std::ostringstream str; create_sstring(str); cout << str.str() << endl; }
};

//====================================================================================================================
struct RFSolution
{
    int nz;
    vector<double> za;
    vector<double> XHI, XHII, dXHI, dXHII;
    vector<double> XHeI, XHeII, XHeIII, dXHeI, dXHeII, dXHeIII;
    vector<double> Xe, TM, dXe, dTM;
    
    RFSolution(){ clear(); }
    
    RFSolution(int nzv){ init(nzv); }
    
    void init(int nzv)
    {
        nz=nzv;
        za.resize(nz);
        XHI.resize(nz); XHII.resize(nz); dXHI.resize(nz); dXHII.resize(nz);
        XHeI.resize(nz); XHeII.resize(nz); XHeIII.resize(nz);
        dXHeI.resize(nz); dXHeII.resize(nz); dXHeIII.resize(nz);
        Xe.resize(nz); TM.resize(nz); dXe.resize(nz); dTM.resize(nz);
    }

    void clear()
    {
        nz=0;
        za.clear();
        XHI.clear(); XHII.clear(); dXHI.clear(); dXHII.clear();
        XHeI.clear(); XHeII.clear(); XHeIII.clear();
        dXHeI.clear(); dXHeII.clear(); dXHeIII.clear();
        Xe.clear(); TM.clear(); dXe.clear(); dTM.clear();
    }
    
    int Get_nz(){ return nz; }
};

//====================================================================================================================
// simple error message
//====================================================================================================================
void throw_error_RF(string funcname, string message, int k);

//====================================================================================================================
// compute ionization history like in Recfast-module
//====================================================================================================================
int Xe_frac(const CosmoPars &Cosmo, const RecPars &Rec, RFSolution &RFSol);

//====================================================================================================================
// to start computation with a given initial solution at low z. RFSol should contains the
// points at which the solution should be obtained and the initial values and derivatives
//====================================================================================================================
int Xe_frac_rescaled(const CosmoPars &Cosmo, const RecPars &Rec, RFSolution &RFSol);

//====================================================================================================================
// compute ionization history using Saha solutions only
//====================================================================================================================
int Xe_frac_Saha(const CosmoPars &Cosmo, const RecPars &Rec, RFSolution &RFSol);

#endif
//====================================================================================================================
//====================================================================================================================
