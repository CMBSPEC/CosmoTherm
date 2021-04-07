//========================================================================================================
// Author: Jens Chluba & Luke Hart
// First implementation: Oct 2010
// CITA, University of Toronto
// All rights reserved.
//========================================================================================================
// 05.12.2016: added parameter to include ~(1+z)^p variations
// 01.12.2016: added parameters for variation of alpha and me [LH]
// 10.10.2014: added magnetic field heating parameters
// 23.07.2014: added possiblity to explicitly set HI A2s1s rate

#ifndef RECFAST_CONSTANTS_H
#define RECFAST_CONSTANTS_H

//========================================================================================================
// Macro for value of PI
//========================================================================================================
#ifndef  RF_PI
#define  RF_PI 3.1415926535897932
#endif

//--------------------------------------------------------------------------------------------------------
// physical constants consistent with CosmoRec values
//--------------------------------------------------------------------------------------------------------
namespace RECFAST_physical_constants
{
    //====================================================================================================
    // Define physical constants. Here we use MKS definitions throughout.
    //====================================================================================================
    const double RF_cLight  =2.99792458E+08;       // Speed of light [m/s]
    const double RF_hPlanck =6.62606896E-34;       // Planck constant [Js]
    const double RF_kBoltz  =1.3806504E-23;        // Boltzman constant [J/K]
    const double RF_mElect  =9.10938215E-31;       // Electron mass [kg]

    //====================================================================================================
    const double RF_amu     = 1.660538782e-24;     // gr  | NIST 2008, error 5.0e-8 
    const double RF_mH_gr   = 1.0078250321*RF_amu; // Hydrogen mass in gr  | NIST 2010

    //====================================================================================================
    const double RF_mHatom = RF_mH_gr*1.0e-3;      // H atom mass   [kg] latest value

    //====================================================================================================
    const double RF_G      = 6.67428e-8*1.0e-3;    // Gravitational constant [N m^2/kg^2]
                                                   // new value from Scott/Wiki/NIST 2008

    //====================================================================================================
    const double RF_sigB   = 5.670400e-8;                   // J s^-1 m^-2 K^-4 | NIST 2008
    const double RF_aRad   = 4.0*RF_sigB/RF_cLight;         // radiation constant
    const double RF_R_me   = 2.8179402894e-15;              // m | NIST 2008
    const double RF_sigmaT = 8.0*RF_PI/3.0*RF_R_me*RF_R_me; // Thomson cross section in m^2

    //====================================================================================================  
    // Mega-parsec
    //====================================================================================================  
    const double RF_Mpc     =3.08568025e+22;       // in meters; June 2010; from web
}

//--------------------------------------------------------------------------------------------------------
// atomic constants consistent with CosmoRec/CosmoSpec values
//--------------------------------------------------------------------------------------------------------
namespace RECFAST_atomic_constants
{
    using namespace RECFAST_physical_constants;

    //====================================================================================================
    // two-photon transition rates
    //====================================================================================================  
    // hydrogen
    //const double RF_Lam2s1sH=8.2206;  // H 2s-1s two photon rate in [s^-1] from Labzowsky 2005
    //const double RF_Lam2s1sH=8.22458; // H 2s-1s two photon rate in [s^-1] (old Recfast value)
    extern double RF_Lam2s1sH;
    
    //====================================================================================================
    // helium 2gamma rate
    //====================================================================================================
    //const double RF_Lam2s1sHe=52.607; // HeI 2s-1s two photon rate in [s^-1] from Labzowsky 2005
    const double RF_Lam2s1sHe  =51.3;   // HeI  2s-1s two photon rate in [s^-1]
    const double RF_Lam2s1sHeII=526.57; // HeII 2s-1s two photon rate in [s^-1]

    //====================================================================================================
    // mass ratios and Ryberg constant
    //====================================================================================================
    const double RF_me_mp   = 5.4461702177e-4;     // --  | NIST 2008, error 4.3e-10, old: --
    const double RF_malp_mp = 3.97259968951;       // -- | NIST 2008, error 1e-10, old: 4.0;
    const double RF_me_malp = RF_me_mp/RF_malp_mp; // --  | NIST 2008, error 4.2e-10, old: me_mp/4.0;
    const double RF_EH_inf  = 2.17987197e-18;      // J   | NIST 2008, error 5.0e-8, old: 2.1798719e-11;

    //====================================================================================================
    // 28.05.2008
    // This is an option which is included to account for the fact that
    // the helium mass is not 4*mH (Wong et al 2008).
    //====================================================================================================
    const double RF_mHe4_mH  = 3.97152594;         // ratio computed from NIST values
    const double RF_fac_mHemH=RF_mHe4_mH/4.0;      // Wong, Moss, Scott, 2008 --> helium mass is not 4*mH
    //const double RF_fac_mHemH=1.0;               // In this case helium mass is assumed to be 4*mH

    //====================================================================================================
    // level energies [exactly like in CosmoRec/CosmoSpec]
    //====================================================================================================
    // hydrogen
    const double RF_EionHI = RF_EH_inf/(1.0+RF_me_mp);       // HI ionization energy in [J]
    const double RF_EionH2s= RF_EionHI/4.0;                  // H 2s ionization energy in [J]
    const double RF_E2s1sH = RF_EionHI*3.0/4.0;              // H 2s energy from 1s in [J]
    
    // helium
    const double RF_EionHe2s=6.363224122721312e-19;          // HeI 2s ionization energy in [J]
    const double RF_EionHeI =3.939333361155514e-18;          // HeI ionization energy in [J]
    const double RF_EionHeII=4.0*RF_EH_inf/(1.0+RF_me_malp); // HeII ionization energy in [J]

    const double RF_E2s1sHe=RF_EionHeI-RF_EionHe2s;          // HeI 2s energy from 1s^2 in [J]
    const double RF_E2p2sHe=9.64907385952456e-20;            // HeI 2p - 2s energy difference in [J]

    //====================================================================================================
    // transition wavelength
    //====================================================================================================
    // hydrogen
    const double RF_LyalphaH =RF_hPlanck*RF_cLight/RF_E2s1sH;  // H Lyman alpha wavelength in [m]
    
    // helium
    const double RF_LyalphaHe=5.843343180891983e-08;           // HeI 2^1p - 1^1s wavelength in [m]
}

#endif
