//==================================================================================================
//
// Purpose: Define Gaunt factors for Bremsstrahlung and Double Compton emission
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2011
// last modification   : Oct  2013
//
//==================================================================================================
// Aug  2nd 2018: added fail-safe for low temperature BR Gaunt-factors
// Jun 12th 2018: added high frequency cutoff for emission. This caused problems...
// Oct 29th 2013: implemented separate nr and relativistic Gaunt-factors
// Oct  8th 2013: included switches for relativistic corrections to Gaunt-factors

#include <iostream>
#include <string>
#include <fstream>
#include <cmath>
#include <vector>

#include "physical_consts.h"
#include "routines.h"
#include "Bremsstrahlung.h"
#include "Gaunt_factors.h"
#include "Gaunt_factor_th_interpolation.h"

using namespace std;

//==================================================================================================
// select versions for Gaunt-factors
//==================================================================================================
#define G0_rel
#define H_rel
#define BR_rel
//#define BR_non_rel_Burigana // switch between Draine and Burigana for non-relativitistic cases

//==================================================================================================
// high frequency cut-off to avoid numerical problems in exponential
//==================================================================================================
const double xmax_EM=1.50e+10;

//==================================================================================================
const double Gaunt_kappa_dc=4.0*const_alpha/(3.0*PI);
const double Gaunt_kappa_br=1.0/(2.0*PI)/sqrt(6.0*PI)*pow(const_lambdac, 3.0)*const_alpha;

//==================================================================================================
//
// only Double Compton emission
//
//==================================================================================================
double Gaunt_fac_DC_nr(double x, double Tg, double Te,
                       double Np, double NHeII, double NHeIII)
{
    if(x>xmax_EM*Te/Tg) return 0.0;
    
    double Th_g=const_kb_mec2*Tg;
    
    //==============================================================================================
    // normal DC Gaunt factor
    //==============================================================================================
    double G0=25.97575760907;
    return Gaunt_kappa_dc*Th_g*Th_g*G0;
}

double Gaunt_fac_DC(double x, double Tg, double Te,
                    double Np, double NHeII, double NHeIII)
{
    // assume xe ~ x
    if(x>xmax_EM*Te/Tg) return 0.0;
    
    double Th_e=const_kb_mec2*Te;
    double Th_g=const_kb_mec2*Tg;

    //==============================================================================================
    // Gaunt DC factors according to Burigana 1991
    //==============================================================================================
    double G0=25.97575760907;
//    double H =sqrt(exp_mx);
    double H = 1.0;
    
    //==============================================================================================
    // Gaunt DC factors according to Chluba & Sunyaev 2011
    //==============================================================================================
#ifdef G0_rel
    G0/=(1.0+14.16*Th_e);
#endif

#ifdef H_rel
    H=exp(-x)*(1.0+(3.0/2.0+(29.0/24.0+(11.0/16.0+5.0/12.0*x)*x)*x)*x);
#endif
    
    return Gaunt_kappa_dc*Th_g*Th_g*G0*H;
}

//==================================================================================================
//
// only Bremsstrahlung
//
//==================================================================================================
double Gaunt_nr(int Z, double xe, double Th_e)
{
#ifdef BR_non_rel_Burigana
    return Gaunt_nr_Burigana(Z, xe, Th_e);
#else
    return Gaunt_nr_Draine(Z, xe, Th_e);
#endif
}

double Gaunt_fac_BR_nr(double x, double Tg, double Te,
                       double Np, double NHeII, double NHeIII)
{
    if(x>xmax_EM*Te/Tg) return 0.0;
    
    double phi=Tg/Te;
    double xe=x*Tg/Te;
    double Th_e=const_kb_mec2*Te;
    
    // non-relativistic BR Gaunt factors from Burigana or Draine
    double G0=Gaunt_nr(1, xe, Th_e)*(Np+NHeII)+4.0*Gaunt_nr(2, xe, Th_e)*NHeIII;
    
    return Gaunt_kappa_br*G0*pow(phi, -3)*pow(Th_e,-3.5);
}

double Gaunt_fac_BR(double x, double Tg, double Te,
                    double Np, double NHeII, double NHeIII)
{
    if(x>xmax_EM*Te/Tg) return 0.0;
    
    double phi=Tg/Te;
    double xe=x*Tg/Te;
    double Th_e=const_kb_mec2*Te, G0;

#ifdef BR_rel
    if(Te>500.0 && xe>1.0e-4 && xe<20.0) G0=Gaunt_nr_Itoh(1, xe, Th_e)*(Np+NHeII)+4.0*Gaunt_nr_Itoh(2, xe, Th_e)*NHeIII;
    else G0=Gaunt_nr(1, xe, Th_e)*(Np+NHeII)+4.0*Gaunt_nr(2, xe, Th_e)*NHeIII;
#else // non-relativistic BR Gaunt factors from Burigana or Draine
    G0=Gaunt_nr(1, xe, Th_e)*(Np+NHeII)+4.0*Gaunt_nr(2, xe, Th_e)*NHeIII;
#endif
    //if(G0<0.0) cout << x << " " << x*Tg/Te << " " << Gaunt_nr(1, xe, Th_e) << " " << Gaunt_nr(2, xe, Th_e) << endl;
    return Gaunt_kappa_br*G0*pow(phi, -3)*pow(Th_e,-3.5);
}

//==================================================================================================
double Gaunt_fac_BR_brpack(double x, double Tg, double Te,
                           double Np, double NHeII, double NHeIII)
{
    if(x>xmax_EM*Te/Tg) return 0.0;
    
    double phi=Tg/Te;
    double xe=x*Tg/Te;
    double Th_e=const_kb_mec2*Te;
    
    double G1=Gaunt_th_interpolated(Th_e, xe, 1);
    double G2=Gaunt_th_interpolated(Th_e, xe, 2);
    double G0=G1*(Np+NHeII)+4.0*G2*NHeIII;
    
    return Gaunt_kappa_br*G0*pow(phi, -3)*pow(Th_e,-3.5);
}

//==================================================================================================
//
// Double Compton + Bremsstrahlung
//
//==================================================================================================
double Gaunt_fac_DC_BR_nr(double x, double Tg, double Te,
                          double Np, double NHeII, double NHeIII)
{
    return Gaunt_fac_DC_nr(x, Tg, Te, Np, NHeII, NHeIII)
          +Gaunt_fac_BR(x, Tg, Te, Np, NHeII, NHeIII);
}

double Gaunt_fac_DC_BR(double x, double Tg, double Te,
                       double Np, double NHeII, double NHeIII)
{
    return Gaunt_fac_DC(x, Tg, Te, Np, NHeII, NHeIII)
          +Gaunt_fac_BR(x, Tg, Te, Np, NHeII, NHeIII);
}

double Gaunt_fac_DC_BR_brpack(double x, double Tg, double Te,
                              double Np, double NHeII, double NHeIII)
{
    return Gaunt_fac_DC(x, Tg, Te, Np, NHeII, NHeIII)
          +Gaunt_fac_BR_brpack(x, Tg, Te, Np, NHeII, NHeIII);
}

//==================================================================================================
//==================================================================================================
