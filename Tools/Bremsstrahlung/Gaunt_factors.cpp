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
// Independent corrections to the soft limit and frequency dependence (Chluba & Sunyaev 2011).
// Scalar callers outside thermalization retain the original default prescription.
//--------------------------------------------------------------------------------------------------
static double DC_normalization(double Tg, double Te, bool G0_rel)
{
    const double Th_g=const_kb_mec2*Tg;
    double G0=25.97575760907;
    if(G0_rel) G0/=(1.0+14.16*(const_kb_mec2*Te));
    return Gaunt_kappa_dc*Th_g*Th_g*G0;
}

static double DC_H(double x)
{
    return exp(-x)*(1.0+(3.0/2.0+(29.0/24.0+(11.0/16.0+5.0/12.0*x)*x)*x)*x);
}

double Gaunt_fac_DC_nr(double x, double Tg, double Te,
                       double Np, double NHeII, double NHeIII)
{
    if(x>xmax_EM*Te/Tg) return 0.0;
    return DC_normalization(Tg, Te, false);
}

double Gaunt_fac_DC(double x, double Tg, double Te,
                    double Np, double NHeII, double NHeIII)
{
    if(x>xmax_EM*Te/Tg) return 0.0;
    return DC_normalization(Tg, Te, true)*DC_H(x);
}

//==================================================================================================
void Gaunt_fac_DC_grid(const vector<double> &x, int nl, int nu, double Tg, double Te,
                       double fc, bool G0_rel, bool H_rel, vector<double> &Gdc)
{
    const double norm=DC_normalization(Tg, Te, G0_rel);
    const double xmax=xmax_EM*Te/Tg;
    for(int i=nl; i<nu; i++)
        Gdc[i]=x[i]>xmax ? 0.0 : fc*(norm*(H_rel ? DC_H(x[i]) : 1.0));
}

//==================================================================================================
//
// only Bremsstrahlung
//
//==================================================================================================
double Gaunt_fac_BR_nr(double x, double Tg, double Te,
                       double Np, double NHeII, double NHeIII)
{
    if(x>xmax_EM*Te/Tg) return 0.0;
    
    double phi=Tg/Te;
    double xe=x*Tg/Te;
    double Th_e=const_kb_mec2*Te;
    
    // Non-relativistic BR Gaunt factors from Draine
    double G0=Gaunt_nr_Draine(1, xe, Th_e)*(Np+NHeII)+4.0*Gaunt_nr_Draine(2, xe, Th_e)*NHeIII;
    
    return Gaunt_kappa_br*G0*pow(phi, -3)*pow(Th_e,-3.5);
}

static bool use_Itoh(double Te, double xe)
{
    return Te>500.0 && xe>1.0e-4 && xe<20.0;
}

double Gaunt_fac_BR(double x, double Tg, double Te,
                    double Np, double NHeII, double NHeIII)
{
    if(x>xmax_EM*Te/Tg) return 0.0;
    
    double phi=Tg/Te;
    double xe=x*Tg/Te;
    double Th_e=const_kb_mec2*Te, G0;

    if(!use_Itoh(Te, xe)) return Gaunt_fac_BR_nr(x, Tg, Te, Np, NHeII, NHeIII);
    G0=Gaunt_nr_Itoh(1, xe, Th_e)*(Np+NHeII)+4.0*Gaunt_nr_Itoh(2, xe, Th_e)*NHeIII;
    return Gaunt_kappa_br*G0*pow(phi, -3)*pow(Th_e,-3.5);
}

//==================================================================================================
void Gaunt_fac_BR_grid(const vector<double> &x, int nl, int nu, double Tg, double Te,
                       double Np, double NHeII, double NHeIII, vector<double> &Gbr)
{
    const double Th_e=const_kb_mec2*Te;
    const double phi_m3=pow(Tg/Te, -3), Th_m35=pow(Th_e, -3.5);

    int i=nl;
    while(i<nu)
    {
        // Use Gbr as workspace for xe over the Itoh range.
        const int first=i;
        for(; i<nu; i++)
        {
            double xe=x[i]*Tg/Te;
            if(!use_Itoh(Te, xe)) break;
            Gbr[i]=xe;
        }
        if(first<i)
        {
            Gaunt_nr_Itoh_grid(i-first, &Gbr[first], Th_e, Np+NHeII, NHeIII);
            for(int k=first; k<i; k++) Gbr[k]=Gaunt_kappa_br*Gbr[k]*phi_m3*Th_m35;
        }
        else
        {
            Gbr[i]=Gaunt_fac_BR_nr(x[i], Tg, Te, Np, NHeII, NHeIII);
            i++;
        }
    }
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
