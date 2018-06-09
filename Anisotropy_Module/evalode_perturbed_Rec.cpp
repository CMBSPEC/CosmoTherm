//================================================================================================================
// Authors: Jens Chluba & Andrea Ravenni
//================================================================================================================

#include <cmath>
#include <iostream>
#include <cstdlib>
#include <vector>

#include "Definitions.h"
#include "physical_consts.h"
#include "evalode_perturbed_Rec.h"

using namespace std;

//================================================================================================================
// Global Variables
//================================================================================================================
bool eval_ion_Tr=1;

//================================================================================================================
// Define physical constants. Here we use MKS definitions throughout.
//================================================================================================================
const double AN_cLight   =2.99792458E+08;      // Speed of light [m/s]
const double AN_hPlanck  =6.62606876E-34;      // Planck constant [Js]
const double AN_kBoltz   =1.3806503E-23;       // Boltzman constant [J/K]
const double AN_mElect   =9.10938188E-31;      // Electron mass [kg]

//================================================================================================================
const double AN_aRad   =4.0*5.670400e-8/AN_cLight; // radiation constant
const double AN_sigmaT =6.6524616e-29;             // Thomson cross section in m^2

//================================================================================================================
// two-photon transition rates
//================================================================================================================
// hydrogen
const double AN_Lam2s1sH=8.2206;  // H 2s-1s two photon rate in [s^-1] from Labzowsky 2005
// helium 2gamma rate
const double AN_Lam2s1sHe=51.3;     // HeI 2s-1s two photon rate in [s^-1]

//================================================================================================================
// transition wavelenght
//================================================================================================================
// hydrogen
const double AN_LyalphaH=1.215670e-07;  // H Lyman alpha wavelength in [m]
// helium
const double AN_LyalphaHe=5.843344e-08; // HeI 2^1p - 1^1s wavelength in [m]

//================================================================================================================
// energy values from Recfast v1.4
//================================================================================================================
// hydrogen
const double AN_L_H_ion   =1.096787737e+7;   // level for H ion. (in m^-1)
const double AN_L_H_alpha =8.225916453e+6;   // averaged over 2 levels

//================================================================================================================
// hydrogen
const double AN_EionH2s=(AN_L_H_ion-AN_L_H_alpha)*AN_cLight*AN_hPlanck; // H 2s ionization energy in [J]
const double AN_E2s1sH = AN_L_H_alpha*AN_cLight*AN_hPlanck;             // H 2s energy from 1s in [J]

// helium
const double AN_EionHe2s=6.363254e-19;  // HeI 2s ionization energy in [J]
const double AN_E2s1sHe=3.30301387e-18; // HeI 2s energy from 1s^2 in [J]
const double AN_E2p2sHe=9.64908313e-20; // HeI 2p - 2s energy difference in [J]

namespace AN_Recombination
{
//================================================================================================================
// Boltzmann factor
//================================================================================================================
double Boltzmann(double gj, double gi, double E, double T )
{ return max(1.0e-300, ( (gj/gi) * exp(-E/(AN_kBoltz*T)) )); }

//================================================================================================================
// Saha-Boltzmann factor for detailed balance relations
//================================================================================================================
double SahaBoltz(double gi, double gc, double ge, double E_ion, double T)
{
    double c1 = (AN_hPlanck/(2.0*PI*AN_mElect)) * (AN_hPlanck/AN_kBoltz);
    return (ge * gi/(2.0*gc) * pow(c1, 1.5) * pow(T, -1.5)
               * exp(min(680.0, E_ion/(AN_kBoltz*T))) );
}

//================================================================================================================
// case B recombination rate for Hydrogen (in m^3 / s) including fudge factor [F~1.14]
//================================================================================================================
double alphaH_func(double TM)
{
  double a1 = 4.309, a2 = -0.6166, a3=0.6703, a4=0.5300, t=TM/1.0e+4;
  return 1.14 * a1*1.0e-19*pow(t, a2)/(1.0+a3*pow(t, a4));
}

//----------------------------------------------------------------------------------------
// photo-ionization rate HI where T=TM or Tr depending on the setting of 'eval_ion_Tr'
//----------------------------------------------------------------------------------------
double betaH_func(double T)
{ return alphaH_func(T)/SahaBoltz(2.0, 1.0, 1.0, AN_EionH2s, T); }

//================================================================================================================
// case B recombination rate for neutral Helium (in m^3 / s)
//================================================================================================================
double alphaHe_func(double TM)
{
  double a1 = pow(10.0, -16.744), a2 = 0.711, T0=3.0, T1=pow(10.0, 5.114);
  double sqrt_TMT0=sqrt(TM/T0), sqrt_TMT1=sqrt(TM/T1); 
  return a1/(sqrt_TMT0*pow(1.0+sqrt_TMT0, 1.0-a2)*pow(1.0+sqrt_TMT1, 1.0+a2));
}

//----------------------------------------------------------------------------------------------------------------
// photo-ionization rate HeI where T=TM or Tr depending on the setting of 'eval_ion_Tr'
//----------------------------------------------------------------------------------------------------------------
double betaHe_func(double T)
{ return alphaHe_func(T)/SahaBoltz(1.0, 2.0, 1.0, AN_EionHe2s, T); }
}

using namespace AN_Recombination;

//----------------------------------------------------------------------------------------------------------------
// Saha solutions
//----------------------------------------------------------------------------------------------------------------
double SahaBoltz_Xe_HeI(double T, double fHe, double Xe, double NH)
{
    double AN_EionHeI  =3.93933e-18;         // HeI ionization energy in [J]
    double AN_EionHeII =4.0*const_EH_inf_ergs*1.0e-7/(1.0+const_me_malp);
    
    double c1 = 2.0*PI*AN_mElect*AN_kBoltz*T/(AN_hPlanck*AN_hPlanck);
    double NHm3=NH*1.0e+6;
    double gHeI  = 4.0*pow(c1, 1.5)*exp(-AN_EionHeI /(AN_kBoltz*T))/NHm3;
    double gHeII =     pow(c1, 1.5)*exp(-AN_EionHeII/(AN_kBoltz*T))/NHm3;
    double XHeI1s=fHe*Xe*Xe/(gHeI*(Xe+gHeII)+Xe*Xe);
    
    return fHe-XHeI1s;
}

double SahaBoltz_Xe_HI(double T, double fHe, double Xe, double NH)
{
    // HeI ionization energy in [J]
    //double AN_EionHI   =2.17869e-18;
    double AN_EionHI   =const_EH_inf_ergs*1.0e-7/(1.0+const_me_mp);
    
    double c1 = 2.0*PI*AN_mElect*AN_kBoltz*T/(AN_hPlanck*AN_hPlanck);
    double NHm3=NH*1.0e+6;
    double g = pow(c1, 1.5)*exp(-AN_EionHI/(AN_kBoltz*T))/NHm3;
    double X1s=Xe/(Xe+g);
    
    return 1.0-X1s;
}

//================================================================================================================
// evaluation of Recfast-system
//================================================================================================================
void evaluate_Recfast_System(double z, double Hz, double NH, double fHe, double TR,
                             double y[], double fvec[], int n)
{
    //====================================================================================
    // standard variables
    //====================================================================================
    double xe, xp, xHep, nH1, nHe1;
    double TM, Comp;
    
    double alphaH, betaH;    // recombination and photo-ionization rates
    double alphaHe, betaHe;  // recombination and photo-ionization rates
    double BH, BHe, BHe2p2s; // Boltzmann and detailed balance factors
    
    double KH, KHe;          // Sobolev-terms for helium and hydrogen Ki = tauS/(A1g NH1).
                             // This is related to the effective Lyman-alpha transition
                             // rate A1g_eff = PS A1g as Ki ~ (A1g_eff NH1)^-1

    double CH, CHe;          // Peebles inhibition factors for HeI & HI
    
    //====================================================================================
    // set variables
    //====================================================================================
    NH*=1.0e+6;  // convert to m^-3
    xHep = y[0];
    xp   = y[1];
    TM   = y[2];
    xe   = xp+xHep;
    
    nH1  = NH*(1.0-xp);
    nHe1 = NH*(fHe-xHep);
    
    //====================================================================================
    // Compton-cooling term
    //====================================================================================
    Comp = 8.0*AN_sigmaT*AN_aRad*pow(TR, 4)/(3.0*Hz*(1.0+z)*AN_mElect*AN_cLight);

    //====================================================================================
    // H recombination coefficient (including fugde-factor F~1.14)
    //====================================================================================
    alphaH = alphaH_func(TM);

    //====================================================================================
    // He recombination coefficient
    //====================================================================================
    alphaHe = alphaHe_func(TM);

    //====================================================================================
    // photo-ionization rates and Boltzmann factors
    //====================================================================================
    if(eval_ion_Tr) // should be evaluated at T=TR to be physically consistent!
    {
        BH  = Boltzmann(1.0, 1.0, AN_E2s1sH,  TR);
        betaH  = betaH_func(TR);

        BHe = Boltzmann(1.0, 1.0, AN_E2s1sHe, TR);
        // energy levels of HeI 2s and 2p differ -> 2. boltzmann factor
        BHe2p2s = 1.0/Boltzmann(1.0, 1.0, AN_E2p2sHe, TR);
        betaHe  = betaHe_func (TR);
    }
    else // this is the usual (but incorrect) evaluation that Recfast would do T==TM
    {
        BH  = Boltzmann(1.0, 1.0, AN_E2s1sH,  TM);
        betaH  = betaH_func (TM);

        BHe = Boltzmann(1.0, 1.0, AN_E2s1sHe, TM);
        // energy levels of HeI 2s and 2p differ -> 2. boltzmann factor
        BHe2p2s = 1.0/Boltzmann(1.0, 1.0, AN_E2p2sHe, TM);
        betaHe  = betaHe_func (TM);
    }
    
    //====================================================================================
    // Sobolev-terms for helium and hydrogen Ki = tauS/(A1g NH1) == lam^3/ [8 pi H]
    //====================================================================================
    KHe = pow(AN_LyalphaHe, 3)/(Hz*8.0*PI);
    KH  = pow(AN_LyalphaH , 3)/(Hz*8.0*PI);
    
    //====================================================================================
    // Inhibition factors for HeI & HI
    //====================================================================================
    CHe = (1.0+KHe*AN_Lam2s1sHe*nHe1*BHe2p2s)/(1.0+KHe*(AN_Lam2s1sHe+betaHe)*nHe1*BHe2p2s);
    CH  = (1.0+KH *AN_Lam2s1sH *nH1         )/(1.0+KH *(AN_Lam2s1sH +betaH )*nH1         );
    
    //====================================================================================
    // derivatives; 1 == He, 2 == H,  3 == TM, 4 == t_cos
    //====================================================================================
    fvec[0] = (alphaHe*xe*xHep*NH - betaHe*(fHe-xHep)*BHe)*CHe/((1.0+z)*Hz);
    fvec[1] = (alphaH *xe*xp  *NH - betaH *(1.0-xp  )*BH )*CH /((1.0+z)*Hz);
    fvec[2] = Comp*xe/(1.0+xe+fHe)*(TM-TR) + 2.0*TM/(1.0+z);

    if(z>=3500) fvec[0]=fvec[1]=0.0;
    
    return;
}

//================================================================================================================
// numerical derivatives
//================================================================================================================
inline double Num_df_dx_4point(const double &fp2, const double &fp1,
                               const double &fm1, const double &fm2,
                               const double &h)
{ return (8.0*(fp1-fm1)+fm2-fp2)/(12.0*h); }

void evaluate_Recfast_System_dyi(int col, double z, double Hz, double NH, double fHe, double TR,
                                 double y[], double fvec[], int n)
{
    double eps=1.0e-8, y0=y[col], yr=(y0==0.0 ? 1.0 : y0);
    vector<double> fp2(n), fp1(n), fm1(n), fm2(n);
    
    y[col]=yr*(1.0+2.0*eps);
    evaluate_Recfast_System(z, Hz, NH, fHe, TR, y, &fp2[0], n);
    y[col]=yr*(1.0+eps);
    evaluate_Recfast_System(z, Hz, NH, fHe, TR, y, &fp1[0], n);
    y[col]=yr*(1.0-eps);
    evaluate_Recfast_System(z, Hz, NH, fHe, TR, y, &fm1[0], n);
    y[col]=yr*(1.0-2.0*eps);
    evaluate_Recfast_System(z, Hz, NH, fHe, TR, y, &fm2[0], n);

    // restore value
    y[col]=y0;
    
    // return evaluation
    for(int k=0; k<n; k++) fvec[k]=Num_df_dx_4point(fp2[k], fp1[k], fm1[k], fm2[k], yr*eps);
    
    return;
}

//================================================================================================================
// perturbed recombination equations
//================================================================================================================
void evaluate_Recfast_System_perturbed(double z, double Hz, double NH, double fHe, double TR,
                                       double delta_b, double delta_g,
                                       double y[], double fvec[], int n)
{
    vector<double> f0(n), f1(n);

    evaluate_Recfast_System(z, Hz, NH*(1.0+delta_b), fHe, TR*(1.0+delta_g/4.0), y, &f1[0], n);
    evaluate_Recfast_System(z, Hz, NH, fHe, TR, y, &f0[0], n);

    for(int k=0; k<n; k++) fvec[k]=f1[k]-f0[k];
    
    return;
}

//================================================================================================================
//================================================================================================================
