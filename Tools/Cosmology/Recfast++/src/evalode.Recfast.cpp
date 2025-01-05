//========================================================================================
// Author: Jens Chluba & Luke Hart
// First implementation: Oct 2010
// CITA, University of Toronto
// All rights reserved.
//========================================================================================
// August  2018: added simple Reionization module
// May     2018: A2s1s control now as parameter that is passed on [JC]
// April   2018: restructured code variables and functions
// March   2017: added control over photoionization evaluation [JC]
// Oct-Dec 2016: added effects for variations of alpha and me/mp
// Oct 11  2014: added switch that allows to change T=TR instead of T=TM for beta_ion
// Oct 10  2014: added heating by magnetic fields

//========================================================================================
// This module contains the evaluation of the RECFAST ODE-system. The code was initially
// based on the C-version for RECFAST from Seager 1999
//========================================================================================

#include <cmath>
#include <iostream>
#include <cstdlib>
#include <vector>

#include "Recfast++.h"
#include "cosmology.Recfast.h"
#include "evalode.Recfast.h"
#include "DM_annihilation_decay.Recfast.h"
#include "Magnetic_fields.Recfast.h"
#include "Variation_constants.Recfast.h"
#include "Reionization.Recfast.h"
#include "Collisions.Recfast.h"

using namespace std;
using namespace Recfastpp_Cosmology;        // defined in cosmology.Recfast.h

//========================================================================================
// Global Variables; defined in Recfast++.h
//========================================================================================
RecPars RecVars;

double RECFAST_atomic_constants::RF_Lam2s1sH=8.22458;           // Recfast default value

void Set_evalode_Vars(const RecPars &RecInputs)
{ RecVars=RecInputs; RECFAST_atomic_constants::RF_Lam2s1sH=RecInputs.A2s1s;}

const RecPars& Get_evalode_Vars(){ return RecVars; }

//========================================================================================
// Boltzmann factor
//========================================================================================
double Boltzmann(double E, double T ){ return max(1.0e-300, exp(-E/(RF_kBoltz*T))); }

//========================================================================================
// Saha-Boltzmann factor for detailed balance relations
//========================================================================================
double SahaBoltz(double gi, double gc, double E_ion, double mu_red, double T)
{
    double qe = pow(2.0*RF_PI*RF_mElect*mu_red*RF_kBoltz*T/(RF_hPlanck*RF_hPlanck), 1.5);
    return gi/(2.0*gc) / qe * exp(min(680.0, E_ion/(RF_kBoltz*T)));
}

//========================================================================================
// case B recombination rate for Hydrogen (in m^3 / s) including fudge factor [F~1.14]
//========================================================================================
double alphaH_func(double TM)
{
  double a1 = 4.309, a2 = -0.6166, a3=0.6703, a4=0.5300, t=TM/1.0e+4;
  return RecVars.F * a1*1.0e-19*pow(t, a2)/(1.0+a3*pow(t, a4));
}

//----------------------------------------------------------------------------------------
// photo-ionization rate HI where T=TM or Tr depending on the setting of 'eval_ion_Tr'
//----------------------------------------------------------------------------------------
double betaH_func(double T)
{ return alphaH_func(T)/SahaBoltz(2.0, 1.0, RF_EionH2s, 1.0/(1.0+RF_me_mp), T); }

//========================================================================================
// case B recombination rate for neutral Helium (in m^3 / s)
//========================================================================================
double alphaHe_func(double TM)
{
  double a1 = pow(10.0, -16.744), a2 = 0.711, T0=3.0, T1=pow(10.0, 5.114);
  double sqrt_TMT0=sqrt(TM/T0), sqrt_TMT1=sqrt(TM/T1); 
  return a1/(sqrt_TMT0*pow(1.0+sqrt_TMT0, 1.0-a2)*pow(1.0+sqrt_TMT1, 1.0+a2));
}

//----------------------------------------------------------------------------------------
// photo-ionization rate HeI where T=TM or Tr depending on the setting of 'eval_ion_Tr'
//----------------------------------------------------------------------------------------
double betaHe_func(double T)
{ return alphaHe_func(T)/SahaBoltz(1.0, 2.0, RF_EionHe2s, 1.0/(1.0+RF_me_malp), T); }

//========================================================================================
// evaluation of Recfast-system
//========================================================================================
void evaluate_Recfast_System(double z, double y[], double fvec[], int n)
{
    if(n!=6) throw_error_RF("evaluate_Recfast_System", "check system", 1);
    
    //====================================================================================
    // standard variables
    //====================================================================================
    double xe, xHI, xHII, xHeI, xHeII, xHeIII;
    double nHI, nHII, nHeI, nHeII, nHeIII;
    double TR, TM, Comp;
    double Hz, t_cos;           // Hubble and cosmic time
    
    double nH, fHe;             // number of H nuclei and NHe/NH
    double alphaHI, betaHI;     // recombination and photo-ionization rates HI
    double alphaHeI, betaHeI;   // recombination and photo-ionization rates HeI
    double alphaHeII, betaHeII; // recombination and photo-ionization rates HeII
    double BHI;                 // Boltzmann factor for HI
    double BHeI, BHeIps;        // Boltzmann and detailed balance factors for HeI
    double BHeII;               // Boltzmann factor for HeII

    double KHI, KHeI, KHeII;    // Sobolev-terms for helium and hydrogen Ki = tauS/(A1g NH1).
                                // This is related to the effective Lyman-alpha transition
                                // rate A1g_eff = PS A1g as Ki ~ (A1g_eff NH1)^-1

    double CHI, CHeI, CHeII;    // Peebles inhibition factors for HI, HeI & HeII
    
    double A2gHI, A2gHeI, A2gHeII;       // two-photon rates
    double lam21HI, lam21HeI, lam21HeII; // transition wavelength
    double TMeval, TReval, TBeval;       // temperatures
    
    double muH_muHe=(1.0+RF_me_malp)/(1.0+RF_me_mp); // H-He reduced mass ratio
    
    //====================================================================================
    // get Hubble & NH
    //====================================================================================
    Hz  = H_z(z);
    nH  = NH(z);
    fHe = f_He();
    
    //====================================================================================
    // set variables
    //====================================================================================
    xHI   = y[0];
    xHeI  = y[1];
    xHeII = y[2];
    xHeIII= y[3];
    TM    = y[4];
    t_cos = y[5];

    xHII  = 1.0-xHI;
    xe    = xHII+xHeII+2.0*xHeIII;
    
    nHI   = xHI   *nH;
    nHII  = xHII  *nH;
    nHeI  = xHeI  *nH;
    nHeII = xHeII *nH;
    nHeIII= xHeIII*nH;

    //====================================================================================
    // radiation temperature at z
    //====================================================================================
    TR = TCMB(z);
    
    //====================================================================================
    // Compton-cooling term
    //====================================================================================
    Comp = 8.0*RF_sigmaT*RF_aRad*pow(TR, 4)/(3.0*Hz*(1.0+z)*RF_mElect*RF_cLight);
    
    //====================================================================================
    // added variables to include variation of fundamental constants (Oct-Dec 2016, LH)
    //====================================================================================
    Variables_Fund_Consts VCD=Variables_Fund_Consts();
    Set_var_const_scale_factors(z, VCD);

    // rescale local variables
    A2gHI=RF_Lam2s1sH*VCD.fA2g; A2gHeI=RF_Lam2s1sHe*VCD.fA2g; A2gHeII=RF_Lam2s1sHeII*VCD.fA2g;
    lam21HI=RF_LyalphaH/VCD.fl; lam21HeI=RF_LyalphaHe/VCD.fl; lam21HeII=lam21HI*muH_muHe/4.0;
    TMeval=TM/VCD.fT, TReval=TR/VCD.fT;
    Comp*=VCD.fC;

    //====================================================================================
    // H recombination coefficient (including fugde-factor F~1.14)
    //====================================================================================
    double b2=pow(Get_Cosmology().sigma_b, 2);
    alphaHI   = alphaH_func(TMeval) * (1.0+b2);

    //====================================================================================
    // He recombination coefficient
    //====================================================================================
    alphaHeI  = alphaHe_func(TMeval) * (1.0+b2);
    alphaHeII = 2.0*pow(muH_muHe, 2) * alphaH_func(TMeval*muH_muHe/4.0) * (1.0+b2);

    //====================================================================================
    // photo-ionization rates and Boltzmann factors
    //====================================================================================
    // should be evaluated at T=TR to be physically consistent
    if(RecVars.eval_ion_Tr) TBeval=TReval;
    // this is the usual (but incorrect) evaluation that Recfast would do T==TM
    else TBeval=TMeval;

    BHI     = Boltzmann(RF_E2s1sH,  TBeval);
    betaHI  = betaH_func(TReval);

    BHeI    = Boltzmann(RF_E2s1sHe, TBeval);
    // energy levels of HeI 2s and 2p differ -> 2. boltzmann factor
    BHeIps  = 1.0/Boltzmann(RF_E2p2sHe, TBeval);
    betaHeI = betaHe_func (TBeval);

    betaHeII= 16.0/muH_muHe * betaH_func(TBeval*muH_muHe/4.0);
    BHeII   = Boltzmann(RF_E2s1sH, TBeval*muH_muHe/4.0);

    //====================================================================================
    // Explicit rescalings for photo-ionization and recombination coefficients (added LH)
    //====================================================================================
    alphaHI*=VCD.fAp; alphaHeI*=VCD.fAp; alphaHeII*=VCD.fAp;
    betaHI *=VCD.fBp; betaHeI *=VCD.fBp; betaHeII *=VCD.fBp;

    //====================================================================================
    // Sobolev-terms for helium and hydrogen Ki = tauS/(3 A1g NHI) == lam^3/ [8 pi H]
    //====================================================================================
    KHI   = pow(lam21HI  , 3)/(Hz*8.0*RF_PI);
    KHeI  = pow(lam21HeI , 3)/(Hz*8.0*RF_PI);
    KHeII = pow(lam21HeII, 3)/(Hz*8.0*RF_PI);

    //====================================================================================
    // Inhibition factors for HI, HeI and HeII
    //====================================================================================
    CHI   = (1.0+KHI  *A2gHI  *nHI        )/(1.0+KHI  *(A2gHI  +betaHI  )*nHI        );
    CHeI  = (1.0+KHeI *A2gHeI *nHeI*BHeIps)/(1.0+KHeI *(A2gHeI +betaHeI )*nHeI*BHeIps);
    CHeII = (1.0+KHeII*A2gHeII*nHeII      )/(1.0+KHeII*(A2gHeII+betaHeII)*nHeII      );

    //====================================================================================
    // derivatives; 0 == HI, 1 == HeI, 2 == HeII, 3 == HeIII, 4 == TM, 5 == t_cos
    //====================================================================================
    double dt_dz=-1.0/(Hz*(1.0+z));
    
    fvec[0] = (alphaHI  *xe*nHII   - betaHI  *xHI  *BHI  )*CHI  * dt_dz;
    fvec[1] = (alphaHeI *xe*nHeII  - betaHeI *xHeI *BHeI )*CHeI * dt_dz;
    fvec[3] =-(alphaHeII*xe*nHeIII - betaHeII*xHeII*BHeII)*CHeII* dt_dz;
    fvec[2] =-(fvec[3] + fvec[1]);
    fvec[4] = Comp*xe/(1.0+xe+fHe)*(TM-TR) + 2.0*TM/(1.0+z);
    fvec[5] = dt_dz;

    //====================================================================================
    // add terms due to DM annihilation
    //====================================================================================
    if(RecVars.f_ann>0.0)
        evaluate_DM_annihilation_terms(z, Hz, xe, xHI, xHeI, xHeII, CHI, CHeI, CHeII,
                                       RecVars.f_ann, fvec);
    
    //====================================================================================
    // add terms due to DM decay
    //====================================================================================
    if(RecVars.f_dec>0.0)
        evaluate_DM_decay_terms(z, Hz, t_cos, xe, xHI, xHeI, xHeII,
                                CHI, CHeI, CHeII,
                                RecVars.f_dec, RecVars.Gamma_dec, RecVars.xinj0,
                                RecVars.decay_scenario, fvec);

    //====================================================================================
    // add terms due to magnetic field heating
    //====================================================================================
    if(RecVars.B0>0.0)
        evaluate_magnetic_field_heating_RF(z, Hz, fHe, nH, xe, xHII, TM, nH/(1.0-Y_p()),
                                           RecVars.B0, RecVars.nB, fvec);

    //====================================================================================
    // add simple reionization model
    //====================================================================================
    if(RecVars.reion_model>0) //JDMOD: Added TM
        evaluate_reionization_terms(z, Hz, xe, xHI, xHeI, xHeII, CHI, CHeI, CHeII, TM, fvec);

    //====================================================================================
    // add collisional processes for cases with potentially lots of heating
    //====================================================================================
    if(RecVars.collisions==1)
        evaluate_collisions_RF(z, Hz, fHe, nH, xe, xHI, xHeI, TM, fvec);
    
    if(RecVars.collisions==2)
        evaluate_collisions_BD_RF(z, Hz, fHe, nH, xe, xHI, xHII, xHeI, xHeII, TM, fvec);

    return;
}

//========================================================================================
// function call without HeIII evolution
//========================================================================================
void evaluate_Recfast_System_HIHeIHeII(double z, double y[], double f[], int n)
{
    static double yp[6], fp[6];

    yp[0]=y[0];                                     // H
    yp[1]=y[1]; yp[2]=y[2]; yp[3]=f_He()-y[1]-y[2]; // He
    yp[4]=y[3]; yp[5]=y[4];                         // TM and t_cos

    evaluate_Recfast_System(z, yp, fp, 6);

    f[0]=fp[0]; f[1]=fp[1]; f[2]=fp[2]; f[3]=fp[4]; f[4]=fp[5];

    return;
}

//========================================================================================
// function call without HeIII evolution and specified settings
//========================================================================================
void evaluate_Recfast_System_HIHeIHeII(double z, double y[], double f[], int n,
                                       const RecPars &RecInputs)
{
    const RecPars current_settings=Get_evalode_Vars();
    Set_evalode_Vars(RecInputs);

    evaluate_Recfast_System_HIHeIHeII(z, y, f, n);

    Set_evalode_Vars(current_settings);

    return;
}

//========================================================================================
// wrapper for ODE-solver
//========================================================================================
void fcn_Recfast_pp(int *neq, double *z, double *y, double *f)
{
    evaluate_Recfast_System(*z, y, f, *neq);
    return;
}

//========================================================================================
// wrapper for ODE-solver with rescaled derivative for Xe
// this is important to stitch the recfast solution to the output of the multi-level code
//========================================================================================
vector<double> fcn_rescaled_fac(6);

void set_rescalings(const vector<double> &ff){ fcn_rescaled_fac=ff; return; }

void fcn_Recfast_pp_rescaled(int *neq, double *z, double *y, double *f)
{
    if((int)fcn_rescaled_fac.size()!=*neq)
        throw_error_RF("fcn_rescaled", "check system", 1);

    evaluate_Recfast_System(*z, y, f, *neq);

    for(int i=0; i<*neq; i++) f[i]*=fcn_rescaled_fac[i];

    return;
}

//========================================================================================
//========================================================================================
