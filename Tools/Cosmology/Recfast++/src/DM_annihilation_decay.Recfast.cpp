//===========================================================================================
// Author: Jens Chluba
// Last modification: March 2020
// CITA, University of Toronto
// All rights reserved.
//===========================================================================================
// 03.03.2020: extended branching ratios to include HeII

//===========================================================================================
// This simple module allows to add the ionizing effect of DM-annihilation and decays.
// The important equations as implemented here were given in Chluba 2010 and then augmented
// to allow for decaying particles. Original works are Chen & Kamionkowski 2004 and
// Padmanabhan & Finkbeiner 2005.
//===========================================================================================

#include <cmath>
#include <iostream>
#include <cstdlib>
#include <fstream>
#include <vector>

#include "Recfast++.h"
#include "cosmology.Recfast.h"
#include "DM_annihilation_decay.Recfast.h"

using namespace std;
using namespace Recfastpp_Cosmology;        // defined in cosmology.Recfast.h

bool RECFAST_add_excitations=1;             // switch the effect of extra excitations on/off

//===========================================================================================
// evaluation of ODE terms given heating rate
//===========================================================================================
void evaluate_ionization_heating_excitation_terms(double z, double Hz, double Xe,
                                                  double XHI, double XHeI, double XHeII,
                                                  double CHI, double CHeI, double CHeII,
                                                  double dE_dz, double fvec[])
{
    //---------------------------------------------------------------------------------------
    // branching ratios according to Chen & Kamionkowski 2004 (see also Chluba 2010)
    //  - about ~1/3 for each ionzation and excitation
    //  - heating follows from energy conservation
    //---------------------------------------------------------------------------------------
    double fHe=f_He();
    double bHI_ion  =XHI  /3.0/(1.0+fHe);
    double bHeI_ion =XHeI /3.0/(1.0+fHe);
    double bHeII_ion=XHeII/3.0/(1.0+fHe);
    double b_heat   =1.0-2.0/3.0*(bHI_ion+bHeI_ion+bHeII_ion);
    // for temperature equation
    double fheat=2.0/3.0*1.602176487e-19/RF_kBoltz/(1.0+fHe+Xe);
    
    //=======================================================================================
    // return different terms (HI, HeI, HeII, Te)
    //=======================================================================================
    fvec[0]+=-bHI_ion  /13.6 *dE_dz;
    fvec[1]+=-bHeI_ion /24.6 *dE_dz;
    fvec[2]+=-bHeII_ion/54.4 *dE_dz + bHeI_ion /24.6 *dE_dz; // added HeI --> HeII
    fvec[3]+= bHeII_ion/54.4 *dE_dz;                         // added HeII --> HeIII

    //=======================================================================================
    // additional excitations
    //=======================================================================================
    if(RECFAST_add_excitations)
    {
        double bHI_ex  =bHI_ion;
        double bHeI_ex =bHeI_ion;
        double bHeII_ex=bHeII_ion;

        fvec[0]+=-(1.0-CHI  )*bHI_ex  /10.2 *dE_dz;
        fvec[1]+=-(1.0-CHeI )*bHeI_ex /21.0 *dE_dz;
        fvec[2]+=-(1.0-CHeII)*bHeII_ex/40.8 *dE_dz;
    }

    //=======================================================================================
    // heating
    //=======================================================================================
    fvec[4]+= fheat*b_heat*dE_dz;

    return;
}


//===========================================================================================
// evaluation of ODE terms for annihilation
//===========================================================================================
void evaluate_DM_annihilation_terms(double z, double Hz, double Xe,
                                    double XHI, double XHeI, double XHeII,
                                    double CHI, double CHeI, double CHeII,
                                    double fDM, double fvec[])
{
    //=======================================================================================
    // fDM [eV/s] gives annihilation efficiency; typical value fDM=2.0e-24 eV/s
    // (see Chluba 2010 for definitions)
    //=======================================================================================
    double Fcal=-(1.0+z)*(1.0+z)/Hz; // '-' from transformation dt --> dz
    double dE_dz=fDM * Fcal;  // here the factor 1/NH was canceled with definition of dE_dt

    //=======================================================================================
    // add boost factor (template)
    //=======================================================================================
    //double zh=20.0, zF=2.0*zh, Fc=1.0;
    //double fh=200.0/3.0 * pow(1.0+zF, 3) * Fc;
    //double erfc_val=erfc((1.0+z)/(1.0+zh));
    //double B=fh/pow(1.0+z, 3) * erfc_val;
    //
    //dE_dz*=B;

    //=======================================================================================
    // add corresponding terms
    //=======================================================================================
    evaluate_ionization_heating_excitation_terms(z, Hz, Xe, XHI, XHeI, XHeII,
                                                 CHI, CHeI, CHeII, dE_dz, fvec);

    return;
}

//===========================================================================================
// evaluation of ODE terms for decay
//-------------------------------------------------------------------------------------------
// fdec      == fraction of dark matter that is decaying. 0<= fdec <= 1
// Gamma_dec == decay rate in sec. This is >~ 10^-17 sec for long-lived particles
//===========================================================================================
void evaluate_DM_decay_terms_std(double z, double Hz, double t_cos, double Xe,
                                 double XHI, double XHeI, double XHeII,
                                 double CHI, double CHeI, double CHeII,
                                 double fdec, double Gamma_dec, double fvec[])
{
    //=======================================================================================
    // total energy deposition in eV per hydrogen nucleus and per dz
    //=======================================================================================
    double rho_cdm_NH=Omega_cdm()/Omega_H() * 938.28e+6; // eV
    double f_eff=0.1; // energy transfer efficiency factor
    double dE_dz=-rho_cdm_NH * f_eff * fdec*Gamma_dec*exp(-Gamma_dec*t_cos)/(Hz*(1.0+z));

    //=======================================================================================
    // add corresponding terms
    //=======================================================================================
    evaluate_ionization_heating_excitation_terms(z, Hz, Xe, XHI, XHeI, XHeII,
                                                 CHI, CHeI, CHeII, dE_dz, fvec);

    return;
}

//===========================================================================================
// read xinj-thick
//===========================================================================================
vector<double> data_xinj_thick_z;
vector<double> data_xinj_thick_x;
int data_xinj_thick_start=0;
const RecPars& Get_evalode_Vars();

void read_xinj_thick()
{
    string fname;
    if(Get_evalode_Vars().reion_model>0)
    //    fname=(string)RECFASTPPPATH+"./src/Data/xinj-thick-reion.dat";
    //else fname=(string)RECFASTPPPATH+"./src/Data/xinj-thick-no-reion.dat";
        fname=(string)RECFASTPPPATH+"./src/Data/tau-abs-reion.dat";
    else fname=(string)RECFASTPPPATH+"./src/Data/tau-abs-no-reion.dat";

    ifstream ifile(fname.c_str());
    double dumx, dumz;

    do
    {
        //ifile >> dumx; ifile >> dumz;
        ifile >> dumz; ifile >> dumx;

        if(ifile)
        {
            data_xinj_thick_x.push_back(log(dumx));
            data_xinj_thick_z.push_back(log(dumz));
        }
    }
    while(ifile);

    return;
}

//===========================================================================================
// compute heating efficiency
//===========================================================================================
double compute_f_heat_thick(double z, double xinj0)
{
    if(data_xinj_thick_z.size()==0) read_xinj_thick();

    //=======================================================================================
    // find next k index with z>z(k); z array ordered as z[0]>z[1]>...z[-1]
    //=======================================================================================
    int ind=data_xinj_thick_start, nz=data_xinj_thick_z.size();
    if(ind<0 || ind>nz) ind=0;

    double lnz=log(max(0.0075995866, z));
    while(lnz<=data_xinj_thick_z[ind] && ind<nz-1) ind++;           // search decending
    if(ind>0) while(lnz>=data_xinj_thick_z[ind-1] && ind>0) ind--;  // search ascending

    data_xinj_thick_start=ind;
    if(ind<1) data_xinj_thick_start=1;
    if(ind>nz-1) data_xinj_thick_start=nz-2;

    //=======================================================================================
    // simple linear interpolation
    //=======================================================================================
    double dz=lnz-data_xinj_thick_z[ind-1];
    double df_dz=(data_xinj_thick_x[ind]-data_xinj_thick_x[ind-1])
                /(data_xinj_thick_z[ind]-data_xinj_thick_z[ind-1]);
    double xinj_thick=exp(data_xinj_thick_x[ind-1]+df_dz*dz);
    
    double xinj=xinj0/(1.0+z);
    //double tau=pow(xinj_thick/xinj, 2)*log(2.25/xinj)/log(2.25/xinj_thick);
    //double tau=pow(xinj_thick/xinj, 2);
    double tau=xinj_thick*pow(1.0e-4/xinj, 2); //*log(2.25/xinj)/log(2.25/1.0e-4);

    return 1.0-exp(-tau);

}

//===========================================================================================
// evaluation of ODE terms for decay assuming full heating
//-------------------------------------------------------------------------------------------
// fdec      == fraction of dark matter that is decaying. 0<= fdec <= 1
// Gamma_dec == decay rate in sec. This is >~ 10^-17 sec for long-lived particles
// xinj0     == injection frequency at z=0; this is needed when computing the heating rate
//===========================================================================================
void evaluate_DM_decay_terms_heat(double z, double Hz, double t_cos, double Xe,
                                  double fdec, double Gamma_dec, double xinj0,
                                  bool stim, double fvec[])
{
    //=======================================================================================
    // total energy deposition in eV per hydrogen nucleus and per dz
    //=======================================================================================
    double rho_cdm_NH=Omega_cdm()/Omega_H() * 938.28e+6; // eV
    double dE_dz=-rho_cdm_NH * fdec*Gamma_dec*exp(-Gamma_dec*t_cos)/(Hz*(1.0+z));

    //=======================================================================================
    // term for temperature equation
    //=======================================================================================
    double fheat=2.0/3.0*1.602176487e-19/RF_kBoltz/(1.0+f_He()+Xe);

    //=======================================================================================
    // term for temperature equation
    //=======================================================================================
    double f_heat_ff=compute_f_heat_thick(z, xinj0);

    //=======================================================================================
    // stimulated decay rate also for evaluation of t_cos
    //=======================================================================================
    double xinj=xinj0/(1.0+z);
    double fstim=(stim ? 1.0+2.0/(exp(xinj)-1.0) : 1.0);

    fvec[4]+= fheat*f_heat_ff*fstim*dE_dz;
    fvec[5]*= fstim;

    return;
}

//===========================================================================================
// evaluation of ODE terms for decay
//-------------------------------------------------------------------------------------------
// fdec      == fraction of dark matter that is decaying. 0<= fdec <= 1
// Gamma_dec == decay rate in sec. This is >~ 10^-17 sec for long-lived particles
// xinj0     == injection frequency at z=0; this is needed when computing the heating rate
//===========================================================================================
void evaluate_DM_decay_terms(double z, double Hz, double t_cos, double Xe,
                             double XHI, double XHeI, double XHeII,
                             double CHI, double CHeI, double CHeII,
                             double fdec, double Gamma_dec, double xinj0,
                             std::string scenario, double fvec[])
{
    if(scenario=="standard")
        evaluate_DM_decay_terms_std(z, Hz, t_cos, Xe, XHI, XHeI, XHeII,
                                    CHI, CHeI, CHeII, fdec, Gamma_dec, fvec);

    else if(scenario=="heating")
        evaluate_DM_decay_terms_heat(z, Hz, t_cos, Xe, fdec, Gamma_dec, xinj0, 0, fvec);

    else if(scenario=="heating-stim")
        evaluate_DM_decay_terms_heat(z, Hz, t_cos, Xe, fdec, Gamma_dec, xinj0, 1, fvec);

    else cerr << " decay scenario not recognized " << endl;

    return;
}

//===========================================================================================
//===========================================================================================

