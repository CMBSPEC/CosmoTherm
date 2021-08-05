//========================================================================================
// Author: Jens Chluba (March 2020)
// The University of Manchester
//========================================================================================

//========================================================================================
// This simple module allows to add the effect of collisional ionization and heating.
// At high redshifts, this pushes the solution into equilibrium with the electrons, while
// at low redshifts it avoids overheating. The rates are similar to those used in the
// Magnetic field heating module but here detailed balance is enforced.
//========================================================================================

#include <cmath>
#include <iostream>
#include <cstdlib>

#include "Recfast++.h"
#include "cosmology.Recfast.h"
#include "Collisions.Recfast.h"

using namespace std;

//========================================================================================
// approximations from Draine [based on Bell et al. 1983]
//========================================================================================
double Ric_expxc_HI (double Tm){ return 5.466e-9*1.07*sqrt(Tm/1.0e+4); }
double Ric_expxc_HeI(double Tm){ return 5.466e-9*0.37*sqrt(Tm/1.0e+4); }

//========================================================================================
// rate coefficients based on Bell et al. 1983 [in cm^3 / s]
//========================================================================================
double Ric_expxc_Bell(double xc, double ai[], double gamma, double bi[])
{
    double r=0.0;
    if(1.0/xc<0.1) r=ai[0]*pow(log10(1.0/xc), 0); // leading order term only at small T
    else if(1.0/xc<10.0) for(int k=0; k<=5; k++) r+=ai[k]*pow(log10(1.0/xc), k);
    else
    {
        r=gamma*log(1.0/xc);
        for(int k=0; k<=2; k++) r+=bi[k]*pow(xc, k);
        r*=xc*exp(xc);
    }

    return r/sqrt(xc);
}

//========================================================================================
double Ric_Bell(double xc, double ai[], double gamma, double bi[])
{  return Ric_expxc_Bell(xc, ai, gamma, bi) * exp(-xc); }

//========================================================================================
double aiHI_Bell[]={2.3742e-8, -3.6866e-9, -1.0366e-8, -3.8010e-9, 3.4159e-9, 1.6834e-9};
double gamma_HI = 2.4617e-8;
double biHI_Bell[]={9.5986e-8, -9.2463e-7, 3.9973e-6};

double aiHeI_Bell[]={1.4999e-8, 5.6656e-10, -6.0821e-9, -3.5894e-9, 1.5529e-9, 1.3207e-9};
double gamma_HeI = 3.1373e-8;
double biHeI_Bell[]={4.7893e-8, -7.7359e-7, 3.7366e-6};

double aiHeII_Bell[]={3.4356e-9, -1.6865e-9, -6.9236e-10, 9.7863e-11, 1.5591e-10, 6.2236e-11};
double gamma_HeII = 3.0772e-9;
double biHeII_Bell[]={1.1902e-8, -1.1514e-7, 5.0489e-7};

//========================================================================================
double Ric_expxc_HI_Bell(double xc)
{ return Ric_expxc_Bell(xc, aiHI_Bell, gamma_HI, biHI_Bell); }

double Ric_HI_Bell(double xc)
{ return Ric_Bell(xc, aiHI_Bell, gamma_HI, biHI_Bell); }

double Ric_expxc_HeI_Bell(double xc)
{ return Ric_expxc_Bell(xc, aiHeI_Bell, gamma_HeI, biHeI_Bell); }

double Ric_HeI_Bell(double xc)
{ return Ric_Bell(xc, aiHeI_Bell, gamma_HeI, biHeI_Bell); }

double Ric_expxc_HeII_Bell(double xc)
{ return Ric_expxc_Bell(xc, aiHeII_Bell, gamma_HeII, biHeII_Bell); }

double Ric_HeII_Bell(double xc)
{ return Ric_Bell(xc, aiHeII_Bell, gamma_HeII, biHeII_Bell); }

//========================================================================================
void test_Bell()
{
    cout << Ric_HI_Bell(13.6/100.0) << " " << 3.0864e-8 << endl;
    cout << Ric_HI_Bell(13.6/10000.0) << " " << 9.48561e-9 << endl;
    cout << Ric_HeI_Bell(24.60/100.0) << " " << 1.9866e-8 << endl;
    cout << Ric_HeI_Bell(24.60/10000.0) << " " << 1.16303e-8 << endl;
    cout << Ric_HeII_Bell(54.42/100.0) << " " << 2.31608e-9 << endl;
    cout << Ric_HeII_Bell(54.42/10000.0) << " " << 2.0164e-9 << endl;
    exit(0);
}

//========================================================================================
// evaluation of ODE terms for collisions according to JPFRM2015
// https://ui.adsabs.harvard.edu/abs/2015MNRAS.451.2244C/abstract
//========================================================================================
void evaluate_collisions_RF(double z, double Hz, double fHe, double NH,
                            double Xe, double XHI, double XHeI,
                            double Tm, double fvec[])
{
    double dE_dz=0.0, fheat=2.0/3.0/RF_kBoltz/(1.0+fHe+Xe)/NH;

    //====================================================================================
    // add collisional ionization for H & He (kci in m^3 / sec from Bell et al. 1983)
    // Usually this does not make a difference due to the exponential suppression.
    //====================================================================================
    double kciH =Ric_expxc_HI (Tm)*1.0e-6*exp(-157821.462/Tm);
    double kciHe=Ric_expxc_HeI(Tm)*1.0e-6*exp(-285471.174/Tm);
    double dt_dz=-1.0/Hz/(1.0+z);

    fvec[0]+=-kciH *Xe*XHI *NH *dt_dz;
    fvec[1]+=-kciHe*Xe*XHeI*NH *dt_dz;
    fvec[2]+= kciHe*Xe*XHeI*NH *dt_dz;

    // cooling terms
    dE_dz+=13.6*1.602176487e-19*kciH *Xe*XHI *NH*NH*dt_dz;
    dE_dz+=24.6*1.602176487e-19*kciHe*Xe*XHeI*NH*NH*dt_dz;

    fvec[4]-=fheat*dE_dz;

    return;
}

//========================================================================================
// detailed balance factor gBD= [N1s/(Ne Nc)]_eq * exp(-Ec/kT)
//========================================================================================
double SahaBoltz_gBD(double gi, double gc, double mu_red, double T)
{
    double qe = pow(2.0*RF_PI*RF_mElect*mu_red*RF_kBoltz*T/(RF_hPlanck*RF_hPlanck), 1.5);
    return gi/(2.0*gc) / qe;
}

//========================================================================================
// evaluation of ODE terms for collisions new setup to include inverse process
//========================================================================================
void evaluate_collisions_BD_RF(double z, double Hz, double fHe, double NH,
                               double Xe, double XHI, double XHII,
                               double XHeI, double XHeII,
                               double Tm, double fvec[])
{
    double dE_dz=0.0, fheat=2.0/3.0/RF_kBoltz/(1.0+fHe+Xe)/NH;
    double Ne=Xe*NH, dt_dz=-1.0/Hz/(1.0+z);

    //====================================================================================
    // add collisional ionization for H & He (kci in m^3 / sec from Bell et al. 1983)
    // Usually this does not make a difference due to the exponential suppression.
    //====================================================================================
    // rates like JPFRM2015
    //double aH =Ric_expxc_HI (Tm)*1.0e-6*Ne;
    //double aHe=Ric_expxc_HeI(Tm)*1.0e-6*Ne;
    double aH =Ric_expxc_HI_Bell (157821.462/Tm)*1.0e-6*Ne;
    double aHe=Ric_expxc_HeI_Bell(285471.174/Tm)*1.0e-6*Ne;

    double CicH =aH * exp(-157821.462/Tm);
    double CicHe=aHe* exp(-285471.174/Tm);

    // collisional recombination rate (using detailed balance)
    double CciH =aH * SahaBoltz_gBD(2.0, 1.0, 1.0/(1.0+RF_me_mp)  , Tm);
    double CciHe=aHe* SahaBoltz_gBD(1.0, 2.0, 1.0/(1.0+RF_me_malp), Tm);

    // net rate per z
    double DRHI =CciH *Ne*XHII -CicH *XHI *dt_dz;
    double DRHeI=CciHe*Ne*XHeII-CicHe*XHeI*dt_dz;

    fvec[0]+= DRHI ;
    fvec[1]+= DRHeI;
    fvec[2]+=-DRHeI;

    // net cooling terms
    dE_dz+=13.6*1.602176487e-19*DRHI *NH;
    dE_dz+=24.6*1.602176487e-19*DRHeI*NH;

    fvec[4]+=fheat*dE_dz;

    return;
}

//========================================================================================
//========================================================================================
