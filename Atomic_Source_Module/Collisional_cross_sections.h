//-------------------------------------------------------------------------------------
// Author Jens Chluba Sept 2015
//-------------------------------------------------------------------------------------
#ifndef COLLISIONAL_CROSS_SECTIONS_H
#define COLLISIONAL_CROSS_SECTIONS_H

using namespace std;

//-------------------------------------------------------------------------------------
// de-excitation rate by electron impact in 1/sec (Eq. 18 in van Regemorter 1962)
//-------------------------------------------------------------------------------------
double Cul_Regemorter_HI_HeI(double Ne, double Dnu, double Te, double A21);
double Cul_Regemorter_HeII(double Ne, double Dnu, double Te, double A21);

//-------------------------------------------------------------------------------------
// ionization rate by electron impact in 1/sec (Mihalas)
//-------------------------------------------------------------------------------------
double Cic_Mihalas_HI_HeI(double Ne, double nuic, double Te, double sig_ic_0);
double Cic_Mihalas_HeII(double Ne, double nuic, double Te, double sig_ic_0);

double Cic_exp_Mihalas_HI_HeI(double Ne, double nuic, double Te, double sig_ic_0);
double Cic_exp_Mihalas_HeII(double Ne, double nuic, double Te, double sig_ic_0);

//-------------------------------------------------------------------------------------
// improved collison rates from ground state
//-------------------------------------------------------------------------------------
double Cic_expxc_HI_Bell(double Ne, double xc);
double Cic_HI_Bell(double Ne, double xc);
double Cic_expxc_HeI_Bell(double Ne, double xc);
double Cic_HeI_Bell(double Ne, double xc);
double Cic_expxc_HeII_Bell(double Ne, double xc);
double Cic_HeII_Bell(double Ne, double xc);

//-------------------------------------------------------------------------------------
// l-mixing rate for impact of ion with M_ion, Z_ion, g_ion
//-------------------------------------------------------------------------------------
double Cnl_nlp(double M_ion, int Z_ion, double N_ion,
               double M_atom, int Z_atom, double Te,
               int n, int l, int lp);

#endif
//-------------------------------------------------------------------------------------
//-------------------------------------------------------------------------------------
