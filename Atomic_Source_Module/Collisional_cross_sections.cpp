//-------------------------------------------------------------------------------------
// Author Jens Chluba Sept 2015
//-------------------------------------------------------------------------------------
#include <iostream>
#include <string>
#include <cmath>

#include "Collisional_cross_sections.h"
#include "Definitions.h"
#include "routines.h"
#include "physical_consts.h"

using namespace std;

//-------------------------------------------------------------------------------------
// approximation by van Regemorter 1962
// l: lower level
// u: upper level
//-------------------------------------------------------------------------------------
double P_Rege_neutral_Data_x[15]=
{0.005, 0.006980, 0.009746, 0.01, 0.01326, 0.01714, 0.02, 0.04, 0.1, 0.2, 0.4, 1.0, 2.0, 4.0, 10.0};

double P_Rege_neutral_Data_y[15]=
{ 1.30006, 1.281, 1.186, 1.160, 1.070, 0.9914, 0.956, 0.758, 0.493, 0.331, 0.209, 0.1, 0.063, 0.040, 0.0208};

double P_Rege_positive_Data_x[11]=
{0.005, 0.01, 0.02, 0.04, 0.1, 0.2, 0.4, 1.0, 2.0, 4.0, 10.0};

double P_Rege_positive_Data_y[11]=
{ 1.30006, 1.160, 0.977, 0.788, 0.554, 0.403, 0.290, 0.214, 0.201, 0.2, 0.2};

//-------------------------------------------------------------------------------------
// comment: the function P is not very accurate...
//-------------------------------------------------------------------------------------
double P_Rege_neutral(double y)
{
	if(y<0.005) return sqrt(3.0)/TWOPI*( -0.57721566-log(y)-y-0.25*y*y );   // expansion of E1 was used...
	if(y>10.0) return 0.066/sqrt(y);
	
	// otherwise interpolate result
	int npol=2, nz=15;
	double v, dv;
	polint_JC(P_Rege_neutral_Data_x, P_Rege_neutral_Data_y, nz, y, npol, &v, &dv);
	
	return v;
}

double P_Rege_positive(double y)
{
	if(y<0.005) return sqrt(3.0)/TWOPI*( -0.57721566-log(y)-y-0.25*y*y );   // expansion of E1 was used...
	if(y>10.0) return 0.2;
	
	// otherwise interpolate result
	int npol=2, nz=11;
	double v, dv;
	polint_JC(P_Rege_positive_Data_x, P_Rege_positive_Data_y, nz, y, npol, &v, &dv);
	
	return v;
}

//-------------------------------------------------------------------------------------
// de-excitation rate by electron impact in 1/sec (Eq. 18 in van Regemorter 1962)
//-------------------------------------------------------------------------------------
double Cul_Regemorter_HI_HeI(double Ne, double Dnu, double Te, double A21)
{
    // Te is in Kelvin
    // the target is assumed to be neutral

    double lambda=const_cl/Dnu;
    double P=P_Rege_neutral(const_h_kb*Dnu/Te);
    
    return 20.608*Ne*pow(lambda, 3)/sqrt(Te)*A21*P;
}

double Cul_Regemorter_HeII(double Ne, double Dnu, double Te, double A21)
{
    // Te is in Kelvin
    // the target is assumed to be neutral
    
    double lambda=const_cl/Dnu;
    double P=P_Rege_positive(const_h_kb*Dnu/Te);
    
    return 20.608*Ne*pow(lambda, 3)/sqrt(Te)*A21*P;
}

//-------------------------------------------------------------------------------------
// ionization rate by electron impact in 1/sec (Mihalas)
//-------------------------------------------------------------------------------------
double Cic_Mihalas_HI_HeI(double Ne, double nuic, double Te, double sig_ic_0)
{
    // Te is in K
    double g=0.2;
    double xi=const_h_kb*nuic/Te;
    
    return 1.55e+13*Ne*sig_ic_0*g*exp(-xi)/xi/sqrt(Te); // in cm^3/s
}

double Cic_Mihalas_HeII(double Ne, double nuic, double Te, double sig_ic_0)
{
    // Te is in K
    double g=0.3;
    double xi=const_h_kb*nuic/Te;
    
    return 1.55e+13*Ne*sig_ic_0*g*exp(-xi)/xi/sqrt(Te); // in cm^3/s
}

//-------------------------------------------------------------------------------------
// Cic * exp(xec)
//-------------------------------------------------------------------------------------
double Cic_exp_Mihalas_HI_HeI(double Ne, double nuic, double Te, double sig_ic_0)
{
    // Te is in K
    double g=0.2;
    double xi=const_h_kb*nuic/Te;

//  JC: one should check the collisional rate again....
//    cout << 1.55e+13*Ne*sig_ic_0*g/xi/sqrt(Te) << " "
//         << 5.466e-9*1.07*sqrt(Te/1.0e+4)*Ne << " "
//         << 5.466e-9*0.37*sqrt(Te/1.0e+4)*Ne << endl;
//    wait_f_r();

    return 1.55e+13*Ne*sig_ic_0*g/xi/sqrt(Te); // in cm^3/s
}

double Cic_exp_Mihalas_HeII(double Ne, double nuic, double Te, double sig_ic_0)
{
    // Te is in K
    double g=0.3;
    double xi=const_h_kb*nuic/Te;

    return 1.55e+13*Ne*sig_ic_0*g/xi/sqrt(Te); // in cm^3/s
}

//-------------------------------------------------------------------------------------
// rate coefficients based on Bell et al. 1983 [in cm^3 / s]
//-------------------------------------------------------------------------------------
double Ric_expxc_Bell_CT(double xc, double ai[], double gamma, double bi[])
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
double Ric_Bell_CT(double xc, double ai[], double gamma, double bi[])
{  return Ric_expxc_Bell_CT(xc, ai, gamma, bi) * exp(-xc); }

//========================================================================================
double aiHI_Bell_CT[]={2.3742e-8, -3.6866e-9, -1.0366e-8, -3.8010e-9, 3.4159e-9, 1.6834e-9};
double gamma_HI_CT = 2.4617e-8;
double biHI_Bell_CT[]={9.5986e-8, -9.2463e-7, 3.9973e-6};

double aiHeI_Bell_CT[]={1.4999e-8, 5.6656e-10, -6.0821e-9, -3.5894e-9, 1.5529e-9, 1.3207e-9};
double gamma_HeI_CT = 3.1373e-8;
double biHeI_Bell_CT[]={4.7893e-8, -7.7359e-7, 3.7366e-6};

double aiHeII_Bell_CT[]={3.4356e-9, -1.6865e-9, -6.9236e-10, 9.7863e-11, 1.5591e-10, 6.2236e-11};
double gamma_HeII_CT = 3.0772e-9;
double biHeII_Bell_CT[]={1.1902e-8, -1.1514e-7, 5.0489e-7};

//-------------------------------------------------------------------------------------
// improved collison rates from ground state
//-------------------------------------------------------------------------------------
double Cic_expxc_HI_Bell(double Ne, double xc)
{ return Ne*Ric_expxc_Bell_CT(xc, aiHI_Bell_CT, gamma_HI_CT, biHI_Bell_CT); }

double Cic_HI_Bell(double Ne, double xc)
{ return Ne*Ric_Bell_CT(xc, aiHI_Bell_CT, gamma_HI_CT, biHI_Bell_CT); }

double Cic_expxc_HeI_Bell(double Ne, double xc)
{ return Ne*Ric_expxc_Bell_CT(xc, aiHeI_Bell_CT, gamma_HeI_CT, biHeI_Bell_CT); }

double Cic_HeI_Bell(double Ne, double xc)
{ return Ne*Ric_Bell_CT(xc, aiHeI_Bell_CT, gamma_HeI_CT, biHeI_Bell_CT); }

double Cic_expxc_HeII_Bell(double Ne, double xc)
{ return Ne*Ric_expxc_Bell_CT(xc, aiHeII_Bell_CT, gamma_HeII_CT, biHeII_Bell_CT); }

double Cic_HeII_Bell(double Ne, double xc)
{ return Ne*Ric_Bell_CT(xc, aiHeII_Bell_CT, gamma_HeII_CT, biHeII_Bell_CT); }

//-------------------------------------------------------------------------------------
// l-mixing rate for impact of ion with M_ion, Z_ion, g_ion
//-------------------------------------------------------------------------------------
double Cnl_nlp(double M_ion, int Z_ion, double N_ion,
                double M_atom, int Z_atom, double Te,
                int n, int l, int lp)
{
    double mu_red=M_ion*M_atom/(M_ion+M_atom)/const_me_gr;
    double Dl=fabs(l-lp), lmin=min(l, lp);
    
    return 2.6e-5*sqrt(mu_red/Te)*N_ion*pow(1.0*Z_ion/Z_atom, 2)/(2.0*l+1.0)
                 *n*n*(n*n*(l+lp)-lmin*lmin*(2.0*Dl+l+lp))/pow(Dl, 3);
}

//-------------------------------------------------------------------------------------
//-------------------------------------------------------------------------------------
