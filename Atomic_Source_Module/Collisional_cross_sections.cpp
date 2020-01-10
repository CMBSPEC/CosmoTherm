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
