//============================================================================================
// Author: Jiten Dhandha
// Last modification: August 2021
//============================================================================================

#ifndef SOLUTION_21CM_MODELLING
#define SOLUTION_21CM_MODELLING

//STANDARD LIBRARIES
#include<cmath>
#include<vector>
using namespace std;

//COSMOTHERM LIBRARIES
#include "routines.h"
#include "Cosmos.h"
#include "define_PDE.h"


//============================================================================================
// CLASS TO STORE AND EVALUATE SOLUTION FOR GLOBAL 21CM SIGNAL EVOLUTION
//============================================================================================
class Global21cmSignal
{
public:

    vector<double> za;   //Redshifts of interest
    vector<double> TRa;  //Radiation (CMB) temperature array
    vector<double> TMa;  //Matter temperature array
    vector<double> TSa;  //21cm spin temperature array
    vector<double> dTba; //21cm differential brightness temperature array

    //Fractional density arrays - useful for testing reionization
    vector<double> xe, xHI, xHII, xHeI, xHeII, xHeIII;

    //Cosmos pointer for accessing cosmology-related variables
    Cosmos *cosm;

    //========================================================================================
    // Initializing object
    //========================================================================================

    void init(Cosmos& cosm);

    //========================================================================================
    // Constants and useful variables
    //========================================================================================

    //21cm variables
    const double T_star = 0.0682; // constant = h_Planck*freq_21cm/k_B  [in K]
    const double A_10 = 2.85e-15; //Einstein's spontaneous emission coefficient [in s^-1]
    const double wavelength_21cm = 21.106114054160e-2; //wavelength of 21cm line [in m]

    //21cm optical depth 
    double tau_21cm(double NHI, double Hz, double TS) const
    {
        return (3.0*A_10*NHI*1.0e+6*pow(wavelength_21cm, 3)*T_star)/(32.0*PI*Hz*TS);
        //(Note: converting NHI from 1/cm^3 to 1/m^3)
    }

    //Lyman-alpha variables
    const double wavelength_Lyalpha = 1215.67e-10; //wavelength of Lyman-alpha line [in m]
    const double gamma_Lyalpha      = 50.0*1.0e+6; //Half width at half maximum (HFHM) of
                                                   //Lyman-alpha resonance [in Hz]

    //Gunn-Peterson optical depth
    double tau_GP(double NHI, double Hz) const
    {
        return (3.0*NHI*1.0e+6*pow(wavelength_Lyalpha, 3)*gamma_Lyalpha)/(2.0*Hz);
        //(Note: converting NHI from 1/cm^3 to 1/m^3)
    }

    //========================================================================================
    // Collisional coupling functions
    //========================================================================================

    //These vectors are single-member and store the index of the spline corresponding to that collision
    vector<int> HH_spline_index, eH_spline_index, pH_spline_index;

    double kappa_HH(double TM);
    double kappa_eH(double TM);
    double kappa_pH(double TM);

    //Collisional coupling coefficient
    double xc(double kappa_HH, double kappa_eH, double kappa_pH,
              double NHI, double Ne, double Np, double TR) const
    {
        return T_star/(A_10*TR) * (kappa_HH*NHI + kappa_eH*Ne + kappa_pH*Np) * 1.0e+6;
        //(Note: converting Ne, Np, NHI from 1/cm^3 to 1/m^3
    }

    //========================================================================================
    // Wouthuysen-Field coupling functions
    //========================================================================================

    double SFRD(double z);
    double emissivity_alpha(double E, double z);
    double J_alpha(double z);

    //Wouthuysen-Field coupling coefficient
    double xa(double S_alpha, double J_alpha, double TR) const
    {
        return (8.0*PI*pow(wavelength_Lyalpha, 2)*gamma_Lyalpha*T_star)
              /(9.0*A_10*TR) * S_alpha * J_alpha;
    }

    //========================================================================================
    // Radiative coupling functions
    //========================================================================================

    //Radiative coupling coefficient
    double xr(double tau_21cm) const
    {
        return one_minus_exp_mx(tau_21cm)/tau_21cm;;
    }

    //========================================================================================
    // Master functions
    //========================================================================================

    //Spin temperature [in K]
    double TS(double xr, double xc, double xa, double TR, double TM, double TCeff) const
    {
        return (xr + xc + xa) / (xr/TR + xc/TM + xa/TCeff);
    }

    //Differential brightness temperature [in mK]
    double dTb(double z, double TR, double TS, double tau_21cm) const
    {
        // TR included distortion as needed [JC]
        return one_minus_exp_mx(tau_21cm)/(1.0+z) * (TS-TR) * 1.0e+3;
        //(Note: Factor of 1000 for converting K to mK)
    }
    
    double evaluate_TS(double z, double TR, double TM, double Ne, double Np, double NHI);
    double evaluate_dTb(double z, double TS, double TR, double NHI);
    void advance_solution(double z, vars_PDE_def &V);

    //========================================================================================
    // Saving the results
    //========================================================================================

    void save_results(ofstream &ofile);
    void save_results(string oname);
};

#endif

//============================================================================================
//============================================================================================
