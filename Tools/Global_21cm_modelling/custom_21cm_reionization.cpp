//============================================================================================
// Author: Jiten Dhandha
// Last modification: August 2021
//============================================================================================

//STANDARD LIBRARIES
#include <cmath>
#include <iostream>
using namespace std;

//RECFAST LIBRARIES
#include "cosmology.Recfast.h"
using namespace Recfastpp_Cosmology;

//COSMOTHERM LIBRARIES
#include "parameters_21cm_modelling.h"

//TODO: Test/develop this reionization model more rigorously.
//TODO: alpha for H and He should be distinguished really [JC]

//============================================================================================
// The following implementation is based on:
// "The global 21 centimeter background from high redshifts"; S. R. Furlanetto; 2016.
//============================================================================================

bool H_evolve = true;   //Whether to evolve hydrogen electron fraction (if not fully ionized)
bool He_evolve = true;  //Whether to evolve helium electron fraction (if not fully ionized)

//============================================================================================
void evaluate_reionization_21cm(double z, double Hz, double Xe,
                                double XHI, double XHeI, double XHeII,
                                double TM, double fvec[], double reion_model)
{

    //========================================================================================
    // Evaluating heating
    //========================================================================================

    //NOTE: Using the scaling factors f_X and f_star
    double f_X    = get_21cm_parameters().f_X;
    double f_star = get_21cm_parameters().f_star; 

    double f_X_heat = (1.0+2.0*Xe)/3.0; // Fraction of X-ray energy into heating [JC]

    //For z>50.0, no star-formation so no reionization.
    if(z<50.0)
    {
        double heating_term = 1.0e+3/(1.0+z) * f_X * (f_star/0.1)
                                                   * (f_X_heat/0.2)
                                                   * (dFcoll_dz(z)/0.01)
                                                   * (1.0+z)/10.0;
        fvec[4] += heating_term;
    }

    //========================================================================================
    // Evaluating ionization
    //========================================================================================

    //NOTE: Using the scaling factors f_esc and N_ion
    double f_esc = get_21cm_parameters().f_esc;
    double N_ion = get_21cm_parameters().N_ion;

    double AHe = 4.0/(4.0-3.0*Y_p()); //correction factor for the presence of helium
    double xi = AHe * f_star * f_esc * N_ion; //ionization efficiency (per H & He)

    //double C = 27.466*exp(-0.114*z + 0.001328*pow(z,2)); //clumping factor
    double C=2.9*pow(((1.0+z)/6.0),-1.1);                  // modified SA
    
    double alpha = 4.2e-13 * pow(TM/1.0e+4,-0.7) * 1.0e-6; //Recombination factor (case B)

    double XTOL = 0.0; //tolerance of ionization fraction

    if(z>=50.0) H_evolve = He_evolve = true;

    //For z>50.0, no star-formation so no reionization
    if(z<50.0)
    {
        double ionizing_term_H=0.0, ionizing_term_He=0.0;

        //For hydrogen
        if(XHI<=XTOL) H_evolve = false;
        
        if(H_evolve)
        {
            if(reion_model==3) //complete reionization
                ionizing_term_H = xi*dFcoll_dz(z) + alpha*C*(1.0-XHI)*Xe*NH(z)/(Hz*(1.0+z));
            
            else if(reion_model==4) //slow reionization (adaptation by JC)
                ionizing_term_H = xi*XHI*dFcoll_dz(z) + alpha*C*(1.0-XHI)*Xe*NH(z)/(Hz*(1.0+z));
        }

        //For helium
        if(XHeI<=XTOL) He_evolve = false;
        
        if(He_evolve)
        {
            if(reion_model==3) //complete reionization
                ionizing_term_He = xi*dFcoll_dz(z) + alpha*C*XHeII*Xe*NH(z)/(Hz*(1.0+z));
            
            else if(reion_model==4) //slow reionization (adaptation by JC)
                ionizing_term_He = xi*XHeI*dFcoll_dz(z) + alpha*C*XHeII*Xe*NH(z)/(Hz*(1.0+z));
        }

        //Setting differential equation terms
        fvec[0] = -ionizing_term_H;
        fvec[1] = -ionizing_term_He;
        fvec[2] =  ionizing_term_He;
        if(!He_evolve) fvec[3] =  0.0;
    }

    return;
}

//============================================================================================
//============================================================================================
