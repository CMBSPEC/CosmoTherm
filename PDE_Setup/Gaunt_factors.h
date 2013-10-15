//==================================================================================================
//
// Purpose: Define Gaunt factors for Bremsstrahlung and Double Compton emission
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2011
// last modification: June 2011
//
//==================================================================================================

#ifndef Gaunt_factors_H
#define Gaunt_factors_H

//==================================================================================================
//
// only Double Compton emission
//
//==================================================================================================
double Gaunt_fac_DC(double x, double exp_x, double exp_x_phi, 
                    double Tg, double Te, 
                    double Np, double NHeII, double NHeIII);

//==================================================================================================
//
// only Bremsstrahlung
//
//==================================================================================================
double Gaunt_fac_BR(double x, double exp_x, double exp_x_phi, 
                    double Tg, double Te, 
                    double Np, double NHeII, double NHeIII);

//==================================================================================================
//
// Double Compton + Bremsstrahlung
//
//==================================================================================================
double Gaunt_fac_DC_BR(double x, double exp_x, double exp_x_phi, 
                       double Tg, double Te, 
                       double Np, double NHeII, double NHeIII);

#endif
//==================================================================================================
//==================================================================================================
