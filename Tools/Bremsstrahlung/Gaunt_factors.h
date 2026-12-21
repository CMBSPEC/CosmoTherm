//==================================================================================================
//
// Purpose: Define Gaunt factors for Bremsstrahlung and Double Compton emission
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2011
// last modification   : Oct  2013
//
//==================================================================================================
// Oct 29th 2013: implemented separate nr and relativistic Gaunt-factors
// Oct  8th 2013: included switches for relativistic corrections to Gaunt-factors

#ifndef Gaunt_factors_H
#define Gaunt_factors_H

#include <vector>

//==================================================================================================
//
// only Double Compton emission
//
//==================================================================================================
double Gaunt_fac_DC_nr(double x, double Tg, double Te,
                       double Np, double NHeII, double NHeIII);

double Gaunt_fac_DC(double x, double Tg, double Te,
                    double Np, double NHeII, double NHeIII);

// The thermalization solver selects both corrections once per grid update.
void Gaunt_fac_DC_grid(const std::vector<double> &x, int nl, int nu, double Tg, double Te,
                       double fc, bool G0_rel, bool H_rel, std::vector<double> &Gdc);

//==================================================================================================
//
// only Bremsstrahlung
//
//==================================================================================================
double Gaunt_fac_BR_nr(double x, double Tg, double Te,
                       double Np, double NHeII, double NHeIII);

double Gaunt_fac_BR(double x, double Tg, double Te,
                    double Np, double NHeII, double NHeIII);

// Evaluate the active grid [nl, nu) without changing the boundary bins.
void Gaunt_fac_BR_grid(const std::vector<double> &x, int nl, int nu, double Tg, double Te,
                       double Np, double NHeII, double NHeIII, std::vector<double> &Gbr);

double Gaunt_fac_BR_brpack(double x, double Tg, double Te,
                           double Np, double NHeII, double NHeIII);

//==================================================================================================
//
// Double Compton + Bremsstrahlung
//
//==================================================================================================
double Gaunt_fac_DC_BR_nr(double x, double Tg, double Te,
                          double Np, double NHeII, double NHeIII);

double Gaunt_fac_DC_BR(double x, double Tg, double Te,
                       double Np, double NHeII, double NHeIII);

double Gaunt_fac_DC_BR_brpack(double x, double Tg, double Te,
                              double Np, double NHeII, double NHeIII);

#endif
//==================================================================================================
//==================================================================================================
