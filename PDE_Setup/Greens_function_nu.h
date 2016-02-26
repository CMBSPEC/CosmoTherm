//==================================================================================================
//
// Purpose: Greens function approximations and representation from Chluba 2015
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2015
// last modification   : June 2015
//
//==================================================================================================

#ifndef GREENS_FUNCTION_NU_H
#define GREENS_FUNCTION_NU_H

#include "Cosmos.h"

//==================================================================================================
//
// Low redshift approximations (a factor (2h/c^2) (kT/h)^4 was taken out)
//
//==================================================================================================
double Greens_low_z(double zi, double xi, double x, double yg, double tauff);
double Greens_low_z_high_freq(double zi, double xi, double x, double yg, double tauff=0.0);

#endif

//==================================================================================================
//==================================================================================================
