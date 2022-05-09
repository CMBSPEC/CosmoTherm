//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//

//#pragma once

#ifndef SPECTRAL_SHAPES_H
#define SPECTRAL_SHAPES_H

#include <cmath>
#include <vector>
#include <algorithm>

#include "routines.h"


namespace spectra
{
    inline double bb(double x){ return 1.0/(exp(x)-1.0); }
    inline double G(double x){ return x*exp(x)/pow(exp(x)-1.0, 2.0); }
    inline double Ysz(double x){ return G(x)*(x*(exp(x)+1.0)/(exp(x)-1.0) - 4.0); }
    inline double M(double x){ return G(x)*(Gamma_JC(2)/3/Gamma_JC(3) - 1.0/x); }
}


#endif
