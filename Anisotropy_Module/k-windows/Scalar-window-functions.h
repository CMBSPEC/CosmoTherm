//==================================================================================================
//
// Computation of scalar window functions using approximate transfer functions.
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: July 2023
// last modification   : July 2023
//
//==================================================================================================
#ifndef SCALAR_K_WINDOWS_H
#define SCALAR_K_WINDOWS_H

#include <string>
#include "Cosmos.h"
#include "Distortion_branching_ratios.h"

using namespace std;

//==================================================================================================
//
// k-space window function approximations from http://arxiv.org/abs/1304.4596
//
//==================================================================================================
double Window_function_scalar_approx(double k, string Xsel="y");

//==================================================================================================
//
// k-space window function from integrals over energy branching ratios
// from http://arxiv.org/abs/1304.4596
//
//==================================================================================================
double Window_function_scalar_y(double k, Cosmos &cosm, string JX_Method="C");
double Window_function_scalar_mu(double k, Cosmos &cosm, string JX_Method="C");

void output_Wk_ymu(string fname, int nk, Cosmos &cosm, string JX_Method="C");

#endif
//==================================================================================================
//==================================================================================================
