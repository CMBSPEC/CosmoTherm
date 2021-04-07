//==================================================================================================
//
// Purpose: provide simple spectral functions like G, Y, M that appear often
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2015
// last modification   : Nov  2017
//
//==================================================================================================

#ifndef SPECTRAL_FUNCTIONS_H
#define SPECTRAL_FUNCTIONS_H

//==================================================================================================
//double one_minus_exp_mx(double x);                   // == 1-exp(-x)
double one_plus_2_np(double x);                      // == 1 + 2 np  == xi(x) in CosmoTherm paper
double m_np_1_plus_np(double x);                     // == -np(1+np) == zeta(x) in CosmoTherm paper

//double nbb_func(double x);                           // == 1/(exp(x)-1)
double nG_func(double x);                            // == x exp(x)/(exp(x)-1)^2 == - x * zeta(x)
double nY_func(double x);                            // == nG(x)(x coth(x/2)-4)
double nM_func(double x);                            // == nG(x)(0.4561-1/x)

double temperature_shift_pre(double x, double DelT); // == npl[x /(1+DelT)]-npl[(x )]
double temperature_shift(double xp, double DelT);    // == npl[xp*(1+DelT)]-npl[(xp)]

double G_func(double x);                             // == x^4 exp(x)/(exp(x)-1)^2
double Y_func(double x);                             // == G(x)(x coth(x/2)-4)
double M_func(double x);                             // == G(x)(0.4561-1/x)

#endif

//==================================================================================================
//==================================================================================================
