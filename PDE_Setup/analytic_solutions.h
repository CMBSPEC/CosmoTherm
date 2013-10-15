//==================================================================================================
//
// Purpose: compute analytic solutions to Kompaneets equation etc
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2011
// last modification   : Oct  2013
//
//==================================================================================================
// 14.10.2013: modified effective temperature and mu expressions to make them numerically stable

#ifndef ANALYTIC_SOLUTIONS_H
#define ANALYTIC_SOLUTIONS_H

//==================================================================================================
//
// simple conversion functions
//
//==================================================================================================
double compute_mu(double x, double Dnx, double Tg, double Te);
double compute_Tg_x(double x, double Dn, double Tg);
double compute_DTg_x(double x, double Dn, double Tg);

//==================================================================================================
//
// superposition of black bodies according to Burigana et al. 1991
//
//==================================================================================================
double superposition_of_bb(double x, double phi_0, double ye);

#endif

//==================================================================================================
//==================================================================================================
