//========================================================================================
// Author: Jens Chluba (July 2020)
// University of Manchester
//========================================================================================
// 21.02.2018: added separate function to evaluate collisions

#ifndef COLLISIONS_H
#define COLLISIONS_H

//========================================================================================
// approximations from Draine [based on Bell et al. 1983]
//========================================================================================
double Ric_expxc_HI (double Tm);
double Ric_expxc_HeI(double Tm);

//========================================================================================
// improved collison rates
//========================================================================================
double Ric_expxc_HI_Bell(double xc);
double Ric_HI_Bell(double xc);
double Ric_expxc_HeI_Bell(double xc);
double Ric_HeI_Bell(double xc);
double Ric_expxc_HeII_Bell(double xc);
double Ric_HeII_Bell(double xc);

//========================================================================================
// evaluation of ODE terms for collisions according to JPFRM2015
// https://ui.adsabs.harvard.edu/abs/2015MNRAS.451.2244C/abstract
//========================================================================================
void evaluate_collisions_RF(double z, double Hz, double fHe, double NH,
                            double Xe, double XHI, double XHeI,
                            double Tm, double fvec[]);

//========================================================================================
// evaluation of ODE terms for collisions new setup to include inverse process
//========================================================================================
void evaluate_collisions_BD_RF(double z, double Hz, double fHe, double NH,
                               double Xe, double XHI, double XHII,
                               double XHeI, double XHeII,
                               double Tm, double fvec[]);

#endif

//========================================================================================
//========================================================================================
