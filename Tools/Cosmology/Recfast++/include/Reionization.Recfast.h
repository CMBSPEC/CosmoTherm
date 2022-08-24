//===========================================================================================
// Author: Jens Chluba
// First implementation: August 2018
//===========================================================================================

//===========================================================================================
// This simple module to add reionization
//===========================================================================================

#ifndef REIONIZATION_H
#define REIONIZATION_H

//===========================================================================================
// evaluation of ODE terms for reionization
//===========================================================================================
void evaluate_reionization_terms(double z, double Hz, double Xe,
                                 double XHI, double XHeI, double XHeII,
                                 double CHI, double CHeI, double CHeII,
                                 double TM, double fvec[]); //JDMOD: Added TM

//===========================================================================================
// evaluate of ODE heating terms from reionization
//===========================================================================================
void evaluate_reionization_Te_terms(double z, double Hz, double Xe,
                                    double XHI, double XHeI, double XHeII,
                                    double TM, double &f_Te); //JDMOD: Added TM

#endif
//===========================================================================================
//===========================================================================================
