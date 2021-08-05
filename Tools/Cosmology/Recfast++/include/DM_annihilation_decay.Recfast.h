//===========================================================================================
// Author: Jens Chluba
// Last modification: March 2020
// CITA, University of Toronto
// All rights reserved.
//===========================================================================================
// 03.03.2020: extended branching ratios to include HeII

//===========================================================================================
// This simple module allows to add the ionizing effect of DM-annihilation and decays.
// The important equations as implemented here were given in Chluba 2010 and then augmented
// to allow for decaying particles. Original works are Chen & Kamionkowski 2004 and
// Padmanabhan & Finkbeiner 2005.
//===========================================================================================

#ifndef DM_ANNIHILATION_DECAY_H
#define DM_ANNIHILATION_DECAY_H

#include <string>

//===========================================================================================
// evaluation of ODE terms given heating rate
//===========================================================================================
void evaluate_ionization_heating_excitation_terms(double z, double Hz, double Xe,
                                                  double XHI, double XHeI, double XHeII,
                                                  double CHI, double CHeI, double CHeII,
                                                  double dE_dz, double fvec[]);

//===========================================================================================
// evaluation of ODE terms for annihilation
//===========================================================================================
void evaluate_DM_annihilation_terms(double z, double Hz, double Xe,
                                    double XHI, double XHeI, double XHeII,
                                    double CHI, double CHeI, double CHeII,
                                    double fDM, double fvec[]);

//===========================================================================================
// evaluation of ODE terms for decay
//-------------------------------------------------------------------------------------------
// fdec      == fraction of dark matter that is decaying. 0<= fdec <= 1
// Gamma_dec == decay rate in sec. This is >~ 10^-17 sec for long-lived particles
// xinj0     == injection frequency at z=0; this is needed when computing the heating rate
//===========================================================================================
void evaluate_DM_decay_terms(double z, double Hz, double t_cos, double Xe,
                             double XHI, double XHeI, double XHeII,
                             double CHI, double CHeI, double CHeII,
                             double fdec, double Gamma_dec, double xinj0,
                             std::string scenario, double fvec[]);

#endif
//===========================================================================================
//===========================================================================================
