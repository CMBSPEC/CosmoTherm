//==================================================================================================
// Author: Jens Chluba (Dec 2025)
//
// following https://ui.adsabs.harvard.edu/abs/2013MNRAS.434.1619C/abstract
//==================================================================================================

#ifndef INITIAL_CONDITIONS_H
#define INITIAL_CONDITIONS_H

#include <iostream>
#include <iomanip>
#include <string>
#include <fstream>
#include <cmath>

#include "Definitions.h"
#include "physical_consts.h"
#include "routines.h"
#include "Cosmos.h"

using namespace std;

//==================================================================================================
void set_initial_conditions_all(double keta, double z, Cosmos *cosm,
                                int index_phi,
                                int index_delta_dm, int index_v_dm,
                                int index_delta_b, int index_v_b,
                                int index_theta, int index_neutrino,
                                double* state, int neq, string pert_mode);

//==================================================================================================
//==================================================================================================

#endif
