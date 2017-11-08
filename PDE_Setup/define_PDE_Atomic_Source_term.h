//==================================================================================================
//
// Purpose: Setup Atomic source term part
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: Nov 2017
// last modification   : Nov 2017
///
//==================================================================================================

#ifndef DEFINE_ATOMIC_S_T_H
#define DEFINE_ATOMIC_S_T_H

//==================================================================================================
#include <vector>
#include "Cosmos.h"

using namespace std;

void compute_source_terms_atomic(double z, Cosmos &cosm, int nShells,
                                 const vector<double> &xarr,
                                 const vector<double> &Dnarr,
                                 double Tg, double Te,
                                 bool do_bb, bool do_fb,
                                 vector<double> &dnx_dz);

#endif
//==================================================================================================
//==================================================================================================



