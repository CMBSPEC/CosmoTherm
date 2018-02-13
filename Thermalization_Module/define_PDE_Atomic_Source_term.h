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
#include "define_PDE.h"

using namespace std;

void compute_source_terms_atomic(double z, Cosmos &cosm, int nShells,
                                 const vector<double> &xarr,
                                 const vector<double> &Dnarr,
                                 double Tg, double Te,
                                 bool do_bb, bool do_fb,
                                 vector<double> &dnx_dz,
                                 bool do_output=0);

void compute_sigma_atomic(double z, Cosmos &cosm, int nShells,
                          const vector<double> &xarr,
                          double Tg, double Te,
                          bool do_bb, bool do_fb,
                          vector<double> &sigma,
                          bool do_output=0);

void compute_sigmaLyc_atomic(double z, Cosmos &cosm, int nShells,
                             const vector<double> &xarr,
                             double Tg, double Te,
                             vector<double> &sigma,
                             bool do_output);

//==================================================================================================
double compute_T_atomic(double z,
                        const vector<double> &xarr,
                        const vector<double> &yarr,
                        const vector<double> Int_li,
                        double phi, int nShells,
                        const vars_PDE_def &DEF);

double compute_T_atomic_drho(double z,
                             const vector<double> &xarr,
                             const vector<double> &yarr,
                             const vector<double> Int_li,
                             int nShells,
                             const vars_PDE_def &DEF);

#endif
//==================================================================================================
//==================================================================================================



