//====================================================================================================================
//
// The code computes plasma emissivities given a spectral distortion from a blackbody at the electron temperature
// All outputs are in units Ne Nc c sigT.
//
// Author: Jens Chluba and Abir Sarkar
// The University of Manchester
// 
// Date: Oct-Nov 2017
//====================================================================================================================

#ifndef _ATOMIC_SOURCE_TERM_
#define _ATOMIC_SOURCE_TERM_

//====================================================================================================================
// Standards
//====================================================================================================================
#include <stdio.h>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <ctime>
#include <iomanip>
#include <cmath>
#include <limits.h>
#include <vector>

//====================================================================================================================
// Relevant external lib files
//====================================================================================================================
#include "Cosmos.h"
#include "Atom.h"
#include "Transition_matrix_setup_Thermalization.h"
#include "LA_solver.h"

//====================================================================================================================
void Set_do_Nnu();    // return N_nu=<2 nu^2/c^2 * dnx_dt>_bin
void unSet_do_Nnu();  // return <dnx_dt>_bin

double one_m_expmx(double x);

//====================================================================================================================
//
// main call of code
//
//====================================================================================================================
void compute_source_terms_atomic(const all_z_dep_vars &D, Gas_of_Atoms &HIAtom,
                                 const vector<double> &xarr,
                                 vector<double> &bi, Sparse_Matrix &Mat,
                                 bool do_bb, bool do_fb,
                                 double (*Dn_n_fptr)(double),
                                 vector<double> &dnx_dt);

//====================================================================================================================
//
// free-free output for comparison
//
//====================================================================================================================
void compute_source_term_ff(const all_z_dep_vars &D,
                            const vector<double> &xarr,
                            double (*Dn_n_fptr)(double),
                            vector<double> &dnx_dt);

//====================================================================================================================
//
// double compton output for comparison
//
//====================================================================================================================
void compute_source_term_dc(const all_z_dep_vars &D,
                            const vector<double> &xarr,
                            double (*Dn_n_fptr)(double),
                            vector<double> &dnx_dt);

//====================================================================================================================
//
// compute bin-averaged cross section
//
//====================================================================================================================
void compute_cross_sections_atomic(double Tg, double Te,
                                   Gas_of_Atoms &HIAtom,
                                   const vector<double> &xarr,
                                   bool do_bb, bool do_fb,
                                   vector<double> &sigma);

#endif
//====================================================================================================================
//====================================================================================================================
