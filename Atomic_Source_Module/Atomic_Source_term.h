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
// 15.04.2018: added options for normalization of photon production rate in bin
// 08.01.2018: added escape probabilies and setup for pre-computed N1s solution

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
void Set_do_Nnu();         // return N_nu=<2 nu^2/c^2 * dnx_dt>_bin
void unSet_do_Nnu();       // return <dnx_dt>_bin

void Set_Norm_per_Dnu();   // <dn_dt>_bin / Dnu_bin
void unSet_Norm_per_Dnu(); // <dn_dt>_bin

double one_m_expmx(double x);

double fi_eq(int i, double T, Gas_of_Atoms &HIA);
double fi_eq(int n, int l, double T, Gas_of_Atoms &HIA);

double xc_atom(int i, double T, Gas_of_Atoms &HIA); // hnuc/kT
double xc_atom(int n, int l, double T, Gas_of_Atoms &HIA); // hnuc/kT

double R_nl_c_Dn(int n, int l, Gas_of_Atoms &HA, double Tbb, double (*Dn_n_fptr)(double));
double R_c_nl_Dn(int n, int l, Gas_of_Atoms &HA, double Tbb, double (*Dn_n_fptr)(double));
double S_fb_Dn(int n, int l, Gas_of_Atoms &HA, double Tbb, double (*Dn_n_fptr)(double));  //Si == Dalpha/fi - Dbeta

//====================================================================================================================
//
// main call of code
//
//--------------------------------------------------------------------------------------------------------------------
// N1s_mode == 0: b1s is computed internally [two iterations, first for standard CCR part]
//          == 1: b1s is set to provided solution
// Lyn_esc  == 0: set Pesc = 1.0, 1: use Sobolev for Lyn       [only at z<30000]
// Lyc_esc  == 0: set Pesc = 1.0, 1: use CS2007 for Lyc-escape [only at z<30000]
//--------------------------------------------------------------------------------------------------------------------
// vector<vector<double> > bi: will contain solutions for each iteration
//====================================================================================================================
void compute_source_terms_atomic(int N1s_mode, bool Lyn_esc, bool Lyc_esc,
                                 all_z_dep_vars &D, Gas_of_Atoms &HIA,
                                 const vector<double> &xarr,
                                 vector<vector<double> > &bi, Sparse_Matrix &Mat,
                                 //----------------------------------------------
                                 double (*Dn_n_func_DT)(double x),
                                 double (*Dn_n_func_dist)(double x),
                                 bool do_bb, bool do_fb,
                                 vector<double> &dnx_dt);

//====================================================================================================================
// version with one iteration only using fully quasi-stationary solution only
//====================================================================================================================
void compute_source_terms_atomic(bool Lyn_esc, bool Lyc_esc,
                                 all_z_dep_vars &D, Gas_of_Atoms &HIA,
                                 const vector<double> &xarr,
                                 vector<double> &bi, Sparse_Matrix &Mat,
                                 //----------------------------------------------
                                 double (*Dn_n_func_dist)(double x),
                                 bool do_bb, bool do_fb,
                                 vector<double> &dnx_dt);

//====================================================================================================================
// only add Ly-c absorption with simple equilibrium b1s
//====================================================================================================================
void compute_source_term_Lyc_eq(all_z_dep_vars &D, Gas_of_Atoms &HIA,
                                const vector<double> &xarr,
                                //----------------------------------------------
                                double (*Dn_n_func_dist)(double x),
                                vector<double> &dnx_dt);

//====================================================================================================================
//
// free-free output for comparison
//
//====================================================================================================================
void compute_source_term_ff(const all_z_dep_vars &D,
                            double (*Dn_n_f)(double x),
                            const vector<double> &xarr,
                            vector<double> &dnx_dt);

//====================================================================================================================
//
// double compton output for comparison
//
//====================================================================================================================
void compute_source_term_dc(const all_z_dep_vars &D,
                            double (*Dn_n_f)(double x),
                            const vector<double> &xarr,
                            vector<double> &dnx_dt);

//====================================================================================================================
//
// compute bin-averaged cross section
//
//====================================================================================================================
void compute_cross_sections_atomic(double Tg, double Te,
                                   Gas_of_Atoms &HIA,
                                   const vector<double> &xarr,
                                   bool do_bb, bool do_fb,
                                   vector<double> &sigma);

#endif
//====================================================================================================================
//====================================================================================================================
