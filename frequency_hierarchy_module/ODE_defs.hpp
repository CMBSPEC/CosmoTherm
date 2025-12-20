//============================================================================//
// Author: Tom Kite and Jens Chluba (April 2022)
// Last modification: August 2022
// University of Manchester
// All rights reserved.
//============================================================================//
#ifndef ODE_defs_hpp
#define ODE_defs_hpp

//============================================================================//
// Helper functions used by multiple ODE systems
//============================================================================//
void set_adiabatic_FH(double ktau, double R_Nu,
                      int neq, int index_phi,
                      int index_delta_dm, int index_v_dm,
                      int index_delta_b, int index_v_b,
                      int index_theta, int index_neutrino,
                      double* state);

void algebraic_update_FH(double z, double kv, bg_quantities &bg,
                         int index_phi, int index_delta_dm, int index_delta_b,
                         int index_v_b, int index_theta, int index_neutrino,
                         double* state, int col);

void add_Liouville_terms(double kv, double eta,
                         double *state, double *f,
                         int index, int n_ell);

void add_Liouville_jac_terms(double kv, double eta, double *f,
                             int index, int n_ell, int col);

void add_Thomson_terms(const bg_quantities &bg, double *state,
                       double *f, bool include_pol,
                       int index_v_b, int index_theta, int index_theta_P,
                       int n_theta);

void add_Thomson_jac_terms(const bg_quantities &bg, double *f, bool include_pol,
                           int index_v_b, int index_theta, int index_theta_P,
                           int n_theta, int col);

void add_Thomson_terms_SD(double dtau_deta,
                          double *state, double *f,
                          int index_0, int n_ell);

void add_Thomson_jac_terms_SD(double dtau_deta,
                              double *state, double *f,
                              int index_0, int n_ell, int col);

#endif
//============================================================================//
//============================================================================//
