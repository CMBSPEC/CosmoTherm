//============================================================================//
// Author: Tom Kite and Jens Chluba (April 2022)
// Last modification: August 2022
// University of Manchester
// All rights reserved.
//============================================================================//
#ifndef ODE_defs_hpp
#define ODE_defs_hpp

#include "Cosmos.h"
#include "freq_hierarchy.hpp"
#include "ODE_defs_aniso.hpp"
#include "ODE_defs_aniso_deltae.hpp"

//============================================================================//
// delta_e variations
//============================================================================//
void update_deltae_terms(double z, Cosmos &cosm,
                         bg_quantities &bg,
                         aniso_system_pars &pars,
                         recombination_splines &rec);

vector<double> compute_Lambda(double sigmae, aniso_system_deltae_pars &pars);

//============================================================================//
// Helper functions used by multiple ODE systems
//============================================================================//
void algebraic_update_FH(double z, double kv, bg_quantities &bg, pert_vars &pv,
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

// for tensor perturbations
void add_Liouville_terms_tensor(double kv, double eta,
                                double *state, double *f,
                                int index, int n_ell, int m, int s);

void add_Liouville_jac_terms_tensor(double kv, double eta, double *f,
                                    int index, int n_ell, int m, int s,
                                    int col);

void add_Thomson_terms_tensor(const bg_quantities &bg, double *state,
                              double *f, int n_TEB, int index_h,
                              int index_theta_T, int index_theta_E, int index_theta_B);

void add_Thomson_jac_terms_tensor(const bg_quantities &bg, double *f,
                                  int n_TEB, int index_h,
                                  int index_theta_T, int index_theta_E, int index_theta_B,
                                  int col);

#endif
//============================================================================//
//============================================================================//
