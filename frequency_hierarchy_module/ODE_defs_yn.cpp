//============================================================================//
// Author: Tom Kite and Jens Chluba (April 2022)
// Last modification: August 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#include "freq_hierarchy.hpp"
#include "Source_functions.hpp"
#include "Initial_conditions.h"
#include "ODE_defs_yn.hpp"
#include "Cosmos.h"

// Global path for frequency hierarchy matrices (single definition)
std::string Komp_data = "frequency_hierarchy_module/matrices-v2.0/";

//============================================================================//
// yn setups
//============================================================================//
yn_system::yn_system(Cosmos* cosm_ptr, yn_system_pars pars):
FH_ODE_def{}, cosm{cosm_ptr}, pars{pars}
{
    num_jac = 0;
    heater = new No_heating{};
    source = new No_Source{};
    
    mixing_matrix = FH_read_matrix(Komp_data+"Y" + to_string(pars.n_max) + "/MkF.dat");
    mixing_matrix.insert(mixing_matrix.begin(), 1, vector<double>(mixing_matrix[0].size(), 0.0));
    for (vector<double>& row : mixing_matrix)
    {
        row.insert(row.begin(), 1, 0.0);
        row.push_back(0.0);
    }

    splines = &(spline_cache::get_instance());
    if (!splines->check_initialised())
        splines->initialise(*cosm);

    xc_functions.init(*cosm_ptr, pars.xc_treatment);

    int neq=set_indices();

    // Initialise the ODE_def parent class
    FH_ODE_def::set_neq(neq);
    FH_ODE_def::initialise();
}

//============================================================================//
int yn_system::set_indices()
{
    int counter = 0;
    index_map["theta_bg"] = counter++;
    for (int i{0}; i<=pars.n_max; ++i)
        index_map["y_" + to_string(i) + "_bg"] = counter++;
    index_map["mu_bg"] = counter++;
    
    index_theta_bg = index_map["theta_bg"];
    index_y_bg     = index_map["y_0_bg"];
    index_mu_bg    = index_map["mu_bg"];
    
    return counter;
}

//============================================================================//
void yn_system::background_update(double z)
{
    if(bg.zv == z) return;

    bg.zv = z;
    bg.Hz = cosm->H(z);
    bg.tcos = splines->tcos(z);

    bg.theta_cmb = cosm->ThetaCMB(z);
    bg.dtau_deta = cosm->dtau_deta(z);
    bg.dysc_deta = bg.dtau_deta*bg.theta_cmb;
    bg.deta_dz = cosm->deta_dz(z);

    bg.xc   = xc_functions.get_x_crit(z);
    bg.aT   = bg.dysc_deta*bg.xc*FH_constants::gamma_T;
    bg.amu  = bg.dysc_deta*bg.xc*FH_constants::gamma_N;
}

//============================================================================//
/*
 * Defines the system of ODEs for the yn_system.
 *
 * This function computes the time derivatives of the spectral distortion parameters
 * in the frequency hierarchy (FH) approach for cosmological thermalization.
 *
 * STATE VECTOR COMPOSITION:
 * state[0]           = theta_bg      (temperature distortion monopole)
 * state[1...n_max+1] = y_0, y_1, ... y_n_max (spectral distortion coefficients)
 * state[n_max+2]     = mu_bg         (chemical potential distortion monopole)
 *
 * DERIVATIVE VECTOR f:
 * f[i] = d(state[i])/dz where z is redshift (final output coordinate)
 * Internally computed as d/deta (conformal time), then converted to d/dz at the end.
 * This is NOT the output spectrum - it's the time evolution of distortion parameters.
 * The actual spectrum is reconstructed from these coefficients elsewhere.
 *
 * JACOBIAN COMPUTATION:
 * - col < 0: Compute full ODE system (normal evolution)
 * - col >= 0: Compute derivatives for Jacobian matrix construction
 *   When col=j, compute d(f[i])/d(state[j]) for all i
 *   This is used by adaptive ODE solvers for stability and accuracy.
 *
 * Inputs:
 *   - int: unused parameter (kept for interface compatibility)
 *   - double z: current redshift
 *   - double* state: current state vector [theta_bg, y_0, y_1, ..., y_n_max, mu_bg]
 *   - double* f: output derivative vector d(state)/d(eta)
 *   - int col: Jacobian column index (if >=0) or -1 for normal ODE evaluation
 */
//============================================================================//
void yn_system::def_ODE(int, double z, double* state, double *f, int col)
{
    // Update background cosmological quantities at redshift z
    background_update(z);

    // Initialize derivative vector to zero
    for (int i{0}; i<number_eqs; ++i) f[i] = 0.0;

    // Set up evaluation vector for Jacobian computation
    // For normal ODE (col<0): use actual state values
    // For Jacobian (col>=0): use unit vector with 1 at position 'col', 0 elsewhere
    vector<double> eval_vec(number_eqs);
    for (int i{0}; i<number_eqs; ++i)
        eval_vec[i] = (col < 0) ? state[i] : (col == i) ? 1.0  : 0.0;

    // dYi/dt = KYi = sum MIX_ij Yj
    int index = 0;
    for (const double& val : M_dot_V(mixing_matrix, eval_vec))
        f[index++] += bg.dysc_deta*val;  // bg.dysc_deta == dtau/deta * theta_CMB

    //========================================================================//
    // PHOTON THERMALIZATION TERMS
    //========================================================================//
    // These couple the chemical potential (mu) to temperature (theta) evolution
    // Represents double Compton emission/absorption and free-bound processes
    //========================================================================//
    f[index_theta_bg] += bg.aT *eval_vec.back();   // aT  == dtau/deta * x_c * gamma_T
    f[index_mu_bg   ] -= bg.amu*eval_vec.back();   // amu == dtau/deta * x_c * gamma_N

    //========================================================================//
    // EXTERNAL HEATING AND SOURCE TERMS
    //========================================================================//
    // Energy injection from various sources (decay, annihilation, etc.)
    // Only computed for full ODE evaluation, not Jacobian
    //========================================================================//
    if (col < 0)
    {
        // Heating term going into the Y component only
        // Comment: convert heating from d/dz to d/deta: deta/dz = -1/H(z)/(1+z)
        // Comment: 1/4 for conversion to Y source
        f[index_y_bg] += heater->eval(bg)/(-bg.deta_dz)/4.0;

        // Source terms, going into all components
        vector<double> source_coeffs = source->eval(bg);
       
        // the other physics terms are computed in d/deta
        // Heating is distributed across entire basis for generality
        // Normalization factor included in heating function (model-dependent)
        for (int i{0}; i<number_eqs; ++i)
            f[i] += source_coeffs[i]/(-bg.deta_dz);
    }

    //========================================================================//
    // FINAL COORDINATE TRANSFORMATION
    //========================================================================//
    // Convert all physics terms from conformal time eta to redshift z coordinate
    // dY/dz = (dY/deta) * (deta/dz) where deta/dz = -1/H(z)/(1+z)
    // All physics (scattering, injection, heating) computed in d/deta, then
    // converted to d/dz for the ODE solver setup
    //========================================================================//
    for (int i{0}; i<number_eqs; ++i) f[i] *= bg.deta_dz;

    return;
}
