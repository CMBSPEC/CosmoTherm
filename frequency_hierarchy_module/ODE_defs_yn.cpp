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

//============================================================================//
// yn setups
//============================================================================//
yn_system::yn_system(Cosmos* cosm_ptr, yn_system_pars pars):
FH_ODE_def{}, cosm{cosm_ptr}, pars{pars}
{
    num_jac = 0;
    heater = new No_heating{};
    source = new No_Source{};
    
    // Reading matrices
    Kompaneets_matrix     = FH_read_MK_matrix(pars.n_max);
    Thermalization_matrix = Kompaneets_matrix;
    //FH_show_matrix(Kompaneets_matrix); wait_f_r();

    splines = &(spline_cache::get_instance());
    if (!splines->check_initialised())
        splines->initialise(*cosm);

    xc_functions.init(*cosm_ptr, pars.xc_treatment);

    int neq=set_indices();
    y00.resize(neq, 0);
    MT_y00.resize(neq, 0);
    dS_dz.resize(neq, 0);

    // Initialise the ODE_def parent class
    FH_ODE_def::set_neq(neq);
    FH_ODE_def::initialise();
}

//============================================================================//
yn_system::~yn_system()
{
    delete heater;
    delete source;

    Kompaneets_matrix.clear();
    Thermalization_matrix.clear();
    y00.clear();
    MT_y00.clear();
    dS_dz.clear();
}

//============================================================================//
int yn_system::set_indices()
{
    int counter = 0;
    index_map["theta_bg"] = counter++;
    for (int n{0}; n<=pars.n_max; ++n)
        index_map["y_" + to_string(n) + "_bg"] = counter++;
    index_map["mu_bg"] = counter++;
    
    index_theta_bg = index_map["theta_bg"];
    index_y_bg     = index_map["y_0_bg"];
    index_mu_bg    = index_map["mu_bg"];
    
    return counter;
}

//============================================================================//
void yn_system::background_update(double z)
{
    if(bg.zv == z) return; // background updates only when z changes

    bg.zv = z;
    bg.Hz = cosm->H(z);
    bg.tcos = splines->tcos(z);

    bg.theta_cmb = cosm->ThetaCMB(z);
    bg.dtau_deta = cosm->dtau_deta(z);
    bg.dysc_deta = bg.dtau_deta*bg.theta_cmb;
    bg.deta_dz   = cosm->deta_dz(z);            // deta/dz = -1/H(z)

    bg.xc   = xc_functions.get_x_crit(z);
    bg.aT   = bg.xc*FH_constants::gamma_T;
    bg.amu  = bg.xc*FH_constants::gamma_N;
    
    //----------------------------------------------------------------------
    // only update modified terms
    //----------------------------------------------------------------------
    Thermalization_matrix    [0].back()=Kompaneets_matrix    [0].back()+bg.aT ;
    Thermalization_matrix.back().back()=Kompaneets_matrix.back().back()-bg.amu;
    //FH_show_matrix(Thermalization_matrix); wait_f_r();

    //----------------------------------------------------------------------
    // update sources
    //----------------------------------------------------------------------
    // update heating term
    dQ_dz=heater->eval(bg);
    
    // update photon source term
    dS_dz=source->eval(bg);
    // exclude average G term since it should be canceled by initial conditions
    if(!pars.initial_distortion) dS_dz[0]=0.0;
}

//============================================================================//
void yn_system::set_initial_spectrum(double z)
{
    if(!pars.initial_distortion) return;
    
    background_update(z);

    vector<double> yin=heater->y_initial(bg, pars.n_max);
    for(int iy=0; iy<pars.n_max+3; iy++) _state.y[iy]+=yin[iy];

    yin=source->y_initial(bg, pars.n_max);
    for(int iy=0; iy<pars.n_max+3; iy++) _state.y[iy]+=yin[iy];
    
    return;
}

//============================================================================//
double yn_system::check_Dz(double z)           // check what Dz ODE_def signals
{
    background_update(z);

    return min(heater->suggested_Dzabs(bg), source->suggested_Dzabs(bg));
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
 * - col <  0: Compute full ODE system (normal evolution)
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

    //--------------------------------------------------------------------------
    // Full ODE evaluation
    //--------------------------------------------------------------------------
    // Here, all physics (scattering, injection, heating) computed in d/deta
    //--------------------------------------------------------------------------
    if (col < 0)
    {
        //----------------------------------------------------------------------
        // get MT * y^(0)_0 == MK yj + Di
        //----------------------------------------------------------------------
        for(int i{0}; i<number_eqs; ++i) y00[i] = state[i];
        MT_y00=M_dot_V(Thermalization_matrix, y00);
        
        //----------------------------------------------------------------------
        // dy^(0)_0/deta with conversion dysc_deta == dtau/deta * theta_CMB
        //----------------------------------------------------------------------
        for(int i{0}; i<(int)MT_y00.size(); ++i) f[i] += bg.dysc_deta*MT_y00[i];

        //----------------------------------------------------------------------
        // Heating term going into the Y component only
        //----------------------------------------------------------------------
        // Comment: '-' from convention of heater / source terms
        // Comment: convert heating from d/dz to d/deta
        // Comment: 1/4 for conversion to Y source
        //----------------------------------------------------------------------
        f[index_y_bg] += -dQ_dz/bg.deta_dz/4.0;

        //----------------------------------------------------------------------
        // Source is distributed across entire basis for generality
        // Normalization factor included in source function (model-dependent)
        //----------------------------------------------------------------------
        for (int i{0}; i<(int)dS_dz.size(); ++i) f[i] += -dS_dz[i]/bg.deta_dz;
    }
    //--------------------------------------------------------------------------
    // evaluate Jacobian
    //--------------------------------------------------------------------------
    else
    {
        for (int i{0}; i<(int)Thermalization_matrix.size(); ++i)
            f[i] += bg.dysc_deta*Thermalization_matrix[i][col];
    }
    
    //--------------------------------------------------------------------------
    // FINAL COORDINATE TRANSFORMATION
    //--------------------------------------------------------------------------
    // Convert all physics terms from conformal time eta to redshift z coordinate
    // dY/dz = (dY/deta) * (deta/dz) where deta/dz = -1/H(z)/(1+z)
    // converted to d/dz for the ODE solver setup
    //--------------------------------------------------------------------------
    for (int i{0}; i<number_eqs; ++i) f[i] *= bg.deta_dz;

    return;
}
