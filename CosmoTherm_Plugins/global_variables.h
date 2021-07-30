#ifndef GLOBAL_VARIABLES_H
#define GLOBAL_VARIABLES_H

#include "Solve_PDE.h"
#include "Cosmos.h"

//==================================================================================================
// for passing on the data about cosmology and initial parameters
//==================================================================================================
struct Parameters_form_initfile
{
    //==============================================================================================
    // CosmoTherm run variables
    //==============================================================================================
    string runmode;
    string path, addname;            // output path and extension at end of name
    int verbosity;                   // level of messages printed while running

    int pertmode;                    // for anisotropy computations
    int lmax, kpts, zpts;
    double k, kmin, kmax;            // in Mpc^-1
    int aniso_fast;
    double TC_cutoff;                // cutoff < 0 means no TC limit applied

    //==============================================================================================
    // cosmological parameter structure as defined in Cosmos.h --> Class Cosmos
    //==============================================================================================
    Cosmos::parameters cosm_pars;    // defaults initially according to Cosmos-object settings

    //==============================================================================================
    // These are defined in Solve_PDE.h and provide the interface to the PDE problem setup.
    //==============================================================================================
    inputs_Solve_PDE SPDE_pars;

    //==============================================================================================
    // defaults
    //==============================================================================================
    Parameters_form_initfile();

    void show() const;
};

struct Greens_info
{
    int nz;                      // number of intermediate heating redshifts
    double zlow, zup;            // lower and upper heating redshift
    double zend;                 // ending redshift for run of Cosmotherm
    double Drho_rho;             // total energy injection

    Greens_info();

    void show() const;
};

struct Visibility_info : Greens_info
{
    string scenario;             // 'decay'   == decaying particle case
                                 // 'delta-t' == quasi-instantaneous at t = tcos(z_h)
                                 // 'delta-z' == quasi-instantaneous in z = z_h

    Visibility_info();

    void show() const;
};

#endif
