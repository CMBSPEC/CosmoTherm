//============================================================================//
// Author: Tom Kite and Jens Chluba (April 2022)
// Last modification: August 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#ifndef YN_H
#define YN_H

#include "Cosmos.h"
#include "Source_functions.hpp"
#include "freq_hierarchy.hpp"
#include "xc_Imu_Jbb_treatment.hpp"

//============================================================================//
// Greens function ODE definition
//============================================================================//
struct yn_system_pars
{
    int n_max;              // nmax in yn hierarchy [==0, 1, 3,..., 13, 15]
    string xc_treatment;    // "xc_dc"       : DC only (non-relativistic)
                            // "xc_dc_rel"   : DC only (relativistic)
                            // "xc_br"       : BR only
                            // "xc_dc+xc_br" : DC + BR relativistic
                            // "xc_corr"     : visibility-calibrated effective turnover (Evangelista et al., arXiv:2501.12822)
                            // "no_emission" : set xc=0 to mimic no emission
    
    bool initial_distortion, PS_tight_coupling;// modified initial spectrum

    yn_system_pars(){ n_max=0; initial_distortion=0; PS_tight_coupling=0; xc_treatment="xc_dc+xc_br"; }
};

//============================================================================//
class yn_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    bg_quantities bg;
    spline_cache* splines;
    xc_Imu_Jbb_treatment xc_functions;
    yn_system_pars pars;
    
    vector<vector<double>> Kompaneets_matrix;       // Kompaneets matrix
    vector<vector<double>> Thermalization_matrix;   // models MK + DC&BR terms
    
    vector<double> y00, MT_y00;                     // y^(0)_0 and MT y^(0)_0

    Heating_function* heater;
    double dQ_dz;

    Source_function* source;
    vector<double> dS_dz;
    
    int index_theta_bg{-1}, index_y_bg{-1}, index_mu_bg{-1};

    int set_indices();

    void background_update(double);

public:
    yn_system(Cosmos*, yn_system_pars pars);
    ~yn_system();

    void set_heating(Heating_function* heat_in) { delete heater; heater = heat_in; }
    void set_source(Source_function* source_in) { delete source; source = source_in; }
    void set_initial_spectrum(double z);

    double check_Dz(double z);                  // check what Dz ODE_def signals

    void def_ODE(int, double, double*, double*, int);
};

//============================================================================//
//============================================================================//
#endif
