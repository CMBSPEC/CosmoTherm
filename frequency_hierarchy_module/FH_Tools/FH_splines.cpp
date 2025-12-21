//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: Dec 2025
// University of Manchester
// All rights reserved.
//============================================================================//
// Dec 2025: introduced storage of bessel functions at first run [JC]

#include <iomanip>
#include <algorithm>
#include <utility>
#include <unordered_set>

#include <boost/math/special_functions/bessel.hpp>
#include <boost/math/interpolators/cardinal_cubic_b_spline.hpp>
#include <boost/random/mersenne_twister.hpp>
#include <boost/random/uniform_int_distribution.hpp>

#include "Cosmos.h"

#include "freq_hierarchy.hpp"
#include "FH_splines.hpp"

//============================================================================//
// spline_cache class
//============================================================================//
void spline_cache::initialise(Cosmos& cosm)
{
    //========================================================================//
    // load information from cosmology object
    //========================================================================//
    vector<double> lz_vals(points, 0.0);
    vector<double> eta_vals(points, 0.0);
    vector<double> ltcos_vals(points, 0.0);
    vector<double> ltau_C(points, 0.0);
    vector<double> ldtau_C_deta(points, 0.0);
    vector<double> lr_s(points, 0.0);

    for (size_t i=0; i<points; ++i)
    {
        lz_vals[i] = lz_min + stepsize*(double)i;
        double z = exp(lz_vals[i]);
        eta_vals[i] = cosm.eta(z)/const_Mpc;
        ltcos_vals[i] = log(cosm.t(z));
        ltau_C[i] = log(cosm.tau_C(z));
        ldtau_C_deta[i] = log(cosm.dtau_deta(z)*const_Mpc);
        lr_s[i] = log(cosm.r_s(z));
    }

    splines["eta"] = bspline(eta_vals.begin(), eta_vals.end(), lz_min, stepsize);
    splines["tcos"] = bspline(ltcos_vals.begin(), ltcos_vals.end(), lz_min, stepsize);
    splines["tau"] = bspline(ltau_C.begin(), ltau_C.end(), lz_min, stepsize);
    splines["dtau_deta"] = bspline(ldtau_C_deta.begin(), ldtau_C_deta.end(), lz_min, stepsize);
    splines["r_s"] = bspline(lr_s.begin(), lr_s.end(), lz_min, stepsize);

    vector<double> leta_vals(points, 0.0);
    vector<double> z_vals(points, 0.0);
    // Subtract some steps to avoid gsl boundary issues
    double leta_min = log(cosm.eta(exp(lz_max-2.0*stepsize))/const_Mpc);
    double leta_max = log(cosm.eta(exp(lz_min+2.0*stepsize))/const_Mpc);
    double new_stepsize = (leta_max-leta_min)/(double)points;
    gsl_loglin_interp_1d temp_interp;
    temp_interp.update(reverse(eta_vals), reverse(lz_vals));
    for (size_t i=0; i<points; ++i)
    {
        double leta = leta_min + new_stepsize*(double)i;
        leta_vals[i] = leta;
        z_vals[i] = exp(temp_interp.evaluate(exp(leta)));
    }

    splines["eta_to_z"] = bspline(z_vals.begin(), z_vals.end(), leta_min, new_stepsize);

    is_initialised = true;

    //verify(cosm);
}

void spline_cache::verify(Cosmos& cosm)
{
    boost::random::mt19937 gen;
    boost::random::uniform_int_distribution<> dist(0, 100'000);

    //for (int i=0; i<20; ++i)
    //{
    //    double z = exp(lz_min + dist(gen)/100'000.0*(lz_max-lz_min));
    //    cout << eta_to_z(z) << ",\t" << cosm.eta(z)/const_Mpc << endl;
    //}
    cout << "eta:" << endl;
    for (int i=0; i<20; ++i)
    {
        double z = exp(lz_min + dist(gen)/100'000.0*(lz_max-lz_min));
        cout << "\t" << eta(z) << ",\t" << cosm.eta(z)/const_Mpc << endl;
    }
    cout << "tcos:" << endl;
    for (int i=0; i<20; ++i)
    {
        double z = exp(lz_min + dist(gen)/100'000.0*(lz_max-lz_min));
        cout << "\t" << tcos(z) << ",\t" << cosm.t(z) << endl;
    }
    cout << "tau:" << endl;
    for (int i=0; i<20; ++i)
    {
        double z = exp(lz_min + dist(gen)/100'000.0*(lz_max-lz_min));
        cout << "\t" << tau(z) << ",\t" << cosm.tau_C(z) << endl;
    }
    cout << "dtau_deta:" << endl;
    for (int i=0; i<20; ++i)
    {
        double z = exp(lz_min + dist(gen)/100'000.0*(lz_max-lz_min));
        cout << "\t" << dtau_deta(z) << ",\t" << cosm.dtau_deta(z)*const_Mpc << endl;
    }
}
