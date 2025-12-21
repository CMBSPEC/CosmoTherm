//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: Dec 2025
// University of Manchester
// All rights reserved.
//============================================================================//

#ifndef FH_SPLINES_H
#define FH_SPLINES_H

//============================================================================//
// Includes
//============================================================================//
#include <list>
#include <fstream>
#include <utility>
#include <unordered_map>
#include <functional>
#include <string>

#include <boost/math/interpolators/cardinal_cubic_b_spline.hpp>

using namespace std;

//============================================================================//
// spline_cache class
//============================================================================//
class spline_cache
{
public:
    using bspline = boost::math::interpolators::cardinal_cubic_b_spline<double>;
    static spline_cache& get_instance(){ static spline_cache instance; return instance; }
    bool check_initialised(){ return is_initialised; }
    void initialise(Cosmos&);
    void verify(Cosmos&);

    inline double eta_to_z(const double& eta){ return splines["eta_to_z"](log(eta)); }
    inline double eta(const double& z){ return splines["eta"](log(z)); }
    inline double tcos(const double& z){ return exp(splines["tcos"](log(z))); }
    inline double tau(const double& z){ return exp(splines["tau"](log(z))); }
    inline double dtau_deta(const double& z){ return exp(splines["dtau_deta"](log(z))); }
    inline double r_s(const double& z){ return exp(splines["r_s"](log(z))); }
    inline double f_visi(const double& z){ return exp(-tau(z))*const_Mpc; }
    inline double g_visi(const double& z){ return dtau_deta(z)*exp(-tau(z)); }

private:
    constexpr static double lz_max = log(1.0e+12);
    constexpr static double lz_min = log(1.0e-4);
    constexpr static size_t points = 5000;
    constexpr static double stepsize = (lz_max - lz_min)/(double)points;

    bool is_initialised = false;

    unordered_map<string, bspline> splines;

    spline_cache() {}
    spline_cache(bessel_cache const&) = delete;
    void operator=(bessel_cache const&) = delete;
};

//============================================================================//
//============================================================================//
#endif
