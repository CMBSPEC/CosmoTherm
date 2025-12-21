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

#include "freq_hierarchy.hpp"
#include "FH_bessel.hpp"

//============================================================================//
// Bessel constants
//============================================================================//
vector<int> FH_bessel::ell_generator(int Dl_high)
{
    vector<int> rval;
    int val = 2;
    while (val<ellmax)
    {
        rval.push_back(val);
        val += 1 + min(Dl_high, (int)(val/10));
    }

    rval.push_back(ellmax);
    return rval;
}

double FH_bessel::j_ell(int ell, double x)
{
    return bessel_cache::get_instance()[ell](x);
    //return boost::math::sph_bessel(ell, x);
}

double FH_bessel::j_ell_10(int ell, double x) // == d_x j_ell(x)
{
    double dell = 1.0*ell;
    return -bessel_cache::get_instance()[ell+1](x) + dell/x*bessel_cache::get_instance()[ell](x);
    //return -boost::math::sph_bessel(ell+1, x) + dell/x*boost::math::sph_bessel(ell, x);
}

double FH_bessel::j_ell_20(int ell, double x) // == (3 d^2_x j_ell(x) + j_ell(x))/2
{
    double dell = 1.0*ell;
    return (3.0*dell*(dell-1.0)/2.0/x/x-1.0)*bessel_cache::get_instance()[ell](x) + 3.0/x*bessel_cache::get_instance()[ell+1](x);
    //return (3.0*dell*(dell-1.0)/2.0/x/x-1.0)*boost::math::sph_bessel(ell, x) + 3.0/x*boost::math::sph_bessel(ell+1, x);
}

double FH_bessel::j_ell_22(int ell, double x) // see Hu & White, 1997
{
    double dell = 1.0*ell;
    double fac = (dell+2.0)*(dell+1.0)*(dell)*(dell-1.0);
    return pow(3.0/8.0*fac, 0.5)/x/x*bessel_cache::get_instance()[ell](x);
}

void bessel_cache::initialise()
{
    unordered_set<int> ells;
    vector<int> ellvec;
    
    for (int ell : FH_bessel::ell_generator())
    {
        ells.insert(ell);
        ells.insert(ell+1);
    }
    
    for (int ell : ells) ellvec.push_back(ell);
    ells.clear();

//    constexpr int k_chebyshev_power = 13;   // 12 is ok at the ~10% level
//    constexpr int keta_chebyshev_power = 10;
//
//    constexpr int ellmax = 4000;
//
//    constexpr double zmax = 2000;
//    constexpr double zmin = 1.0e-3;
//
//    constexpr static double keta_max = 7500.0;
//    constexpr static double keta_min = 0.0;
//    constexpr static int    steps    = 12000;

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), shared(ellvec)
#endif
    for (int ell : ellvec)
    {
        if (is_in(ell, cache)) continue;

        vector<double> ketavec;
        for (int i=0; i<steps; ++i)
        {
            double x = keta_min + (double)i*stepsize;
            ketavec.push_back(boost::math::sph_bessel(ell, x));
        }
        
        boost::math::interpolators::cardinal_cubic_b_spline<double> spl(ketavec.begin(), ketavec.end(), keta_min, stepsize);

#ifdef OPENMP_ACTIVATED
#pragma omp critical
#endif
        cache[ell] = spl;
    }
}

void bessel_cache::verify()
{
    boost::random::mt19937 gen;
    boost::random::uniform_int_distribution<> dist(0, 100'000);
    for (auto k_v : cache)
    {
        for (int i=0; i<20; ++i)
        {
            double x = keta_min + dist(gen)/100'000.0*(keta_max-keta_min);
            cout << k_v.second(x) << ",\t" << boost::math::sph_bessel(k_v.first, x) << endl;
        }
    }
}
