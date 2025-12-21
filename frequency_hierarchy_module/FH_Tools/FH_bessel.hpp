//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: Dec 2025
// University of Manchester
// All rights reserved.
//============================================================================//
// Dec 2025: introduced storage of bessel functions at first run [JC]

#ifndef FH_BESSEL_H
#define FH_BESSEL_H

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
// FH bessel routines
//============================================================================//
namespace FH_bessel
{
    constexpr int ellmax = 4000;
    constexpr int Dl_high= 10;

    vector<int> ell_generator();

    double j_ell   (int, double);
    double j_ell_10(int, double);
    double j_ell_20(int, double);
    double j_ell_22(int, double);
}

class bessel_cache
{
private:
    const string path{"./FH_bessel_data/"};
    const string filename{"bessel_data_default.dat"};

    constexpr static double keta_max = 7500.0;
    constexpr static double keta_min = 0.0;
    constexpr static int    steps    = 12000;
    constexpr static double stepsize = (keta_max - keta_min)/(double)steps;
    
    unordered_map<int, boost::math::interpolators::cardinal_cubic_b_spline<double>> cache;

    bessel_cache() {}
    bessel_cache(bessel_cache const&) = delete;
    void operator=(bessel_cache const&) = delete;
    
    int check_for_file();
    int create_file(vector<vector<double>> &ketavec);
    int read_file(vector<vector<double>> &ketavec);

public:
    static bessel_cache& get_instance(){ static bessel_cache instance; return instance; }
    void initialise();
    void initialise_old();
    boost::math::interpolators::cardinal_cubic_b_spline<double>& operator[](int ell){ return cache[ell]; }

    void verify();
};

//============================================================================//
//============================================================================//
#endif
