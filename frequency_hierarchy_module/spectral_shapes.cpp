//============================================================================//
// Author: Tom Kite (May 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//


#include<vector>
#include<functional>
#include<unordered_map>

#include "spectral_shapes.hpp"

struct pair_hash
{
    template <class T1, class T2>
    std::size_t operator() (const std::pair<T1, T2> &pair) const {
        return std::hash<T1>()(pair.first) ^ std::hash<T2>()(pair.second);
    }
};

// ONLY USE THESE FOR N<=20. COULD OVERFLOW
long int combinatorics::nCr(long int n, long int r)
{
    static unordered_map<pair<long int, long int>, long int, pair_hash> cache;
    if (cache.find({n, r}) != cache.end()) return cache[{n, r}];

    long int rval = (n == r || r==0) ? 1 : nCr(n - 1, r - 1) + nCr(n - 1, r);
    cache[{n, r}] = rval;
    return rval;

    //return (n == r || r==0) ? 1 : nCr(n - 1, r - 1) + nCr(n - 1, r);
}

// ONLY USE THESE FOR N<=20. COULD OVERFLOW
long int combinatorics::stirlingS2(long int n, long int k)
{
    static unordered_map<pair<long int, long int>, long int, pair_hash> cache;
    if (cache.find({n, k}) != cache.end()) return cache[{n, k}];

    if (k == n)
        return 1;
    if (k == 0 || k > n)
        return 0;

    long int rval = k * stirlingS2(n - 1, k) + stirlingS2(n - 1, k - 1);
    cache[{n, k}] = rval;
    return rval;

    //return k * stirlingS2(n - 1, k) + stirlingS2(n - 1, k - 1);
}

// ONLY USE THESE FOR N<=20. COULD OVERFLOW
long int combinatorics::eulerian(long int n, long int m)
{
    static unordered_map<pair<long int, long int>, long int, pair_hash> cache;
    if (cache.find({n,m}) != cache.end()) return cache[{n,m}];

    if (m >= n || n == 0)
        return 0;
    if (m == 0)
        return 1;

    long int rval = ( ( (n - m) * eulerian(n - 1, m - 1) ) + ( (m + 1) * eulerian(n - 1, m) ) );
    cache[{n,m}] = rval;
    return rval;

    //return ( ( (n - m) * eulerian(n - 1, m - 1) ) + ( (m + 1) * eulerian(n - 1, m) ) );
}

frequency_builder::frequency_builder(double xm, double xh, int n):
xmin{xm}, xmax{xh}, npts{n}
{
    xvals.clear();
    xvals.resize(npts, 0.0);
    init_xarr(xmin, xmax, &xvals[0], npts, 1, 0);

    reset_output();
}

void frequency_builder::add_spectrum(double amp, function<double(double)> func)
{
    for (int i{0}; i<npts; i++)
        output[i] += amp*pow(xvals[i], 3.0)*func(xvals[i]);
}

void frequency_builder::add_yvec(vector<double> amps)
{
    add_Ysz( amps[0] );
    for (int i{1}; i<(int)amps.size()-2; ++i)
        add_Yn( amps[i], i );
    add_M( amps[amps.size()-2] );
    add_G( amps[amps.size()-1] );
}

void frequency_builder::reset_output()
{
    output.clear();
    output.resize(npts, 0.0);
}
