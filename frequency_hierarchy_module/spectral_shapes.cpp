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
#include "global_variables.h"
#include "freq_hierarchy.hpp"

#include "./matrices/Si_vectors.cpp"

//============================================================================//
// Combinatorics
//============================================================================//
// ONLY USE THESE FOR N<=20. COULD OVERFLOW
long int combinatorics::nCr(long int n, long int r)
{
    pair<long int, long int> p{n, r};
    static unordered_map<pair<long int, long int>, long int, pair_hash> cache;
    if (cache.find(p) != cache.end()) return cache[p];

    long int rval = (n == r || r==0) ? 1 : nCr(n - 1, r - 1) + nCr(n - 1, r);
    cache[p] = rval;
    return rval;

    //return (n == r || r==0) ? 1 : nCr(n - 1, r - 1) + nCr(n - 1, r);
}

// ONLY USE THESE FOR N<=20. COULD OVERFLOW
long int combinatorics::stirlingS2(long int n, long int k)
{
    pair<long int, long int> p{n, k};
    static unordered_map<pair<long int, long int>, long int, pair_hash> cache;
    if (cache.find(p) != cache.end()) return cache[p];

    if (k == n)
        return 1;
    if (k == 0 || k > n)
        return 0;

    long int rval = k * stirlingS2(n - 1, k) + stirlingS2(n - 1, k - 1);
    cache[p] = rval;
    return rval;

    //return k * stirlingS2(n - 1, k) + stirlingS2(n - 1, k - 1);
}

// ONLY USE THESE FOR N<=20. COULD OVERFLOW
long int combinatorics::eulerian(long int n, long int m)
{
    pair<long int, long int> p{n, m};
    static unordered_map<pair<long int, long int>, long int, pair_hash> cache;
    if (cache.find(p) != cache.end()) return cache[p];

    if (m >= n || n == 0)
        return 0;
    if (m == 0)
        return 1;

    long int rval = ( ( (n - m) * eulerian(n - 1, m - 1) ) + ( (m + 1) * eulerian(n - 1, m) ) );
    cache[p] = rval;
    return rval;

    //return ( ( (n - m) * eulerian(n - 1, m - 1) ) + ( (m + 1) * eulerian(n - 1, m) ) );
}

//============================================================================//
// Spectra
//============================================================================//
double spectra::bb_moment(double x, int k)
{
    return pow(-x, (double)k)*exp(-x)/pow(1.0-exp(-x), (double)k+1.0);
}

double spectra::xm_dxm_nbb(double x, int k)
{
    if (k == 0)
        return bb(x);

    double rval{0.0};
    for (int m{k-1}; m>=0; m--)
        rval += (double)combinatorics::eulerian(k, m)*exp(-(double)m*x);
    return bb_moment(x, k)*rval;
}

double spectra::diff_N_boost_M_bb(double x, int N, int M)
{
    double rval{0.0};
    for (int k{0}; k<=N; k++)
    {
        double temp{0.0};
        for (int ell{2*N+M-k}; ell>=1; ell--)
            temp += (double)combinatorics::stirlingS2(2*N-k+M, ell)*xm_dxm_nbb(x, ell);
        rval += (double)combinatorics::nCr(N, k)*pow(3.0, (double)k)*temp;
    }
    return rval;
}

double spectra::OM(double x)
{
    return exp(x)*x*(PI*PI * (1.0 + exp(x)*(-1.0+x) + x) - 18.0*(1.0+exp(x))*FH_constants::Zeta3)/18.0/pow(exp(x)-1.0, 3.0)/FH_constants::Zeta3;
}


//============================================================================//
// Frequency builder
//============================================================================//
spectrum_builder::spectrum_builder(double xm, double xh, int n):
xmin{xm}, xmax{xh}, npts{n}
{
    xvals.clear();
    xvals.resize(npts, 0.0);
    init_xarr(xmin, xmax, &xvals[0], npts, 1, 0);

    reset_output();
}

void spectrum_builder::add_spectrum(double amp, function<double(double)> func)
{
    for (int i{0}; i<npts; i++)
        output[i] += amp*pow(xvals[i], 3.0)*func(xvals[i]);
}

void spectrum_builder::add_yvec(vector<double> amps)
{
    add_Ysz( amps[0] );
    for (int i{1}; i<(int)amps.size()-2; ++i)
        add_Yn( amps[i], i );
    add_M( amps[amps.size()-2] );
    add_G( amps[amps.size()-1] );
}

void spectrum_builder::add_yvec_no_theta(vector<double> amps)
{
    add_Ysz( amps[0] );
    for (int i{1}; i<(int)amps.size()-1; ++i)
        add_Yn( amps[i], i );
    add_M( amps[amps.size()-1] );
}

void spectrum_builder::reset_output()
{
    output.clear();
    output.resize(npts, 0.0);
}

//============================================================================//
// get representation in terms of residual distortions [JC, 20.07.2022]
// Function returns array [x, DI_x] based on input T, y0, y1, …, yN, mu
//============================================================================//
vector<vector<double>> spectrum_builder::get_spectrum_ri(const vector<double> &yi, int rmax)
{
    if(rmax>5) throw_error("spectrum_builder::get_spectrum_ri", "choose rmax<=5", 1);

    vector<double> Tymuri=yi2ri.convert_yi2ri(yi);
    vector<vector<double>> xDI(2, vector<double>(PCA::nx, 0.0));

    for(int k=0; k<PCA::nx; k++)
    {
        xDI[0][k]=PCA::nuGHz2x(PCA::nuGHz[k]);

        xDI[1][k]+=PCA::G[k]*Tymuri[0];
        xDI[1][k]+=PCA::Y[k]*Tymuri[1];

        if(rmax>=1) xDI[1][k]+=PCA::S1[k]*Tymuri[1+1];
        if(rmax>=2) xDI[1][k]+=PCA::S2[k]*Tymuri[1+2];
        if(rmax>=3) xDI[1][k]+=PCA::S3[k]*Tymuri[1+3];
        if(rmax>=4) xDI[1][k]+=PCA::S4[k]*Tymuri[1+4];
        if(rmax>=5) xDI[1][k]+=PCA::S5[k]*Tymuri[1+5];

        xDI[1][k]+=PCA::M[k]*Tymuri.back();

        xDI[1][k]/=PCA::I0; // to remove units of the PCA vectors
    }

    return xDI;
}

//============================================================================//
//============================================================================//
