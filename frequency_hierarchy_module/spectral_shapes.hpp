//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#pragma once

#include <cmath>
#include <vector>
#include <algorithm>
#include <functional>

#include "routines.h"

namespace combinatorics
{
    inline long int factorial(int n)
    {
        return (n == 0) ? 1 : n*factorial(n-1);
    }

    inline long int nCr(int n, int r)
    {
        return (n == r || r==0) ? 1 : nCr(n - 1, r - 1) + nCr(n - 1, r);
    }

    inline long int stirlingS1(int r, int n)
    {
        if (n == 0)
            return 0;

        if (r == n)
            return 1;

        if (n == 1)
            return factorial(r - 1);

        if (r - n == 1)
            return nCr(r, 2);

        return stirlingS1(r - 1, n - 1) + (r - 1) * stirlingS1(r - 1, n);
    }

    inline long int stirlingS2(int n, int k)
    {
        if (k == n)
            return 1;
        if (k == 0 || k > n)
            return 0;
        return k * stirlingS2(n - 1, k) + stirlingS2(n - 1, k - 1);
    }

    inline long int eulerian(int n, int m)
    {
       if (m >= n || n == 0)
          return 0;
       if (m == 0)
          return 1;
       return ( ( (n - m) * eulerian(n - 1, m - 1) ) + ( (m + 1) * eulerian(n - 1, m) ) );
    }
}

namespace spectra
{
    double bb(double);

    inline double bb_moment(double x, int k)
    {
        return pow(-x, (double)k)*exp(-x)/pow(1.0-exp(-x), (double)k+1.0);
    }

    inline double xm_dxm_nbb(double x, int k)
    {
        if (k == 0)
            return bb(x);

        double rval{0.0};
        for (int m{k-1}; m>=0; m--)
            rval += (double)combinatorics::eulerian(k, m)*exp(-(double)m*x);
        return bb_moment(x, k)*rval;
    }

    inline double diff_N_boost_M_bb(double x, int N, int M)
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

    inline double Yn(double x, int n) { return diff_N_boost_M_bb(x, 1, n)/pow(-4.0, n); }

    inline double bb(double x){ return 1.0/(exp(x)-1.0); }
    inline double G(double x){ return x*exp(x)/pow(exp(x)-1.0, 2.0); }
    inline double Ysz(double x){ return G(x)*(x*(exp(x)+1.0)/(exp(x)-1.0) - 4.0); }
    inline double Y1(double x){ return Yn(x, 1); }
    inline double Y2(double x){ return Yn(x, 2); }
    inline double Y3(double x){ return Yn(x, 3); }
    inline double Y4(double x){ return Yn(x, 4); }
    inline double Y5(double x){ return Yn(x, 5); }
    inline double Y6(double x){ return Yn(x, 6); }
    inline double Y7(double x){ return Yn(x, 7); }
    inline double Y8(double x){ return Yn(x, 8); }
    inline double Y9(double x){ return Yn(x, 9); }
    inline double Y10(double x){ return Yn(x, 10); }
    inline double Y11(double x){ return Yn(x, 11); }
    inline double Y12(double x){ return Yn(x, 12); }
    inline double Y13(double x){ return Yn(x, 13); }
    inline double Y14(double x){ return Yn(x, 14); }
    inline double Y15(double x){ return Yn(x, 15); }
    inline double M(double x){ return G(x)*(0.4561 - 1.0/x); } // TODO higher precision parameter
}

class frequency_builder
{
private:
    double xmin, xmax;
    int npts;

    vector<double> xvals{};
    vector<double> output{};

public:
    frequency_builder(double, double, int);
    ~frequency_builder(){ xvals.clear(); output.clear(); }

    void add_spectrum(double, function<double(double)>);

    void add_bb(double amp){ add_spectrum(amp, spectra::bb); }
    void add_G(double amp){ add_spectrum(amp, spectra::G); }
    void add_Ysz(double amp){ add_spectrum(amp, spectra::Ysz); }
    void add_Yn(double amp, int n){ add_spectrum(amp, [&](double x){return spectra::Yn(x, n);}); }
    void add_Y1(double amp){ add_spectrum(amp, spectra::Y1); }
    void add_Y2(double amp){ add_spectrum(amp, spectra::Y2); }
    void add_Y3(double amp){ add_spectrum(amp, spectra::Y3); }
    void add_Y4(double amp){ add_spectrum(amp, spectra::Y4); }
    void add_Y5(double amp){ add_spectrum(amp, spectra::Y5); }
    void add_Y6(double amp){ add_spectrum(amp, spectra::Y6); }
    void add_Y7(double amp){ add_spectrum(amp, spectra::Y7); }
    void add_Y8(double amp){ add_spectrum(amp, spectra::Y8); }
    void add_Y9(double amp){ add_spectrum(amp, spectra::Y9); }
    void add_M(double amp){ add_spectrum(amp, spectra::M); }

    void add_yvec(vector<double> amps);

    void reset_output();
    vector<double> get_spectrum(){ return output; }
    vector<double> get_xvals(){ return xvals; }
};
