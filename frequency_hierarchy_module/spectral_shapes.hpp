//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//

//#pragma once

#ifndef SPECTRAL_SHAPES_H
#define SPECTRAL_SHAPES_H

#include <cmath>
#include <vector>
#include <algorithm>

#include "routines.h"

namespace combinatorics
{
    inline long long factorial(int n)
    {
        return (n == 0) ? 1 : n*factorial(n-1);
    }

    inline int nCr(int n, int r)
    {
        return (n == r || r==0) ? 1 : nCr(n - 1, r - 1) + nCr(n - 1, r);
    }

    inline long long stirling(int r, int n)
    {
        if (n == 0)
            return 0;

        if (r == n)
            return 1;

        if (n == 1)
            return factorial(r - 1);

        if (r - n == 1)
            return nCr(r, 2);

        return stirling(r - 1, n - 1) + (r - 1) * stirling(r - 1, n);
    }

    inline int eulerian(int n, int m)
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
    inline double bb_moment(double x, int k, int m)
    {
        double num = pow(-x, (double)k)*exp(-x);
        double den = pow(1.0-exp(-x), (double)k+1.0);
        return num/den * exp(-(double)m*x);
    }

    inline int diff_N_boost_M_coeff(int N, int M)
    {
        double rval{0.0};
        for (int k{0}; k<N; k++)
        {
            double temp{0.0};
            for (int m{1}; m<2*N+M-k; m++)
            temp += combinatorics::stirling(2*N-k+M, m);
            rval += combinatorics::nCr(N, k)*pow(3.0,k)*temp;
        }
        return rval;
    }

    inline double xm_dxm_nbb(double x, int k)
    {
        double rval{0.0};
        for (int m{0}; m<k-1; m++)
        rval += combinatorics::eulerian(k, m)*exp(-(double)m*x);
        return rval * pow(-x, (double)k)*exp(-x)/pow(1.0-exp(-x), (double)k+1.0);
    }

    inline double Yn(double x, int n) { return diff_N_boost_M_coeff(1, n)*xm_dxm_nbb(x, n); }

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
    inline double M(double x){ return G(x)*(Gamma_JC(2)/3/Gamma_JC(3) - 1.0/x); }


}


#endif
