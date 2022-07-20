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
#include "freq_hierarchy.hpp"

// ONLY USE THESE FOR N<=20. COULD OVERFLOW
namespace combinatorics
{
    long int nCr(long int n, long int r);
    long int stirlingS2(long int n, long int k);
    long int eulerian(long int n, long int m);
}

namespace spectra
{
    double bb_moment(double x, int k);
    double xm_dxm_nbb(double x, int k);
    double diff_N_boost_M_bb(double x, int N, int M);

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
    double OM(double x);
}

class spectrum_builder
{
private:
    double xmin, xmax;
    int npts;

    vector<double> xvals{};
    vector<double> output{};
    rdistortion_converter yi2ri;

public:
    spectrum_builder(double, double, int);
    ~spectrum_builder(){ xvals.clear(); output.clear(); }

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
    void add_Y10(double amp){ add_spectrum(amp, spectra::Y10); }
    void add_Y11(double amp){ add_spectrum(amp, spectra::Y11); }
    void add_Y12(double amp){ add_spectrum(amp, spectra::Y12); }
    void add_Y13(double amp){ add_spectrum(amp, spectra::Y13); }
    void add_Y14(double amp){ add_spectrum(amp, spectra::Y14); }
    void add_Y15(double amp){ add_spectrum(amp, spectra::Y15); }
    void add_M(double amp){ add_spectrum(amp, spectra::M); }
    void add_OM(double amp){ add_spectrum(amp, spectra::OM); }

    void add_yvec(vector<double>);
    void add_yvec_no_theta(vector<double>);

    void reset_output();
    vector<double> get_spectrum(){ return output; }
    vector<double> get_xvals(){ return xvals; }

    //============================================================================//
    // get representation in terms of residual distortions [JC, 20.07.2022]
    // Function returns array [x, DI_x] based on input T, y0, y1, …, yN, mu
    //============================================================================//
    vector<vector<double>> get_spectrum_ri(const vector<double> &yi, int rmax);
};

//================================================================================//
//================================================================================//
