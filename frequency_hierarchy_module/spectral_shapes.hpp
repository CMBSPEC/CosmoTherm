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
public:
    virtual ~spectrum_builder(){}

    virtual vector<double> get_xvals() = 0;
    virtual vector<double> get_spectrum(const vector<double>&) = 0;
    virtual vector<double> get_spectrum_no_G(const vector<double>&) = 0;
    virtual string get_spectrum_label() = 0;
};

class yspectrum_builder: public spectrum_builder
{
private:
    double xmin = 0.01;
    double xmax = 50.0;
    int npts = 250;

    vector<double> xvals;

public:
    yspectrum_builder(){ init_xarr(xmin, xmax, xvals, npts, 1, 0); }
    ~yspectrum_builder(){ xvals.clear(); }

    vector<double> get_xvals(){ return xvals; }
    vector<double> get_spectrum(const vector<double>&);
    vector<double> get_spectrum_no_G(const vector<double>&);
    string get_spectrum_label(){ return "y"s; }
};

//============================================================================//
// convert computational variables (Theta, y0, y1, ..., yN, mu) to
// residual distortion parameters (rmax=5) [JC, 20.07.2022]
//============================================================================//
class rdistortion_converter
{
private:
    int Nmax;
    vector<vector<double>> yi2ri_matrix;

public:

    rdistortion_converter();
    ~rdistortion_converter(){ yi2ri_matrix.clear(); }

    vector<double> convert(const vector<double>&);
    vector<double> E_norm_convert(const vector<double>&);
};

//============================================================================//
// get representation of distortion in terms of residual distortions. Function
// returns array [x, DI_x] based on input T, y0, y1, …, yN, mu
// [JC, 20.07.2022]
//============================================================================//
class rspectrum_builder: public spectrum_builder
{
private:
    rdistortion_converter yi2ri;
    int rmax;

public:
    rspectrum_builder(int rmax_in=5): rmax{rmax_in} {};
    ~rspectrum_builder(){}

    vector<double> get_Tyrimu(const vector<double>&);
    vector<double> get_xvals();
    vector<double> get_spectrum(const vector<double>&);
    vector<double> get_spectrum_no_G(const vector<double>&);
    string get_spectrum_label(){ return "r"s + to_string(rmax); }
};

//============================================================================//
// New spectrum builder all from files
//============================================================================//
class new_rspectrum_builder: public spectrum_builder
{
private:
    double numin, numax, dnu;
    int rmax, n_nu;
    vector<double> energy_norms;
    vector<vector<double>> SED_vec;
    vector<vector<double>> rot_mat;

    void init(string);

public:
    new_rspectrum_builder(string folder_name): { init(folder_name); };
    ~new_rspectrum_builder(){}

    vector<double> get_Tyrimu(const vector<double>&);
    vector<double> get_xvals();
    vector<double> get_spectrum(const vector<double>&);
    vector<double> get_spectrum_no_G(const vector<double>&);
    string get_spectrum_label(){ return "r"s + to_string(rmax); }
};

//============================================================================//
//============================================================================//
