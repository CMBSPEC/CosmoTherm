//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//
// Sara Evangelista (2024–2026) — numerical M spectral-shape option and 
// associated interpolation and spline handling.
//============================================================================//

#pragma once

#include <cmath>
#include <vector>
#include <string>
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

    inline double bb(double x){ return nbb_func(x); }
    inline double G(double x){ return x*exp(-x)/pow(one_minus_exp_mx(x), 2); }
    inline double Ysz(double x){ return G(x)*(x*(1.0+exp(-x))/one_minus_exp_mx(x) - 4.0); }

    inline double Y0(double x){ return Ysz(x); }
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

    inline double M(double x){ return G(x)*(0.45614425920673529191 - 1.0/x); }
    double OM(double x);
}

class spectrum_builder
{
public:
    virtual ~spectrum_builder(){}

    virtual vector<double> get_xvals() = 0;
    virtual vector<double> get_spectrum(const vector<double>&) = 0;
    virtual vector<double> get_distortion(const vector<double>&) = 0;
    virtual string get_spectrum_label() = 0;

    double get_Drho_rho_T(const vector<double> &yi);
    double get_Drho_rho_d(const vector<double> &yi);
    double get_Drho_rho_tot(const vector<double> &yi);
};

//============================================================================//
//
// Class for Yn representation
//
//============================================================================//
class yspectrum_builder: public spectrum_builder
{
private:
    double xmin = 0.001;
    double xmax = 50.0;
    int npts = 500;
    int spline_mem_M=-1;
    

    vector<double> xvals;
    vector<double> Gx, Mx;
    vector<vector<double>> Ykx; // Y==Y0

    vector<double> calc_spectrum(const vector<double> &yi, bool add_G=1);

public:
    yspectrum_builder(string M_treatment = "analytical");
    ~yspectrum_builder();

    vector<double> get_xvals(){ return xvals; }

    vector<double> get_spectrum(const vector<double> &yi){ return calc_spectrum(yi, 1); };
    vector<double> get_distortion(const vector<double> &yi){ return calc_spectrum(yi, 0); };
    string get_spectrum_label(){ return "computation-basis"; }
};

//============================================================================//
//
// Functionality of PCA projections [JC, 08.08.2022]
//
//============================================================================//

//============================================================================//
// Class to read PCA info
//============================================================================//
class PCA_basis
{
private:
    const double T0 = 2.726;
    const double I0 = 2.70216413*pow(T0/2.726, 3.0); // 10^-8 Jy/sr
    const double x0 = 0.017605339/(T0/2.726);
    
    string datadir;
    string basis_type; // == Observer or Scattering basis
    
    int nx, rmax;
    vector<double> Enorm, Normfac;
    vector<double> nuConf;
    
    // PCA info
    vector<vector<double>> PCA_vectors;

public:

    PCA_basis(){};
    PCA_basis(string config_dir);
    ~PCA_basis();
    void init(string config_dir);

    string Get_dir(){ return datadir; }
    double x2nuGHz(double x){ return x/x0; }
    double nuGHz2x(double nuGHz){ return nuGHz*x0; }
    double Get_I0(){ return I0; }
    
    int Get_nx(){ return nx; }
    int Get_rmax(){ return rmax; }
    string Get_basis_type(){ return basis_type; }

    // energies of modes
    double Get_Ei(int i);
    double Get_EG(){ return Enorm[0]; }
    double Get_EY(){ return Enorm[1]; }
    double Get_EM(){ return Enorm.back(); }
    
    double Get_ESi(int ir);
    double Get_Normfac(int ir);

    // access info
    vector<double> nuGHz, xvals;
    vector<double> G, Y, M;
    vector<double> Get_Si(int ir);
    
    double Get_Si(int ix, int ir);
    
    void output_spectra(string fname);
};

//============================================================================//
// convert computational variables (Theta, y0, y1, ..., yN, mu) to
// residual distortion parameters up to rmax [JC, 20.07.2022]
//============================================================================//
enum basis_request { scattering_basis, observer_basis };

class rdistortion_converter : public PCA_basis
{
private:
    int Nmax;
    vector<vector<double>> yi2ri_matrix;

public:

    rdistortion_converter(const basis_request &b);
    ~rdistortion_converter(){ yi2ri_matrix.clear(); }

    vector<double> convert(const vector<double> &yi);
    vector<double> convert_w_theta(const vector<double> &yi);
};

//============================================================================//
// get representation of distortion in terms of residual distortions.
// Function returns array [x, DI_x] based on input T, y0, y1, …, yN, mu
// [JC, 20.07.2022]
//============================================================================//
class rspectrum_builder : public rdistortion_converter, public spectrum_builder
{
private:
    int rmax_eval;
    vector<double> calc_spectrum(const vector<double> &yi, bool add_G=1);

public:
    rspectrum_builder(const basis_request &b, int rmax_in=5);
    ~rspectrum_builder(){}

    vector<double> get_Tyrimu(const vector<double> &yi);
    vector<double> get_xvals();

    vector<double> get_spectrum(const vector<double> &yi){ return calc_spectrum(yi, 1); };
    vector<double> get_distortion(const vector<double> &yi){ return calc_spectrum(yi, 0); };

    // compute representation of the distortion in chosen basis.
    // This assumes that NO G term is present ininput distortion spectrum.
    vector<double> get_Tymu(const vector<double> &DIx);
    vector<double> get_distortion_representation(const vector<double> &xv, const vector<double> &DIx);
    
    string get_spectrum_label(){ return Get_basis_type()+"_rmax" + to_string(rmax_eval); }
};

//============================================================================//
//============================================================================//
