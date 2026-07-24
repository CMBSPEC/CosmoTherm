//==================================================================================================
//
// class to provide ell-dependent heating functions from temperature mixing
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: July 2022
// last modification   : July 2022
//
//==================================================================================================

#ifndef HEATERMIXING_H
#define HEATERMIXING_H

//==================================================================================================
// Standards
//==================================================================================================
#include <stdio.h>
#include <iostream>
#include <fstream>
#include <string>
#include <ctime>
#include <iomanip>
#include <cmath>
#include <limits.h>
#include <vector>
#include <omp.h>

//==================================================================================================
// required libs
//==================================================================================================
#include "Definitions.h"
#include "physical_consts.h"
#include "routines.h"
#include "Integration_routines.h"
#include "Cosmos.h"

//==================================================================================================
// namespaces
//==================================================================================================
using namespace std;

//==================================================================================================
// class for power spectra
//==================================================================================================
class Gaussian_curvature_PS
{
private:

    string model{"None"};

public:

    Gaussian_curvature_PS() = default;
    virtual ~Gaussian_curvature_PS() = default;

    string Get_model(){ return model; }
    double P_S(double k){ return 2.0*PI2*Delta_S(k)/pow(k, 3); }
    virtual double Delta_S(double k) = 0;
};

//==================================================================================================
class LCDM_PS final : public Gaussian_curvature_PS
{
private:
    
    string model{"LCDM"};
    
    double k0{0.002}, AS{2.4e-9}, nS{0.96}, nrun{0.0};
    double Delta_LCDM(double k) { return AS*pow(k/k0, nS-1.0+0.5*nrun*log(k/k0)); }

public:
    
    LCDM_PS(){}
    LCDM_PS(double k0, double AS, double nS, double nrun) : k0{k0}, AS{AS}, nS{nS}, nrun{nrun} {}
    ~LCDM_PS(){}

    // standard power-law with running
    double Delta_S(double k) override { return Delta_LCDM(k); }
};

//==================================================================================================
class M1_PS final : public Gaussian_curvature_PS
{
private:
    
    string model{"M1"};
    
    // M1 = Ap (k/kp)^np-1 exp(-k/kc)
    double kp{1.0e+0}, Ap{1.0e-5}, np{2.0}, kc{1.0e+3};
    double Delta_M1(double k) { return Ap*pow(k/kp, np-1.0) * exp(-k/kc); }

public:
    
    M1_PS(){}
    M1_PS(double kp, double Ap, double np, double kc) : kp{kp}, Ap{Ap}, np{np}, kc{kc} {}
    ~M1_PS(){}

    // standard power-law with running
    double Delta_S(double k) override { return Delta_M1(k); }
};

//==================================================================================================
class Multiple_PS final : public Gaussian_curvature_PS
{
private:
    
    string model{"Multiple"};
    
    vector<Gaussian_curvature_PS*> PSM;
    double Delta_Multiple(double k);

public:
    
    Multiple_PS(){}
    Multiple_PS(vector<Gaussian_curvature_PS*> PSM);
    ~Multiple_PS(){}

    // standard power-law with running
    double Delta_S(double k) override { return Delta_Multiple(k); }
};

//==================================================================================================
// main heater class
//==================================================================================================
class Heater_mixing
{
private:
    double k{0.01};                                               // heater at this large scale mode
    Cosmos cosm;
    
    Gaussian_curvature_PS *PSM;
    int istart{0}, npol{5}, lmax{4};
    bool use_TC_approx{0};
    bool with_polarization{1};
    int Chebyshev_pmax{8};
    
    double kD, polfac, cs, rs, taudot, R_b, R_nu, dtau_C_dlnz, Hc, zeval{-1.0};
    
    void update_redshift(int z);
    
    vector<double> generate_Legendre_P (double x, int lmax);
    vector<double> generate_Legendre_dP(double x, vector<double> &Pell);
    
    vector<double> k_arr, lk_arr, z_arr;
    vector<vector<vector<double> > > Theta_arr;
    
    vector<double> lka_S, lza_S;
    vector<vector<vector<double> > > S_arr;
    void init();
    
public:
    
    double Get_k(){ return k; }
    string Get_model(){ return PSM->Get_model(); }
    double Delta_S(double k){ return PSM->Delta_S(k); }
    double P_S(double k){ return PSM->P_S(k); }
    
    double Theta1g_tc(int iz, double k);
    double Theta2_tc_CG(int iz, double k);
    double Theta2_tc(int iz, double k);
    double Theta_tc(int iz, double k, int ell);
    double Theta(int iz, double k, int ell);
    
    double Mhat(int iz, double k1, double k2, int ell);
    double Mhat(int iz, double k , double k1, double k2, int ell);
    double Mhat_av(int iz, double k, double k1, int ell);
    
    double k2_integral_full(int iz, double k1, int ell); // do full k2 integral
    double k2_integral(int iz, double k1, int ell);      // do full k2 integral for k ~ k1
    double k1_integral(int iz, int ell);
    
    int Get_nk(){ return k_arr.size(); }
    vector<double> Get_k_arr(){ return k_arr; }
    vector<double> Get_Theta_ell_k(int iz, int ell){ return Theta_arr[ell][iz]; }
    
    // when lmax<0 --> transfer database is not loaded and TC solutions are being offered only
    Heater_mixing(Cosmos &cosm, int lmax=2);
    Heater_mixing(Cosmos &cosm, double k, int lmax=2);
    Heater_mixing(Cosmos &cosm, double k, Gaussian_curvature_PS *PSM, int lmax=2);
    ~Heater_mixing();
    
    void Switch_to_using_approximation(){ use_TC_approx = 1; }
    void Switch_to_using_Database(){ use_TC_approx = 0; }
    
    void Set_k(double kv){ k=kv; return; }
    int Get_nz(){ return z_arr.size(); }
    double Get_z(int iz){ return z_arr[iz]; }
    vector<double> Get_z_arr(){ return z_arr; }
    unsigned long Get_z_index(double z);
    
    void write_k_slices(string fname, int ell);
    void output_Theta_ell_k_examples(double z, string fname, bool use_approx=0);
    void output_Heating_rates_examples(double kv, string fname, bool use_approx=0);
    void create_Heating_rate_Database(string addname, vector<double> kvals, int lmax, bool use_approx=0);
    void create_Heating_rate_Database(string addname, int nthreads, vector<double> kvals, int lmax, bool use_approx=0);

    void load_Heating_rate_Database(int lmax, bool use_approx=0);
    double eval_Source_function(double z, double k, int ell);
};

//==================================================================================================
//==================================================================================================
#endif // HEATERMIXING_H
