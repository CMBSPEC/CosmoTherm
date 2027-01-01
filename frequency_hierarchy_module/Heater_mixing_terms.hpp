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
#include "Cosmos.h"

#include "PS_models.hpp"

//==================================================================================================
// namespaces
//==================================================================================================
using namespace std;

//==================================================================================================
// main heater class
//==================================================================================================
class Heater_mixing
{
private:
    double k{0.01};                                               // heater at this large scale mode
    Cosmos cosm;
    
    Gaussian_curvature_PS *PSM;
    int npol{5}, lmax{4};
    bool use_TC_approx{0};
    bool with_polarization{1};
    int Chebyshev_pmax{12};
    
    double kD, kD_Mpc, polfac, cs, rs, taudot, R_b, R_nu, dtau_C_dlnz, Hc, zeval{-1.0};
    double klim_z, z_TC;
    
    void update_redshift(int z);
    
    string generate_name(string addname, bool use_approx);
    
    vector<double> generate_Legendre_P (double x, int lmax);
    vector<double> generate_Legendre_dP(double x, vector<double> &Pell);
    
    vector<double> k_arr, lk_arr, z_arr;
    vector<vector<vector<double> > > Theta_arr;
    vector<vector<double> > ThetaP_arr; // Theta^P_0 + Theta^P_2
    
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
    double ThetaP(int iz, double k);                      // Theta^P_0 + Theta^P_2
    double Quadrupole_heating(int iz, double k1, double k2);
    
    double Mhat(int iz, double k1, double k2, int ell);
    double Mhat(int iz, double k , double k1, double k2, int ell);
    double Mhat_av(int iz, double k, double k1, int ell);
    
    double k2_integral_full(int iz, double k1, int ell); // do full k2 integral
    double k2_integral(int iz, double k1, int ell);      // do full k2 integral for k ~ k1
    double k1_integral_log(int iz, int ell);             // using dlnk1 for integration
    double k1_integral_lin(int iz, int ell);             // using dk1 for integration
    double k1_integral_1_k(int iz, int ell);             // using d(1/k) for integration
    double k1_integral(int iz, int ell);                 // to switch between the two option easily
    
    int Get_nk(){ return k_arr.size(); }
    vector<double> Get_k_arr(){ return k_arr; }
    vector<double> Get_Theta_ell_k(int iz, int ell){ return Theta_arr[ell][iz]; }
    
    // when lmax<0 --> transfer database is not loaded and TC solutions are being offered only
    Heater_mixing(Cosmos &cosm, int lmax=2);
    Heater_mixing(Cosmos &cosm, double k, int lmax=2);
    Heater_mixing(Cosmos &cosm, Gaussian_curvature_PS *PSM, int lmax=2);
    Heater_mixing(Cosmos &cosm, Gaussian_curvature_PS *PSM, double k, int lmax=2);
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
    void output_integrand_k1(double z, double k, string fname, bool use_approx=0);

    void create_Heating_rate_Database(string tag, vector<double> kvals, int lmax, bool use_approx=0);
    void create_Heating_rate_Database(string tag, int nthreads, vector<double> kvals, int lmax, bool use_approx=0);
    void load_Heating_rate_Database(string tag, int lmax, bool use_approx=0);
    
    double eval_Source_function(double z, double k, int ell);
};

//==================================================================================================
//==================================================================================================
#endif // HEATERMIXING_H
