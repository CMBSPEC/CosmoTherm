//==============================================================================
// Author: Tom Kite (Sept 2021)
// Last modification: Nov 2021
// University of Manchester
// All rights reserved.
//==============================================================================

#ifndef T2_EVOL_H
#define T2_EVOL_H

#include <vector>
#include "Cosmos.h"
#include "Anisotropies.h"

using namespace std;

struct integration_variables
{
    string WT_fname = "Anisotropy_Module/T2_Module/spline_data/WT_spline_approx.dat";
    //string WT_fname = "Anisotropy_Module/T2_Module/spline_data/WT_spline_full.dat";
    string k2_fname = "Anisotropy_Module/T2_Module/spline_data/k2int_spline.dat";

    int int_power = 12;

    double WT_k1 = 100.0;
    double WT_k2 = 100.0;
    double WT_kmin = 1.0e0;
    double WT_kmax = 6.0e5;
    double WT_dkmin = 1.0e-6;
    double WT_dkmax = 3.0;

    double k1 = 100.0;
    double k2 = 100.0;
    double k3 = 100.0;

    double z = 1.0;
    double zmax = 1.0;

    integration_variables(){}
    ~integration_variables(){}
};

class T2_approx
{
public:
    int mem_index_eta = -1;
    int mem_index_kD = -1;
    int mem_index_rs = -1;

    vector<double> T2_spl_lnk;
    vector<int> mem_indices_T2;
    vector<tuple<double, double>> T2_spl_z_lims;

    vector<double> WT_spl_lnkx;
    vector<int> mem_indices_WT;

    vector<double> k2int_spl_lnkx;
    vector<int> mem_indices_k2int;

    Anisotropies* aniso_solver;

    bool nu_kD = true;

    integration_variables int_var;

    power_spectrum P_zeta;
    Cosmos *cosm_ptr;
    Parameters_from_initfile *params;

    T2_approx();
    T2_approx(Parameters_from_initfile *params, Cosmos *cosm_ptr_in);
    ~T2_approx();
    void init(Parameters_from_initfile *params, Cosmos *cosm_ptr_in);
    void init_splines(bool force_gen=false);
    void allocate_splines();

    // Spline generators
    void generate_T2_full_spline(int nz, int nk);
    void generate_WT_approx_spline(int nk, int ndk, string fname="Anisotropy_Module/T2_Module/spline_data/WT_spline_approx.dat");
    void generate_WT_full_spline(  int nk, int ndk, string fname="Anisotropy_Module/T2_Module/spline_data/WT_spline_full.dat");
    void generate_k2int_spline(int nk, int ndk, string fname="Anisotropy_Module/T2_Module/spline_data/k2int_spline.dat");

    // Spline loaders
    void load_T2_spline();
    void load_WT_spline(string fname="-1");
    void load_k2int_spline(string fname="-1");

    // Spline accessors
    double eta_spl(double z);
    double kD_spl(double z);
    double rs_spl(double z);

    double T2_full_spl(double k1, double lnz);
    double WT_spl(double k1, double k2);
    double WT_spl(double k1) {return WT_spl(k1, k1);}
    double k2int_spl(double k, double k1);

    // Approximate base quantities
    double J_bb(double z);
    double G_T(double z);
    double theta_2(double k, double z);
    double theta2_2_approx(double k1, double k2, double z);

    // Approximate integrated quantities
    double window_T_full(double k1, double k2, double z, double zmax);
    double window_T_approx(double k1, double k2, double z, double zmax=1.0e8);
    double k2_integral();
    double P_T_approx(double k, double z, double zmax=1.0e8);

    // Full integrated quantities
    //vector<double> window_T_full(double k1, double k2, vector<double> zs, double zmax=1.0e8);

    //vector<vector<double>> window_T_full_parallel(vector<double> kvec1, vector<double> kvec2,
    //                                              vector<double> zs, double zmax=1.0e8);

    // Useful overloads
    //double window_T_full(double k1, double k2, double z, double zmax)
    //{return window_T_full(k1, k2, vector<double>{z}, zmax)[0];}

    //double window_T_full(double k, double z, double zmax)
    //{return window_T_full(k, k, vector<double>{z}, zmax)[0];}

    //vector<double> window_T_full_parallel(vector<double> kvec1, vector<double> kvec2, double z, double zmax)
    //{return get_col(window_T_full_parallel(kvec1, kvec2, vector<double>{z}, zmax), 0);}

    //vector<vector<double>> window_T_full_parallel(vector<double> kvec, vector<double> zs, double zmax)
    //{return window_T_full_parallel(kvec, kvec, zs, zmax);}

    //vector<double> window_T_full_parallel(vector<double> kvec, double z, double zmax)
    //{return get_col(window_T_full_parallel(kvec, kvec, vector<double>{z}, zmax), 0);}


    // Output functions
    void debug_output(string name="");
    void window_samek_approx_output(string name="");
    void window_samek_full_output(string name="");
    void window_mixk_approx_output(string name="");
    void window_mixk_full_output(string name="");
    void window_dk_grid_output(string name="");
    void k2_integral_output(string name="");
    void k2_grid_output(string name="");
    void PT_output(string name="");
};

#endif
