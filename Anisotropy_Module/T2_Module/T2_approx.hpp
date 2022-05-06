//============================================================================//
// Author: Tom Kite (Sept 2021)                                               //
// Last modification: Dec 2021                                                //
// University of Manchester                                                   //
// All rights reserved.                                                       //
//============================================================================//

#ifndef T2_EVOL_H
#define T2_EVOL_H

#include <vector>
#include <string>

#include "Cosmos.h"
#include "Anisotropies.hpp"
#include "T2_slice_stack.hpp"

using namespace std;

struct integration_variables
{
    string WT_approx_slice_fname = "Anisotropy_Module/T2_Module/spline_data/WT_spline_approx.dat";
    string WT_full_slice_fname = "Anisotropy_Module/T2_Module/spline_data/WT_spline_full.dat";
    string k2int_approx_slice_fname = "Anisotropy_Module/T2_Module/spline_data/k2int_approx_spline.dat";
    string k2int_full_slice_fname = "Anisotropy_Module/T2_Module/spline_data/k2int_full_spline.dat";

    string WT_approx_stack_fname = "Anisotropy_Module/T2_Module/spline_data/WTstack_approx/";
    string WT_full_stack_fname = "Anisotropy_Module/T2_Module/spline_data/WTstack_full/";
    string k2int_approx_stack_fname = "Anisotropy_Module/T2_Module/spline_data/k2int_approx_stack/";
    string k2int_full_stack_fname = "Anisotropy_Module/T2_Module/spline_data/k2int_full_stack/";

    int int_power = 14;

    double WT_kmin = 1.0e0;
    double WT_kmax = 6.0e5;
    double WT_dkmin = 1.0e-6;
    double WT_dkmax = 3.0;
    double WT_zmin = 1.0e3;
    double WT_zmax = 5.0e9;

    double WT_k1 = 100.0;
    double WT_k2 = 100.0;
    double k1 = 100.0;
    double k2 = 100.0;
    double k3 = 100.0;
    double zmin = 1.0e0;
    double zmax = 1.0e10;


    integration_variables(){}
    ~integration_variables(){}
};

class T2_approx
{
public:
    bool generated_WT_approx_slice = false;
    bool generated_WT_approx_stack = false;
    bool generated_WT_full_slice = false;
    bool generated_WT_full_stack = false;
    bool generated_k2int_approx_slice = false;
    bool generated_k2int_approx_stack = false;
    bool generated_k2int_full_slice = false;
    bool generated_k2int_full_stack = false;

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

    WT_slice* WT_approx_slice;
    interpolation_stack<WT_slice>* WT_approx_stack;
    WT_slice* WT_full_slice;
    interpolation_stack<WT_slice>* WT_full_stack;
    k2int_slice* k2int_approx_slice;
    interpolation_stack<k2int_slice>* k2int_approx_stack;
    k2int_slice* k2int_full_slice;
    interpolation_stack<k2int_slice>* k2int_full_stack;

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
    void generate_WT_approx_spline(int nk, int ndk, string fname="-1");
    void generate_WT_full_spline(int nk, int ndk, string fname="-1");
    void generate_k2int_approx_spline(int nk, int ndk, string fname="-1");
    void generate_k2int_full_spline(int nk, int ndk, string fname="-1");

    // Stack generators
    void generate_WT_stack_approx(int nk, int ndk, int ndz, string foldername="-1");
    void generate_WT_stack_full(int nk, int ndk, int ndz, string foldername="-1");
    void generate_k2int_approx_stack(int nk, int ndk, string foldername="-1");
    void generate_k2int_full_stack(int nk, int ndk, string foldername="-1");

    // Spline+Stack loaders
    void load_WT_approx_spline(string fname="-1", bool force=false);
    void load_WT_approx_stack(string fname="-1", bool force=false);
    void load_WT_full_spline(string fname="-1", bool force=false);
    void load_WT_full_stack(string fname="-1", bool force=false);
    void load_k2int_approx_spline(string fname="-1", bool force=false);
    void load_k2int_approx_stack(string fname="-1", bool force=false);
    void load_k2int_full_spline(string fname="-1", bool force=false);
    void load_k2int_full_stack(string fname="-1", bool force=false);

    // Spline accessors
    double eta_spl(double z);
    double kD_spl(double z);
    double rs_spl(double z);

    double WT_approx_spl(double k1, double k2);
    double WT_approx_spl(double k1) {return WT_approx_spl(k1, k1);}
    double WT_full_spl(double k1, double k2);
    double WT_full_spl(double k1) {return WT_full_spl(k1, k1);}
    double k2int_approx_spl(double k, double k1);
    double k2int_full_spl(double k, double k1);

    // Approximate base quantities
    double J_bb(double z);
    double G_T(double z);
    double theta_2_slow(double k, double z);
    double theta2_2(double k1, double k2, double z);

    // Approximate integrated quantities
    double window_T_approx(double k1, double k2, double z, double zmax=1.0e8);
    double k2_approx_integral();
    double k2_full_integral();
    double P_T_approx(double k);
    double P_T_full(double k);

    // Output functions
    void debug_output(string name="");
    void PT_output(string name="");
    void spline_validation(string name="");
};

#endif
