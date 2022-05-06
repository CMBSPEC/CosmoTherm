//==================================================================================================
// Author: Jens Chluba (Oct 2011)
// Last modification: Oct 2011
// CITA, University of Toronto
// All rights reserved.
//==================================================================================================

#ifndef ANISOTROPIES_H
#define ANISOTROPIES_H

#include <iostream>
#include <cmath>
#include <string>
#include <tuple>

#include "Cosmos.h"
#include "global_variables.h"
#include "physical_consts.h"
#include "ODE_solver.h"

using namespace std;
using namespace ODE_solver;


double func_kval(double logkv, void *pars);
double kD_Mpc_from_z(double z, Parameters_from_initfile *params);
double z_from_kD_Mpc(double kD_Mpc, Parameters_from_initfile *params);
tuple<double, double> full_aniso_z_range(double k, Cosmos* cosmos_ptr, Parameters_from_initfile* params_ptr);
double SD_branching_ratio_y(double z);
double SD_branching_ratio_mu(double z);
double SD_branching_ratio_T(double z);

//============================================================================//
// Forward declare all classes/structs
struct Integral_data_k;
struct Anisotropy_z_data;
struct power_spectrum;
class Anisotropies;
class Anisotropies_approx;
class Aniso_solution_data;
class Aniso_sing_controller;
class Aniso_integrated_controller;
//============================================================================//


//============================================================================//
//======================== Trivial Component Classes =========================//
//============================================================================//
struct Integral_data_k
{
    vector<double> kvals;
    int pmax, neval;
    double lgkmin, lgkmax;

    Integral_data_k();

    void build(Parameters_from_initfile *params);
};

struct Anisotropy_z_data
{
    double zv;
    double Hz, a;
    double Hc, kappa;
    double R, dtau_deta, sig_s2;
    double eta, deta_dz;

    double rho_dm, rho_b;
    double rho_g, rho_Nu;

    double Psi_m_Phi;

    double TCMB, NH;
};

struct power_spectrum
{
    double nS, n_run, k0_Mpc, A_zeta;

    power_spectrum();

    power_spectrum(double nS_in, double n_run_in, double k0_in, double A_zeta_in);

    ~power_spectrum();

    void set_power_spectrum(double nS_in, double n_run_in, double k0_in, double A_zeta_in);

    void set_power_spectrum(Parameters_from_initfile *params);

    double eval(double k);

    double integration_measure(double k);

    void show();
};


//============================================================================//
//=========================== Approximations Class ===========================//
//============================================================================//
class Anisotropies_approx
{
public:
    int mem_index_eta = -1;
    int mem_index_kD = -1;
    int pert_mode = 0;
    power_spectrum P_zeta;
    Cosmos *cosm_ptr;
    Parameters_from_initfile *params;
    double zz;

    Anisotropies_approx(Parameters_from_initfile *params, Cosmos *cosm_ptr_in);
    ~Anisotropies_approx();
    void init_splines();
    void allocate_splines();
    void set_perturbation_mode(int mode);

    // Spline accessors
    double eta_spl(double z);
    double kD_spl(double z);

    // Approximate base quantities
    double Phi_f(double z, double k);
    double dphi_f_dz(double z, double k);
    double Theta0_f(double z, double k);
    double Theta1_f(double z, double k);
    double Theta2_f(double z, double k);

    // Approximate potentials
    double heat_approx(double z);
    double Snew_approx(double z);
    double source_E_approx(double z, double kcut);
    double source_H_approx(double z, double kcut);
    double y_av_approx_sub(double z);
    double y_av_approx_sup(double z, double kcut);

    // Approximate integrated quantities
    double k_int_heating_rate(double z, double kmin, double kmax);
    double heating_rate_higher_order_integrand(double logkv, void *pars);
    double k_int_heating_rate_higher_order(double z, double kmin_inv_Mpc);
    double full_integrated_rate(double ze, double zs);

    // Output functions
    void create_output_file(string name="");
};

//============================================================================//
//============================ Main Solver Class =============================//
//============================================================================//
class Anisotropies
{

private:
    // Solver indices
    int index_Nu, index_gamma, index_gamma_P, index_rec, index_mu, index_y;
    int n_Nu, n_gamma, n_gamma_P, n_rec, n_mu, n_y, neq;

    // Run parameters
    int pert_mode = 0;
    int verbosity = 0;

    // ODE options
    bool num_jac = false;
    bool include_Pol = true;

    // Spline indices
    int mem_index_eta = -1;

    // Precision parameters
    double tol_rel = 1.0e-5;
    double tol_abs = 1.0e-30;
    double dzmax_fac = 0.2;
    double dzmin_fac = 1.0e-5;
    int solver_maxorder = 6;

    void define_initial_conditions_adiabatic(double z, double *y);
    void define_initial_conditions_isobaryon(double z, double *y);
    void define_initial_conditions_isoCDM(double z, double *y);
    void define_initial_conditions_isoNu(double z, double *y);
    void define_initial_conditions_isoNuv(double z, double *y);
    void define_initial_conditions_initial_velocity(double z, double *y);
    void define_initial_conditions(double z, double *y);

    void update_Anisotropy_z_data(double z);

    void compute_jacobian(int *neq, double *z, double *y, double *f, int col, double kv);

    void ODE_evaluation(int *neq, double *z, double *y, double *f, int col, double kv);

public:
    power_spectrum P_zeta;
    double kv_Mpc, kv;
    Anisotropy_z_data z_data;
    Cosmos *cosm_ptr;

    //==========================================================================
    // Constructors and Destructors
    Anisotropies();
    Anisotropies(Parameters_from_initfile *params, Cosmos *cosm_ptr_in);
    Anisotropies(Parameters_from_initfile *params, double k_in, Cosmos *cosm_ptr_in);
    void init_splines();
    void allocate_splines();
    void set_k(double k_in);
    void init(Parameters_from_initfile *params, Cosmos *cosm_ptr_in);

    ~Anisotropies();

    void set_perturbation_mode(int mode); // mode == 0..2
    void set_power_spectrum(double nS, double n_run, double k0, double A_zeta);
    void set_power_spectrum(Parameters_from_initfile *params);
    void set_verbosity(int verb){ verbosity = verb; }
    void show();

    //==========================================================================
    // Accessor functions
    int get_index_gamma(){ return index_gamma; }
    int get_index_gamma_P(){ return index_gamma_P; }
    int get_index_Nu(){ return index_Nu; }
    int get_n_gamma(){ return n_gamma; }
    int get_n_gamma_P(){ return n_gamma_P; }
    int get_n_Nu(){ return n_Nu; }

    //==========================================================================
    // Spline accessor functions
    double eta_spl(double z);
    double kD_spl(double z);

    //==========================================================================
    // solver modes
    void set_ODE_indices();

    void ODEdef_anisotropies(int *neq, double *z, double *y, double *f, int col);

    void solve_anisotropy(vector<double> zoutput, vector<Aniso_solution_data> *data_out);

    // [TODO] [TKITE] Various functions to implement...
    //void compute_approximations(string path, double zs, double ze);

    //==============================================================================================
    //void compute_mu_y_rho(double zmuy, double Ax, double &mu, double &y, double &Drho_rho);

    //void compute_mu_y_estimates(double zmuy, double nS_l, double nS_u, double Ax);
};

//============================================================================//
//=========================== Simple Bridge Class ============================//
//============================================================================//
class Aniso_solution_data
{
    /*
    This object will contain all important data from the Anisotropies solver,
    which can then be fed into the output controller for file creation.
    */

    private:
    double k, k_Mpc, z;
    double phi, psi, delta_dm, v_dm, delta_b, v_b;
    vector<double> Theta, Theta_P, Nu;
    double new_source_term;

    public:
    // Constructors
    Aniso_solution_data(ODE_solver_Solution *S_sol, Anisotropies *Aniso);

    // Trivial accessor functions
    double get_k(){ return k; }
    double get_k_Mpc(){ return k_Mpc; }
    double get_z(){ return z; }
    double get_a(){ return 1.0/(1.0+z); }

    double get_phi(){ return phi; }
    double get_psi(){ return psi; }
    double get_delta_dm(){ return delta_dm; }
    double get_v_dm(){ return v_dm; }
    double get_delta_b(){ return delta_b; }
    double get_v_b(){ return v_b; }

    vector<double> get_Theta(){ return Theta; }
    double get_Theta(int index){ return Theta[index]; }
    double get_Theta_monopole(){ return Theta[0]; }
    double get_Theta_dipole(){ return Theta[1]; }
    double get_Theta_quadrupole(){ return Theta[2]; }
    double get_Theta_octopole(){ return Theta[3]; }
    double get_Theta_highell(size_t lowest_ell=3);

    vector<double> get_Theta_P(){ return Theta_P; }
    double get_Theta_P_monopole(){ return Theta_P[0]; }
    double get_Theta_P_dipole(){ return Theta_P[1]; }
    double get_Theta_P_quadrupole(){ return Theta_P[2]; }
    double get_Theta_P_octopole(){ return Theta_P[3]; }

    vector<double> get_Nu(){ return Nu; }

    double get_y_window(){return 0.25*SD_branching_ratio_y(z)*Sac();}
    double get_mu_window(){return 1.401*SD_branching_ratio_mu(z)*Sac();}
    double get_T_window(){return SD_branching_ratio_T(z)*Sac();}

    // Equations numbers and indices
    int get_n_gamma(){ return (int)Theta.size(); }
    int get_n_gamma_P(){ return (int)Theta_P.size(); }
    int get_n_Nu(){ return (int)Nu.size(); }
    int get_index_gamma(){ return 5; }
    int get_index_gamma_P(){ return 5 + (int)Theta.size(); }
    int get_index_Nu(){ return 5 + (int)Theta.size() + (int)Theta_P.size(); }
    int get_neq(){ return 5+get_n_gamma()+get_n_gamma_P()+get_n_Nu(); }

    // Physics functions
    double Sac();
    double get_new_source_term(){ return new_source_term; }

    // Predefined format vector of outputs:
    // z k phi delta_dm v_dm delta_b v_b Theta Theta_P Nu Psi
    vector<double> get_data_vec(int mult_to_show);

    // Show function, data with labels
    void show();
    // Function to generate an axis label header
    string generate_header(int mult_to_show);

    // Function to give an sstream of data
    string get_data_sstream(int mult_to_show);
};


//============================================================================//
//=========================== Analysis Controllers ===========================//
//============================================================================//
class Aniso_sing_controller
{
    /*
    This object will hold all relevant data for a single k mode. This is a lot
    of data, but gives complete control over it

    (CAUTION) Works on assumption that all entries in a vector provided
    have the same k
    */

private:
    double k_Mpc;
    vector<double> zvec;
    vector<Aniso_solution_data> solution_data;
    int multipoles_to_show = 8;
    Cosmos *cosm_ptr;
    Parameters_from_initfile* params;

public:
    // Constructors
    Aniso_sing_controller(Parameters_from_initfile *params_in, Cosmos *cosm_ptr_in, double k_in);
    Aniso_sing_controller(Parameters_from_initfile *params, Cosmos *cosm_ptr_in);
    Aniso_sing_controller(Parameters_from_initfile *params_in, Cosmos *cosm_ptr_in, vector<Aniso_solution_data> sol_dat);

    // Fill solutions
    void fill();

    // Accessor functions
    void add_run(vector<Aniso_solution_data> entry, int index);
    vector<double> get_zvec(){ return zvec; }
    void show();

    // Functionality
    double get_mu_window();
    double get_y_window();
    double get_T_window();

    // Output functions
    string get_data_sstream();
    void create_output_file(string name="");
    void analytic_approx_comp(string name="analytic.");
    void create_output_json(string name="");
};

class Aniso_integrated_controller
{
    /*
    [TODO] [TKITE] write this!
    */

private:
    vector<double> zvec;
    Integral_data_k IDk;

    Cosmos *cosm_ptr;
    Parameters_from_initfile *params;

    vector<vector<double> > k_integrated_vals;
    vector<vector<double> > z_integrated_vals;
    // Main data here in format data[k][z][v]
    vector<vector<vector<double> > > raw_vals;

    // Physics functions
    double P_zeta_eval(double k_in);

public:
    power_spectrum P_zeta;
    // Some indices for ease of integrating
    size_t z_ind, k_ind, v_ind;
    // Constructors
    Aniso_integrated_controller(Parameters_from_initfile *params_in, Cosmos *cosm_ptr_in);

    vector<double> get_integrated_quantities(Aniso_solution_data *entry);

    void fill();

    // Accessor functions
    void set_power_spectrum(double ns_in, double nrun_in, double k0_in, double A_zeta_in);
    void set_power_spectrum(Parameters_from_initfile *params);

    void add_run(vector<Aniso_solution_data> entry, int index);

    void perform_k_integration();
    void perform_z_integration();

    vector<double> get_zvec(){ return zvec; }

    // Output functions
    string output_header();
    void full_grid_output(string name="pert_grid.");
    void k_integrated_outputs(string name="k_int.");
    void z_integrated_outputs(string name="z_int.");
    void create_output_json(string name="");
};

#endif

//==================================================================================================
//==================================================================================================
