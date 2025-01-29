//============================================================================//
// Author: Tom Kite and Jens Chluba (April 2022)
// Last modification: August 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#pragma once

//============================================================================//
// Includes
//============================================================================//
#include <list>
#include <fstream>
#include <utility>
#include <unordered_map>
#include <functional>

#include <boost/math/interpolators/cardinal_cubic_b_spline.hpp>

#include "Cosmos.h"
#include "ODE_solver.h"
#include "spectral_shapes.hpp"
#include "Anisotropies.hpp"
#include "freq_hierarchy.hpp"

#ifndef ODE_defs_hpp
#define ODE_defs_hpp

// TODO: why are these needed? freq_hierarchy.hpp contains them???
class spline_cache;
class FH_solver;

class Heating_function;
class No_heating;
class Gaussian_heating;
class Decay_heating;
class Approx_acoustic_heating;

class FH_ODE_def;

class yn_system;
class aniso_system;
class yn_aniso_system;

//============================================================================//
// Helper structure for Aniso solvers
//============================================================================//
struct bg_quantities
{
    double zv;
    double Hz, a, tcos;
    double Hc, kappa;
    double R, dtau_deta, zetae, sig_s2;
    double eta, deta_dz, theta_cmb, dysc_deta;

    double rho_dm, rho_b;
    double rho_g, rho_Nu;

    double TCMB, NH;

    double del_rho_m0;
    double del_rho_r0;
    double del_rho_r2;
    double psi, dpsi;
    double xc;
    double imu;
    double aT, amu;
    
    bg_quantities bg_quantities(){ zetae=0.0; }
};

//============================================================================//
// Heating functions (implemented using the 'Strategy' design pattern)
//============================================================================//
class Heating_function
{
public:
    Heating_function(){};
    virtual ~Heating_function(){};

    virtual double eval(const bg_quantities&) = 0;
    virtual double eval_pert(const bg_quantities&, double delta_cdm) = 0;
};

class No_heating: public Heating_function
{
public:
    No_heating(){};
    ~No_heating(){};

    double eval(const bg_quantities&) { return 0; }
    double eval_pert(const bg_quantities&, double delta_cdm) { return 0; }
};

class Gaussian_heating: public Heating_function
{
private:
    double Drho_rho, mean, std;

public:
    Gaussian_heating(const double& Drho_rho, const double& mean, const double& std):
    Drho_rho{Drho_rho}, mean{mean}, std{std} {};
    ~Gaussian_heating(){};

    double eval(const bg_quantities& bg)
    {
        double val = 1.0/std/sqrt(TWOPI)*exp(-pow((bg.zv-mean)/std, 2.0)/2.0);
        return (val > 1.0e-20) ? Drho_rho*val : 0.0;
    }

    double eval_pert(const bg_quantities&, double delta_cdm) { return 0; }
};

class Decay_heating: public Heating_function
{
private:
    double fdm, Gamma_X;

public:
    Decay_heating(const double& fdm, const double& Gamma_X): fdm{fdm}, Gamma_X{Gamma_X} {};
    ~Decay_heating(){};

    double eval(const bg_quantities& bg) // dQ/dz is needed
    {
        double dQ_dt=4.85e+3*fdm*Gamma_X*exp(-Gamma_X*bg.tcos)/(1.0+bg.zv);

        return dQ_dt/(bg.Hz*(1.0+bg.zv)); // JC: '-' not there per definition...
    }

    double eval_pert(const bg_quantities& bg, double delta_cdm) { return delta_cdm*eval(bg); }
};

class Approx_acoustic_heating: public Heating_function
{
private:
    Anisotropies_approx aniso_obj;
public:
    Approx_acoustic_heating(Parameters_from_initfile *params_in, Cosmos *cosm_ptr):
    aniso_obj{params_in, cosm_ptr} {};
    ~Approx_acoustic_heating(){};

    double eval(const bg_quantities& bg) { return aniso_obj.heat_approx(bg.zv); }

    double eval_pert(const bg_quantities&, double delta_cdm) { return 0; }
};

//============================================================================//
// ODE definitions (implemented using the 'Strategy' design pattern)
//============================================================================//
class FH_ODE_def
{
protected:
    friend FH_solver;

    ODE_solver::ODE_solver_Solution _state{};
    ODE_solver::ODE_solver_accuracies tolerance{};
    int number_eqs;
    int num_jac{ 1 };
    double tol_abs{ 1.0e-50 };
    double tol_rel{ 1.0e-4 };

    unordered_map<string, int> index_map{};

    void set_neq(int neq){ _state.neq = tolerance.neq = number_eqs = neq; }
    void set_abs_tol() { tolerance.abs.resize(number_eqs, tol_abs); }
    void set_rel_tol() { tolerance.rel.resize(number_eqs, tol_rel); }
    /*
    This function sets all important parameters, and must be called by any
    derived class unless neq is specified upon construction
    */
    void initialise()
    {
        _state.neq = tolerance.neq = number_eqs;
        _state.y.resize(number_eqs, 0.0); _state.dy.resize(number_eqs, 0.0);
        set_abs_tol(); set_rel_tol();
    }

    virtual double get_j_00_source(PS_request) { return 0.0; };
    virtual double get_j_10_source(PS_request) { return 0.0; };
    virtual double get_j_20_source(PS_request) { return 0.0; };
    virtual double get_j_22_source(PS_request) { return 0.0; };

public:
    FH_ODE_def(int neq, double rel, double abs):
    number_eqs{neq}, tol_abs{abs}, tol_rel{rel} { initialise(); };
    FH_ODE_def(int neq): number_eqs{neq} { initialise(); };
    FH_ODE_def() {};
    virtual ~FH_ODE_def(){};

    void set_abs_tol(const double& tol) { tol_abs = tol; set_abs_tol(); }
    void set_rel_tol(const double& tol) { tol_rel = tol; set_rel_tol(); }
    unordered_map<string, int> get_index_map() { return index_map; }
    void set_state(int index, double val) { _state.y[index] = val; }
    vector<string> get_state_header();

    vector<double> get_state() const
    {
        // TODO: better use append than full creation of new vector [should be faster...]
        vector<double> rval{_state.z};
        for (double val : _state.y)
            rval.push_back(val);
        return rval;
    }

    virtual void def_ODE(int, double, double*, double*, int) = 0;
};

//============================================================================//
// Greens function ODE definition
//============================================================================//
class yn_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    bg_quantities background;
    Heating_function* heater;
    spline_cache* splines;
    xc_Imu_Jbb_treatment xc_functions;
    string xc_treatment;

    int n_max;
    vector<vector<double>> mixing_matrix;

    int index_y{-1}, index_mu{-1}, index_theta{-1};

    void set_indices();

    void algebraic_update(double, double*);

public:
    yn_system(Cosmos*, int, string);
    yn_system(Cosmos*, int, string, Heating_function*);
    ~yn_system() { delete heater; }

    void def_ODE(int, double, double*, double*, int);
};

//============================================================================//
// standard anisotropy definition
//============================================================================//
class aniso_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    double k_Mpc, kv;
    bg_quantities background;

    int n_neutrino, n_theta, n_mu;
    int index_phi{-1};
    int index_delta_dm{-1}, index_v_dm{-1};
    int index_delta_b{-1}, index_v_b{-1};
    int index_theta{-1}, index_theta_P{-1}, index_neutrino{-1};

    bool include_pol{true};

    spline_cache* splines;

    void set_indices();

    double get_j_00_source(PS_request);
    double get_j_10_source(PS_request);
    double get_j_20_source(PS_request);
    double get_j_22_source(PS_request);

    void background_update(double, double*);
    void algebraic_update(double, double*, int);

    void add_Psi_terms(double Psi, double *f);
    void add_Phidot_terms(double Phidot, double *f);
    void def_ODE_full(int, double, double*, double*);
    void def_ODE_jac(int, double, double*, double*, int);

public:
    aniso_system(Cosmos*, double, int, int);
    ~aniso_system() {}

    void set_adiabatic(double);

    void def_ODE(int, double, double*, double*, int);
};

//============================================================================//
// extended Boltzmann hierarchy definition
//============================================================================//
class yn_aniso_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    double k_Mpc, kv;
    bg_quantities background;
    Heating_function* heater{ new No_heating{} };
    rdistortion_converter r_converter{};
    spline_cache* splines;
    xc_Imu_Jbb_treatment xc_functions;

    // n basis function indices
    int yn_max;

    // ell indices
    int n_neutrino, n_yn, n_mu, n_theta;
    int index_phi{-1};
    int index_delta_dm{-1}, index_v_dm{-1};
    int index_delta_b{-1}, index_v_b{-1};
    int index_theta{-1}, index_theta_P{-1}, index_neutrino{-1}, index_mu{-1}, index_y{-1};
    int index_y_bg{-1}, index_theta_bg{-1}, index_mu_bg{-1};

    // physics settings
    bool perturbed_heating;
    bool perturbed_therm_em;
    bool perturbed_therm_sc;
    bool Potential_driving;
    bool Doppler_driving;
    string xc_treatment;
    bool corr_Theta;

    double SD_update_z{-1.0};
    int SD_update_col{-10};
    double j_update_z{-1.0};

    vector<double> y_bg_monopole, y_pert_monopole;  // These include theta
    vector<double> Mk_y00_th, Mk_y10_th;            // These include theta
    vector<double> D_vec_bg, D_vec;                 // These include theta
    vector<double> Q_vec_bg, Q_vec;                 // These include theta
    
    // driving terms: Db terms do not include usual Theta terms
    vector<double> Db_vec_p, Db_vec_v;              // These include theta
    vector<double> b_vec_p, b_vec_v;                // These include theta

    // for jacobian evaluations
    vector<double> dD_vec_bg, dD_vec;               // These include theta
    vector<double> dQ_vec;                          // These include theta
    vector<double> dDb_vec_p, dDb_vec_v;            // These include theta
    
    vector<double> j00_source_vec, j10_source_vec, j20_source_vec; // In the r basis

    vector<vector<double>> homogeneous_matrix, boost_matrix;
    vector<vector<double>> homogeneous_matrix_th, boost_matrix_th;

    void set_indices();

    void background_update(double, double*);
    void algebraic_update(double, double*, int);
    void SD_vector_update(double, double*, int);
    void j_source_update();

    void add_Psi_terms_T(double Psi, double *f);
    void add_Psi_terms_SD(double Psi, const vector<double> &Db, double *f);
    void add_Psi_terms(double Psi, const vector<double> &Db, double *f);
    void add_Phidot_terms_T(double Phidot, double *f);
    void add_Phidot_terms_SD(double Phidot, const vector<double> &Db, double *f);
    void add_Phidot_terms(double Phidot, const vector<double> &Db, double *f);
    void def_ODE_full(int, double, double*, double*);
    void def_ODE_jac(int, double, double*, double*, int);

    double get_j_00_source(PS_request);
    double get_j_10_source(PS_request);
    double get_j_20_source(PS_request);
    double get_j_22_source(PS_request);

public:
    yn_aniso_system(Cosmos*, double, int, int, int, int, int, bool, bool, bool, string);
    yn_aniso_system(Cosmos*, double, int, int, int, int, int, bool, bool, bool, bool, bool, string);
    ~yn_aniso_system() { delete heater; }

    void set_adiabatic(double z);

    void set_heating(Heating_function* heat_in) { delete heater; heater = heat_in; }

    //vector<string> get_state_header() const;

    void def_ODE(int, double, double*, double*, int);
};

#endif
//============================================================================//
//============================================================================//
