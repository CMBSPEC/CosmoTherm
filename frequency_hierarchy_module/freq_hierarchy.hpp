//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#pragma once

//============================================================================//
// Includes
#include <list>
#include <fstream>
#include <utility>
#include <unordered_map>
#include <functional>

#include "Cosmos.h"
#include "ODE_solver.h"
#include "Anisotropies.hpp"

//============================================================================//
// Map utilities
struct pair_hash
{
    template <class T1, class T2>
    std::size_t operator() (const std::pair<T1, T2> &pair) const {
        return std::hash<T1>()(pair.first) ^ std::hash<T2>()(pair.second);
    }
};

template<class K, class V>
bool is_in(const K& key, const unordered_map<K, V>& dict)
{
    return dict.find(key) != dict.end();
}

//============================================================================//
// FH constants
namespace FH_constants
{
    const double Gpl1 = 1.644934066848226;
    const double Gpl2 = 2.404113806319189;
    const double Gpl3 = 6.493939402266829;
    const double Gpl4 = 24.88626612344088;
    const double Gpl5 = 122.0811674381339;

    const double Zeta3 = 1.2020569031595942853997381615114;

    const double kappa_rho_c = 8.0*Gpl1/Gpl2 - 9.0*Gpl2/Gpl3;
    const double gamma_N = 4.0/Gpl2/kappa_rho_c;
    const double gamma_rho = 3.0/kappa_rho_c;

    const double gamma_T = gamma_N/gamma_rho/4.0;
}

//============================================================================//
// Bessel equations
//============================================================================//
double FH_j_ell(int, double);
double FH_j_ell_10(int, double);
double FH_j_ell_20(int, double);

//============================================================================//
// Forward declarations
double get_x_crit(double z, double theta_cmb);
double kD_Mpc_from_z(double z);
double z_from_kD_Mpc(double kD_Mpc);
pair<double, double> full_aniso_z_range(double k_Mpc, Cosmos* cosm_ptr);

// TODO Make an FH namespace
vector<vector<double>> FH_read_matrix(string);
void transpose_matrix_in_place(vector<vector<double>>&);
vector<double> M_dot_V(const vector<vector<double>>&, const vector<double>&);
ostream& operator<<(ostream& os, const vector<vector<double>>& mat);
ostream& operator<<(ostream& os, const vector<double>& vec);

struct bg_quantities;

class heating_function;
class No_heating;
class Gaussian_heating;
class Decay_heating;
class Approx_acoustic_heating;

class FH_ODE_def;
class yn_system;
class mu_aniso_system;
class yn_aniso_system;

class FH_Observer;
class Freq_solver;

class FH_Subject;
class FH_custom_output;
class FH_screen_update;
class FH_state_file;
class FH_finalstate_file;
class FH_finalstate_spectrum;
class FH_LOS_observer;

//============================================================================//
// Helper structure for Aniso solvers
struct bg_quantities
{
    double zv;
    double Hz, a, tcos;
    double Hc, kappa;
    double R, dtau_deta, sig_s2;
    double eta, deta_dz, dysc_deta;

    double rho_dm, rho_b;
    double rho_g, rho_Nu;

    double TCMB, NH;

    double del_rho_m0;
    double del_rho_r0;
    double del_rho_r2;
    double psi;
    double xc;
};

//============================================================================//
// Heating functions (implemented using the 'Strategy' design pattern)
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

class FH_ODE_def
{
protected:
    friend Freq_solver;

    ODE_solver::ODE_solver_Solution _state{};
    ODE_solver::ODE_solver_accuracies tolerance{};
    int number_eqs;
    int num_jac{ 1 };
    double tol_abs{ 1.0e-30 };
    double tol_rel{ 1.0e-5 };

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

public:
    FH_ODE_def(int neq, double rel, double abs): number_eqs{neq}, tol_abs{abs}, tol_rel{rel} { initialise(); };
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
        vector<double> rval{_state.z};
        for (double val : _state.y)
            rval.push_back(val);
        return rval;
    }

    virtual void def_ODE(int, double, double*, double*, int) = 0;
};

class yn_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    bg_quantities background;
    Heating_function* heating;
    
    int n_max;
    vector<vector<double>> mixing_matrix;

    int index_y{-1}, index_mu{-1}, index_theta{-1};

    gsl_loglog_interp_1d* tcos_spl;

    void set_indices();

public:
    yn_system(Cosmos*, int);
    yn_system(Cosmos*, int, Heating_function*);
    ~yn_system() { delete heating; delete tcos_spl; }

    void algebraic_update(double, double*);
    void def_ODE(int, double, double*, double*, int);
};

class mu_aniso_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    double k_Mpc, kv;
    bg_quantities background;
    Heating_function* heater{ new No_heating{} };

    int n_neutrino, n_theta, n_mu;
    int index_phi{-1};
    int index_delta_dm{-1}, index_v_dm{-1};
    int index_delta_b{-1}, index_v_b{-1};
    int index_theta{-1}, index_neutrino{-1}, index_mu{-1};
    int index_theta_bg{-1}, index_mu_bg{-1};

    gsl_loglog_interp_1d* eta_spl;
    gsl_loglog_interp_1d* tcos_spl;

    void set_indices();

public:
    mu_aniso_system(Cosmos*, double, int, int, int);
    ~mu_aniso_system() { delete heater; delete eta_spl; delete tcos_spl; }

    void set_adiabatic(double z);

    void set_heating(Heating_function* heat_in) { delete heater; heater = heat_in; }

    void algebraic_update(double, double*);
    void def_ODE(int, double, double*, double*, int);
    void def_ODE_full(int, double, double*, double*, int);
    void def_ODE_jac(int, double, double*, double*, int);
};

class yn_aniso_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    double k_Mpc, kv;
    bg_quantities background;
    Heating_function* heater{ new No_heating{} };

    // n basis function indices
    int yn_max;

    // ell indices
    int n_neutrino, n_yn, n_mu, n_theta;
    int index_phi{-1};
    int index_delta_dm{-1}, index_v_dm{-1};
    int index_delta_b{-1}, index_v_b{-1};
    int index_theta{-1}, index_neutrino{-1}, index_mu{-1}, index_y{-1};
    int index_y_bg{-1}, index_theta_bg{-1}, index_mu_bg{-1};

    // physics settings
    double p_sc;                // 1.0: for perturbed scattering effects; 0.0: effects off
    double p_em;                // 1.0: for perturbed DC & BR effects; 0.0: effects off
    double Doppler;
    double Potential;
    bool perturbed_heating;

    gsl_loglog_interp_1d* eta_spl;
    gsl_loglog_interp_1d* tcos_spl;

    vector<vector<double>> homogeneous_matrix, komp_matrix, boost_matrix;

    void set_indices();

public:
    yn_aniso_system(Cosmos*, double, int, int, int, int, int, bool, bool, bool);
    ~yn_aniso_system() { delete heater; delete eta_spl; delete tcos_spl; }

    void set_adiabatic(double z);

    void set_heating(Heating_function* heat_in) { delete heater; heater = heat_in; }

    //vector<string> get_state_header() const;

    void algebraic_update(double, double*);
    void def_ODE(int, double, double*, double*, int);
    void def_ODE_full(int, double, double*, double*, int);
    void def_ODE_jac(int, double, double*, double*, int);
};

//============================================================================//
// Event managers (implemented using the 'Observer' design pattern)
enum FH_events { solver_start, solver_step, solver_finished, solver_destroyed };

class FH_Observer
{
public:
    virtual ~FH_Observer(){};
    virtual void update(size_t, const FH_events&) = 0;
};

class FH_Subject
{
private:
    size_t subject_ID;
    void request_ID(){ static size_t subject_counter{0}; subject_ID = subject_counter++; }
protected:
    FH_Subject(){ request_ID(); };
public:
    virtual ~FH_Subject(){};
    virtual void add_observer(FH_Observer*) = 0;
    virtual void remove_observer(FH_Observer*) = 0;
    virtual void notify(const FH_events&) = 0;
    size_t get_ID(){ return subject_ID; }
};

//============================================================================//
// Solver for the frequency system
class Freq_solver: public FH_Subject
{
private:
    FH_ODE_def* ode_def{ nullptr };

    int verbosity{ 0 };

    // Observer pattern functionality //
    list<FH_Observer*> observers{};

public:
    // Contructors & Destructors //
    Freq_solver(){};
    Freq_solver(FH_ODE_def* ode_ptr): ode_def{ode_ptr} {}
    ~Freq_solver(){ notify(solver_destroyed); delete ode_def; }  // TODO delete ODE_def better?

    // ODE definition //
    void set_ode_def(FH_ODE_def*);

    // Simple accessors //
    Freq_solver& set_verbosity(const int& verb) { verbosity = verb; return *this; }
    FH_ODE_def* get_ode_def() { return ode_def; }

    // ODE transparent access //
    void set_state(int ind, double val) { ode_def->set_state(ind, val); }
    vector<string> get_state_header() const { return ode_def->get_state_header(); }
    vector<double> get_state() const { return ode_def->get_state(); }
    void set_abs_tol(const double& tol) { ode_def->set_abs_tol(tol); }
    void set_rel_tol(const double& tol) { ode_def->set_rel_tol(tol); }
    unordered_map<string, int> get_index_map() { return ode_def->get_index_map(); }

    // Run solver //
    void solve_system(const double&, const double&, const int&);

    // Observer pattern functionality //
    void add_observer(FH_Observer* o){ observers.push_back(o); }
    void remove_observer(FH_Observer* o){ observers.remove(o); }
    void notify(const FH_events& event) { for (auto& o : observers) o->update(get_ID(), event); }
};

//============================================================================//
// Observers for data analysis
class FH_custom_output: public FH_Observer
{
private:
    Freq_solver* subject;
    bool connected;
    vector<int> selected_vars;
    vector<vector<double>> data;
    ofstream ofile;

    void write_file();
public:
    FH_custom_output(Freq_solver* fs, const string& fname);
    ~FH_custom_output();

    void update(size_t, const FH_events&);
    const vector<double>& Get_last_observation() { return data.back(); }
};

class FH_screen_update: public FH_Observer
{
private:
    Freq_solver* subject;
    bool connected;
public:
    FH_screen_update(Freq_solver* fs);
    ~FH_screen_update();

    void update(size_t, const FH_events&);
};

class FH_state_file: public FH_Observer
{
private:
    Freq_solver* subject;
    bool connected;
    vector<vector<double>> data;
    ofstream ofile;

    void write_file();
public:
    FH_state_file(Freq_solver* fs, const string& fname);
    ~FH_state_file();

    void update(size_t, const FH_events&);
};

class FH_finalstate_file: public FH_Observer
{
private:
    unordered_map<size_t, Freq_solver*> subjects;
    unordered_map<size_t, vector<double>> final_states;
    ofstream ofile;
    string fname;
    vector<string> file_header{};

    void write_file();
public:
    FH_finalstate_file(const string& fname);
    ~FH_finalstate_file();

    void add_subject(Freq_solver*, const double&);

    void update(size_t, const FH_events&);
};

class FH_finalstate_spectrum: public FH_Observer
{
private:
    unordered_map<size_t, Freq_solver*> subjects;
    unordered_map<size_t, vector<double>> final_states;
    ofstream ofile;
    string fname;

    void write_file();
public:
    FH_finalstate_spectrum(const string& fname);
    ~FH_finalstate_spectrum();

    void add_subject(Freq_solver*, const double&);

    void update(size_t, const FH_events&);
};

class FH_state_spectrum_observer: public FH_Observer
{
private:
    Freq_solver* subject;
    bool connected;
    unordered_map<string, int> index_map;
    vector<vector<double>> data;

    string fname;
    ofstream ofile;

    // Helper function for writing all files
    void write_files();
    // Function for writing the background y_n_bg
    void write_bg_spectrum_file();
    // Function for writing the perturbed y_n_ell
    void write_pert_spectrum_file(int);
public:
    FH_state_spectrum_observer(Freq_solver* fs, const string& fname);
    ~FH_state_spectrum_observer();

    void update(size_t, const FH_events&);
};

class FH_LOS_observer: public FH_Observer
{
private:
    using bessel_moment = tuple<double, double, double, double>;

    double zmax{1.0e+90}, zmin{-1.0};

    unordered_map<size_t, Freq_solver*> subjects;
    unordered_map<size_t, double> k_vals;
    vector<double> z_vals;
    unordered_map<size_t, vector<bessel_moment>> solver_data;

    size_t main_solver;

    void build_functions(unordered_map<string, int>);
    function<double(vector<double>)> moment_1, moment_2, moment_3, moment_4;

public:
    FH_LOS_observer();
    FH_LOS_observer(double, double);
    ~FH_LOS_observer();

    void add_subject(Freq_solver*, const double&);

    void update(size_t, const FH_events&);

    void debug();
    tuple< vector<double>, vector<double>, vector<vector<tuple<double, double, double, double>>> > get_k_z_grid();
};

class FH_late_time_integrator: public FH_Observer
{
private:
    Cosmos* cosm;
    Freq_solver* subject;
    bool connected;
    vector<vector<double>> data;

    double k_Mpc, kv;
    double zmax{1.0e+90}, zmin{-1.0};

    unordered_map<string, int> index_map{};
    int yn_max{-1};

    double etaf;
    gsl_loglin_interp_1d eta_interp{};
    gsl_loglin_interp_1d tau_interp{};
    gsl_loglin_interp_1d dtau_dz_interp{};
    gsl_loglin_interp_1d phi_interp{};
    gsl_loglin_interp_1d psi_interp{};
    gsl_loglin_interp_1d beta_interp{};
    gsl_loglin_interp_1d b0_interp{};
    gsl_loglin_interp_1d y0_interp{};
    gsl_loglin_interp_1d y2_interp{};

    double g_visi(double);

    double moment_1(double);
    double moment_2(double);
    double moment_3(double);

    function<double(double)> integrand;

    void build_data_extraction(const unordered_map<string, int>&);
    function<vector<double>(const vector<double>&)> data_extraction;

    void build_interps();
    void integrate();

public:
    FH_late_time_integrator(Cosmos*, double, Freq_solver*, double, double);
    ~FH_late_time_integrator();

    unordered_map<int, double> results;
    void update(size_t, const FH_events&);
};

//============================================================================//
// LOS integrator
class FH_LOS_integrator
{
private:
    using bessel_moment = tuple<double, double, double, double>;
    vector<double> kvals, zvals;
    vector<vector<bessel_moment>> k_z_grid;
    Cosmos* cosm;

    unordered_map<int, double> final_values;

    function<double(double)> integrand;

    double j_ell(int, double);
    double j_ell_10(int, double);
    double j_ell_20(int, double);

    double choose_zmin(int, double);
    double choose_zmax(int, double);

public:
    FH_LOS_integrator(vector<double>, vector<double>, vector<vector<bessel_moment>>, Cosmos*);
    ~FH_LOS_integrator();

    void integrate(int);
    void integrate(int, int);
};


//============================================================================//
// FH macro runs
Heating_function* create_heating_function(Parameters_from_initfile*, Cosmos*);

FH_ODE_def* create_ode_def(Parameters_from_initfile*, Cosmos*, double);
FH_ODE_def* create_ode_def(Parameters_from_initfile*, Cosmos*);

void FH_finalstate_macro(Parameters_from_initfile* params, Cosmos* cosm);

void FH_sing_macro(Parameters_from_initfile*, Cosmos*);

void FH_final_k_macro(Parameters_from_initfile*, Cosmos*);

void FH_batch_macro(Parameters_from_initfile*, Cosmos*);

void FH_LOS_macro(Parameters_from_initfile*, Cosmos*);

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

    vector<double> convert_yi2ri(const vector<double> &yi);
};

//============================================================================//
//============================================================================//
