//============================================================================//
// Author: Tom Kite and Jens Chluba (April 2022)
// Last modification: August 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#ifndef FREQUENCY_HIERARCHY_H
#define FREQUENCY_HIERARCHY_H

//============================================================================//
// Includes
//============================================================================//
#include <list>
#include <memory>
#include <fstream>
#include <utility>
#include <unordered_map>
#include <functional>

#include <boost/math/interpolators/cardinal_cubic_b_spline.hpp>

#include "Cosmos.h"
#include "ODE_solver.h"

#include "FH_matrices.hpp"
#include "FH_bessel.hpp"
#include "FH_splines.hpp"
#include "spectral_shapes.hpp"
#include "Anisotropies.hpp"
#include "Source_functions.hpp"

// Global path for frequency hierarchy matrices
extern std::string Komp_data;

//============================================================================//
// Classes that will be made available below
//============================================================================//
struct bg_quantities;

class FH_ODE_def;
class FH_Observer;
class FH_solver;

class FH_Subject;
class FH_custom_output;
class FH_screen_update;
class FH_full_state_observer;
class FH_custom_state_observer;
class FH_final_state_observer;
class FH_final_spectrum_observer;
class FH_LOS_mediator;

//============================================================================//
// Map utilities
//============================================================================//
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

enum PS_request { T, E, y, mu, r1, r2, r3, r4, r5, r6, B, T_corr};
string PS_request_to_string(PS_request);

//============================================================================//
// FH constants
//============================================================================//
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
// Forward declarations
//============================================================================//
pair<double, double> full_aniso_z_range(double k_Mpc, Cosmos* cosm_ptr);

template<class T>
ostream& operator<<(ostream& os, const vector<T>& vec)
{
    for (size_t i{0}; i<vec.size(); ++i)
    {
        if (i==0) os << "( ";
        os << left << setw(14) << setprecision(5) << vec[i];
        if (i+1==vec.size()) os << " )";
    }
    return os;
}

//============================================================================//
// Helper structure for Aniso solvers
//============================================================================//
struct bg_quantities
{
    double zv;
    double Hz, a, tcos;
    double Hc, kappa;
    double R, dtau_deta, sig_s2;
    double eta, deta_dz, theta_cmb, dysc_deta, r_s;
    
    // new Thomson scattering terms
    double tauc, sigmae, alpha, zetae, f1, f2, f3, f2P;
    double g_visi, f_visi;

    double rho_dm, rho_b;
    double rho_g, rho_Nu;

    double TCMB, NH, Xe;

    double xc;
    double imu;
    double aT, amu;
    
    bg_quantities(){ tauc=sigmae=zetae=f1=f2=f3=f2P=0.0; }
};

struct pert_vars
{
    double del_rho_m0;
    double del_rho_r0;
    double del_rho_r2;
    double psi, dpsi;
    double phi, dphi, ddphi;

    
    // energy densities of photons
    double epsilon0_0, depsilon0_0;
    double epsilon1_0, depsilon1_0;
    double epsilon1_1, depsilon1_1;
    double epsilon1_2, depsilon1_2;

    pert_vars()
    {
        del_rho_m0=del_rho_r0=del_rho_r2=0.0;
        psi=dpsi=phi=dphi=ddphi=0.0;
        epsilon0_0=epsilon1_0=epsilon1_1=epsilon1_2=0.0;
        depsilon0_0=depsilon1_0=depsilon1_1=depsilon1_2=0.0;
    }
};

//============================================================================//
// modelling of pre-loaded recombination history
//============================================================================//
class recombination_splines
{
private:
    
    vector<int> spline_index;
    void load_recombination_info(string Ne_name, string s2e_name, double sigb);
    double eval_spline(const double& z, int index);
    double sig2b;
    
public:

    recombination_splines(){};
    recombination_splines(string model);
    ~recombination_splines();
    
    void initialise(string model);    
    double Ne_model (const double& z);
    double s2e_model(const double& z);
    double Get_sig2b(){ return sig2b; }
};

//============================================================================//
// modelling of pre-loaded recombination history changes DNe_Ne
//============================================================================//
class recombination_sig2b
{
private:
    
    vector<double> sig2b_vals;
    vector<int> spline_index;

    void clear();
    void load_recombination_info(string database_fname);
    double eval_spline(const double& z, int is);
    
public:

    recombination_sig2b();
    ~recombination_sig2b();
    
    void initialise();
    double DNe_Ne(const double z, const double sigb);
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
    int number_eqs, nOAE{ 0 };
    int num_jac{ 1 };
    double tol_abs{ 1.0e-12 };
    double tol_rel{ 1.0e-4 };
    vector<double> dum_state_vector;
    vector<double> y_initial;        // to save initial condition

    unordered_map<string, int> index_map{};

    void set_neq(int neq){ _state.neq = tolerance.neq = number_eqs = neq; }
    void set_nOAE(int nOAE){ this->nOAE=nOAE; }
    void set_abs_tol() { tolerance.abs.resize(number_eqs, tol_abs); }
    void set_rel_tol() { tolerance.rel.resize(number_eqs, tol_rel); }
    
    // for use in tight coupling treatments
    int tight_coupling_approx{0}; // set the tight coupling approximation level
    vector<double> saved_state;
    
    //========================================================================//
    // This function sets all important parameters, and must be called by any
    // derived class unless neq is specified upon construction
    //========================================================================//
    void initialise()
    {
        _state.neq = tolerance.neq = number_eqs;
        _state.y.resize(number_eqs, 0.0); _state.dy.resize(number_eqs, 0.0);
        dum_state_vector.resize(number_eqs, 0.0);
        set_abs_tol(); set_rel_tol();
        saved_state.resize(number_eqs, 0.0);
    }

    virtual double get_j_00_source(PS_request) { return 0.0; };
    virtual double get_j_10_source(PS_request) { return 0.0; };
    virtual double get_j_20_source(PS_request) { return 0.0; };
    virtual double get_j_22_source(PS_request) { return 0.0; };
    virtual double get_e_2_source (PS_request) { return 0.0; };
    virtual double get_b_2_source (PS_request) { return 0.0; };

public:
    FH_ODE_def(int neq, double rel, double abs): number_eqs{neq}, tol_abs{abs}, tol_rel{rel} { initialise(); };
    FH_ODE_def(int neq): number_eqs{neq} { initialise(); };
    FH_ODE_def() {};
    virtual ~FH_ODE_def(){};

    void set_abs_tol(const double& atol) { tol_abs = atol; set_abs_tol(); }
    void set_abs_tol(int i, const double& atol) { tolerance.abs[i] = atol; }
    void set_rel_tol(const double& rtol) { tol_rel = rtol; set_rel_tol(); }
    void set_rel_tol(int i, const double& rtol) { tolerance.rel[i] = rtol; }
    unordered_map<string, int> get_index_map() { return index_map; }
    void set_state(int index, double val) { _state.y[index] = val; }
    
    vector<string> get_state_header();
    vector<double> get_state() const;
    virtual vector<string> get_redshift_info_header() { return {}; }
    virtual vector<double> get_redshift_info() { return {}; }
    virtual double get_eta(double z){ throw_error("get_eta", "forgot setting function!", 10); return 0.0; }
    virtual double get_k_Mpc(){ throw_error("get_k_Mpc", "forgot setting function!", 10); return 0; }
    virtual double get_v_b() { return 0.0; }
    virtual double get_psi() { return 0.0; }

    virtual bool check_stop() { return 0; }           // check if ODE_def signals stop
    virtual double check_Dz(double z) { return z; }   // check what Dz ODE_def signals

    virtual void def_ODE(int, double, double*, double*, int) = 0;
};

//============================================================================//
// Event managers (implemented using the 'Observer' design pattern)
//============================================================================//
enum FH_events { solver_start, solver_step, solver_finished, solver_destroyed };

class FH_Observer
{
private:
    vector<double> dum;
    
public:
    virtual ~FH_Observer(){};
    virtual void update(size_t, const FH_events&) = 0;
    virtual const vector<double>& Get_last_observation(){ return dum; }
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
//============================================================================//
class FH_solver: public FH_Subject
{
private:
    FH_ODE_def* ode_def{ nullptr };

    int verbosity{ 0 };

    // Observer pattern functionality //
    list<FH_Observer*> observers{};

public:
    // Contructors & Destructors //
    FH_solver(){};
    FH_solver(FH_ODE_def* ode_ptr): ode_def{ode_ptr} {}
    ~FH_solver(){ notify(solver_destroyed); delete ode_def; }

    // ODE definition //
    void set_ode_def(FH_ODE_def*);

    // Simple accessors //
    FH_solver& set_verbosity(const int& verb) { verbosity = verb; return *this; }
    FH_ODE_def* get_ode_def() { return ode_def; }

    // ODE transparent access //
    void set_state(int ind, double val) { ode_def->set_state(ind, val); }
    vector<string> get_state_header() const { return ode_def->get_state_header(); }
    vector<double> get_state() const { return ode_def->get_state(); }
    vector<string> get_redshift_info_header() { return ode_def->get_redshift_info_header(); }
    vector<double> get_redshift_info() { return ode_def->get_redshift_info(); }
    void set_abs_tol(const double& tol) { ode_def->set_abs_tol(tol); }
    void set_rel_tol(const double& tol) { ode_def->set_rel_tol(tol); }
    unordered_map<string, int> get_index_map() { return ode_def->get_index_map(); }

    double get_j_00_source(PS_request req) { return ode_def->get_j_00_source(req); };
    double get_j_10_source(PS_request req) { return ode_def->get_j_10_source(req); };
    double get_j_20_source(PS_request req) { return ode_def->get_j_20_source(req); };
    double get_j_22_source(PS_request req) { return ode_def->get_j_22_source(req); };
    double get_e_2_source (PS_request req) { return ode_def->get_e_2_source (req); };
    double get_b_2_source (PS_request req) { return ode_def->get_b_2_source (req); };
    double get_eta(double z){ return ode_def->get_eta(z); };
    double get_k_Mpc(){ return ode_def->get_k_Mpc(); }
    double get_v_b() { return ode_def->get_v_b(); }
    double get_psi() { return ode_def->get_psi(); }
    
    bool check_stop() { return ode_def->check_stop(); }         // check if ODE_def_signals stop
    double check_Dz(double z) { return ode_def->check_Dz(z); }  // check what Dz ODE_def signals

    // Run solver //
    void solve_system(const double& z_start, const double& z_end, const int& zpts);
    void solve_system(const double& z_start, const double& z_crit, const double& z_end, const int& zpts);

    // Observer pattern functionality //
    void add_observer(FH_Observer* o){ observers.push_back(o); }
    void remove_observer(FH_Observer* o){ observers.remove(o); }
    void notify(const FH_events& event) { for (auto& o : observers) o->update(get_ID(), event); }
};

//============================================================================//
// Helper functions for observers
//============================================================================//
vector<double> get_y_vec(const vector<double>&, const unordered_map<string, int>&, string, int);
void output_spec_file(string, const vector<double>&, const vector<double>&, const vector<vector<double>>&);
void output_state_file(string, const vector<string>&, const vector<vector<double>>&);
void output_state_file(string, const vector<string>&, const vector<vector<double>>&, const vector<double>&);

//============================================================================//
// Observers for data analysis
//============================================================================//
class FH_custom_output: public FH_Observer
{
private:
    FH_solver* subject;
    bool connected;
    vector<int> selected_vars;
    vector<vector<double>> data;
    ofstream ofile;

    void write_file();
    
public:
    FH_custom_output(FH_solver* fs, const string& fname);
    ~FH_custom_output();

    void update(size_t, const FH_events&);
    const vector<double>& Get_last_observation() { return data.back(); }
};

class FH_transfer_dump: public FH_Observer
{
private:
    unordered_map<size_t, FH_solver*> subjects;
    unordered_map<size_t, double> k_vals;
    unordered_map<size_t, vector<vector<double>>> data;
    unordered_map<string, int> index_map;
    string fname;

    int ell_max = 8;

    vector<double> extract_data(const vector<double>&);

    void write_files();
    
public:
    FH_transfer_dump(const string& fname);
    ~FH_transfer_dump();

    void add_subject(FH_solver*, const double&);

    void update(size_t, const FH_events&);
};

//============================================================================//
// Screen update
//============================================================================//
class FH_screen_update: public FH_Observer
{
private:
    FH_solver* subject;
    bool connected;
public:
    FH_screen_update(FH_solver*);
    ~FH_screen_update();

    void update(size_t, const FH_events&);
};

//============================================================================//
// State files
//============================================================================//
class FH_full_state_observer: public FH_Observer
{
private:
    FH_solver* subject;
    bool connected;
    string fname;

    vector<string> header;
    unordered_map<string, int> index_map;
    vector<vector<double>> data;

    void write_file(const basis_request &req);
    
public:
    FH_full_state_observer(FH_solver*, const string&);
    ~FH_full_state_observer();

    void update(size_t, const FH_events&);
    const vector<double>& Get_last_observation() { return data.back(); }
};

//============================================================================//
// State files with control over selected outputs
//============================================================================//
// Resolve requested state names once; convert only requested basis/multipole blocks.
// Unqualified names refer to native state columns. Qualified names are, e.g.,
// scattering:mu_2 or observer:r1_bg. State vectors include redshift at index 0.
class FH_requested_outputs
{
    struct Block {
        string suffix;
        int basis;
        vector<size_t> columns;
    };
    struct Column {
        int block; // -1 for a raw state column
        size_t column;
    };
    vector<Block> blocks;
    vector<Column> columns;
    std::unique_ptr<rdistortion_converter> scattering, observer;
public:
    FH_requested_outputs(const vector<string>& header, const vector<string>& output_names);
    vector<double> evaluate(const vector<double>& state, bool total_theta);
};

class FH_custom_state_observer: public FH_Observer
{
private:
    FH_solver* subject;
    bool connected;
    string path, label, addname, fname;

    FH_requested_outputs custom_outputs;
    vector<string> header;
    vector<vector<double>> data;

    vector<string> redshift_info_header;
    vector<vector<double>> redshift_info;

    void write_file();
    
public:
    FH_custom_state_observer(FH_solver*,
                             string path, string label, string addname,
                             vector<string> &requested_variables);
    ~FH_custom_state_observer();

    void update(size_t, const FH_events&);
    const vector<double>& Get_last_observation() { return data.back(); }
};

//============================================================================//
// final state observer
//============================================================================//
class FH_final_state_observer: public FH_Observer
{
private:
    unordered_map<size_t, FH_solver*> subjects;
    unordered_map<size_t, double> solver_vals;
    unordered_map<size_t, vector<double>> final_states;
    unordered_map<string, int> index_map;
    string fname;
    vector<string> file_header{};

    void write_file();
    
public:
    FH_final_state_observer(const string& fname);
    ~FH_final_state_observer();

    void add_subject(FH_solver*, const double&);

    void update(size_t, const FH_events&);
};

//============================================================================//
// Spectrum files
//============================================================================//
class FH_full_spectrum_observer: public FH_Observer
{
private:
    FH_solver* subject;
    bool connected;
    unordered_map<string, int> index_map;
    vector<vector<double>> data;
    string fname, M_treatment;

    // Function for writing all files
    void write_files();
    
public:
    FH_full_spectrum_observer(FH_solver* fs, const string& fname, const string& M_treatment);
    ~FH_full_spectrum_observer();

    void update(size_t, const FH_events&);
};

class FH_final_spectrum_observer: public FH_Observer
{
private:
    unordered_map<size_t, FH_solver*> subjects;
    unordered_map<size_t, double> solver_vals;
    unordered_map<size_t, vector<double>> final_states;
    unordered_map<string, int> index_map;
    string fname, M_treatment;

    // Function for writing all files
    void write_files();
    
public:
    FH_final_spectrum_observer(const string& fname, const string& M_treatment);
    ~FH_final_spectrum_observer();

    void add_subject(FH_solver*, const double&);

    void update(size_t, const FH_events&);
};

//============================================================================//
// LOS helper class
//============================================================================//
namespace FH_LOS_settings
{
    constexpr int k_chebyshev_power = 13;   // 12 is ok at the ~10% level
    constexpr int keta_chebyshev_power = 10;
    constexpr double zmax = 2000;
    constexpr double zmin = 1.0e-3;
}

class FH_LOS_mediator: public FH_Observer
{
private:
    FH_solver* subject;
    bool connected;

    vector<PS_request> variable_request;

    double k_Mpc;
    vector<double> eta_store;
    vector<vector<double>> j00_store, j10_store, j20_store, j22_store;
    vector<vector<double>> e2_store, b2_store;
    gsl_loglin_interp_1d j00_interp{};
    gsl_loglin_interp_1d j10_interp{};
    gsl_loglin_interp_1d j20_interp{};
    gsl_loglin_interp_1d j22_interp{};
    gsl_loglin_interp_1d e2_interp {};
    gsl_loglin_interp_1d b2_interp {};

    unordered_map<string, int> index_map{};
    int yn_max{-1};

    void establish_request();

public:
    FH_LOS_mediator(FH_solver*);
    ~FH_LOS_mediator();

    unordered_map<int, double> results;
    void update(size_t, const FH_events&);

    bool has_variable(PS_request);
    void build_interps(PS_request);

    double get_k_Mpc(){ return k_Mpc; }
    double get_eta_min(){ return eta_store[0]; }
    double get_eta_max(){ return eta_store.back(); }

    double get_j00_source(const double&);
    double get_j10_source(const double&);
    double get_j20_source(const double&);
    double get_j22_source(const double&);
    double get_e2_source (const double&);
    double get_b2_source (const double&);
};

//============================================================================//
// FH macros for various runmodes
//============================================================================//
Heating_function* create_heating_function(Parameters_from_initfile*, Cosmos*);
Source_function* create_source_function(Parameters_from_initfile*, Cosmos*, double, int);

string set_file_label(const Parameters_from_initfile*);
string create_path(const Parameters_from_initfile*);

FH_ODE_def* create_ode_def(Parameters_from_initfile*, Cosmos*, double);
FH_ODE_def* create_ode_def(Parameters_from_initfile*, Cosmos*);

void FH_finalstate_macro(Parameters_from_initfile*, Cosmos*);

void FH_sing_macro(Parameters_from_initfile*, Cosmos*);

void FH_final_k_macro(Parameters_from_initfile*, Cosmos*);

void FH_batch_macro(Parameters_from_initfile*, Cosmos*);
void FH_Database_macro(const Parameters_from_initfile& params, Cosmos* cosm);

struct FH_table
{
    vector<string> header;
    vector<vector<double>> rows;
};

// Always return the computed table. Native output switches independently
// control whether state and power-spectrum files are also written.
FH_table FH_power_spectrum_macro_JC(Parameters_from_initfile*, Cosmos*);
void FH_power_spectrum_macro_TK_mod(Parameters_from_initfile*, Cosmos*);
void FH_power_spectrum_macro_adaptive(Parameters_from_initfile*, Cosmos*);

void FH_power_spectrum_macro_tensor(Parameters_from_initfile*, Cosmos*);

//============================================================================//
//============================================================================//
#endif
