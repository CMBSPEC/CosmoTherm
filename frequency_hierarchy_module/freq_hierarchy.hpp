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

#include "Cosmos.h"
#include "ODE_solver.h"
#include "Anisotropies.hpp"

//============================================================================//
// FH constants
namespace FH_constants
{
    const double Gpl1 = 1.644934066848226;
    const double Gpl2 = 2.404113806319189;
    const double Gpl3 = 6.493939402266829;
    const double Gpl4 = 24.88626612344088;
    const double Gpl5 = 122.0811674381339;

    const double kappa_rho_c = 8.0*Gpl1/Gpl2 - 9.0*Gpl2/Gpl3;
    const double gamma_N = 4.0/Gpl2/kappa_rho_c;
    const double gamma_rho = 3.0/kappa_rho_c;

    const double gamma_T = gamma_N/gamma_rho/4.0;
}

//============================================================================//
// Forward declarations
double get_x_crit(double z, double theta_cmb);
double kD_Mpc_from_z(double z);
double z_from_kD_Mpc(double kD_Mpc);
pair<double, double> full_aniso_z_range(double k_Mpc, Cosmos* cosm_ptr);


struct bg_quantities;

class heating_function;
class No_heating; class Gaussian_heating; class Approx_acoustic_heating;

class FH_ODE_def;
class y0_system; class y1_system; class y3_system; class y5_system;
class y7_system; class y9_system; class y11_system;
class y13_system; class y15_system;
class mu_limit_system;

class FH_Observer;
class Freq_solver;

class FH_Subject;
class FH_screen_update; class FH_state_file; class FH_sing_spectrum; class FH_finalstate_file; class FH_finalstate_spectrum;

//============================================================================//
// Helper structure for Aniso solvers
struct bg_quantities
{
    double zv;
    double Hz, a;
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

    virtual double eval(const double&) = 0;
};

class No_heating: public Heating_function
{
public:
    No_heating(){};
    ~No_heating(){};

    double eval(const double&) { return 0; }
};

class Gaussian_heating: public Heating_function
{
private:
    double amplitude, mean, std;
public:
    Gaussian_heating(const double& amplitude, const double& mean, const double& std):
        amplitude{amplitude}, mean{mean}, std{std} {};
    ~Gaussian_heating(){};

    double eval(const double& z)
    {
        double val = 1.0/std/sqrt(TWOPI)*exp(-pow((z-mean)/std, 2.0)/2.0);
        return (val > 1.0e-20) ? amplitude*val : 0.0;
    }
};

class Approx_acoustic_heating: public Heating_function
{
private:
    Anisotropies_approx aniso_obj;
public:
    Approx_acoustic_heating(Parameters_from_initfile *params_in, Cosmos *cosm_ptr): aniso_obj{params_in, cosm_ptr} {};
    ~Approx_acoustic_heating(){};

    double eval(const double& z) { return aniso_obj.heat_approx(z); }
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
        _state.y.resize(number_eqs, 1.0e-200); _state.dy.resize(number_eqs, 1.0e-200);
        set_abs_tol(); set_rel_tol();
    }

public:
    FH_ODE_def(int neq, double rel, double abs): number_eqs{neq}, tol_abs{abs}, tol_rel{rel} { initialise(); };
    FH_ODE_def(int neq): number_eqs{neq} { initialise(); };
    FH_ODE_def() {};
    virtual ~FH_ODE_def(){};

    void set_abs_tol(const double& tol) { tol_abs = tol; set_abs_tol(); }
    void set_rel_tol(const double& tol) { tol_rel = tol; set_rel_tol(); }

    void set_state(int index, double val) { _state.y[index] = val; }
    virtual vector<string> get_state_header() const = 0;
    vector<double> get_state() const
    {
        vector<double> rval{_state.z};
        for (double val : _state.y)
            rval.push_back(val);
        return rval;
    }

    virtual void def_ODE(int, double, double*, double*, int) = 0;
};

class y0_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    Heating_function* heating;
public:
    y0_system(Cosmos* cosm_ptr): FH_ODE_def{3}, cosm{cosm_ptr}, heating{new No_heating{}} { num_jac = 0; }
    y0_system(Cosmos* cosm_ptr, Heating_function* heater): FH_ODE_def{3}, cosm{cosm_ptr}, heating{heater} {}
    ~y0_system() { delete heating; }

    vector<string> get_state_header() const
    {
        return {"z", "y", "mu", "theta"};
    }

    void def_ODE(int, double, double*, double*, int);
};

// Template this?
class y1_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    Heating_function* heating;
public:
    y1_system(Cosmos* cosm_ptr): FH_ODE_def{4}, cosm{cosm_ptr}, heating{new No_heating{}} { num_jac = 0; }
    y1_system(Cosmos* cosm_ptr, Heating_function* heater): FH_ODE_def{4}, cosm{cosm_ptr}, heating{heater} {}
    ~y1_system() { delete heating; }

    vector<string> get_state_header() const
    {
        return {"z", "y", "y1", "mu", "theta"};
    }

    void def_ODE(int, double, double*, double*, int);
};

class y3_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    Heating_function* heating;
public:
    y3_system(Cosmos* cosm_ptr): FH_ODE_def{6}, cosm{cosm_ptr}, heating{new No_heating{}} { num_jac = 0; }
    y3_system(Cosmos* cosm_ptr, Heating_function* heater): FH_ODE_def{6}, cosm{cosm_ptr}, heating{heater} {}
    ~y3_system() { delete heating; }

    vector<string> get_state_header() const
    {
        return {"z", "y", "y1", "y2", "y3", "mu", "theta"};
    }

    void def_ODE(int, double, double*, double*, int);
};

class y5_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    Heating_function* heating;
public:
    y5_system(Cosmos* cosm_ptr): FH_ODE_def{8}, cosm{cosm_ptr}, heating{new No_heating{}} { num_jac = 0; }
    y5_system(Cosmos* cosm_ptr, Heating_function* heater): FH_ODE_def{8}, cosm{cosm_ptr}, heating{heater} {}
    ~y5_system() { delete heating; }

    vector<string> get_state_header() const
    {
        return {"z", "y", "y1", "y2", "y3", "y4", "y5", "mu", "theta"};
    }

    void def_ODE(int, double, double*, double*, int);
};

class y7_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    Heating_function* heating;
public:
    y7_system(Cosmos* cosm_ptr): FH_ODE_def{10}, cosm{cosm_ptr}, heating{new No_heating{}} { num_jac = 0; }
    y7_system(Cosmos* cosm_ptr, Heating_function* heater): FH_ODE_def{10}, cosm{cosm_ptr}, heating{heater} {}
    ~y7_system() { delete heating; }

    vector<string> get_state_header() const
    {
        return {"z", "y", "y1", "y2", "y3", "y4", "y5", "y6", "y7", "mu", "theta"};
    }

    void def_ODE(int, double, double*, double*, int);
};

class y9_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    Heating_function* heating;
public:
    y9_system(Cosmos* cosm_ptr): FH_ODE_def{12}, cosm{cosm_ptr}, heating{new No_heating{}} { num_jac = 0; }
    y9_system(Cosmos* cosm_ptr, Heating_function* heater): FH_ODE_def{12}, cosm{cosm_ptr}, heating{heater} {}
    ~y9_system() { delete heating; }

    vector<string> get_state_header() const
    {
        return {"z", "y", "y1", "y2", "y3", "y4", "y5", "y6", "y7", "y8", "y9", "mu", "theta"};
    }

    void def_ODE(int, double, double*, double*, int);
};

class y11_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    Heating_function* heating;
public:
    y11_system(Cosmos* cosm_ptr): FH_ODE_def{14}, cosm{cosm_ptr}, heating{new No_heating{}} { num_jac = 0; }
    y11_system(Cosmos* cosm_ptr, Heating_function* heater): FH_ODE_def{14}, cosm{cosm_ptr}, heating{heater} {}
    ~y11_system() { delete heating; }

    vector<string> get_state_header() const
    {
        return {"z", "y", "y1", "y2", "y3", "y4", "y5", "y6", "y7", "y8", "y9", "y10", "y11", "mu", "theta"};
    }

    void def_ODE(int, double, double*, double*, int);
};

class y13_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    Heating_function* heating;
public:
    y13_system(Cosmos* cosm_ptr): FH_ODE_def{16}, cosm{cosm_ptr}, heating{new No_heating{}} { num_jac = 0; }
    y13_system(Cosmos* cosm_ptr, Heating_function* heater): FH_ODE_def{16}, cosm{cosm_ptr}, heating{heater} {}
    ~y13_system() { delete heating; }

    vector<string> get_state_header() const
    {
        return {"z", "y", "y1", "y2", "y3", "y4", "y5", "y6", "y7", "y8", "y9", "y10", "y11", "y12", "y13", "mu", "theta"};
    }

    void def_ODE(int, double, double*, double*, int);
};

class y15_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    Heating_function* heating;
public:
    y15_system(Cosmos* cosm_ptr): FH_ODE_def{18}, cosm{cosm_ptr}, heating{new No_heating{}} { num_jac = 0; }
    y15_system(Cosmos* cosm_ptr, Heating_function* heater): FH_ODE_def{18}, cosm{cosm_ptr}, heating{heater} {}
    ~y15_system() { delete heating; }

    vector<string> get_state_header() const
    {
        return {"z", "y", "y1", "y2", "y3", "y4", "y5", "y6", "y7", "y8", "y9", "y10", "y11", "y12", "y13", "y14", "y15", "mu", "theta"};
    }

    void def_ODE(int, double, double*, double*, int);
};

class mu_limit_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    double k_Mpc, kv;
    bg_quantities background;
    Heating_function* heater{ new No_heating{} };

    int n_neutrino, n_theta, n_mu;
    int index_phi{-1};
    int index_delta_dm{-1}; int index_v_dm{-1};
    int index_delta_b{-1}; int index_v_b{-1};
    int index_theta{-1}; int index_neutrino{-1}; int index_mu{-1};
    int index_theta_bg{-1}; int index_mu_bg{-1};

    gsl_interp_1d* eta_spl;

    void set_indices();

public:
    mu_limit_system(Cosmos*, double, int, int, int);
    ~mu_limit_system() { delete heater; delete eta_spl; }

    void set_adiabatic(double z);

    void set_heating(Heating_function* heat_in) { delete heater; heater = heat_in; }

    vector<string> get_state_header() const;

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

    // Run solver //
    void solve_system(const double&, const double&, const int&);

    // Observer pattern functionality //
    void add_observer(FH_Observer* o){ observers.push_back(o); }
    void remove_observer(FH_Observer* o){ observers.remove(o); }
    void notify(const FH_events& event) { for (auto& o : observers) o->update(get_ID(), event); }
};

//============================================================================//
// Observers for data analysis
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

class FH_sing_spectrum: public FH_Observer
{
private:
    Freq_solver* subject;
    bool connected;
    vector<vector<double>> data;
    ofstream ofile;

    void write_file();
public:
    FH_sing_spectrum(Freq_solver* fs, const string& fname);
    ~FH_sing_spectrum();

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

//============================================================================//
// FH macro runs
Heating_function* create_heating_function(Parameters_from_initfile*, Cosmos*);

FH_ODE_def* create_ode_def(Parameters_from_initfile*, Cosmos*, double);
FH_ODE_def* create_ode_def(Parameters_from_initfile*, Cosmos*);

void FH_finalstate_macro(Parameters_from_initfile* params, Cosmos* cosm);

void FH_sing_macro(Parameters_from_initfile*, Cosmos*);

void FH_batch_macro(Parameters_from_initfile*, Cosmos*);
