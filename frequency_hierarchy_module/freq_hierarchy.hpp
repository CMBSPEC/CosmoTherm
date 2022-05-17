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
double get_x_crit(const double& z);
double get_x_crit(const double& z, const double& theta_cmb);

class heating_function;
class No_heating; class Gaussian_heating; class Approx_acoustic_heating;

class FH_ODE_def;
class y0_system; class y1_system; class y3_system; class y5_system;
class y7_system; class y9_system; class y11_system;
class y13_system; class y15_system;

class FH_Observer;
class Freq_solver;

class FH_Subject;
class FH_screen_update; class FH_sing_amplitudes; class FH_sing_spectrum; class FH_finalstate_amplitudes; class FH_finalstate_spectrum;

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
    { return amplitude/std/sqrt(TWOPI)*exp(-pow((z-mean)/std, 2.0)/2.0); }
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

    ODE_solver::ODE_solver_Solution state{};
    ODE_solver::ODE_solver_accuracies tolerance{};
    int number_eqs;
    int num_jac{ 1 };

public:
    FH_ODE_def(int neq): number_eqs{neq} { initial_setup(); };
    virtual ~FH_ODE_def(){};

    void initial_setup()
    {
        state.neq = tolerance.neq = number_eqs;
        state.y.resize(number_eqs, 0.0); state.dy.resize(number_eqs, 0.0);
        set_abs_tol(1.0e-30); set_rel_tol(1.0e-5);
    }

    void set_abs_tol(const double& tol) { tolerance.abs.resize(number_eqs, tol); }
    void set_rel_tol(const double& tol) { tolerance.rel.resize(number_eqs, tol); }

    void set_state(int index, double val) { state.y[index] = val; }
    vector<double> get_state() const
    {
        vector<double> rval{state.z};
        for (double val : state.y)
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

    void def_ODE(int, double, double*, double*, int);
};

class y3_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    Heating_function* heating;
public:
    y3_system(Cosmos* cosm_ptr): FH_ODE_def{6}, cosm{cosm_ptr}, heating{new No_heating{}} {}
    y3_system(Cosmos* cosm_ptr, Heating_function* heater): FH_ODE_def{6}, cosm{cosm_ptr}, heating{heater} {}
    ~y3_system() { delete heating; }

    void def_ODE(int, double, double*, double*, int);
};

class y5_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    Heating_function* heating;
public:
    y5_system(Cosmos* cosm_ptr): FH_ODE_def{8}, cosm{cosm_ptr}, heating{new No_heating{}} {}
    y5_system(Cosmos* cosm_ptr, Heating_function* heater): FH_ODE_def{8}, cosm{cosm_ptr}, heating{heater} {}
    ~y5_system() { delete heating; }

    void def_ODE(int, double, double*, double*, int);
};

class y7_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    Heating_function* heating;
public:
    y7_system(Cosmos* cosm_ptr): FH_ODE_def{10}, cosm{cosm_ptr}, heating{new No_heating{}} {}
    y7_system(Cosmos* cosm_ptr, Heating_function* heater): FH_ODE_def{10}, cosm{cosm_ptr}, heating{heater} {}
    ~y7_system() { delete heating; }

    void def_ODE(int, double, double*, double*, int);
};

class y9_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    Heating_function* heating;
public:
    y9_system(Cosmos* cosm_ptr): FH_ODE_def{12}, cosm{cosm_ptr}, heating{new No_heating{}} {}
    y9_system(Cosmos* cosm_ptr, Heating_function* heater): FH_ODE_def{12}, cosm{cosm_ptr}, heating{heater} {}
    ~y9_system() { delete heating; }

    void def_ODE(int, double, double*, double*, int);
};

class y11_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    Heating_function* heating;
public:
    y11_system(Cosmos* cosm_ptr): FH_ODE_def{14}, cosm{cosm_ptr}, heating{new No_heating{}} {}
    y11_system(Cosmos* cosm_ptr, Heating_function* heater): FH_ODE_def{14}, cosm{cosm_ptr}, heating{heater} {}
    ~y11_system() { delete heating; }

    void def_ODE(int, double, double*, double*, int);
};

class y13_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    Heating_function* heating;
public:
    y13_system(Cosmos* cosm_ptr): FH_ODE_def{16}, cosm{cosm_ptr}, heating{new No_heating{}} {}
    y13_system(Cosmos* cosm_ptr, Heating_function* heater): FH_ODE_def{16}, cosm{cosm_ptr}, heating{heater} {}
    ~y13_system() { delete heating; }

    void def_ODE(int, double, double*, double*, int);
};

class y15_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    Heating_function* heating;
public:
    y15_system(Cosmos* cosm_ptr): FH_ODE_def{18}, cosm{cosm_ptr}, heating{new No_heating{}} {}
    y15_system(Cosmos* cosm_ptr, Heating_function* heater): FH_ODE_def{18}, cosm{cosm_ptr}, heating{heater} {}
    ~y15_system() { delete heating; }

    void def_ODE(int, double, double*, double*, int);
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
    Freq_solver(FH_ODE_def*);
    ~Freq_solver(){ notify(solver_destroyed); delete ode_def; }  // TODO delete ODE_def better?

    // ODE definition //
    void set_ode_def(FH_ODE_def*);

    // Set state //
    // TODO

    // Simple accessors //
    Freq_solver& set_verbosity(const int& verb) { verbosity = verb; return *this; }

    // ODE transparent access //
    void set_state(int ind, double val) { ode_def->set_state(ind, val); }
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

class FH_sing_amplitudes: public FH_Observer
{
private:
    Freq_solver* subject;
    bool connected;
    ofstream ofile;
public:
    FH_sing_amplitudes(Freq_solver* fs, const string& fname);
    ~FH_sing_amplitudes();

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

class FH_finalstate_amplitudes: public FH_Observer
{
private:
    unordered_map<size_t, Freq_solver*> subjects;
    unordered_map<size_t, vector<double>> final_states;
    ofstream ofile;
    string fname;

    void write_file();
public:
    FH_finalstate_amplitudes(const string& fname);
    ~FH_finalstate_amplitudes();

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
