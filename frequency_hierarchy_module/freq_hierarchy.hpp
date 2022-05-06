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
// Event managers (implemented using the 'Observer' design pattern)
enum FH_events { solver_start, solver_step, solver_finished, solver_destroyed };

class FH_Observer; class FH_Subject;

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
    static constexpr double Gpl1 = 1.644934066848226;
    static constexpr double Gpl2 = 2.404113806319189;
    static constexpr double Gpl3 = 6.493939402266829;
    static constexpr double Gpl4 = 24.88626612344088;
    static constexpr double Gpl5 = 122.0811674381339;

    static constexpr double kappa_rho_c = 8*Gpl1/Gpl2 - 9*Gpl2/Gpl3;
    static constexpr double gamma_N = 4/Gpl2/kappa_rho_c;
    static constexpr double gamma_rho = 3/kappa_rho_c;

    Cosmos* cosm{ nullptr };
    Heating_function* heating{ nullptr };
    int verbosity{ 0 };

    int number_eqs{ 4 };

    ODE_solver::ODE_solver_Solution state{};
    ODE_solver::ODE_solver_accuracies tolerance{};

    double* z{ nullptr };
    double* y{ nullptr };
    double* mu{ nullptr };
    double* theta{ nullptr };

    // Observer pattern functionality //
    list<FH_Observer*> observers{};

public:
    // Contructors & Destructors //
    Freq_solver(Cosmos*);
    Freq_solver(Cosmos*, Heating_function*);
    ~Freq_solver(){ notify(solver_destroyed); delete heating; };

    // Heating function //
    void set_heating_function(Heating_function*);

    // Set state //
    Freq_solver& set_y(const double& y_in) { *y = y_in; return *this; }
    Freq_solver& set_mu(const double& mu_in) { *mu = mu_in; return *this; }
    Freq_solver& set_theta(const double& theta_in) { *theta = theta_in; return *this; }

    // Get state //
    double get_z() const { return *z; }
    double get_y() const { return *y; }
    double get_mu() const { return *mu; }
    double get_theta() const { return *theta; }
    vector<double> get_state() const { return {*z, *y, *mu, *theta}; }

    // Simple accessors //
    Freq_solver& set_verbosity(const int& verb) { verbosity = verb; return *this; }

    // Set precision //
    Freq_solver& set_abs_tol(const double& tol) { tolerance.abs.resize(number_eqs, tol); return *this; }
    Freq_solver& set_rel_tol(const double& tol) { tolerance.rel.resize(number_eqs, tol); return *this; }

    // ODE definition //
    void def_ODE(double, double*, double*, int) const;

    // Physics function  //
    static double get_x_crit(const double&);
    double tau_c(const double&, const double&);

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

class FH_file_recorder: public FH_Observer
{
private:
    Freq_solver* subject;
    bool connected;
    ofstream ofile;
public:
    FH_file_recorder(Freq_solver* fs, const string& fname);
    ~FH_file_recorder();

    void update(size_t, const FH_events&);
};

class FH_finalstate_recorder: public FH_Observer
{
private:
    unordered_map<size_t, Freq_solver*> subjects;
    unordered_map<size_t, vector<double>> final_states;
    ofstream ofile;
    string fname;

    void write_file();
public:
    FH_finalstate_recorder(const string& fname);
    ~FH_finalstate_recorder();

    void add_subject(Freq_solver*, const double&);

    void update(size_t, const FH_events&);
};
