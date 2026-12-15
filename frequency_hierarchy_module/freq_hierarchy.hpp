//============================================================================//
// Author: Tom Kite and Jens Chluba (April 2022)
// Last modification: August 2022
// University of Manchester
// All rights reserved.
//============================================================================//
// Sara Evangelista (2024–2026) — extended heating/source setup, 
// photon-conversion integration and output controls.
//============================================================================//
/**
 * @file freq_hierarchy.hpp
 * @brief Hub of the frequency-hierarchy module: spectral distortions that vary across the
 *        sky, not just the sky-averaged ones.
 *
 * The Thermalization_Module (@ref Solve_PDE.h) follows the photon spectrum on a grid of a
 * few thousand frequencies, for the average universe only. This module keeps the spatial
 * perturbations too, and to afford that it drops the frequency grid: the spectrum is
 * written as a short sum of fixed analytic shapes,
 *
 *     Dn(x) = Theta G(x) + y Y_0(x) + y_1 Y_1(x) + ... + y_N Y_N(x) + mu M(x),
 *
 * so around ten numbers replace several thousand. `G` is a temperature shift, `M` a mu-type
 * distortion, `Y_0` the usual y-type one, and the higher `Y_n` are further y-type shapes
 * (see spectra::Yn). These coefficients are what the module evolves; `spectral_shapes.cpp`
 * turns them back into a spectrum for output.
 *
 * This is then expanded into multipoles as usual (runfile: `FH: ell_max_FH`). `n_max` sets
 * how many `Y_n` shapes are kept (`FH: yn_max`): 0, 1, then odd values up to 15; the even
 * systems above 1 are numerically unstable.
 *
 * Note that there are two temperature variables: the `theta` multipoles are the ordinary CMB
 * temperature anisotropy and follow the usual Boltzmann hierarchy. On the other hand
 * `theta_bg` is the first coefficient of the average spectrum, evolved with the `y_n` and
 * `mu`. `yn_T_aniso` adds a correction on top, so its temperature is `theta + theta_corr`.
 * Every perturbation variable gets such a correction, not just temperature (runfile:
 * `FH: compute delta var`).
 *
 * @par What is in this file
 * - ::FH_ODE_def — base class for the ODE systems. create_ode_def() picks one per run from
 *   `FH: ode_def`; the systems themselves live in the `ODE_defs*` files.
 * - ::FH_solver — runs the chosen system and notifies observers as it steps.
 * - The ::FH_Observer classes — all of the output, each attached to a solver.
 * - The `FH_*_macro` functions — the run modes `CosmoTherm.cpp` calls.
 *
 * @par References
 * Chluba, Kite & Ravenni, JCAP 11 (2023) 026 (arXiv:2210.09327) for the spectral basis;
 * Chluba, Ravenni & Kite, JCAP 11 (2023) 027 (arXiv:2210.15308) for the anisotropies;
 * Kite, Ravenni & Chluba, (arXiv:2212.02817) for transfer functions and power spectra;
 * Chluba, Evangelista, Daman & Vasil, (arXiv:2602.14963) for the `yn_T_aniso` system.
 */

#ifndef FREQUENCY_HIERARCHY_H
#define FREQUENCY_HIERARCHY_H

//============================================================================//
// Includes
//============================================================================//
#include <list>
#include <limits>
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

/// Global path for frequency hierarchy matrices — the precomputed `matrices-v2.0/` tables.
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
/// Lets a `std::pair` be used as a lookup-table key, which C++ does not allow on its own.
/// Used by the combinatorics caches in `spectral_shapes.cpp`, which are keyed on `(n, r)`.
struct pair_hash
{
    template <class T1, class T2>
    std::size_t operator() (const std::pair<T1, T2> &pair) const {
        return std::hash<T1>()(pair.first) ^ std::hash<T2>()(pair.second);
    }
};

/// True if `key` is present in `dict`. Mostly used to ask whether the chosen system carries
/// a given variable at all, before trying to read it.
template<class K, class V>
bool is_in(const K& key, const unordered_map<K, V>& dict)
{
    return dict.find(key) != dict.end();
}

/**
 * @brief Which variable a line-of-sight source is wanted for.
 *
 * Used to ask an ODE system, through ::FH_LOS_mediator, for the source term belonging to one
 * quantity, so a power spectrum can be built for it. 
 */
enum PS_request { T, E, y, mu, r1, r2, r3, r4, r5, r6, B, T_corr};

/// Name of a ::PS_request, as used in output file names and headers.
string PS_request_to_string(PS_request);

//============================================================================//
// FH constants
//============================================================================//
/**
 * @brief Fixed numbers the thermalization terms are built from.
 *
 * `Gpl1`...`Gpl5` are the blackbody integrals of `x^n/(e^x - 1)`, each equal to
 * `n! * zeta(n+1)`, and `Zeta3` is the Riemann zeta value. The `gamma_*` are formed from
 * those.
 */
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
/// Redshift range (start, end) to solve a mode of wavenumber `k_Mpc` over. Not used at
/// present: callers take the three-argument version in `Anisotropies.hpp`.
pair<double, double> full_aniso_z_range(double k_Mpc, Cosmos* cosm_ptr);

/// Print a vector as `( a b c )`, for screen output and debugging.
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
/**
 * @brief Background (unperturbed) quantities at one redshift.
 *
 * Each ODE system refreshes one of these once per step, so the many terms of the right-hand
 * side can read the expansion rate, densities, scattering rates and so on without working
 * them out again. Everything here comes from the @ref Cosmos object or from
 * `xc_Imu_Jbb_treatment`; nothing in it is evolved.
 */
struct bg_quantities
{
    // A new object must refresh its background even when storage is reused.
    double zv{std::numeric_limits<double>::quiet_NaN()};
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

/**
 * @brief Perturbation quantities worked out at the current step.
 *
 * The metric potentials and their derivatives, the density contrasts they are built from, and
 * the photon energy-density perturbations. Like ::bg_quantities these are scratch values
 * recomputed each step, not part of the evolved state.
 */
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
/**
 * @brief A recombination history read from file instead of computed.
 *
 * Loads a named model from `Ne-models/` and splines it in log-log, giving the free-electron
 * number density and the squared electron-density fluctuation at any redshift. Used where a
 * run should follow a fixed, pre-computed history rather than the one @ref Cosmos provides.
 *
 * A `2` in these names means squared: `s2e` is sigma_e squared, and `sig2b` the variance of
 * the baryon density fluctuation the table was built for.
 */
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
/**
 * @brief Change in the free-electron density caused by a given baryon-density fluctuation.
 *
 * Loads the database of pre-computed histories once, then returns the relative change
 * `DNe/Ne` for a chosen fluctuation amplitude, interpolating between the stored cases. 
 */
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
/**
 * @brief Interface every frequency-hierarchy ODE system implements.
 *
 * One derived class per `FH: ode_def` value, each living in its own `ODE_defs*` file, and
 * create_ode_def() builds the one a run asked for. ::FH_solver then drives it without knowing
 * which it got: all it needs is def_ODE(), which the derived class fills in.
 *
 * All the evolved variables sit in one flat array, ordered however each system likes.
 * #index_map gives the position of each by name — `y_1_2` is y_1 at multipole 2, `mu_bg` the
 * background mu — so observers can read one without assuming an order.
 */
class FH_ODE_def
{
protected:
    friend FH_solver;

    ODE_solver::ODE_solver_Solution _state{};        ///< Current solution: redshift, state and derivatives.
    ODE_solver::ODE_solver_accuracies tolerance{};   ///< Per-equation absolute and relative tolerances.
    int number_eqs;                                  ///< Size of the state vector.
    int nOAE{ 0 };                                   ///< How many of the trailing equations are algebraic, not differential.
    int num_jac{ 1 };                                ///< 1 to let the solver build the Jacobian numerically.
    double tol_abs{ 1.0e-12 };
    double tol_rel{ 1.0e-4 };
    vector<double> dum_state_vector;
    vector<double> y_initial;        // to save initial condition

    /// Name of every slot in the state vector, so a variable can be found by name.
    unordered_map<string, int> index_map{};

    void set_neq(int neq){ _state.neq = tolerance.neq = number_eqs = neq; }
    void set_nOAE(int nOAE){ this->nOAE=nOAE; }
    
    // for use in tight coupling treatments
    int tight_coupling_approx{0}; ///< set the tight coupling approximation level; 0 turns it off
    vector<double> saved_state;   ///< the full state, kept so it can be restored after a tight-coupling step
    
    /// This function sets all important parameters, and must be called by any
    /// derived class unless neq is specified upon construction.
    void initialise()
    {
        _state.neq = tolerance.neq = number_eqs;
        _state.y.resize(number_eqs, 0.0); _state.dy.resize(number_eqs, 0.0);
        dum_state_vector.resize(number_eqs, 0.0);
        tolerance.abs.resize(number_eqs, tol_abs);
        tolerance.rel.resize(number_eqs, tol_rel);
        saved_state.resize(number_eqs, 0.0);
    }

    /**
     * @name Line-of-sight sources
     * Source terms a power-spectrum run integrates along the line of sight, one call per
     * requested variable (see ::PS_request). They return zero unless the system overrides
     * them, so a system that cannot supply them simply contributes nothing.
     */
    ///@{
    virtual double get_j_00_source(PS_request) { return 0.0; };
    virtual double get_j_10_source(PS_request) { return 0.0; };
    virtual double get_j_20_source(PS_request) { return 0.0; };
    virtual double get_j_22_source(PS_request) { return 0.0; };
    virtual double get_e_2_source (PS_request) { return 0.0; };
    virtual double get_b_2_source (PS_request) { return 0.0; };
    ///@}

public:
    FH_ODE_def(int neq, double rel, double abs): number_eqs{neq}, tol_abs{abs}, tol_rel{rel} { initialise(); };
    FH_ODE_def(int neq): number_eqs{neq} { initialise(); };
    FH_ODE_def() {};
    virtual ~FH_ODE_def(){};

    /// Set the absolute tolerance on every equation.
    void set_abs_tol(const double& atol) { tol_abs = atol; tolerance.abs.assign(number_eqs, tol_abs); }
    /// Set the absolute tolerance on equation `i` alone.
    void set_abs_tol(int i, const double& atol) { tolerance.abs[i] = atol; }
    /// Set the relative tolerance on every equation.
    void set_rel_tol(const double& rtol) { tol_rel = rtol; tolerance.rel.assign(number_eqs, tol_rel); }
    /// Set the relative tolerance on equation `i` alone.
    void set_rel_tol(int i, const double& rtol) { tolerance.rel[i] = rtol; }
    /// Name of every slot of the state vector (see #index_map).
    unordered_map<string, int> get_index_map() { return index_map; }
    /// Overwrite one slot of the state, used to set initial conditions.
    void set_state(int index, double val) { _state.y[index] = val; }
    
    /// Column titles for the state, in the order get_state() returns it.
    vector<string> get_state_header();
    /// The current state, with the redshift in front of it.
    vector<double> get_state() const;
    /// Column titles for the extra quantities a system reports at each step: values it works
    /// out along the way but never evolves — the visibility, the scattering rate, the
    /// delta_e factors and so on. Empty unless the system overrides it.
    virtual vector<string> get_redshift_info_header() { return {}; }
    /// Those quantities at the current step, in the same order as the header.
    virtual vector<double> get_redshift_info() { return {}; }
    /// Conformal time at redshift `z`. Systems that need it must override it.
    virtual double get_eta(double z){ throw_error("get_eta", "forgot setting function!", 10); return 0.0; }
    /// The mode being solved, in 1/Mpc. Only the anisotropic systems have one.
    virtual double get_k_Mpc(){ throw_error("get_k_Mpc", "forgot setting function!", 10); return 0; }
    /// Current baryon velocity, for observers that need it.
    virtual double get_v_b() { return 0.0; }
    /// Current metric potential, for observers that need it.
    virtual double get_psi() { return 0.0; }

    /// Lets a system halt its own solve: while this is true the step is skipped and the state
    /// carried on unchanged. Currently unused — every override returns 0.
    virtual bool check_stop() { return 0; }
    /// Largest step the system will allow from `z`, so a fast-varying heating or source term
    /// is not stepped straight over. Only some systems override it; the default is no limit.
    virtual double check_Dz(double z) { return z; }

    /**
     * @brief The system of equations itself — the one thing a derived class must supply.
     *
     * Called by the solver at each step with the current redshift and state, and fills the
     * right-hand side. The last argument is the column: negative for the full right-hand
     * side, otherwise the single Jacobian column being asked for.
     */
    virtual void def_ODE(int, double, double*, double*, int) = 0;
};

//============================================================================//
// Event managers (implemented using the 'Observer' design pattern)
//============================================================================//
/// Points in a solve at which observers are told something happened.
enum FH_events { solver_start, solver_step, solver_finished, solver_destroyed };

/**
 * @brief Anything that wants to watch a solve — every output class here derives from it.
 *
 * An observer attaches itself to a ::FH_solver on construction and detaches on destruction,
 * so output is turned on by creating one and off by deleting it. Nothing else about the run
 * changes.
 */
class FH_Observer
{
private:
    vector<double> dum;
    
public:
    virtual ~FH_Observer(){};
    /// Called at each ::FH_events, with the ID of the solver it came from.
    virtual void update(size_t, const FH_events&) = 0;
    /// Most recent row this observer recorded; empty unless it keeps one.
    virtual const vector<double>& Get_last_observation(){ return dum; }
};

/**
 * @brief Anything observers can watch. ::FH_solver is the only one.
 *
 * Each subject takes a number at construction so an observer following several solvers at
 * once can tell which of them is calling.
 */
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
/**
 * @brief Runs one frequency-hierarchy system and reports on it as it goes.
 *
 * Give it a system from create_ode_def() and call solve_system(): it steps the state down in
 * redshift and tells every attached ::FH_Observer at each step, which is how all output is
 * produced. It works only through the ::FH_ODE_def interface, so it does not care which of
 * the systems it was handed.
 *
 * The solver **takes ownership** of the system it is given and deletes it, so the same
 * pointer must not be freed by the caller or handed to a second solver.
 */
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
    /// Take over `ode_ptr` and solve that system.
    FH_solver(FH_ODE_def* ode_ptr): ode_def{ode_ptr} {}
    ~FH_solver(){ notify(solver_destroyed); delete ode_def; }

    // ODE definition //
    /// Replace the system, deleting the one held before.
    void set_ode_def(FH_ODE_def*);

    // Simple accessors //
    FH_solver& set_verbosity(const int& verb) { verbosity = verb; return *this; }
    FH_ODE_def* get_ode_def() { return ode_def; }

    /**
     * @name Access to the ODE system
     * Straight pass-throughs to the system being solved, so observers and the run macros can
     * reach it without holding a second pointer. See ::FH_ODE_def for what each one means.
     */
    ///@{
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
    ///@}

    // Run solver //
    /**
     * @brief Solve from `z_start` down to `z_end` over `zpts` points, logarithmically spaced.
     *
     * Observers are notified once at the start, once per step and once at the end. The step
     * the solver may take is capped by the system's check_Dz(), and once its check_stop()
     * returns true the remaining points are stepped over without solving.
     */
    void solve_system(const double& z_start, const double& z_end, const int& zpts);
    /**
     * @brief Same as the overload above, but stop solving below `z_crit`.
     *
     * The state is carried down to `z_end` unchanged once `z_crit` is passed. Useful when a
     * mode has nothing left to contribute below some redshift and the remaining steps would
     * only cost time.
     */
    void solve_system(const double& z_start, const double& z_crit, const double& z_end, const int& zpts);

    // Observer pattern functionality //
    /// Start reporting to `o`. Observers normally do this for themselves on construction.
    void add_observer(FH_Observer* o){ observers.push_back(o); }
    /// Stop reporting to `o`.
    void remove_observer(FH_Observer* o){ observers.remove(o); }
    /// Tell every attached observer that `event` happened.
    void notify(const FH_events& event) { for (auto& o : observers) o->update(get_ID(), event); }
};

//============================================================================//
// Helper functions for observers
//============================================================================//
/// Pull one spectral vector (theta, y_0...y_N, mu) out of a state row, for the multipole
/// named by the suffix — `_bg` for the average spectrum, `_0`, `_1`, ... for the multipoles.
vector<double> get_y_vec(const vector<double>&, const unordered_map<string, int>&, string, int);
/// Write a spectrum file: a frequency column, a redshift row, and the intensities between them.
void output_spec_file(string, const vector<double>&, const vector<double>&, const vector<vector<double>>&);
/// Write a table of state rows under the given column titles.
void output_state_file(string, const vector<string>&, const vector<vector<double>>&);
/// Same as the overload above, with one extra leading column prepended to every row.
void output_state_file(string, const vector<string>&, const vector<vector<double>>&, const vector<double>&);

//============================================================================//
// Observers for data analysis
//============================================================================//
/**
 * @brief Writes a fixed short list of variables, one row per step.
 *
 * The selection is hard-coded — the background y, mu and theta, and the first three
 * multipoles of each. Not to be confused with ::FH_custom_state_observer, which writes
 * whatever the runfile asked for.
 */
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

/**
 * @brief Collects many solvers, one per wavenumber, and writes their transfer functions.
 *
 * Add a solver with add_subject() together with its `k`. Once they have all run, one file per
 * variable is written on the resulting redshift-by-wavenumber grid.
 */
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
/// Prints the state to the screen at every step (runfile: `FH: screen_print`).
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
/**
 * @brief Writes the whole state at every step (runfile: `FH: state_file`).
 *
 * Alongside the raw state it also writes the same numbers re-expressed in the scattering and
 * observer bases, using the converters in `spectral_shapes.cpp`.
 */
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

/// Writes only the variables the runfile asked for, by name (runfile: `FH: requested outputs`).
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
/**
 * @brief Collects the final state of many solvers into one file, a row per solver.
 *
 * Register each solver with add_subject(), together with the value labelling its row — the
 * heating redshift, written as column `zh`. A row is taken when its own solver is destroyed,
 * and the file is written when this observer is, so the solvers must be deleted first and
 * this object outlive them all. Rows come out sorted by the label.
 */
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
/**
 * @brief Turns the coefficients back into a distortion spectrum `DI(x)` (runfile: `FH: spectrum_file`).
 *
 * Writes the spectrum for the average and for the first few multipoles, in each of the
 * available bases, and prints the total energy release it implies.
 */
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

/**
 * @brief Like ::FH_full_spectrum_observer, but across a sweep rather than a single solve.
 *
 * Each solver registered with add_subject() contributes one curve, labelled by the value
 * given alongside it. The builders differ too: the observer basis keeping one residual
 * component, then two, and so on up to five, where the single-solver version uses the
 * observer and scattering bases with six.
 */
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
/// Resolution and redshift limits used when building the line-of-sight integrals.
namespace FH_LOS_settings
{
    constexpr int k_chebyshev_power = 13;   // 12 is ok at the ~10% level
    constexpr int keta_chebyshev_power = 10;
    constexpr double zmax = 2000;
    constexpr double zmin = 1.0e-3;
}

/**
 * @brief Collects the line-of-sight sources during a solve, ready for a power spectrum.
 *
 * A power spectrum is not built from the final state but from source terms accumulated all
 * the way along the solve. This observer stores them at each step, then splines them in
 * conformal time so the power-spectrum macros can integrate them against Bessel functions.
 *
 * Which variables it asks the system for is worked out at construction from the names in the
 * state, so a system that does not carry, say, polarization simply has none collected.
 */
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

    /// True if this solve collected sources for the given variable.
    bool has_variable(PS_request);
    /// Build the splines in conformal time for one variable; call before asking for sources.
    void build_interps(PS_request);

    double get_k_Mpc(){ return k_Mpc; }
    double get_eta_min(){ return eta_store[0]; }
    double get_eta_max(){ return eta_store.back(); }

    /**
     * @name Sources at a conformal time
     * The stored sources interpolated to any conformal time within the solve, for the
     * variable most recently passed to build_interps().
     */
    ///@{
    double get_j00_source(const double&);
    double get_j10_source(const double&);
    double get_j20_source(const double&);
    double get_j22_source(const double&);
    double get_e2_source (const double&);
    double get_b2_source (const double&);
    ///@}
};

//============================================================================//
// FH macros for various runmodes
//============================================================================//
/// Build the heating process a run asked for (runfile: `FH: heating_mode`).
Heating_function* create_heating_function(Parameters_from_initfile*, Cosmos*);
/// Build the photon source a run asked for (runfile: `FH: source_mode`), for one wavenumber
/// and truncation order.
Source_function* create_source_function(Parameters_from_initfile*, Cosmos*, double, int);

string set_file_label(const Parameters_from_initfile*);
string create_path(const Parameters_from_initfile*);

/**
 * @brief Build the ODE system a run asked for — the dispatch at the centre of the module.
 *
 * Reads `FH: ode_def`, creates the matching ::FH_ODE_def, copies its settings across from the
 * runfile, attaches the heating and source functions where the system takes them, and sets
 * the initial conditions. Throws if the name is not one of the known systems.
 *
 * The caller owns the result. Handing it straight to a ::FH_solver passes that ownership on,
 * which is what all the macros below do.
 */
FH_ODE_def* create_ode_def(Parameters_from_initfile*, Cosmos*, double);
/// Same as the overload above, for the single wavenumber `FH: ksing`.
FH_ODE_def* create_ode_def(Parameters_from_initfile*, Cosmos*);

/**
 * @name Run modes
 * One function per frequency-hierarchy run mode, called from `CosmoTherm.cpp` on the
 * `runmode` the runfile names. Each builds its solvers with create_ode_def(), attaches the
 * observers the output settings ask for, runs them, and cleans up.
 */
///@{
/// `Freq_hierarchy_final_state`: sweeps the heating redshift over a fixed grid between
/// z = 1e7 and 2e3, solving each case and keeping only its end state.
void FH_finalstate_macro(Parameters_from_initfile*, Cosmos*);

/// `Freq_hierarchy_sing`: one wavenumber, solved once, with the full output written along the way.
void FH_sing_macro(Parameters_from_initfile*, Cosmos*);

/// `Freq_hierarchy_batch_k`: many wavenumbers between `FH: kmin` and `FH: kmax`, solved in
/// parallel, each writing its own state file.
void FH_final_k_macro(Parameters_from_initfile*, Cosmos*);

/// `Freq_hierarchy_batch`: the same sweep in wavenumber, collected into transfer-function
/// files instead of one file per mode.
void FH_batch_macro(Parameters_from_initfile*, Cosmos*);
/// `Freq_hierarchy_HR-Database`: builds the transfer-function database, choosing its own
/// redshift range and its own resolution and stopping redshift for each wavenumber.
void FH_Database_macro(const Parameters_from_initfile& params, Cosmos* cosm);

/// Computed angular power spectra: column names and rows indexed by multipole.
struct FH_table
{
    vector<string> header;
    vector<vector<double>> rows;
};

/**
 * @brief `Freq_hierarchy_power_spectrum`: solve a grid of wavenumbers, collecting
 *        line-of-sight sources with ::FH_LOS_mediator, and integrate them into
 *        angular power spectra.
 *
 * Always returns the computed table. Native output switches independently
 * control whether state and power-spectrum files are also written.
 */
/// Optimized scalar driver sharing source evaluations across multipoles; same table and output controls.
FH_table FH_power_spectrum_macro_JC_Codex(Parameters_from_initfile*, Cosmos*);
//FH_table FH_power_spectrum_macro_JC(Parameters_from_initfile*, Cosmos*);
/// Alternative to the above. No runfile setting reaches it: the call in `CosmoTherm.cpp` is
/// commented out, so using it means editing that file and recompiling.
void FH_power_spectrum_macro_TK_mod(Parameters_from_initfile*, Cosmos*);
/// As above with adaptive sampling in wavenumber, and likewise commented out.
void FH_power_spectrum_macro_adaptive(Parameters_from_initfile*, Cosmos*);

/// The same run mode, taken instead of the above when `FH: ode_def = aniso_system_tensor`:
/// tensor modes rather than scalar, giving T, E and B spectra.
void FH_power_spectrum_macro_tensor(Parameters_from_initfile*, Cosmos*);
///@}

//============================================================================//
//============================================================================//
#endif
