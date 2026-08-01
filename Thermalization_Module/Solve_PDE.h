//==================================================================================================
//
// Solve the thermalization problem for given initial spectrum
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2011
// last modification   : Feb  2018
//
//==================================================================================================
// 29.05.2018: tidied up code into sub-files
// 11.02.2018: added structures to communicate run-parameters
// 08.11.2017: memory was wasted when resetting Tg [JC]
// 05.06.2015: tidied code up; created extra file for special output functions
// 03.04.2012: added runmode that starts with mu=const
// 08.04.2013: added possibility to reset reference temperature
// 14.10.2013: changed step-size setting and update function for temperature shift

/**
 * @file Solve_PDE.h
 * @brief Public entry point of the Thermalization_Module, it drives the CMB
 *        spectral-distortion thermalization solve.
 *
 * This header declares the single function the rest of CosmoTherm calls to run a
 * thermalization simulation, Solve_Thermalization_Problem(), together with the
 * structures used to configure a run (::inputs_Solve_PDE, ::Solver_Run_parameters)
 * and to hand its results back to the caller (::Results_Data, ::py_Results).
 *
 * @par Where this sits in the code
 * `CosmoTherm.cpp` (the program entry point) and the pybind11 Python bindings both
 * call Solve_Thermalization_Problem(). Internally, the solver advances a partial
 * differential equation (PDE) for the photon occupation number through cosmic history
 * (from high redshift down to low); the right-hand side of that PDE (every physical
 * heating/source term) is built in `define_PDE.cpp`. A @ref Cosmos object supplies the background
 * cosmology (expansion rate, recombination history) the solve evolves against.
 */

#ifndef Solve_PDE_H
#define Solve_PDE_H

#include <sstream>
#include <iomanip>
#include <cmath>
#include "Cosmos.h"
#include "define_PDE.h"

using namespace std;

//==================================================================================================
//
// General control of runs
//
//==================================================================================================
/**
 * @brief Settings that control *how* the solver runs (accuracy, stepping,
 *        verbosity), rather than *what* physics it solves.
 *
 * Every field has a sensible default set in the constructor, so most callers only
 * change one or two through the small helper functions below (e.g. Silence_PDE_Solver()).
 * This struct is held inside ::inputs_Solve_PDE as the `RP` member.
 */
struct Solver_Run_parameters
{
    bool do_temperature_shift;      ///< Re-reference the CMB temperature between output steps to keep the distortion small (default off). (runfile: `solver do T shift`)
    double eps_thresh;              ///< Threshold on the temperature shift that triggers a re-referencing (default 0.5). (runfile: `solver T shift eps T`)
    double eps_dis;                 ///< Distortion energy density (Drho/rho) below which temperature shifting stops (default 0.0). (runfile: `solver T shift eps dis`)
    bool do_fine_start;             ///< Sample the first ~2% of the redshift range very finely, for high accuracy (default off). (runfile: `solver careful initial part`)
    bool num_jac_PDE;               ///< Use a numerical Jacobian instead of the analytic one, for testing only.
    bool overshoot;                 ///< Allow the stepper to overshoot an output redshift and interpolate back. (runfile: `solver overshooting`)
    bool solve_g_energetics;        ///< Estimate the run's energetics via an auxiliary ODE solve (default on).

    // verbosity
    int show_messages;              ///< Verbosity level for solver progress messages (-1 silences output).
    int glob_message_injection;     ///< Verbosity level for energy-injection messages.

    // output counter for files and Grace
    int output_count;               ///< Running index appended to output file names / Grace frames.
    bool output_headers;            ///< Whether to write column headers into output files.

    /// Constructor: fills every field with its default value.
    Solver_Run_parameters()
    {
        do_temperature_shift=0;
        eps_thresh=0.5;
        eps_dis=0.0;
        do_fine_start=0;
        overshoot=1;
        solve_g_energetics=1;
        show_messages=0;
        glob_message_injection=0;
        num_jac_PDE=0;
        output_count=0;
    }

    //--------------------------------------------------------------------------------------------------
    // settings for output steps
    //--------------------------------------------------------------------------------------------------
    void Do_careful_initial_part()      // if set, then the inital 0.02 of redshift range is sampled
                                        // very finely. This can be required for high accuracy
    { do_fine_start=1; return; }

    void No_careful_initial_part(){ do_fine_start=0; return; }

    //--------------------------------------------------------------------------------------------------
    // perform temperature shifts between outputs
    //--------------------------------------------------------------------------------------------------
    void Do_temperature_shift(){ do_temperature_shift=1; return; }
    void No_temperature_shift(){ do_temperature_shift=0; return; }

    //--------------------------------------------------------------------------------------------------
    // flags for message output
    //--------------------------------------------------------------------------------------------------
    void Set_verbosity_PDE_Solver(int v){ show_messages=v; return; }
    void Silence_PDE_Solver(){ show_messages=-1; return; }

    //--------------------------------------------------------------------------------------------------
    // control overshooting, overwriting internal setting
    //--------------------------------------------------------------------------------------------------
    void Do_overshooting(){ overshoot=1; return; }
    void No_overshooting(){ overshoot=0; return; }
};

//==================================================================================================
//
// structure with additional information relevant to the Solve_PDE-part only
//
//==================================================================================================
/**
 * @brief Complete description of a single thermalization run: the main input
 *        object passed to Solve_Thermalization_Problem().
 *
 * Holds the frequency grid, redshift range, output selection, solver choice, and
 * the physics settings (::def_PDE_vars, which is where the heating mode is chosen).
 * The constructor fills every field with defaults for a plain adiabatic cooling run,
 * so you can make one, change only the fields you care about, and pass it straight
 * to the solver.
 */
struct inputs_Solve_PDE
{
    // frequency grid
    int npts;               ///< Number of points in the dimensionless frequency grid x = h*nu / k*Tg.
    double xmin;            ///< Lower bound of the frequency grid in x.
    double xmax;            ///< Upper bound of the frequency grid in x.

    // redshifts
    double zs;              ///< Start redshift of the solve (high z). (runfile: `zstart`)
    double ze;              ///< End redshift of the solve (integrated from high z downwards). (runfile: `zend`)
    /// Redshift at which Compton (electron) scattering switches to a cheaper "late-time"
    /// treatment, used at low z where scattering is too weak to reshape the spectrum much:
    /// below zlate the full frequency-redistribution term is dropped and only the source term
    /// from the electron-photon temperature difference (Te != Tz) is kept, with the electron
    /// temperature set by Compton equilibrium. Above zlate the full treatment is used; -1
    /// disables the switch (full treatment at all redshifts).
    double zlate;

    // file for external heating rate
    string heating_file_name; ///< Path to a tabulated dQ/dz energy-injection history (used by tabulated heating modes).

    // file name setup
    int write_outputs;      ///< Output verbosity: <=0 none; 1 final spectrum; 2 +temperatures; 3 +ionization/energy; >=4 all.
    string path;            ///< Output directory.
    string addname;         ///< Output filename suffix.

    // special output setups for spectrum
    string special_outputs;  ///< Special run type: "Greens" (energy Green's function), "Greens-nu" (photon-injection), or "none".

    // Settings for Grace output et al.
    bool Grace_video;       ///< Show live xmgrace plotting (disable for the Python interface).
    bool Grace_file_save;   ///< Save Grace plot files.
    bool Grace_JPEG_save;   ///< Save Grace plots as JPEG images.
    string Grace_print_sel; ///< Which quantity Grace plots: "DIx" (distortion) or "Ix" (total intensity).

    // input variables for def_PDE part
    initial_def_PDE_vars def_PDE_vars; ///< Physics settings handed to define_PDE.cpp, in particular the heating mode (see Solve_Thermalization_Problem()).

    // main run parameters for solver
    Solver_Run_parameters RP; ///< Low-level solver control (accuracy, stepping, verbosity).

    // solver setup
    string solver;         ///< Solver backend: "exact", "exact-Msc", "PDE", or "PDE-non-linear". (runfile: `solver selection`)

    string setup;          ///< Run structure: "single" (default), or a comparison sweep ("PDE_treatments", "PDE_lin_nonlin", "PDE_kernel", "convergence"). (runfile: `solver setup`)
    
    //================================================================================
    // default values set through constructor. This will do adiabatic heating case
    //================================================================================
    /// Constructor: fills every field with defaults for a plain adiabatic-cooling run.
    inputs_Solve_PDE()
    {
        xmin=1.0e-5; xmax=100.0; npts=5000;
        zs=1.0e+7; ze=200.0, zlate=-1.0;
        heating_file_name="./dQdz.dat";
        write_outputs=1;
        path="./"; addname=".dat";
        special_outputs="none";
        Grace_video=0; Grace_file_save=0; Grace_JPEG_save=0; // SE: Grace video is on by default, but can be turned off if not desired. Problematic for python interface
        Grace_print_sel="DIx";
        solver="PDE";
        setup="single";
    }

    //================================================================================
    /// Append a human-readable summary of this run configuration to @p str.
    void create_sstring(std::ostringstream &str, bool show_dPDE=1) const
    {
        str << setfill('=') << setw(80) << "=" << endl;
        str << " inputs_Solve_PDE :: show() " << endl;
        str << setfill('=') << setw(80) << "=" << endl;
        str << " xmin= " << xmin << " xmax= " << xmax << " npts= " << npts << endl;
        str << " zs= " << zs << " ze= " << ze << " zlate= " << zlate << endl;
        str << " heating_file_name= " << heating_file_name << endl;
        str << " write_outputs= " << write_outputs << endl;
        str << " path= " << path << " addname= " << addname << endl;
        str << " show Grace video= " << Grace_video
            << " save Grace files= " << Grace_file_save
            << " save Grace JPEG= " << Grace_JPEG_save << endl;
        str << " solver = " << solver << endl;
        str << endl;
        
        if(show_dPDE) def_PDE_vars.create_sstring(str);
    }
    
    //================================================================================
    /// Print this run configuration to the terminal.
    void show() const
    { std::ostringstream str; create_sstring(str); cout << str.str() << endl; }
};

//==================================================================================================
//
// JDMOD:
// structures that returns any desired variables to the Python end of code
// (may also be useful for accessing these results elsewhere) 
//
//==================================================================================================
/**
 * @brief Full solution history collected during a run, arranged for easy use
 *        from Python.
 *
 * Where ::Results_Data holds single-number summaries of a finished run, this class
 * keeps the redshift-by-redshift arrays a user usually wants to plot: the distortion
 * spectrum, the various temperatures, and the ionization fractions. It is filled in
 * step by step by update_solution() as the solver advances, then made available
 * through the pybind11 bindings as numpy arrays.
 */
class py_Results{

public:

    //==============================================================================================
    // Variables of interest
    //==============================================================================================

    vector<double> z; ///< Redshifts at which the solution was recorded.

    vector<double> x; ///< Dimensionless frequency grid (fixed; note len(x) != len(z)).

    /// Spectral distortion Dnx = nx - npl(x, Tg), indexed [redshift][frequency].
    vector<vector<double>> Dnx;

    //Temperature arrays -- radiation (both) and electron/mattter
    vector<double> Tz;      ///< Reference/radiation temperature at each redshift.
    vector<double> Tg;      ///< Photon temperature at each redshift.
    vector<double> Te;      ///< Electron temperature at each redshift.
    vector<double> Drho;  ///< Fractional electron-to-photon temperature offset, Te/Tg - 1.

    //Fractional density arrays - useful for testing reionization
    vector<double> Xe;      ///< Free-electron fraction at each redshift.
    vector<double> XHI;     ///< Neutral-hydrogen (HI) fraction at each redshift.
    vector<double> XHII;    ///< Ionized-hydrogen (HII) fraction at each redshift.
    vector<double> XHeI;    ///< Neutral-helium (HeI) fraction at each redshift.
    vector<double> XHeII;   ///< Singly-ionized-helium (HeII) fraction at each redshift.
    vector<double> XHeIII;  ///< Doubly-ionized-helium (HeIII) fraction at each redshift.

    /// Set the (fixed) frequency grid @p x.
    void init_xarr(const vector<double> x)
    {
        this->x = x;
    }

    /// Append the current solver state @p V as one redshift entry across all arrays.
    void update_solution(const vars_PDE_def &V)
    {
        z.push_back(V.z);
        Dnx.push_back(V.Dnx);
        Tz.push_back(V.Tz); Tg.push_back(V.Tg); Te.push_back(V.Te);
        Drho.push_back(V.Drho);
        Xe.push_back(V.Xe); XHI.push_back(V.XHI); XHII.push_back(V.Xp); 
        XHeI.push_back(V.XHeI); XHeII.push_back(V.XHeII); XHeIII.push_back(V.XHeIII);
    }
    
    /// Empty every array (reset for a new run).
    void clear()
    {
        z.clear(); x.clear(); Dnx.clear();
        Tz.clear(); Tg.clear(); Te.clear();
        Drho.clear();
        Xe.clear(); XHI.clear(); XHII.clear();
        XHeI.clear(); XHeII.clear(); XHeIII.clear();
    }
};

//==================================================================================================
//
// structures to return solution info
//
//==================================================================================================
/**
 * @brief The 21cm temperature history: one value per output redshift, recorded during a
 *        run when 21cm modelling is switched on. Held in ::Results_Data as `Sol21cm`.
 */
struct Temperature_Data
{
    vector<double> za;    ///< Redshift of each entry.
    vector<double> TMa;   ///< Matter (gas) temperature [K].
    vector<double> TRa;   ///< Radiation (CMB) temperature [K].
    vector<double> TSa;   ///< 21cm spin temperature [K].
    vector<double> dTba;  ///< 21cm brightness temperature dTb [mK].
};

/**
 * @brief Single-number summary of a finished run, plus the full solution arrays.
 *
 * One of these is returned per run. It stores the distortion "visibility" measures
 * (how much of an injected energy release survives as a distortion we could observe,
 * under several definitions), the final temperature ratios, the final spectrum, and
 * through the `pyRes` member, the complete redshift history for further
 * analysis in Python.
 */
struct Results_Data
{
    string solver_mode;  ///< Solver mode this result came from ("PDE", "exact", "PDE-non-linear", ...).

    double Drho_rho_inj; ///< Total injected fractional energy release, Drho/rho.
    double Drho_rho_d;   ///< Total Drho/rho left in the distortion at the end (the fraction of the injected energy is Jd = this / Drho_rho_inj).
    double f_X;          ///< Decay efficiency factor f_X (decaying-particle runs, heating mode 2); the particle lifetime is set separately by z_X, and it may be back-solved to hit a target Drho/rho.

    double Jmu;          ///< Distortion visibility from the final mu value (measured at x=10).
    double Jd;           ///< Distortion visibility from the final distortion energy density.

    // from photon injection greens function paper [JC 2015 http://arxiv.org/abs/1506.06582]
    double JN;           ///< Visibility based on final photon number (Chluba 2015, arXiv:1506.06582).
    double Jrho;         ///< Visibility based on final photon energy density.
    double JrhoN;        ///< Visibility based on the final energy-minus-number difference.
    double Tg_Tz;        ///< Final photon-to-reference temperature ratio.
    double Te_Tg;        ///< Final electron-to-photon temperature ratio.

    // python solution for processing
    py_Results pyRes;    ///< Full redshift-by-redshift solution history.
    Temperature_Data Sol21cm; ///< 21cm temperature history over redshift.

    // save spectrum and other info
    vector<double> nu;   ///< Final spectrum: frequency.
    vector<double> DI;   ///< Final spectrum: distortion intensity.
    
    /// Constructor: clears the solver-mode string and zeroes f_X.
    Results_Data()
    {
        solver_mode="";
        f_X=0.0;
    }
    
    /// Fill the final-spectrum fields (`nu`, `DI`) in physical units from the final PDE state.
    /// Called once when the solve finishes, together with the scalar summaries above
    void update_Results(const vars_PDE_def &V, double T0);
};

/**
 * @brief Solve the thermalization problem: evolve the photon spectrum through cosmic
 *        history and return the resulting CMB spectral distortion.
 *
 * This is the single public entry point of the Thermalization_Module. Given a run
 * description and a background cosmology, it integrates the photon-field PDE from
 * `inputs_SPDE.zs` down to `inputs_SPDE.ze` and reports the distortion together with
 * derived quantities (visibilities, temperatures) in @p results.
 *
 * The physical heating mechanism is selected by
 * `inputs_SPDE.def_PDE_vars.heating_mode`:
 *
 * Value | Heating mechanism
 * ----- | -----------------
 * 0     | No extra heating (standard adiabatic cooling)
 * 1     | Particle annihilation (e.g. dark matter)
 * 2     | Decaying particles
 * 3     | Quasi-instantaneous injection (Gaussian in cosmic time or redshift)
 * 4     | Damping of acoustic waves
 * 5     | Tabulated energy-injection history (from an external file)
 * 6     | Start already in a constant mu-distortion (mu from the runfile `initial mu-parameter`)
 * 7     | Photon injection (Chluba 2015)
 * 8     | Soft-photon emission + heating
 * 9     | Cosmic strings
 * 10    | Photon-to-dark-photon / axion conversion
 *
 * @note This picks *what* physics is injected. It is separate from the *numerical method*,
 *       which is chosen by `inputs_SPDE.solver` ("PDE", "PDE-non-linear", "exact", "exact-Msc").
 *
 * @par The three overloads
 * There is one solver; the three overloads below differ only in what they hand back:
 * - this one fills a `vector<Results_Data>`, the general form, since a single run can
 *   produce several solutions at once (an `inputs_SPDE.setup` comparison sweep runs a few
 *   solver treatments together and returns one result each);
 * - the `Results_Data&` form is for the usual single-solution case and just returns the first;
 * - the no-results form runs purely for its file output and keeps nothing in memory.
 *
 * @param[in]  inputs_SPDE  Full run configuration (grid, redshifts, solver, physics).
 * @param[in]  cosm         Background cosmology the solve evolves against.
 * @param[out] results      One ::Results_Data per solution produced (usually one; more when
 *                          `inputs_SPDE.setup` requests a comparison sweep).
 */
void Solve_Thermalization_Problem(const inputs_Solve_PDE &inputs_SPDE,
                                  Cosmos &cosm,
                                  vector<Results_Data> &results);

/**
 * @brief Convenience form returning a single ::Results_Data (the first solution) instead
 *        of a vector, for the common case of one solution per run.
 * @param[in]  inputs_SPDE  Full run configuration.
 * @param[in]  cosm         Background cosmology.
 * @param[out] results      The single solve's result.
 */
void Solve_Thermalization_Problem(const inputs_Solve_PDE &inputs_SPDE,
                                  Cosmos &cosm,
                                  Results_Data &results);

/**
 * @brief Convenience form that runs the solve purely for its file output and returns
 *        nothing (output is still written to disk per `write_outputs`).
 * @param[in]  inputs_SPDE  Full run configuration.
 * @param[in]  cosm         Background cosmology.
 */
void Solve_Thermalization_Problem(const inputs_Solve_PDE &inputs_SPDE,
                                  Cosmos &cosm);

#endif

//==================================================================================================
//==================================================================================================
