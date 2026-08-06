/**
 * @file global_variables.h
 * @brief The run-parameter container: everything a `.ini` runfile can set, in one object.
 *
 * ::Parameters_from_initfile carries a run's settings around the code. convert_entries()
 * (see `initial_setup.h`) fills it from the runfile, `main()` hands it to the run mode
 * asked for. The smaller structs hold the settings of one run mode each. Members are named
 * after their runfile key unless the comment says otherwise.
 */

#ifndef GLOBAL_VARIABLES_H
#define GLOBAL_VARIABLES_H

#include "Solve_PDE.h"
#include "Cosmos.h"
#include "parameters_21cm_modelling.h" //JDMOD: Added 21cm modelling
#include "Heater_mixing_terms.hpp"

//==================================================================================================
// Info for batch and loop modes
//==================================================================================================
/**
 * @brief A parameter sweep: which runfile key to vary, and over which values.
 *
 * Used twice in ::Parameters_from_initfile: `batch` (see run_CosmoTherm_batch()) and `loop` 
 * (see run_CosmoTherm_default_loop()). A sweep only happens if
 * both @c pcallid and @c pname are set. 
 */
struct batch_info
{
    string pcallid;            ///< runfile key of the scanned parameter, written exactly as in the file
    string pname;              ///< short label for that parameter, used in output file names
    bool logscaling;           ///< log or linear spacing of the values

    double pmin;               ///< lower parameter
    double pmax;               ///< upper parameter
    int np;                    ///< number points
    vector<double> pvals;      ///< given parameter values; replace @c pmin / @c pmax / @c np when set

    int chunk;                 ///< batch only: how many values launch together @see run_CosmoTherm_batch()
    int NUM_threads;           ///< batch only: cap on the OpenMP threads per spawned process @see run_CosmoTherm_batch()

    // these are used internally only...
    string fixed_pname;        ///< loop only: name of the *outer* parameter of a 2D scan (runfile: `loop: fixed pname`)
    double fixed_pval;         ///< its value for this run (runfile: `loop: fixed val`)

    /// Constructor: no sweep set up, log spacing on, one chunk, one thread.
    batch_info(){ pcallid=pname=fixed_pname=""; logscaling=1; np=0; pmin=pmax=0; chunk=1; NUM_threads=1; }

    /// Stop with an error on a range that makes no sense. Only checked when a sweep is asked
    /// for and @c pvals is empty.
    void check();

    /// Declared but never defined, and nothing calls it — a caller would fail to link.
    void show() const;
};

//==================================================================================================
// Info for 'Greens' and 'visibility' runmodes
//==================================================================================================
/**
 * @brief Settings for the `Greens` run mode: the energy-injection Green's function.
 *
 * One run per heating redshift, each injecting the same small amount of energy and
 * recording the distortion that comes out. Together they give the Green's function, from
 * which any energy-release history can be integrated
 * (see [Chluba 2013](https://arxiv.org/pdf/1304.6120)).
 */
struct Greens_info
{
    int nz;                      ///< number of intermediate heating redshifts, i.e. how many runs are done (runfile: `Greens: number of z points`)
    double zlow;                 ///< lower heating redshift (runfile: `Greens: lower heating redshift`)
    double zup;                  ///< upper heating redshift (runfile: `Greens: upper heating redshift`)
    double zend;                 ///< ending redshift for run of Cosmotherm (runfile: `Greens: run ending redshift`)
    double Drho_rho;             ///< total energy injection, as a fraction Drho/rho (runfile: `Greens: Drho/rho`)

    /// Constructor: fills every field with its default value.
    Greens_info();

    /// Print these settings to stdout.
    void show() const;
};

//==================================================================================================
/**
 * @brief Settings for the `visibility` run mode: the distortion visibility function.
 *
 * Same scan over heating redshifts as ::Greens_info, but asking how much of the released
 * energy survives as a visible distortion rather than thermalising away. Inherits that
 * redshift grid and Drho/rho, read from `visibility: ...` keys instead, and adds the shape
 * of the release in time.
 */
struct Visibility_info : Greens_info
{
    string scenario;             ///< 'decay'   == decaying particle case
                                 ///< 'delta-t' == quasi-instantaneous at t = tcos(z_h)
                                 ///< 'delta-z' == quasi-instantaneous in z = z_h

    /// Constructor: ::Greens_info defaults plus a default scenario.
    Visibility_info();

    /// Print these settings to stdout.
    void show() const;
};

//==================================================================================================
/**
 * @brief Settings for the frequency-hierarchy run modes (`Freq_hierarchy*`), read from the
 *        `FH: ...` runfile keys.
 *
 * That module solves the photon Boltzmann problem mode by mode, for perturbations of a
 * given wavenumber, rather than for the background alone.
 *
 * @note Members are left undocumented on purpose — they belong with the module's own
 * documentation. The group headings below say what each block controls.
 */
struct FH_info
{
    string ode_def, heating_mode, source_mode;
    int yn_max;
    bool initial_distortion;
    
    string model;
    double beta, zstart;

    bool normalize_Dlnrho;
    bool perturbed_heating;
    bool perturbed_therm_em, perturbed_therm_sc;
    bool Potential_driving, Doppler_driving;
    bool calc_corrs, kinematic_corrs;
    bool include_pol;
    string xc_treatment, M_treatment;

    double m_dp, eps_dp, gamma_dp, Drho_rho_d, zcon, zcon_crit; //variables for p-dp conversion
    bool Xe_evol;

    double Drho_rho, z_heat, relative_width_heat;
    double fdm, Gamma_X;

    int ell_max_neutrino, ell_max_theta, ell_max_FH;

    //==============================================================================================
    // modeling of electron fluctuations in anisotropy treatments
    //==============================================================================================
    string delta_e_model;   // "none"           : normal modeling
                            // "tau_c-sigma_e"  : given tau_c & sigma_e
                            // "zeta_e-Deta_c"  : given zeta_e & Deta_c
                            // "zeta_e-tau_c"   : given zeta_e & tau_c
                            // "zeta_e-sigma_e" : given zeta_e & sigma_e
    string stat_model;      // "Gaussian"
                            // "log-normal"
    
    double zeta_r, Deta_r;  // parameter values are recombination
    double tau_r, sigma_r;
    double Deta_r_rs;
    double gamma;

    int p_max_moments;
    string moment_model;    // "X" using kappa variables
                            // "deltaX" using mu variables
    
    bool include_DXe;

    //==============================================================================================
    // mode info
    //==============================================================================================
    double ksing, kmin, kmax;
    double zs, ze, zc;
    int kpts, zpts;
    bool PS_tight_coupling;
    string pert_mode;       // "adiabatic", "baryon-iso", "CDM-iso", "nu-iso", "nuv-iso"
    double r, nT;

    //==============================================================================================
    // power spectrum modeling
    //==============================================================================================
    Gaussian_curvature_PS *PSM;
    string PS_model;
    double k0, A0, nS, nrun; // LCDM model with running
    double kp, Ap, np, kc;   // power-law with exponential cutoff at k>kc
    double fNL;
    void init_PS();

    //==============================================================================================
    // acoustic heating
    //==============================================================================================
    int damping_lmax;
    bool use_TC_approx;
    string TDB_tag;
    string dissipation_mode;
    Heater_mixing *HH;
    
    //==============================================================================================
    // output parameters
    //==============================================================================================
    int screen_print, state_file, spectrum_file;
    vector<string> custom_outputs;

    /// Constructor: fills every field with its default value.
    FH_info();

    /// Print these settings to stdout.
    void show() const;
};

//==================================================================================================
// for passing on the data about cosmology and input parameters
//==================================================================================================
/**
 * @brief Everything one run needs: the settings read from the runfile, in a single object.
 *
 * Made in `main()`, filled from the `.ini` file by read_startup_data_parser(), completed by
 * set_startup_data() once the cosmology exists, then passed to the run mode that does the
 * work. Keys the file leaves out keep their defaults, so a runfile only lists what it
 * changes. The members below are the general settings; per-mode settings sit in the nested
 * structs.
 */
struct Parameters_from_initfile {

    //==============================================================================================
    // CosmoTherm run variables
    //==============================================================================================
    /// Which calculation to run — what `main()` dispatches on. The runfile lists the modes;
    /// adding `-batch` or `-loop` sweeps a mode over a parameter (see ::batch_info).
    string runmode;
    string path;                     ///< output path (runfile: `path for output`)
    string addname;                  ///< extension at end of name (runfile: `addition to filename at end`)
    string parameter_file;           ///< parameter filename; comes from the command line, not a key
    int verbosity;                   ///< level of messages printed while running, -1 being silent (runfile: `verbosity level CosmoTherm`)

    /** @name Anisotropy settings
     *  Used by the `Aniso_*` run modes. Keys are the member name prefixed with
     *  `Anisotropy: `, the three wavenumbers ending in ` in Mpc^-1`.
     *  @warning None of these is set by the constructor, so the runfile has to give every
     *           key that the run needs.
     */
    ///@{
    int pertmode;                    ///< for anisotropy computations: type of initial perturbation (runfile: `Anisotropy: mode`)
    int lmax;                        ///< highest multipole kept in the Boltzmann hierarchies, neutrinos and photon intensity and polarisation each (runfile: `Anisotropy: lmax`)
    int kpts;                        ///< number of wavenumber points 
    int zpts;                        ///< number of redshift points 
    double k;                        ///< single wavenumber to solve for [Mpc^-1] 
    double kmin;                     ///< lower end of the scanned wavenumber range [Mpc^-1] 
    double kmax;                     ///< upper end of the scanned wavenumber range [Mpc^-1]
    ///@}

    // driver info for energy injection Greens function setup [see https://arxiv.org/pdf/1304.6120]
    Greens_info Greens;

    // visibility function setups
    Visibility_info Vis;             ///< runfile keys `visibility: ...`

    // Frequency hierarchy setups
    FH_info FH;                     ///< runfile keys `FH: ...`

    // global 21cm signal modelling
    Pars21cm P21cm;                  ///< runfile keys `Model 21cm signal`, `21cm modelling: ...`

    // for batch and loop runmodes
    batch_info batch;                ///< the `*-batch` sweep
    batch_info loop;                 ///< the `*-loop` sweep

    //==============================================================================================
    // cosmological parameter structure as defined in Cosmos.h --> Class Cosmos
    //==============================================================================================
    Cosmos_parameters cosm_pars;     ///< defaults initially according to Cosmos-object settings; turned into the @ref Cosmos by set_cosmology()

    //==============================================================================================
    // These are defined in Solve_PDE.h and provide the interface to the PDE problem setup.
    //==============================================================================================
    inputs_Solve_PDE SPDE_pars;      ///< Handed to Solve_Thermalization_Problem().

    //==============================================================================================
    // defaults
    //==============================================================================================
    /// Constructor: sets the general settings; the nested structs bring their own. A fresh
    /// object therefore already describes a valid run — bar the anisotropy fields above.
    Parameters_from_initfile();

    /// Print the general settings to stdout, plus the Green's-function or visibility ones
    /// when that mode is active. Called at verbosity > 1.
    void show() const;
};

#endif

//==================================================================================================
//==================================================================================================
