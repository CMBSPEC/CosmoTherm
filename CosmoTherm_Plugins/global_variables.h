// Authors: Jens Chluba and Tom Kite
// Contributors: Sara Evangelista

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
    double Drho_rho;             ///< Total fractional energy injection.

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
 * Keys are `FH: ` prefixed unless a member says otherwise. What each setting *does* is
 * documented in `frequency_hierarchy_module/freq_hierarchy.hpp`; the allowed values and
 * defaults are in `runfiles/parameters-ref.ini`.
 */
struct FH_info
{
    /// Which ODE system to run — the choice every other setting is read against.
    string ode_def;
    string heating_mode;             ///< Which energy-injection process to attach, if any.
    string source_mode;              ///< Which direct photon source to attach, if any.
    int yn_max;
    bool initial_distortion;

    /// @name Temperature-shift injection
    /// Only read when `source_mode` is `Inject_T_shift` (runfile: `FH: T injection ...`).
    ///@{
    string model;                    ///< Time dependence of the injection.
    double beta;                     ///< Its power-law index.
    double zstart;                   ///< Redshift at which it starts.
    ///@}

    /// @name Terms to include
    /// Each switches one group of terms in the right-hand side on or off.
    ///@{
    bool normalize_Dlnrho;
    bool perturbed_heating;
    bool perturbed_therm_em;
    bool correct_gauge_xc;           ///< Include emission gauge corrections (runfile: `FH: correct gauge xc`).
    bool perturbed_therm_sc;
    bool Potential_driving;
    bool Doppler_driving;
    bool calc_corrs;                 ///< Evolve the correction variables (runfile: `FH: compute delta var`).
    bool kinematic_corrs;
    bool include_pol;
    ///@}
    string xc_treatment;
    string M_treatment;

    /// @name Photon to dark-photon conversion
    /// Read from the `photon-conversion: ` block, not `FH: `, and used when
    /// `source_mode` is `Dp_p_conversion`. Whichever of the three couplings is given, the
    /// others are worked out from it at startup.
    ///@{
    double m_dp;
    double eps_dp;
    double gamma_dp;
    double Drho_rho_d;
    double zcon;                     ///< Redshift of resonant conversion (also set by `FH: z_heat`).
    double zcon_crit;                ///< Dead: the key that set it is commented out in the parser.
    bool Xe_evol;
    ///@}

    /// @name How much energy, and when
    ///@{
    double Drho_rho;
    double z_heat;
    double relative_width_heat;
    double fdm;
    double Gamma_X;
    ///@}

    /// @name Multipole cuts
    /// Highest multipole kept in each hierarchy. Anything below 4 is raised to 4.
    ///@{
    int ell_max_neutrino;
    int ell_max_theta;
    int ell_max_FH;
    ///@}

    //==============================================================================================
    // modeling of electron fluctuations in anisotropy treatments
    //==============================================================================================
    /// How the electron-density fluctuations are specified. Every model sets the same two
    /// quantities, `tau_c` and `sigma_e`, and differs only in which of the values below it
    /// reads; the runfile lists them. Read by the `aniso` systems only.
    string delta_e_model;
    /// The statistics assumed for those fluctuations.
    string stat_model;

    /// @name Fluctuation values
    /// parameter values are recombination (z = 1100). Which of these is read depends on
    /// @c delta_e_model; the rest are ignored.
    ///@{
    double zeta_r;
    double Deta_r;
    double tau_r;
    double sigma_r;
    double Deta_r_rs;                ///< As @c Deta_r, but in units of the sound horizon.
    double gamma;                    ///< Power-law index, read by the `tau_c-power` model only.
    ///@}

    int p_max_moments;
    string moment_model;

    bool include_DXe;

    //==============================================================================================
    // mode info
    //==============================================================================================
    double ksing;
    double kmin;
    double kmax;
    double zs;                       ///< Redshift the solve starts at (runfile: `FH: zstart`).
    double ze;                       ///< Redshift it ends at (runfile: `FH: zend`).
    /// Redshift below which the solver stops working and just carries the state down. No
    /// runfile key: only `FH_Database_macro` sets it, per wavenumber.
    double zc;
    int kpts;
    int zpts;
    bool PS_tight_coupling;
    string pert_mode;                ///< "adiabatic", "baryon-iso", "CDM-iso", "nu-iso", "nuv-iso"
    double r;                        ///< Tensor-to-scalar ratio (runfile: `tensor to scalar ratio r`).
    double nT;                       ///< Tensor spectral index (runfile: `tensor to scalar index nT`).

    //==============================================================================================
    // power spectrum modeling
    //==============================================================================================
    /// The curvature power spectrum object, built by init_PS(). Null until then.
    Gaussian_curvature_PS *PSM;
    /// Which spectrum to build, including the combined and non-Gaussian forms.
    /// Read from `curvature PS model M`, outside the `FH: ` block.
    string PS_model;

    /// @name LCDM model with running
    /// Read from the top-level cosmology keys, not `FH: `.
    ///@{
    double k0;                       ///< Pivot scale.
    double A0;                       ///< Scalar amplitude.
    double nS;                       ///< Spectral index.
    double nrun;                     ///< Its running.
    ///@}

    /// @name power-law with exponential cutoff at k>kc
    /// Read from the `curvature PS model ...` keys.
    ///@{
    double kp;                       ///< Pivot scale.
    double Ap;                       ///< Amplitude.
    double np;                       ///< Index.
    double kc;                       ///< Cutoff wavenumber.
    ///@}
    double fNL;                      ///< Non-Gaussianity, used by the `fNL2+` models.

    /// Build @c PSM from @c PS_model and the values above. Throws on an unknown model.
    void init_PS();

    //==============================================================================================
    // acoustic heating
    //==============================================================================================
    int damping_lmax;
    bool use_TC_approx;
    string TDB_tag;                  ///< Tag naming the database (runfile: `FH: tag of TransferDB`).
    string dissipation_mode;         ///< Which part of the dissipation to keep.
    Heater_mixing *HH;               ///< The heating-rate object, when one is built.
    
    //==============================================================================================
    // output parameters
    //==============================================================================================
    int screen_print;                ///< Terminal output level for the FH solver.
    int state_file;                  ///< Write native state histories and requested state columns.
    int spectrum_file;               ///< Write native frequency-spectrum files.
    int power_spectrum_file;         ///< Write the native angular power-spectrum table, independently of frequency spectra.
    /// Variables for the custom state file, named as in the state header or with a basis prefix.
    /// (runfile: `FH: requested outputs`).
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
    int kpts;
    int zpts;
    double k;                        ///< single wavenumber to solve for [Mpc^-1] 
    double kmin;
    double kmax;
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
