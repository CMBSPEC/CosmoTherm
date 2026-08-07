//==================================================================================================
//
// simple setup routines for thermalization code.
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2011
// last modification: June 2011
//
//==================================================================================================

/**
 * @file initial_setup.h
 * @brief Turns a parsed parameter file into a ready-to-run configuration and cosmology.
 *
 * This is the setup layer between the raw `.ini` file and a running simulation. `main()`
 * (in `CosmoTherm.cpp`) uses it in two steps at startup:
 *
 * 1. read_startup_data_parser(filename, parameters) — read the file and fill `parameters`
 *    (a ::Parameters_from_initfile); anything the file leaves out keeps its default.
 * 2. set_startup_data(parameters, cosmos) — build the @ref Cosmos from those parameters
 *    and finalise the settings that depend on it.
 *
 * The other functions here are helpers that those two call, plus reset_startup_data() and
 * convert_entries(), which parameter loops use to change one setting between runs without
 * re-reading the file or rebuilding the cosmology.
 *
 */

#ifndef INITIAL_SETUP_H
#define INITIAL_SETUP_H

#include<Cosmos.h>
#include<global_variables.h>

/// Parsed contents of a parameter file; defined in `parser.h`. Only used by reference
/// below, so the declaration does not need the full definition.
struct file_content;

//==================================================================================================
// setup cosmology object according to 'cosm_pars'
//==================================================================================================
/**
 * @brief Build and initialise the @ref Cosmos object from cosmology parameters.
 *
 * Passes the parameters into the @ref Cosmos and builds its interpolation splines, so it
 * is ready to answer "what is the universe doing at redshift z?". Optionally prints the
 * key cosmological parameters first.
 *
 * @param cosm_pars  Cosmology parameters (densities, T0, Y_p, ...) read from the file.
 * @param cosmos     The @ref Cosmos object to initialise (output).
 * @param mess       Verbosity: 0 silent, 1 print parameters, 2 also show derived cosmology.
 */
void set_cosmology(const Cosmos_parameters &cosm_pars, Cosmos &cosmos, int mess=0);

//==============================================================================================
// reset some of the variables that depend on cosmology object
//==============================================================================================
/**
 * @brief Apply parameter adjustments that can only be made once the cosmology exists.
 *
 * Some settings depend on the initialised @ref Cosmos and so cannot be fixed while the
 * file is being read. This finalises them — for example widening the frequency grid for
 * a photon-injection/decay run, normalising the frequency-hierarchy heating to a target
 * Drho/rho, and converting dark-photon-conversion inputs (mass, coupling) into the
 * internal parameters. Called from both set_startup_data() and reset_startup_data().
 *
 * @param inp   Parameters to adjust in place.
 * @param cosm  The already-initialised background cosmology.
 */
void update_settings(Parameters_from_initfile &inp, Cosmos &cosm);

//==============================================================================================
// display information about settings
//==============================================================================================
/**
 * @brief Print a human-readable summary of the chosen run and heating scenario.
 *
 * Writes to stdout (only when verbosity allows) which heating mode is active and its
 * key numbers, any reionization/21cm model in use, and warnings when inputs stray
 * outside recommended ranges. Purely informational — it changes no parameters.
 *
 * @param inp     The run parameters.
 * @param dPDE    The heating/source settings (a shortcut into @p inp).
 * @param vars_C  The cosmology parameters.
 * @param cosm    The background cosmology (used for derived quantities in messages).
 */
void show_settings(const Parameters_from_initfile &inp,
                   const initial_def_PDE_vars &dPDE,
                   const Cosmos_parameters &vars_C,
                   Cosmos &cosm);

//==================================================================================================
// main startup for any run. Here cosmology object is set and all the PDE parameters are converted.
//==================================================================================================
/**
 * @brief Full startup path: build the cosmology, finalise settings, print a summary.
 *
 * Called by `main()` right after the parameter file has been read. Sets a few
 * recombination-related flags from the heating mode, builds the @ref Cosmos via
 * set_cosmology(), finalises cosmology-dependent settings via update_settings(), and
 * prints the run summary via show_settings().
 *
 * @param inp   The parsed parameters (adjusted in place).
 * @param cos   The @ref Cosmos object to build (output).
 * @param wait  If 1, pause for a key press after printing the summary.
 */
void set_startup_data(Parameters_from_initfile &inp, Cosmos &cos, int wait=0);

// here the cosmology object is not reset
/**
 * @brief Re-apply settings against an existing cosmology, without rebuilding it.
 *
 * Same as set_startup_data() but skips set_cosmology() — used inside parameter loops
 * (e.g. run_CosmoTherm_default_loop()) where the @ref Cosmos is unchanged from run to
 * run and only the run parameters vary, so rebuilding it each time would be wasted work.
 *
 * @param inp   The parsed parameters (adjusted in place).
 * @param cosm  An already-built background cosmology, reused as-is.
 * @param wait  If 1, pause for a key press after printing the summary.
 */
void reset_startup_data(Parameters_from_initfile &inp, Cosmos &cosm, int wait=0);

//==================================================================================================
// read information from parameter file
//==================================================================================================
/**
 * @brief Read a parameter file into a ::Parameters_from_initfile.
 *
 * The first setup call `main()` makes: opens @p filename, hands its contents to
 * convert_entries() to fill @p inp, then frees the parsed file. Anything not specified
 * in the file keeps its default value.
 *
 * @param filename  Path to the `.ini` parameter file.
 * @param inp       Parameter struct to populate (output).
 */
void read_startup_data_parser(string filename, Parameters_from_initfile &inp);

/**
 * @brief Copy every value present in the parsed file into the parameter struct.
 *
 * The central runfile-to-parameters mapping: for each supported runfile key it reads the
 * value (if the key appears) and stores it in the matching field of @p inp; keys left
 * out of the file keep their existing defaults. This is the one place that knows the
 * full set of `.ini` keys, so it doubles as the reference for what every key does.
 *
 * Normally called through read_startup_data_parser(). Loop runmodes call it directly, on
 * a parsed file whose last line has been replaced by the parameter being scanned, which
 * re-reads the settings as if a new file had been given.
 *
 * @param pfc          Parsed contents of the parameter file.
 * @param inp          Parameter struct to fill in (defaults preserved where a key is absent).
 * @param show_params  If true, echo each key as it is read (used at higher verbosity).
 */
void convert_entries(const struct file_content &pfc,
                     Parameters_from_initfile &inp,
                     bool show_params=0);

#endif // INITIAL_SETUP_H

//==================================================================================================
//==================================================================================================
