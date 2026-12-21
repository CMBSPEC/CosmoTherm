//==================================================================================================
//
// Purpose: Setup routine for PDE of form
//
// du/dt = A(x,t) d^2u/dx^2 + B(x,t) du/dx + C(x,t) u + D(x,t) + E(x,t) u du/dx + F(x,t) u^2
//
// This PDE should describe the evolution of photons under electron scattering, Bremsstrahlung
// and Double Compton scattering in the expanding Universe
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June  2011
//
//==================================================================================================
// 10.06.2021: big rework of PDE setup + addition of kernel treatment [JC]
// 31.03.2019: fixed bugs in Flux boundary condition and emission term contribution to rho [JC]
// 22.08.2018: reworked Jacobian setup [JC]
// 22.08.2018: added Ly-c absorption switch [JC]
// 02.08.2018: added control of Te cooling terms and buffer region for emission / scatt integrals
// 29.05.2018: tidied up code into sub-files
// 01.03.2016: adiabatic cooling term used Xe=NH/Nb instead of Ne/NH, which made a tiny difference
// 31.05.2015: changed T_eff_Num --> T_eff_N and fixed bug with respect to this definition
// 11.07.2011: cleaned code up and checked the whole implementation again.
// 03.04.2012: added runmode that starts with mu=const
// 08.04.2013: separated heating methods; added possibility to reset reference temperature
// 13.10.2013: added temperature shift term to avoid noisy contribution caused by this
// 14.10.2013: - added function to get temperature different from number integral
//             - replaced all rho-1 --> Drho terms
// 15.10.2013: added yg-function + fixed bugs for y-function
// 16.10.2013: added DG31_G31 and density access functions
//==================================================================================================

/**
 * @file define_PDE.h
 * @brief The right-hand side (collision term) of the thermalization PDE: every physical
 *        process that changes the photon spectrum, and the object that holds a run's
 *        current state.
 *
 * `Solve_PDE.h` drives a run; this file says what is being solved. The physics is the usual
 * collision term for the photon occupation number n(x), on the grid x = h*nu / (k*Tg):
 * Compton scattering off electrons, emission and absorption (Bremsstrahlung and double
 * Compton), and whichever energy-release or photon-injection process the run selected.
 *
 * The code steps the distortion Dn(x) = n(x) - n_pl(x, Tg) rather than n itself, because at
 * small x the reference blackbody swamps the distortion. Substituting n = n_pl + Dn gives the
 * form the coefficient arrays below hold, rebuilt at every redshift step:
 *
 *     dDn/dz = A d^2Dn/dx^2 + B dDn/dx + C Dn + D  ( + E Dn dDn/dx + F Dn^2 )
 *
 * `D` is the source term. `E` and `F` are the parts of the stimulated term n(1+n) that come
 * out quadratic in Dn, so `PDE` is this equation linearized in Dn and `PDE-non-linear` is the
 * full collision term. Alongside the spectrum the same system carries the electron
 * temperature, and optionally XHI, XHeI and XHeII.
 *
 * `define_PDE.cpp` is split into sub-files under `define_PDE_Plugins/`, `#include`d into it
 * rather than compiled separately. Three of them also have a header, included just below.
 */

#ifndef DEFINE_PDE_H
#define DEFINE_PDE_H

#include <memory>
#include <utility>
#include <sstream>
#include <iomanip>
#include "PDE_solver.h"
#include "Solution_handling.h"
#include "Spectral_functions.h"
#include "CSpack.h"
#include "routines.h"

using namespace CSpack_scattering_matrix;

#include "define_PDE_photon_injection_decay.h"
#include "define_PDE_cosmic_strings.h"
#include "define_PDE_photon_conversion.h"

//==================================================================================================
// these structure are used to pass on all the starting parameters to the PDE-problem setup. It is
// then converted to parameters in the 'inputs_def_PDE' structure that contains copies of the
// startup parameters but also additional derived parameters.
//==================================================================================================
/**
 * @brief The physics settings for one run: which energy-release process is active, which
 *        emission and absorption terms are included, and the parameters that go with them.
 *
 * The runfile parser fills these. The same type appears twice under different names: as
 * `def_PDE_vars` in ::inputs_Solve_PDE (`Solve_PDE.h`), and as `initial` in ::inputs_def_PDE
 * below, the copy `define_PDE.cpp` reads. Only the selected `heating_mode`'s parameters are
 * read; the rest keep the defaults below, and `runfiles/parameters-ref.ini` lists what each
 * key accepts.
 */
struct initial_def_PDE_vars
{
    //==================================================================================
    // common settings for physics
    //==================================================================================
    int heating_mode;            ///< Which physical energy-release process is active; Solve_Thermalization_Problem() lists the modes.
    bool include_Hubble;         ///< Include adiabatic cooling of the electrons by the expansion. (runfile: `include Hubble cooling`)
    /// Legacy emission/absorption preset. Startup resolves the two rates below.
    int emission_mode;
    /// Evolve the distortion with no CMB blackbody underneath it: zeroes the
    /// blackbody-dependent scattering functions in ::Frequency_functions_on_grid. For tests.
    /// (runfile: `switch off CMB background`)
    bool exclude_CMB;
    bool include_Lyc_absorption; ///< Include Lyman-continuum absorption, which removes photons above the ionization thresholds.
    /// Solve for the ground-state fractions XHI, XHeI and XHeII along with the spectrum, rather
    /// than reading them from the ::Cosmos (`Cosmos.h`) recombination history. Adds three ODEs
    /// to the system (`vars_PDE_def::nODE` becomes 4).
    bool evolve_Xe;
    int include_collisions;      ///< Include collisional processes out of the ground state.
    /// Whether the double-Compton emissivity uses the blackbody value of the integral
    /// int x^4 n(1+n) dx, or an extra algebraic equation following the true one.
    /// @note 0, not 1, switches the explicit solve on. (runfile: `solve DC emission integral`)
    bool solve_Idc_integral;
    bool smooth_PDE_grid;        ///< Smooth the logarithmic wings while preserving the linear grid from x=0.1 to 15.
    string branching_ratios;     ///< How injected energy is split between heating, ionization and excitation.

    // Startup resolves the legacy preset and the two optional overrides.
    string DC_treatment, BR_treatment;
    bool DC_override=false, BR_override=false;
    void set_emission_mode(int mode);
    void set_DC_treatment(const string &value);
    void set_BR_treatment(const string &value);

    bool DC_enabled() const { return DC_treatment!="off"; }
    bool BR_enabled() const { return BR_treatment!="off"; }
    bool DC_G0_rel() const { return DC_treatment=="G0_rel" || DC_treatment=="G0_rel+H_rel"; }
    bool DC_H_rel() const { return DC_treatment=="H_rel" || DC_treatment=="G0_rel+H_rel"; }
    bool uses_DCpack() const { return DC_treatment.compare(0, 7, "DCpack:")==0; }

    bool DCpack_equivalent() const
    { return DC_treatment=="DCpack:DC-equivalent"; }

    bool DCpack_emissivity_only() const
    { return DC_treatment=="DCpack:emissivity_only"; }

    bool DCpack_emissivity_Y() const
    { return DC_treatment=="DCpack:emissivity_Y"; }

    bool DCpack_exchange() const
    { return DC_treatment=="DCpack:full_Y" || DC_treatment=="DCpack:full"; }

    bool DCpack_pairs() const
    { return DC_treatment=="DCpack:gould" || DCpack_exchange(); }

    bool DCpack_uses_TC() const
    { return DCpack_emissivity_only() || DCpack_emissivity_Y(); }

    string emission_mode_error() const;  ///< Empty for an available combination of emission settings.
    double zlate;                ///< A copy of ::inputs_Solve_PDE::zlate.
    //==================================================================================

    // DN_N and Drho_rho which can be used to fix normalizations in various cases
    double DN_N;                 ///< Photon number injected in heating mode 7, as a fraction of the CMB photon number. (runfile: `fractional DN/N around xinj`)
    /// Total fractional energy release Drho/rho for the run. A shared slot: mechanisms with
    /// their own parameter block write it here at setup, so it is not always a runfile value.
    double Drho_rho;

    // annihilation cases
    double f_ann;                ///< Annihilation efficiency, in the CS2012 parametrization (heating mode 1).

    /// @name Decaying particles (heating mode 2)
    ///@{
    double f_X;                  ///< Decay efficiency, in the CS2012 parametrization.
    double z_X;                  ///< Sets the particle lifetime through Gamma_X = 1/t(z_X).
    bool include_hubble_change;  ///< explicitly treat effect on Hubble from injection process
    ///@}

    /// @name Delta-function energy release (heating mode 3)
    ///@{
    double f_h;                  ///< Total energy-release efficiency of the single injection.
    double z_h;                  ///< Redshift the energy is released at.
    string variable_h;           ///< Whether the release is a delta in time or in redshift. (runfile: `delta: variable`)
    ///@}

    /// @name Acoustic heating (heating mode 4)
    ///@{
    double A0;                   ///< Amplitude of the scalar power spectrum. (runfile: `amplitude of scalar perturbation A0`)
    double k0;                   ///< Pivot scale of the power spectrum. (runfile: `pivot scale k0`)
    double nS;                   ///< Scalar spectral index. (runfile: `spectral index nS`)
    double nrun;                 ///< Running of the spectral index. (runfile: `running of spectral index nrun`)
    string treatment;            ///< Which acoustic-heating approximation to use.
    ///@}

    // file for external heating rate
    string heating_file_name;    ///< Path to the tabulated dQ/dz history, heating mode 5. (runfile: `file with heating rate`)

    // photon injection problems
    /// Injection frequency, x = h*nu_inj / (k*Tz). Heating mode 7 takes it from the runfile;
    /// mode 8 and the decay injection overwrite it at setup from their own parameter blocks
    /// below. (runfile: `injection frequency xinj`)
    double xinj;

    // constant initialization for mu
    double mu_in;                ///< Chemical potential the run starts from, heating mode 6. (runfile: `initial mu-parameter`)

    // to pass on interpolation function for heating rate from file
    /// Spline-memory index of the loaded dQ/dz table of heating mode 5 (see calc_spline_JC()
    /// in `routines.h`). The default of -109 means "nothing loaded"; the solver sets it when
    /// it reads the file.
    int mem_index_heating;

    // atomic transitions
    bool include_Atomic_Source_term; ///< Include emission and absorption in atomic transitions. Much slower. (runfile: `atomic trans: include Atomic emission terms`)
    int nptsx;                   ///< Number of frequency points used for the atomic spectrum. (runfile: `atomic trans: Atomic frequency points`)
    int nShells;                 ///< Number of hydrogen shells resolved. (runfile: `atomic trans: number of Shells`)
    bool bb_trans;               ///< Include bound-bound transitions. (runfile: `atomic trans: include bound-bound transitions`)
    bool fb_trans;               ///< Include free-bound transitions. (runfile: `atomic trans: include free-bound transitions`)
    bool include_HeII;           ///< Include HeII as well as HI. (runfile: `atomic trans: include helium II`)

    // photon injection by decaying particle
    /// Add photons injected by a decaying particle. A switch of its own, not a heating mode:
    /// parsed and dispatched separately, so it can be on alongside any mode.
    /// (runfile: `include photon injection from decaying particle`)
    bool include_photon_injection_decay;
    Photon_Injection_pars PIpars; ///< Lifetime, abundance and injection profile of the decaying particle. (runfile: the `photon injection: ` block)
    /// How densely the high-frequency tail of the grid is sampled: the number of extra
    /// points added per unit ln(x) above the injection region, so that a narrow injection
    /// feature at large x is resolved. (runfile: `photon injection: HFdens`)
    int HFdens;
    int pi_energy_norm; ///< 0: Drho_rho_tot estimate simple;
                        ///< 1: Drho_rho_tot estimate jens
                        ///< 2: uses 'solve energetics' to get Drho_rho_tot estimate
                        ///<    (stimulated terms can be included there)
                        ///< (runfile: `photon injection: energy norm`)

    // soft emission parameters (heating mode = 8)
    Soft_Photon_Injection_pars SEpars; ///< Soft-photon emission parameters. (runfile: the `soft emission: ` block)
    
    // Cosmic string parameters (heating mode = 9)
    Cosmic_String_pars CSpars;   ///< Cosmic-string parameters. (runfile: the `cosmic-string: ` block)

    // photon conversion
    // Highest and lowest redshift at which photon-to-dark-photon conversion happens. Set by
    // the conversion setup rather than the runfile: for a single conversion redshift both
    // hold that redshift, and for the resonance-crossing case they bracket the range.
    double zcon_max;             ///< Highest redshift at which photon-to-dark-photon conversion happens.
    double zcon_min;             ///< Lowest redshift at which it happens; equal to `zcon_max` for a single conversion redshift.
    Photon_Conversion_pars PCpars;  ///< Photon-conversion parameters for a single conversion redshift. (runfile: the `photon-conversion: ` block)
    Photon_Conversion_pars_multiple PCpars_m; ///< Photon-conversion parameters for the case with several resonance crossings.

    //==================================================================================
    // default values set through constructor. This will do adiabatic heating case
    //==================================================================================
    /// Constructor: fills every field with defaults for a plain adiabatic-cooling run.
    initial_def_PDE_vars()
    {
        heating_mode=0;
        include_Hubble=1;
        emission_mode=0;
        exclude_CMB=0;
        include_Lyc_absorption=0;
        evolve_Xe=0;
        include_collisions=0;
        solve_Idc_integral=1;
        smooth_PDE_grid=1;
        include_hubble_change=0;
        branching_ratios="CK4";
        DC_treatment="G0_rel+H_rel";
        BR_treatment="BR_rel";
        zlate=-1.0;
        //
        DN_N=Drho_rho=0.0;
        //
        f_ann=0.0;
        f_X=z_X=0.0;
        f_h=z_h=0; variable_h="redshift";
        //
        A0=2.207e-9, k0=0.05; nS=0.96; nrun=0.0; treatment="CKS";
        heating_file_name="./dQdz.dat";
        xinj=0.0;
        mu_in=0.0;
        mem_index_heating=-109;
        //
        include_Atomic_Source_term=0;
        nptsx=0; nShells=0;
        bb_trans=0; fb_trans=0;
        include_HeII=0;
        //
        include_photon_injection_decay=0;
        HFdens=100;
        pi_energy_norm = 0;
        // maximal conversion redshift
        zcon_max=0.0;
        zcon_min=0.0;
    }

    //==================================================================================
    /// Append a human-readable summary of these settings to @p str.
    void create_sstring(std::ostringstream &str) const
    {
        //==============================================================================
        str << setfill('=') << setw(80) << "=" << endl;
        str << " initial_def_PDE_vars :: show()" << endl;
        str << setfill('=') << setw(80) << "=" << endl;
        //==============================================================================
        str << " heating_mode= " << heating_mode << endl;
        str << " include Hubble term= " << include_Hubble << endl;
        str << " emission/absorption mode= " << emission_mode << endl;
        str << " include Lyc absorption = " << include_Lyc_absorption << endl;
        str << " evolve Xe = " << evolve_Xe << endl;
        str << " include collisions = " << include_collisions << endl;
        str << " solve Idc integral = " << solve_Idc_integral << endl;
        str << " solver smooth frequency grid = " << smooth_PDE_grid << endl;
        str << " branching_ratios = " << branching_ratios << endl;
        str << " DC treatment = " << DC_treatment << endl;
        str << " BR treatment = " << BR_treatment << endl;
        str << " zlate = " << zlate << endl;
        //==============================================================================
        str << " f_h= " << f_h << " z_h= " << z_h << endl;
        str << " f_ann= " << f_ann << endl;
        str << " f_X= " << f_X << " z_X= " << z_X << endl;

        str << " A0= " << A0 << " k0= " << k0
            << " nS= " << nS << " nrun= " << nrun << endl;
        str << " treatment = " << treatment << endl;
        str << " heating_file_name = " << heating_file_name << endl;
        
        str << " xinj= " << xinj << " DN_N_inj= " << DN_N << endl;
        str << " mu_in= " << mu_in << endl;
        str << " mem_index_heating= " << mem_index_heating << endl;
        //==============================================================================
        str << " include Atomic Source term= " << include_Atomic_Source_term << endl;
        str << " nptsx= " << nptsx << " nShells= " << nShells << endl;
        str << " add bound-bound =" << bb_trans
            << " add free-bound =" << fb_trans << endl;
        str << " include He II =" << include_HeII << endl;
        //==============================================================================
        str << " include photon injection from decay = " << include_photon_injection_decay << endl;
        str << " photon injection HFdens = " << HFdens << endl;
        str << " pi_energy_norm = " << pi_energy_norm << endl;
        //==============================================================================
        str << " maximal photon conversion redshift = " << zcon_max << endl;
        str << " minimal photon conversion redshift = " << zcon_min << endl;
        //==============================================================================
        PIpars.create_sstring_input(str);
        SEpars.create_sstring_input(str);
        CSpars.create_sstring_input(str);
        PCpars.create_sstring_input(str);
        //==============================================================================
        str << endl;
    }

    //==================================================================================
    /// Print these settings to the terminal.
    void show() const
    { std::ostringstream str; create_sstring(str); cout << str.str() << endl; }
};

//==================================================================================================
// structure with information relevant only to the def_PDE-part
//==================================================================================================
/**
 * @brief Quantities worked out once at startup from ::initial_def_PDE_vars, so that the
 *        step function does not have to recompute them.
 *
 * `compute_derived_vars_and_update_settings()` in
 * `define_PDE_Plugins/define_PDE_initialization.cpp` fills these in, converting the
 * runfile's parameters into what the physics terms actually need — a lifetime into a decay
 * rate, a heating redshift into a cosmic time and a width, a requested energy release into
 * an injection normalization. Which fields are used depends on the heating mode; the rest
 * keep the constructor defaults.
 */
struct derived_def_PDE_vars
{
    /** @name Delta-function energy release (heating mode 3)
     *  Worked out from `f_h`, `z_h` and `variable_h`.
     */
    ///@{
    double sig_h;         ///< Width of the release, in whichever variable `variable_h` names.
    double t_h;           ///< Cosmic time at the heating redshift z_h.
    double dz_h;          ///< Width of the release in redshift. The solver samples z_h finely over this width, and splits the energy-release integral around it.
    double sig_scale;     ///< enhance precision of sampling around z_h
    ///@}

    /// @name Decaying particles (heating mode 2)
    ///@{
    double t_X;           ///< Particle lifetime: the cosmic time at redshift z_X.
    double Gamma_X;       ///< Decay rate, == 1/t_X.
    ///@}

    /// @name Photon injection (heating mode 7)
    ///@{
    double Drho_rho_inj;  ///< Total fractional energy release the run was set up for. Kept for the distortion-visibility output.
    double sig_inj;       ///< Width of the Gaussian used to lay the injected photons onto the grid at `xinj`.
    ///@}

    /// @name Photon injection from a decaying particle
    ///@{
    double t_cosmic_in;   ///< cosmic time at starting redshift
    double t_cosmic_end;  ///< cosmic time at ending redshift
    double finj;          ///< finj from photon number injection
    double f_dm;          ///< f_dm == dark matter fraction
    double Dlnrho_finj1;  ///< Drho/rho|tot computed with solve energetics and finj=1
    ///@}

    // for large distortion cases
    /// Spline-memory index for the tabulated H(z), used when the energy release is large
    /// enough to change the expansion rate. -19 means "not set", and then ::Cosmos (`Cosmos.h`) supplies
    /// the background value instead. @see vars_PDE_def::calc_Hz()
    int mem_DH_H;
    /// Spline-memory index for the matching tabulated t(z). @see vars_PDE_def::calc_tz()
    int mem_tz;
    double zu;            ///< Upper end of the redshift range those two splines cover; outside it ::Cosmos is used.
    double zl;            ///< Lower end of that range.

    RecPars RF_Settings;  ///< Settings handed to Recfast++ (`Recfast++.h`) when the run evolves the ionization fractions itself.

    //================================================================================
    // default values set through constructors. This will do adiabatic heating case
    //================================================================================
    /// Constructor: zeroes everything, i.e. nothing derived has been computed yet.
    derived_def_PDE_vars()
    {
        sig_h=t_h=dz_h=0.0;
        sig_scale=1.0;
        t_X=Gamma_X=0.0;
        Drho_rho_inj=sig_inj=0.0;
        t_cosmic_in=t_cosmic_end=0.0;
        finj=f_dm=0.0;
        Dlnrho_finj1=1.0;
        mem_DH_H=mem_tz=-19;
        zu=zl=-1.0;
    }

    //================================================================================
    /// Append a human-readable summary of the derived parameters to @p str.
    void create_sstring(std::ostringstream &str) const
    {
        str << setfill('=') << setw(80) << "=" << endl;
        str << " derived_def_PDE_vars :: show() derived parameters " << endl;
        str << setfill('=') << setw(80) << "=" << endl;
        str << " sig_h= " << sig_h << " t_h=" << t_h << " dz_h= " << dz_h << endl;
        str << " t_X= " << t_X << " Gamma_X= " << Gamma_X << endl;
        str << " Drho_rho_inj= " << Drho_rho_inj << " sig_inj= " << sig_inj << endl;
        str << " initial cosmic time = " << t_cosmic_in << endl;
        str << " ending cosmic time = " << t_cosmic_end << endl;
        str << " finj = " << finj << " f_dm = " << f_dm << endl;
        str << " Dlnrho_finj1 = " << Dlnrho_finj1 << endl;
        //============================================================================
        RF_Settings.create_sstring(str);
        str << endl;
    }

    //================================================================================
    /// Print the derived parameters to the terminal.
    void show() const
    { std::ostringstream str; create_sstring(str); cout << str.str() << endl; }
};

//==================================================================================================
//
// structure with information relevant only to the def_PDE-part
//
//==================================================================================================
/**
 * @brief Everything the PDE right-hand side needs to know about a run: the settings that
 *        came from the runfile, plus what was derived from them.
 *
 * This is the object ::vars_PDE_def keeps as its `inputs` member, and it is what the
 * physics terms throughout `define_PDE.cpp` read. It is filled once, by
 * vars_PDE_def::init(), and then treated as read-only for the rest of the run.
 */
struct inputs_def_PDE
{
    initial_def_PDE_vars initial; ///< The settings as the runfile gave them.
    derived_def_PDE_vars derived; ///< What was worked out from those settings at startup.

    //================================================================================
    /// Append a human-readable summary of both halves to @p str.
    void create_sstring(std::ostringstream &str) const
    {
        str << setfill('=') << setw(80) << "=" << endl;
        str << " inputs_def_PDE :: show()" << endl;
        str << setfill('=') << setw(80) << "=" << endl << endl;
        initial.create_sstring(str);
        derived.create_sstring(str);
        str << setfill('=') << setw(80) << "=" << endl << endl;
    }

    //================================================================================
    /// Print both halves to the terminal.
    void show() const
    { std::ostringstream str; create_sstring(str); cout << str.str() << endl; }
};

//==================================================================================================
/**
 * @brief The blackbody functions of x, tabulated once on the frequency grid.
 *
 * Every one of these depends only on x, so they stay the same for the whole run and are
 * worked out once when the grid is set up rather than at each of the many thousands of
 * redshift steps. The Compton-scattering coefficients are written in terms of the last four
 * (`G`, `Y`, `A`, `nY`), which are the standard combinations that appear in the Kompaneets
 * equation.
 *
 * If ::initial_def_PDE_vars::exclude_CMB is set, the constructor blanks the terms that come
 * from the blackbody the distortion sits on: `chi_x` and `dlnxi_dx` become 0 and `xi_x`
 * becomes 1, which removes the stimulated-scattering contributions.
 */
struct Frequency_functions_on_grid
{
    vector<double> x3;             // Reuse x^3 in the weights and emission terms.
    vector<double> exp_mx;         // == exp(-x)
    vector<double> one_m_exp_mx;   // == 1 - exp(-x)
    vector<double> n_plx;          // == n_pl(x) = 1/[exp(x)-1]
    vector<double> chi_x;          // == -n_pl(n_pl+1) = - exp(x)/[exp(x)-1]^2 = -G/x
    vector<double> xi_x;           // ==  2n_pl+1 = [exp(x)+1]/[exp(x)-1] = coth(x/2)
    vector<double> dlnxi_dx;       // == -2 n_pl(n_pl+1)/(2n_pl+1) = - 2 exp(-x)/[1-exp(-2x)]
    // standard distortion functions
    vector<double> nY;             // == x coth(x/2) - 4 == x xi_x - 4
    vector<double> G;              // == x exp(x)/[exp(x)-1]^2 == - x * chi_x
    vector<double> Y;              // == G * nY
    vector<double> A;              // == xi_x

    /// Default constructor: leaves every array empty, to be filled by copying a
    /// tabulated one in.
    Frequency_functions_on_grid(){}

    /// Tabulate all of the functions above on the grid @p xa.
    /// @param xa           the frequency grid x = h*nu / (k*Tg).
    /// @param exclude_CMB  drop the terms that come from the underlying blackbody.
    Frequency_functions_on_grid(const vector<double> &xa, bool exclude_CMB=0)
    {
        int np=xa.size();
        x3      .resize(np);
        exp_mx  .resize(np);
        one_m_exp_mx.resize(np);
        n_plx   .resize(np);
        chi_x   .resize(np);
        xi_x    .resize(np);
        dlnxi_dx.resize(np);
        //
        nY.resize(np);
        G.resize(np);
        Y.resize(np);
        A.resize(np);

        //==========================================================================================
        // these are x-dependent functions that will remain the same for the whole computation
        //==========================================================================================
        for(int i=0; i<np; i++)
        {
            x3      [i]=pow(xa[i], 3);
            exp_mx  [i]=exp(-xa[i]);
            one_m_exp_mx[i]=one_minus_exp_mx(xa[i]);
            n_plx   [i]= exp_mx[i]/one_m_exp_mx[i];
            chi_x   [i]=-n_plx [i]/one_m_exp_mx[i];
            xi_x    [i]=(1.0+exp_mx[i])/one_m_exp_mx[i];
            dlnxi_dx[i]=-2.0*exp_mx[i] /one_minus_exp_mx(2.0*xa[i]);
            //
            nY      [i]= xa[i] * xi_x[i] - 4.0;
            G       [i]=-xa[i] * chi_x[i];
            Y       [i]= G[i] * nY[i];
            A       [i]= xi_x[i];

            if(exclude_CMB) {
                chi_x[i]=dlnxi_dx[i]=0.0;
                xi_x[i]=1.0;
            }
        }
    }
};

//==================================================================================================
//
// run-flags
//
//==================================================================================================
/**
 * @brief Which terms of the PDE and of the electron-temperature equation are switched on.
 *
 * The solver selection and the resolved DC and BR treatments determine which
 * terms are active. Individual terms can also be switched off while testing.
 */
struct define_PDE_runflags
{
    /// Include photon emission and absorption at all. Turned off automatically when
    /// both the selected DC and BR treatments are off.
    bool emission;
    bool escattering;          ///< Include Compton scattering off electrons.
    bool add_nonlinear_terms;  ///< for non-linear terms in Dnx [SKA]. Set by the `PDE-non-linear` solver.

    //----------------------------------------------------------------------------------------------
    // use derivative extrapolation for upper boundary condition at low z [JC, Nov 2017]
    //----------------------------------------------------------------------------------------------
    bool derivative_extrapolation;  ///< use derivative extrapolation for upper boundary condition at low z [JC, Nov 2017]

    //----------------------------------------------------------------------------------------------
    // these are settings for temperature evolution equation
    //----------------------------------------------------------------------------------------------
    bool rescale_Tg;              ///< Tz/Tg rescaling at initial time [default = 1]
    bool include_H_DCBR;          ///< heating/cooling from emission processes [default = 1]
    bool coll_cooling;            ///< collisional cooling [not used right now]
    bool Lyc_cooling;             ///< cooling from Ly-c interaction [default = 1]
    bool include_source_heating;  ///< heating from photon source outside domain [default = 1]

    /// Carry the coupling between the distortion and the ground-state populations in the
    /// Jacobian, so the solver sees how a change in the spectrum feeds back on XHI, XHeI and
    /// XHeII. Only matters when ::initial_def_PDE_vars::evolve_Xe is on.
    bool include_Xi_Dn_coupling;

    /// do not include boundary terms when doing PDE setup: how many grid points are skipped at
    /// each end, in every sum and integral over the frequency grid. 0 for the exact-kernel
    /// solvers.
    int buf;

    //----------------------------------------------------------------------------------------------
    // Atomic transition module parameters
    //----------------------------------------------------------------------------------------------
    int Atomic_approx;            ///< Which atomic-transition treatment is used; only approximation 1 is wired up.
    double z_crit_atomic;         ///< Atomic transitions are only added below this redshift.
    bool use_Xi_solutions;        ///< Take the ground-state populations from a precomputed solution instead of solving for them. Not currently used.

    //----------------------------------------------------------------------------------------------
    // relativistic correction to electron temperature equation
    //----------------------------------------------------------------------------------------------
    bool include_rel_corrs;       ///< relativistic correction to electron temperature equation. Switched on by the exact-kernel solvers.


    /// Constructor: the defaults used for an ordinary run.
    define_PDE_runflags()
    {
        emission=1;
        escattering=1;
        add_nonlinear_terms=0;

        derivative_extrapolation=1; // derivative extrapolation

        rescale_Tg=1;
        include_H_DCBR=1;
        coll_cooling=0;
        Lyc_cooling=1;
        include_source_heating=1;

        // settings for Jacobian matrix and population coupling
        include_Xi_Dn_coupling=1;

        // for compton scattering integrals
        buf=1;

        // Atomic transition module parameters
        Atomic_approx=1;
        z_crit_atomic=1.0e+6;
        use_Xi_solutions=0;

        // relativistic correction to electron temperature equation
        include_rel_corrs=0;
    }
    
    /// Drop both routes by which soft photons heat the electrons: emission/absorption inside
    /// the grid, and injection from a source outside it.
    void switch_off_soft_photon_heating(){ include_H_DCBR=include_source_heating=0; }
    /// Drop only the free-free (and double-Compton) emission heating of the electrons.
    void switch_off_ff_heating(){ include_H_DCBR=0; }
};

//==================================================================================================
/**
 * @brief The working object of a thermalization run: everything the PDE right-hand side
 *        needs at the current redshift, and the functions that read physics back out of it.
 *
 * One of these is created per solve and lives for the whole run. The solution itself — `x`,
 * `Dnx`, `z`, `Drho` and the ground-state fractions — comes from ::Solution_Data
 * (`Solution_handling.h`); everything else is either a run setting or a value worked out from
 * the solution. PDE_CODE_def() refreshes those worked-out values at the start of each step,
 * and only when the redshift or a solved variable has changed, so every field below is as of
 * the last update rather than as of now.
 *
 * @par Reading the names
 * - `x` is the dimensionless frequency h*nu / (k*Tg), and an array indexed over it runs over
 *   the frequency grid.
 * - A leading `D` means a departure from the reference blackbody: `Dnx` is the distortion,
 *   `DG31` the distortion's share of the energy integral, `Drho` the electron-temperature
 *   offset.
 * - `N...` are number densities in cm^-3, `X...` the matching fractions relative to hydrogen.
 * - `Th_...` are temperatures in units of the electron rest mass, k*T / (m_e c^2).
 *
 * @par The three temperatures
 * `Tz` is the CMB temperature the background cosmology gives, T0*(1+z). `Te` is the electron
 * temperature. `Tg` is the internal reference temperature T_ref. It sets the grid and the
 * blackbody subtracted in `Dnx`. It scales as (1+z) between reference-temperature shifts.
 * Between shifts the photon number can change while `Tg_Tz` stays fixed. Get_Tg_eff_N()
 * gives the temperature T_N of a blackbody with that photon number. DCpack uses T_N for
 * the emissivity. Balance is set by Te in DC-equivalent and by the Compton equilibrium
 * temperature T_C in emissivity_only and emissivity_Y. In gould the photon pairs determine
 * the imbalance and supply all the energy. In full_Y and full, DCpack also computes the
 * energy exchanged with the electrons. The grid reference temperature is Tg.
 */
struct vars_PDE_def : Solution_Data
{
    bool inputs_set;              ///< Whether init() has run. Guards against using a half-built object.
    inputs_def_PDE inputs;        ///< The run's physics settings and everything derived from them.
    define_PDE_runflags runflags; ///< Which terms of the equations are switched on.

    //==============================================================================================
    // background cosmology object
    //==============================================================================================
    /// The background cosmology the run evolves against (`Cosmos.h`). Not owned: it is set up
    /// outside and only pointed at here.
    Cosmos *cosm;

    //==============================================================================================
    // information about state of the solution
    //==============================================================================================
    int nODE;                         ///< number of ODEs. Usually this is 1 or 4: the electron temperature, plus XHI, XHeI and XHeII when those are solved for.
    int nOAE;                         ///< Algebraic constraints. DCpack has one to three photon moments. Built-in DC has zero or one.
    int neq;                          ///< Total size of the system, nx + nODE + nOAE.
    double Hz;                        ///< Hubble rate at the current redshift, in 1/s.
    double Ne;
    double NH;
    double NHe;
    double t_cos;                     ///< Cosmic time at the current redshift.
    double dt_dz;                     ///< dt/dz, the factor that converts a rate per unit time into one per unit redshift.
    double Np;
    double NHI;
    double Nb;                        ///< Total number density of baryons (electrons, hydrogen and helium).
    double NHeI;
    double NHeII;
    double NHeIII;
    // XHI, XHeI & XHeII already available in Solution_Data
    double Xe;
    double Xp;                        ///< Proton fraction, 1 - XHI.
    double XHeIII;
    double dtau_C_dt;                 ///< Compton scattering rate, c * sigma_T * Ne: optical depth per unit time.
    double dtau_C_dz;                 ///< The same per unit redshift.
    double dyg_dlnz;                  ///< == Thg * Ne sigT c / H
    double alpha_h;                   ///< Heat capacity of the matter without relativistic corrections, 1.5*(Ne + NH + NHe).
    double CV;                        ///< Heat capacity actually used, alpha_h with the relativistic correction folded in.
    double lambda_h;                  ///< Relativistic correction to the heat capacity. Zero unless define_PDE_runflags::include_rel_corrs is set.
    double dlambda_h_dThe;            ///< Derivative of `lambda_h` with respect to the electron temperature.
    double convert_drhog_dz;          ///< Converts a change in photon energy density into the matching change in matter temperature.
    double t_dec;                     ///< total elapsed time for decay (can include stimulated terms). Equals `t_cos` unless stimulated decay is on.

    // temperature variables
    double Tz;                        ///< Tz == TCMB(z) = T0*(1+z)
    double Tg;                        ///< Tg == reference blackbody with Tref0 * (1+z)
    double Te;                        ///< Te == electron temperature
    double Tg_in;                     ///< Initial reference temperature, divided by (1+zs) so it does not scale with redshift.
    double Tg_N_in;                   ///< The same for the temperature that matches the initial photon number.
    double Tg_rho_in;                 ///< The same for the temperature that matches the initial photon energy.
    double DTg_Tz_N_in;               ///< Initial offset of the number-matched temperature from the CMB, DT/T.
    double DTg_Tz_rho_in;             ///< Initial offset of the energy-matched temperature from the CMB, DT/T.
    double Th_z;
    double Th_g;
    double Th_e;
    double Tg_Tz;                     ///< Current ratio Tg/Tz of the reference blackbody to the CMB.
    /// Cumulative shift of the reference temperature since the start of the run, Tg/Tg_in - 1.
    /// Every re-referencing adds to it, so the distortion can be expressed relative to the
    /// initial blackbody again.
    double DT_Tg_shift_tot;

    // rho = Te/Tg and phi = 1/rho; Dphi = phi-1
    // Drho = rho - 1 available in Solution_Data
    double rho;                       ///< Te/Tg, the electron temperature in units of the reference blackbody.
    double phi;                       ///< == 1/rho
    double Dphi;                      ///< == phi-1
    /// The Compton part of the electron-temperature equation, kept from the last evaluation so
    /// its derivative with respect to the ionization fractions can be formed without redoing it.
    double fe;
    double ye;                        ///< == int The * Ne sigT c dt
    double Dye;                       ///< == int (The-Thg) * Ne sigT c dt
    double ye_temp;                   ///< Value of the `ye` integrand at the previous step, for the trapezoidal update.
    double Dye_temp;                  ///< The same for `Dye`.
    double yg;                        ///< == int Thg * Ne sigT c dt
    double yg_temp;                   ///< The same for `yg`.

    double G31;                       ///< Energy integral int x^3 n dx over the full spectrum.
    double DG31;                      ///< The distortion's share of it, int x^3 Dn dx.
    double G21;                       ///< Number integral int x^2 n dx over the full spectrum.
    double DG21;                      ///< The distortion's share of it, int x^2 Dn dx.
    double I4;                        // no readers found
    double DI4;                       // no readers found
    double Idc;                       ///< DC integral in grid units. DCpack uses I4_Int_pl*(Tg_N/Tg)^5.
    double DIdc;                      ///< Idc - I4_Int_pl, evaluated accurately for small shifts.
    // The DCpack constraints end with Theta_N. The emissivity treatments also use Theta_C.
    // In emissivity_Y a third constraint supplies the energy for the compensating Y source.
    double Theta_C=0.0, Theta_N=0.0;  ///< Trial values of T_C/Tg-1 and T_N/Tg-1.
    double Theta_C_spectrum=0.0;      ///< Linear photon moment shared with the Compton heating integral.
    double DC_soft_energy=0.0;        ///< Net soft energy integral per unit optical depth, divided by kappa_DC.
    vector<double> DC_Y;              ///< Y in occupation units with zero photon number and unit energy.
    shared_ptr<class DCpack_pairs> DC_pairs;  ///< Pair response on this grid for gould, full_Y and full.
    void init_DCpack_Y();
    void init_DCpack_temperatures(vector<double> &y);
    double H_DCBR;                    // no readers found
    double dH_DCBR_drho;              // no readers found
    double rho_eq;                    // no readers found
    
    //==============================================================================================
    // heating rates for outputs and fe setup
    //==============================================================================================
    // The fields below are the contributions to drho/dz, the change in the electron temperature
    // per unit redshift. They are summed into the temperature equation, and also written out
    // separately so a run's energy budget can be inspected term by term.
    double drhodz_external;           ///< From the selected energy-release mechanism.
    double drhodz_Hubble;             ///< From adiabatic cooling by the expansion.
    double drhodz_CS;                 ///< From Compton scattering off the photon field.
    double drhodz_em;                 ///< From photon emission and absorption (Bremsstrahlung and double Compton).
    double drhodz_Lyc;                ///< From Lyman-continuum interactions.
    double drhodz_reion;              ///< From reionization heating, when the recombination history includes it.
    double drhodz_low;                ///< from photon sources: the part injected below the grid.
    double drhodz_high_heat;          ///< from photon sources: the part injected above 10.2 eV, treated through branching ratios.

    //==============================================================================================
    // n_pl(x), exp(-x) etc
    //==============================================================================================
    Frequency_functions_on_grid Fx;   ///< The blackbody functions of x, tabulated once on the grid.

    //==============================================================================================
    // PDE discretization
    //==============================================================================================
    /// Discretization of the PDE (`PDE_solver.h`), filled by initialize_x_vars(): the
    /// finite-difference coefficients, the stepper's workspace, and the integration weights
    /// the arrays below are built from.
    PDE_Stepper_Data PDE_D;

    //==============================================================================================
    // add Ci, Di for matter-photon emission processes to handle derivatives and integrals better
    //==============================================================================================
    // Asc ... Fsc are the Compton-scattering coefficients A...F of the PDE, on the frequency
    // grid and per unit redshift. Esc and Fsc are the non-linear ones: always filled in, but
    // only used when define_PDE_runflags::add_nonlinear_terms is set.
    vector<double> Asc;               ///< Compton-scattering coefficient A, multiplying d^2Dn/dx^2.
    vector<double> Bsc;               ///< Compton-scattering coefficient B, multiplying dDn/dx.
    vector<double> Csc;               ///< Compton-scattering coefficient C, multiplying Dn.
    vector<double> Dsc;               ///< Compton-scattering source term D.
    vector<double> Esc;               ///< Non-linear coefficient E, multiplying Dn dDn/dx.
    vector<double> Fsc;               ///< Non-linear coefficient F, multiplying Dn^2.
    vector<double> fsc;               ///< The assembled scattering term, kept from the last evaluation for reuse in the Jacobian.
    vector<double> Csrc;              ///< C term from external photon sources (injection, conversion, cosmic strings).
    vector<double> Dsrc;              ///< D term from the same sources.
    vector<double> Gdc;               ///< DC Gaunt factor, or the physical DCpack emission coefficient.
    vector<double> Gbr;               ///< Bremsstrahlung Gaunt factor on the grid.
    vector<double> Gtot;              ///< Built-in Gaunt factors. With DCpack this contains only BR.
    vector<double> Cem;               ///< C term from photon emission and absorption.
    vector<double> Dem;               ///< D term from photon emission and absorption.
    vector<double> dCem_drho;         ///< Derivative of `Cem` with respect to the electron-temperature offset Drho.
    vector<double> dDem_drho;         ///< Derivative of `Dem` with respect to Drho.
    vector<double> dCem_dXi;          ///< Derivative of `Cem` with respect to a ground-state fraction.
    vector<double> dDem_dXi;          ///< Derivative of `Dem` with respect to a ground-state fraction.
    vector<double> dCemtemp;          ///< Scratch space used while forming those derivatives numerically.
    vector<double> dDemtemp;          ///< Scratch space, as `dCemtemp`.
    vector<double> Int_w;             ///< weights for energy and number density integrals
    vector<double> Int_wx2;           ///< The same, pre-multiplied by x^2.
    vector<double> Int_wx3;           ///< The same, pre-multiplied by x^3.

    //==============================================================================================
    // Lyman-continuum absorption terms, kept between calls to avoid recomputing them
    //==============================================================================================
    vector<double> Cx_HI1s;    ///< C term for Lyman-continuum absorption out of the HI ground state.
    vector<double> Cx_HeI1s;
    vector<double> Cx_HeII1s;
    vector<double> Dx_HI1s;    ///< D term for Lyman-continuum absorption out of the HI ground state.
    vector<double> Dx_HeI1s;
    vector<double> Dx_HeII1s;

    // derivative terms with respect to Drho
    vector<double> dCx_HI1s_Drho; ///< Derivative of `Cx_HI1s` with respect to Drho.
    vector<double> dCx_HeI1s_Drho;
    vector<double> dCx_HeII1s_Drho;
    vector<double> dDx_HI1s_Drho;
    vector<double> dDx_HeI1s_Drho;
    vector<double> dDx_HeII1s_Drho;

    // Net rate at which the Lyman-continuum photon field changes each ground-state fraction:
    // the correction added to the Recfast++ rates when the run evolves the fractions itself.
    double dXHI1s_dz_phot;          ///< Lyman-continuum correction to dXHI/dz.
    double dXHeI1s_dz_phot;
    double dXHeII1s_dz_phot;        
    double dXHI1s_dz_phot_Drho;     ///< Lyman-continuum correction to dXHI/dz, with respect to Drho.
    double dXHeI1s_dz_phot_Drho;
    double dXHeII1s_dz_phot_Drho;

    //==============================================================================================
    // temporary data used in computation
    //==============================================================================================
    /** @name Values at the last update
     *  PDE_CODE_def() compares these against the current ones, and only redoes the update
     *  when something has changed.
     */
    ///@{
    double DCpack_Th_g=-1.0;          ///< Reference temperature used for Gdc.
    double DCpack_TN_Tg=0.0;          ///< Number temperature ratio used for Gdc.
    double rho_pre;
    double z_pre;
    double zdum;                      // no readers found; retained in its original member order
    double XHI_pre;
    double XHeI_pre;
    double XHeII_pre;
    ///@}
    double drho_dy_l;                 // no readers found
    double drho_dy_u;                 // no readers found
    double b1s_HI;                    ///< HI ground-state departure coefficient, used only by the atomic-transition treatment.
    double b1s_HeII;                  ///< The same for HeII.

    //==============================================================================================
    // default values
    //==============================================================================================
    /// Default constructor: marks the object as not yet initialized and sets the
    /// "nothing computed yet" sentinels the update functions test against.
    vars_PDE_def() : Solution_Data()
    {
        nODE=nOAE=0;
        rho_pre=-1.0e+300;
        z_pre=XHI_pre=XHeI_pre=XHeII_pre=-1.0;
        inputs_set=0;
        dXHI1s_dz_phot=dXHeI1s_dz_phot=dXHeII1s_dz_phot=0.0;
        dXHI1s_dz_phot_Drho=dXHeI1s_dz_phot_Drho=dXHeII1s_dz_phot_Drho=0.0;
        Idc=I4_Int_pl; DIdc=0.0;
    }

    //==============================================================================================
    // initialization
    //==============================================================================================
    /**
     * @brief Set the object up for a run: work out the derived parameters, estimate the total
     *        energy release, and fix the initial reference temperature.
     *
     * Called once, before the frequency-dependent setup (initialize_x_vars()) and the initial
     * spectrum (initialize_distortion()).
     *
     * @param[in]     zs        Start redshift of the solve.
     * @param[in]     ze        End redshift of the solve.
     * @param[in]     cosm      Background cosmology; the object keeps a pointer to it.
     * @param[in]     startup   Physics settings for the run. Taken by value: setup fills in and
     *                          converts several of them, and that finished version is what
     *                          lands in `inputs`.
     * @param[in,out] Drho_rho  Total fractional energy release. Pass 0 to have it estimated
     *                          here from the chosen mechanism; otherwise the value given is used.
     * @param[in]     show_mess Print what was worked out.
     */
    void init(double zs, double ze,
              Cosmos &cosm, inputs_def_PDE startup,
              double &Drho_rho, bool show_mess=0);

    // unused; the vars_PDE_def() line below does not delegate. Check before using -- see TIDY.md
    vars_PDE_def(double zs, double ze,
                 Cosmos &cosm, inputs_def_PDE startup,
                 double &Drho_rho, bool show_mess=0)
    {
        vars_PDE_def();
        init(zs, ze, cosm, startup, Drho_rho, show_mess);
    }

    /// Set the frequency grid and size every solution array to match.
    void init(const vector<double> &xa){ Solution_Data::init(xa); return; }
    /// Copy the solver's state vector @p y back into the solution: the spectrum, the electron
    /// temperature, and the ground-state fractions (from ::Cosmos instead when they are not solved for).
    void update_Solution(double z, const double *y);

    /// Set up everything that depends only on the frequency grid: the blackbody functions, the
    /// coefficient arrays, the PDE discretization and the integration weights. Call once, after init().
    void initialize_x_vars(string mode, bool show_mess);
    /// Lay down the initial spectrum for the chosen heating mode: zero for most, and a
    /// ready-made distortion for the modes that start from one (constant mu, photon injection,
    /// photon conversion).
    void initialize_distortion();
    /**
     * @brief Re-reference the spectrum to a new blackbody temperature partway through a run.
     *
     * As energy is added the distortion grows, and the numerics get less accurate the further
     * the spectrum sits from the reference blackbody. This shifts the reference temperature to
     * the one that matches the current photon number, interpolates the solution @p ya onto the
     * rescaled frequency grid, and adds the shift to `DT_Tg_shift_tot` so the total is still
     * measured against the original blackbody.
     *
     * @param[in]     mode      Solver mode, for the message only.
     * @param[in]     zrein     Redshift the shift happens at.
     * @param[in,out] ya        Solution vector, rewritten in place onto the new reference.
     * @param[in]     show_mess Print the old and new temperatures.
     */
    void reinitialize_vars_PDE_def(string mode, double zrein, vector<double> &ya, bool show_mess);

    //==============================================================================================
    // interpolation functions (used in large energy release case)
    //==============================================================================================
    /// Cosmic time at redshift @p z. Uses the run's own tabulated t(z) if the energy release was
    /// large enough for one to be built, and otherwise the background ::Cosmos value.
    double calc_tz(double z);
    /// Hubble rate at redshift @p z, from the run's own tabulated H(z) where there is one.
    double calc_Hz(double z);

    //==============================================================================================
    // important functions for update
    //==============================================================================================
    /// Move every density, rate and background quantity to redshift @p z, for the given
    /// ground-state fractions. Call this before update_temperatures(), which uses its results.
    void update_densities(double z, double XHI, double XHeI, double XHeII);
    void update_densities(double z);      ///< use internal XHI, XHeI & XHeII or cosmos if nODE==1
    void update_densities_cosm(double z); ///< use cosmology object to update
    /// Move the three temperatures, the heat capacity and the energy-conversion factor to
    /// redshift @p z, for an electron-temperature offset @p Drho.
    void update_temperatures(double z, double Drho);
    void update_temperatures(double z);   ///< use stored Drho
    /// Add one trapezoidal step of width @p Dz to the accumulated y-parameters `ye`, `Dye` and `yg`.
    void update_ye(double z, double Dz);
    void update_DGi_Integrals();          ///< energy and number integrals
    void update_Grace_info();             ///< to pass on info to Grace
    /// Recompute the Bremsstrahlung and double-Compton Gaunt factors on the grid, for the
    /// selected DC and BR treatments.
    void update_Gaunt_factors();

    //==============================================================================================
    // access some variables
    //==============================================================================================
    double Get_Te() const { return Te; }
    double Get_Tz() const { return Tz; }
    double Get_Tg() const { return Tg; }
    double Get_Te_Tg() const { return Get_Te()/Get_Tg(); } ///< == Te/Tg
    double Get_Tg_Tz() const { return Tg_Tz; }

    //==============================================================================================
    // integrals over numerical solution
    //==============================================================================================
    /// fractional number density in current Dnx
    double Get_DG21_G21() const { return DG21/G21_Int_pl; }

    /// fractional energy density in current Dnx
    double Get_DG31_G31() const { return DG31/G31_Int_pl; }

    //==============================================================================================
    // energy density contributions
    //==============================================================================================
    /// total fractional energy density in current Dnx relative to final CMB
    double Get_Drho_rho() const
    { return pow(Get_Tg_Tz(), 4)*Get_DG31_G31(); }

    /// fractional energy density in current distortion part relative to final CMB. This is the
    /// piece that cannot be absorbed into a temperature shift, i.e. the observable distortion.
    double Get_Drho_rho_d() const
    { return pow(Get_Tg_Tz(), 4)*( Get_DG31_G31()-special_func_photon_integrals(Get_DG21_G21(), 4.0/3.0) ); }

    /// fractional energy density in current temperature part relative to final CMB, i.e. the
    /// piece that only shows up as a shift of the blackbody temperature.
    double Get_Drho_rho_T() const
    { return pow(Get_Tg_Tz(), 4)*special_func_photon_integrals(Get_DG21_G21(), 4.0/3.0); }

    /// effective chemical potential mu=(3 DE_E-4DN_N)/kappa^c
    double Get_mueff() const { return (3.0*Get_DG31_G31()-4.0*Get_DG21_G21())/kappa_Int_pl; }

    //==============================================================================================
    // effective temperature with respect to rho
    //==============================================================================================
    /// Temperature of the blackbody carrying the same energy density as the current spectrum.
    double Get_Tg_eff_rho() const { return Get_Tg()*pow(1.0+Get_DG31_G31(), 0.25); }

    /// The same as a fractional offset from the reference blackbody, DT/Tg.
    double Get_DTg_Tg_eff_rho() const
    { return special_func_photon_integrals(Get_DG31_G31(), 1.0/4.0); }

    /// The same as an absolute temperature difference.
    double Get_DTg_eff_rho() const // JC mod May, 2015
    { return Get_Tg()*Get_DTg_Tg_eff_rho(); }

    //==============================================================================================
    // effective temperature with respect to N
    //==============================================================================================
    /// Temperature of the blackbody carrying the same photon number as the current spectrum.
    /// This is the one a temperature re-referencing shifts to, since Compton scattering
    /// conserves photon number.
    double Get_Tg_eff_N() const { return Get_Tg()*pow(1.0+Get_DG21_G21(), 1.0/3.0); }

    /// The same as a fractional offset from the reference blackbody, DT/Tg.
    double Get_DTg_Tg_eff_N() const // JC mod May, 2015
    { return special_func_photon_integrals(Get_DG21_G21(), 1.0/3.0); }

    /// The same as an absolute temperature difference.
    double Get_DTg_eff_N() const // JC mod May, 2015
    { return Get_Tg()*Get_DTg_Tg_eff_N(); }

    //==============================================================================================
    // y-parameters
    //==============================================================================================
    double Get_ye() const { return ye; }
    double Get_Dye() const { return Dye; }
    double Get_yg() const { return yg; }
    double Get_dyg_dlnz() const { return dyg_dlnz; }
    double Get_Drhoe() const { return Drho; }        ///< Electron-temperature offset Te/Tg - 1. JC mod Oct 14th, 2013: this is more accurate

    //==============================================================================================
    // densities
    //==============================================================================================
    double Get_Xe() const { return Xe; }
    double Get_Xp() const { return Xp; }
    double Get_XHI() const { return XHI; }
    double Get_XHeI() const { return XHeI; }
    double Get_XHeII() const { return XHeII; }
    double Get_XHeIII() const { return XHeIII; }

    double Get_Ne() const { return Ne; }
    double Get_Np() const { return Np; }
    double Get_NHI() const { return NHI; }
    double Get_NHeI() const { return NHeI; }
    double Get_NHeII() const { return NHeII; }
    double Get_NHeIII() const { return NHeIII; }

    // the same quantities under ground-state names, for the Lyman-continuum code
    double Get_XHI1s() const { return XHI; }
    double Get_XHeI1s() const { return XHeI; }
    double Get_XHeII1s() const { return XHeII; }
    double Get_NHI1s() const { return NHI; }
    double Get_NHeI1s() const { return NHeI; }
    double Get_NHeII1s() const { return NHeII; }

    //==============================================================================================
    // initial energy and number densities of photons etc
    //==============================================================================================
    double Get_Tg_in() const { return Tg_in; }
    double Get_Tg_rho_in() const { return Tg_rho_in; }
    double Get_Tg_N_in() const { return Tg_N_in; }
    double Get_DTg_Tz_rho_in() const { return DTg_Tz_rho_in; }
    double Get_DTg_Tz_N_in() const { return DTg_Tz_N_in; }
    double Get_DT_Tg_shift_tot() const { return DT_Tg_shift_tot; }

    /// Fractional photon number carried by the reference-temperature shifts.
    double Get_DN_N_shift() const { return 3.0*Get_DT_Tg_shift_tot(); }
    /// Fractional photon energy carried by the reference-temperature shifts.
    double Get_Drho_rho_shift() const { return 4.0*Get_DT_Tg_shift_tot(); }
    /// Total fractional photon number change: the shifts plus what is still in the distortion.
    double Get_DN_N_tot() const { return 3.0*Get_DT_Tg_shift_tot()+Get_DG21_G21(); }
    /// Total fractional photon energy change: the shifts plus what is still in the distortion.
    double Get_Drho_rho_tot() const { return 4.0*Get_DT_Tg_shift_tot()+Get_DG31_G31(); }

    // Ly-c net rate correction
    double Get_dXHI1s_dz_phot() const { return dXHI1s_dz_phot; }
    double Get_dXHeI1s_dz_phot() const { return dXHeI1s_dz_phot; }
    double Get_dXHeII1s_dz_phot() const { return dXHeII1s_dz_phot; }

    /// Print the current ionization fractions to the terminal.
    
    void show()
    {
        cout << " Densities at z= " << z << endl;
        cout << " XHI = " << XHI << " Xp = " << Xp << endl;
        cout << " XHeI = " << XHeI << " XHeII = " << XHeII << " XHeIII = " << XHeIII << endl;
        return;
    }
};

//==================================================================================================
//
// compute approximate y-parameter
//
//==================================================================================================
/// Photon number density of a blackbody at temperature @p Tg. @p G21 is the number integral,
/// which defaults to its blackbody value; pass 1 to get just the prefactor.
double compute_N_g(double Tg, double G21=2.404113806319189);
/// Photon energy density of a blackbody at temperature @p Tg, in units of the electron rest
/// mass. @p G31 is the energy integral, defaulting to its blackbody value.
double compute_rho_g(double Tg, double G31=6.493939402266829);
/**
 * @brief Estimate the total fractional energy release between @p ze and @p z, by integrating
 *        the heating rate rather than solving the spectrum.
 *
 * Used at startup to size the problem — it fixes the initial reference temperature, and gives
 * the normalization a mechanism is scaled to when the runfile asks for a particular Drho/rho.
 * Where the release is concentrated at one redshift the integration range is split around it
 * so the narrow feature is not missed.
 */
double compute_Drho_rho(vars_PDE_def &DEF, double ze, double z);
/// estimated change in Hubble. A more precise treatment is obtained using the energetics solver
double compute_DHz_Hz(vars_PDE_def &DEF, double ze, double z);

//==================================================================================================
// set initial data and functions and initial condition for Te
//==================================================================================================
/**
 * @brief Evaluate the right-hand side of the whole system at one redshift, or one column of
 *        its Jacobian. This is the function the ODE solver calls at every step.
 *
 * It first refreshes @p DEF — densities, temperatures, Gaunt factors, scattering and emission
 * terms — if anything has changed since the last call, then fills @p f. The spectrum, electron
 * temperature and ground-state fractions it works from are the ones update_Solution() last
 * copied over from the solver.
 *
 * @param[in]     neq  Size of the system, `DEF.neq`.
 * @param[in]     z    Current redshift.
 * @param[in,out] DEF  The run's working object; refreshed in place before evaluation.
 * @param[out]    f    The result. Length @p neq.
 * @param[in]     col  Which piece to evaluate: -1 for the right-hand side itself, a frequency
 *                     index for the Jacobian column with respect to that grid point, `nx` for
 *                     the column with respect to the electron temperature, and `nx+1 ... nx+3`
 *                     for the columns with respect to XHI, XHeI and XHeII.
 */
void PDE_CODE_def(int neq, double z, vars_PDE_def &DEF, double *f, int col);

//==================================================================================================
//
// Define ODE for problem of global energetics
//
//==================================================================================================
/**
 * @brief Right-hand side of the simplified energetics problem, which tracks the total energy
 *        budget without resolving the spectrum.
 *
 * Coupled ODEs in redshift for the energy still held by the injecting species (which drains as
 * it decays), the photon energy density, the electron temperature, and the running total
 * Drho/rho. Solving this first is much cheaper than a full run, and gives the total energy
 * release a run has to be set up for. The signature is the one the ODE solver expects: @p p is
 * the ::vars_PDE_def to evaluate against, and @p col selects the right-hand side (-1) or one
 * Jacobian column.
 */
void fcn_jac_energy(int *neq, double *z, double *y, double *f, int col, void *p);
/// The same for a large energy release, where the injected energy is enough to change the
/// expansion rate: this version follows the decaying species itself and carries the correction
/// to the Hubble rate as a fourth variable.
void fcn_jac_large_energy(int *neq, double *z, double *y, double *f, int col, void *p);
/// Fractional change in the Hubble rate caused by the injected energy, given the state @p y of
/// the large-energy-release problem. Returns 0 unless
/// ::initial_def_PDE_vars::include_hubble_change is set. With @p i of 0 or 1 it returns the
/// derivative with respect to that variable instead of the value.
double compute_DH_H(double zn, const double *y, const vars_PDE_def &DEF, int i=-1);

//==================================================================================================
//
// For atomic emission routines
//
//==================================================================================================
/// Let the Lyman-continuum terms use the actual ground-state populations rather than their
/// equilibrium values. Off by default, and currently only switched on in commented-out code.
void include_level_departure_on();
void include_level_departure_off();  ///< Undo include_level_departure_on().
/// Let the Lyman-continuum terms see the departure of the radiation field from a blackbody.
/// Off by default, with the same caveat as above.
void include_departure_BB_on();
void include_departure_BB_off();     ///< Undo include_departure_BB_on().

/// Photoionization data for the three Lyman continua. Only the threshold frequencies are
/// exported; the cross-sections themselves stay inside the plugin.
namespace add_Lyc_absorption_functions
{
    double nu_ion_Lyc_HI();    ///< Ionization threshold frequency of hydrogen, in Hz.
    double nu_ion_Lyc_HeI();   ///< Ionization threshold frequency of neutral helium, in Hz.
    double nu_ion_Lyc_HeII();  ///< Ionization threshold frequency of singly-ionized helium, in Hz.
}

/// Write one row of Lyman-continuum diagnostics to @p file: the chemical potential of each
/// ground state relative to its equilibrium value, and the ionization fractions.
void output_Lyc_info(ofstream &file, double z, const vars_PDE_def &V);

//==================================================================================================
//
// solver for late evolution
//
//==================================================================================================
/// @brief A spectrum at one redshift.
/// @note Dead code: nothing constructs or reads one of these.
struct Distortion_solution
{
    double z;
    int nx;
    vector<double> x, Dn;

    void init(int nxv)
    {
        nx=nxv;
        x.resize(nx); Dn.resize(nx);
    }
};

//==================================================================================================
/**
 * @brief Workspace for the exact-kernel solvers, which replace the Kompaneets operator with
 *        the full Compton scattering kernel.
 *
 * The `PDE` solvers approximate scattering by the diffusion operator A...F above. The `exact`
 * and `exact-Msc` solvers instead move photons between every pair of frequency bins according
 * to the scattering kernel from CSpack. The frequency-pair factors depend only on the grid.
 * The active scattering matrix depends on temperature. For exact-Msc its cached temperature
 * samples have compact rows, and the working matrix is accessed only within its active ranges.
 *
 * An ordinary PDE run still creates one of these, but leaves it empty.
 */
struct Solver_data_setup
{
    int npx;
    vector<double> x, npl, fsc;
    vector<double> G, Y, Bv;
    vector<vector<double> > fstim, expf, B;
    double wx3B, wx3YG, fe;

    string kernel;
    string tag;
    double kernel_eps;
    double znonrel;                 // use non-relativistic limit of temperature equation below

    Msc_representation_Te Msc_The;  // representation of scattering matrix for exact kernel

    vector<double> sigarr;

    double Th_old, Thg_old;         // to define thresholds for updating the matrix

    // scattering matrix (npx, npx) in explicit form
    vector<vector<double> > Msc;
    vector<Kernel_representation> KR;

    // Half-open ranges on the current temperature stencil. Other kernels use the whole matrix.
    int Msc_iT=-1, Msc_iR=-1;
    vector<pair<int,int> > Msc_rows, Msc_cols;

    /// Size every array for a grid of @p npx points and set the accuracy defaults.
    void allocate(int npx)
    {
        this->npx=npx;
        kernel="";

        x.resize(npx);
        npl.resize(npx);
        fsc.resize(npx);

        G.resize(npx); Y.resize(npx); Bv.resize(npx);
        fstim.resize(npx, vector<double>(npx, 0.0));
        expf.resize(npx, vector<double>(npx, 0.0));
        B.resize(npx, vector<double>(npx, 0.0));
        sigarr.resize(npx);
        Msc.assign(npx, vector<double>(npx, 0.0));
        Msc_iT=Msc_iR=-1;
        Msc_rows.assign(npx, {0,npx});
        Msc_cols.assign(npx, {0,npx});

        Th_old=Thg_old=1.0e+30;
        kernel_eps=1.0e-8;
        znonrel=1.0e+4;
    }

    //================================================================================================
    // initialize structures
    //================================================================================================
    /// Allocate and fill everything that depends only on the frequency grid @p x: the blackbody
    /// functions, and the frequency-pair factors the scattering matrix is assembled from.
    void init(const vector<double> &x,
              string kernel="SS_C",
              string tag="solution")
    {
        allocate(x.size());

        this->kernel=kernel;
        this->tag=tag;
        this->x=x;

        for(int i=0; i<npx; i++)
        {
            npl[i]=nbb_func(x[i]); // uses numerically stable version for 1/[exp(x)-1]

            double n1=nbbp1_func(x[i]); // == 1+npl
            G[i]=x[i]*npl[i]*n1;
            Y[i]=x[i]*(1.0+exp(-x[i]))/one_minus_exp_mx(x[i])-4.0;

            for(int j=0; j<npx; j++)
            {
                fstim[i][j]=nbbp1_func(x[j])/n1; // == (1+nplp)/(1+npl)
                expf[i][j]=exp(x[i]-x[j]);
                B[i][j]=G[i]*fstim[i][j]*(x[j]/x[i]-1.0);
            }
        }
    }

    /// Convenience constructor that builds the object and calls init() on it.
    Solver_data_setup(const vector<double> &x,
                      string kernel="SS_C",
                      string tag="solution")
    {
        init(x, kernel, tag);
    }

    /// Default constructor: leaves everything empty, which is what a plain PDE run uses.
    Solver_data_setup(){};

    //================================================================================================
    // setup scattering matrix representation for exact kernel if requested
    //================================================================================================
    /// setup scattering matrix representation for exact kernel if requested
    /// @note Currently a no-op: the body is commented out, so `exact-Msc` builds its
    ///       representation elsewhere.
    void prepare_Msc(double Themin, double Themax, const vector<double> &Int_wi)
    {
        return;
//
//        if(kernel!="exact-Msc") return;
//
//        cout << " prepare_Msc : setting up scattering matrix representation. " << endl;
//
//        Msc_The.init(x, Int_wi, Themin/1.01, Themax*1.01, 20, kernel_eps, 1.0e-6, -1, 0);
//
//        cout << " prepare_Msc : done. " << endl;
    }
};

/// @brief General form of PDE_CODE_def(), which also takes the exact-kernel workspace.
///
/// @p mode picks how scattering is treated: anything starting with `"PDE"` uses the diffusion
/// operator and ignores @p SD, while `"exact"` and `"exact-Msc"` use the full scattering kernel
/// held in @p SD. The overload above is this one with @p mode fixed to `"PDE"`.
/// A positive @p band gives the half-bandwidth for consecutive PDE columns using the same
/// buffer, starting at column zero. Leave it at zero for individual calls.
void PDE_CODE_def(int neq, double z,
                  vars_PDE_def &DEF, Solver_data_setup &SD,
                  double *f, int col, const string &mode="PDE", int band=0);

/// Frequency below which cosmic-string photons are absorbed again, at redshift @p z.
double Cosmic_Strings_xabs(double z);
/// Fractional energy injected by cosmic strings between @p xmin and @p xmax, per unit redshift.
double compute_Drho_rho_cosmic_string(const vars_PDE_def &V, double z, double xmin, double xmax);
/// Fractional photon number injected by cosmic strings below @p xmax, per unit redshift.
double compute_DN_N_cosmic_string(const vars_PDE_def &V, double z, double xmax);

#endif

//==================================================================================================
//==================================================================================================
