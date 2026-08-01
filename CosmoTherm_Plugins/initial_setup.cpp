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
 * @file initial_setup.cpp
 * @brief Turns a parsed parameter file into a ready-to-run configuration and cosmology.
 *
 * This is the setup layer between the raw `.ini` file and a running simulation, `#include`d
 * straight into `CosmoTherm.cpp`. `main()` uses it in two steps at startup:
 *
 * 1. read_startup_data_parser(filename, parameters) — read the file and fill `parameters`
 *    (a ::Parameters_from_initfile); anything the file leaves out keeps its default.
 * 2. set_startup_data(parameters, cosmos) — build the @ref Cosmos from those parameters
 *    and finalise the settings that depend on it.
 *
 * Everything else here is a helper that those two call, documented on its own function.
 */

#include<parser.h>
#include<global_variables.h>
#include<initial_setup.h>
#include<global_functions.h>

//==================================================================================================
//
// set cosmology object
//
//==================================================================================================
/**
 * @brief Build and initialise the @ref Cosmos object from cosmology parameters.
 *
 * Passes the parameters into the @ref Cosmos and builds its interpolation splines, so it
 * is ready to answer "what is the universe doing at redshift z?". Optionally prints the
 * key cosmological parameters first.
 *
 * @param cosm_pars  Cosmology parameters (densities, T0, Y_p, ...) read from the file.
 * @param cosm       The @ref Cosmos object to initialise (output).
 * @param mess       Verbosity: 0 silent, 1 print parameters, 2 also show derived cosmology.
 */
void set_cosmology(const Cosmos_parameters &cosm_pars, Cosmos &cosm, int mess)
{
    if(mess>=2) print_message(" Initializing cosmology object ");

    if(mess>=1)
    {
        cout << " Y_p: " << cosm_pars.Yp << "\t TCMB: " << cosm_pars.T0 << endl;
        cout << " Omega_m: " << cosm_pars.Omega_m << "\t Omega_b: " << cosm_pars.Omega_b
             << "\n Omega_L: " << cosm_pars.Omega_L << "\t Omega_k: " << cosm_pars.Omega_k
             << "\t Omega_rel: " << cosm.calc_Orel(cosm_pars.T0, cosm_pars.Nnu, cosm_pars.h100)
             << " Nnu= " << cosm_pars.Nnu << endl;
        cout << " Hubble constant in units of 100 km s-1 Mpc-1: " << cosm_pars.h100 << endl;
        cout << " Fudge factor for H recombination: " << cosm_pars.Rec.F << endl << endl;
        cout << " Baryon density enhancement: " << cosm_pars.Fb << endl;
        cout << " Baryon density variance: " << cosm_pars.sigma_b << endl << endl;
        if(cosm_pars.Saha_recombination) cout << " Using Saha recombination" << endl;
    }
    
    //==============================================================================================
    // initializing cosmos object
    //==============================================================================================
    cosm.init(cosm_pars);
    cosm.init_splines();

    if(mess>=2) cosm.display_cosmology();

    return;
}


//==================================================================================================
//
// setting the startup parameters according to Parameters_from_initfile inp
//
//==================================================================================================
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
void update_settings(Parameters_from_initfile &inp, Cosmos &cosm)
{
    const initial_def_PDE_vars &dPDE=inp.SPDE_pars.def_PDE_vars;
    
    //==============================================================================================
    // set proper upper frequency once cosmology object is initialized
    //==============================================================================================
    if(inp.SPDE_pars.def_PDE_vars.include_photon_injection_decay)
    {
        Photon_Injection_pars PIpars=inp.SPDE_pars.def_PDE_vars.PIpars;
        //------------------------------------------------------------------------------------------
        double Dlnx_tot=log(inp.SPDE_pars.xmax/inp.SPDE_pars.xmin);
        // zend here is the end of injection estimated as exp(-GX t ) ~ exp(-10)
        double zend=max(inp.SPDE_pars.ze, cosm.t_to_z(10.0/PIpars.Gamma_dec));
        inp.SPDE_pars.xmax=max(150.0, PIpars.x_dec/(1.0+zend));
        
        //------------------------------------------------------------------------------------------
        // minimal frequency
        //------------------------------------------------------------------------------------------
        double xmin_s=inp.SPDE_pars.xmin;
        //double xdec_thick=inp.SPDE_pars.def_PDE_vars.x_dec/(1300.0)/3.0;
        double xdec_thick=max(1.0e-9, PIpars.x_dec/1000.0/3.0);
        inp.SPDE_pars.xmin=(inp.SPDE_pars.ze<1000.0 ? min(xmin_s, xdec_thick) : xmin_s);
        // add extra points
        inp.SPDE_pars.npts+=(int)(log(xmin_s/inp.SPDE_pars.xmin)*inp.SPDE_pars.npts/Dlnx_tot);
        
        if(inp.verbosity>=0)
            cout << " adding np= "
            << log(xmin_s/inp.SPDE_pars.xmin)*inp.SPDE_pars.npts/Dlnx_tot
            << " points at low frequencies " << endl;
        //------------------------------------------------------------------------------------------
    }
    
    //==============================================================================================
    // check FH heater normalization
    //==============================================================================================
    if(inp.FH.normalize_Dlnrho)
    {
        if(inp.FH.heating_mode=="Decay_heating")
        {
            double Eint=cosm.Drho_rho_dec_tot_int(inp.FH.Gamma_X, inp.FH.zs, inp.FH.ze);
            inp.FH.fdm=inp.FH.Drho_rho/(Eint*4.85e+3);
        }
    }
    
    //==============================================================================================
    // photon conversion settings
    //==============================================================================================
    if(inp.runmode.compare(0, 7, "default")==0)
    {
        if(dPDE.heating_mode==10)
        {
            cout << dPDE.PCpars.m_X << " " << dPDE.PCpars.zcon << endl;
            
            // prefer m_X setting over zcon
            if(dPDE.PCpars.m_X > 0.0) inp.SPDE_pars.def_PDE_vars.PCpars.zcon = cosm.m_X_to_zcon(dPDE.PCpars.m_X);
            // If m_X is not set, use given zcon
            else if(dPDE.PCpars.zcon > 0.0)
            {
                double m2_val = cosm.m2_gamma_eV(dPDE.PCpars.zcon, 0.0);
                if (m2_val < 0.0) throw_error("initial_setup", "Invalid zcon for dark photon conversion", 1);
                
                inp.SPDE_pars.def_PDE_vars.PCpars.m_X = sqrt(m2_val);
                inp.SPDE_pars.def_PDE_vars.PCpars.zcon = dPDE.PCpars.zcon;
            }
            else throw_error("initial_setup", "give zcon or m_X", 1);
            
            // use direct analytic expression to convert to epsilon
            if(dPDE.PCpars.gamma_X>0)
            {
                inp.SPDE_pars.def_PDE_vars.PCpars.eps_X=convert_gamma_to_eps(dPDE.PCpars.gamma_X,
                                                                             inp.SPDE_pars.def_PDE_vars.PCpars.zcon,
                                                                             dPDE.PCpars.m_X, cosm, dPDE.PCpars.con_case);
                inp.SPDE_pars.def_PDE_vars.PCpars_m.eps_X=inp.SPDE_pars.def_PDE_vars.PCpars.eps_X;
            }
            
            // if at high z use single conversion with initial condition
            if(dPDE.PCpars.zcon>=dPDE.PCpars_m.zcon_crit) inp.SPDE_pars.zs=dPDE.PCpars.zcon;
            // otherwise start before the critical redshift
            else inp.SPDE_pars.zs=max(5.0e+4, dPDE.PCpars_m.zcon_crit*1.2);
        }
    }
    
    if(inp.runmode.compare(0, 14, "Freq_hierarchy")==0)
    {
        if(inp.FH.source_mode=="Dp_p_conversion")
        {
            // prefer m_dp setting over zcon
            if(inp.FH.m_dp > 0.0) inp.FH.zcon = cosm.m_X_to_zcon(inp.FH.m_dp);
            // If m_dp is not set, use given zcon
            else if(inp.FH.zcon > 0.0)
            {
                double m2_val = cosm.m2_gamma_eV(inp.FH.zcon, 0.0);
                if (m2_val < 0.0) throw_error("initial_setup", "Invalid zcon for dark photon conversion", 1);
                
                inp.FH.m_dp = sqrt(m2_val);
            }
            else throw_error("initial_setup", "give zcon or m_dp", 1);
            
            // this is the default case
            if(inp.FH.eps_dp>0) {}
            // use direct analytic expression to convert to epsilon
            else if(inp.FH.gamma_dp>0 && inp.FH.eps_dp<=0.0)
                inp.FH.eps_dp=convert_gamma_to_eps(inp.FH.gamma_dp, inp.FH.zcon, inp.FH.m_dp, cosm, "dark-photon");
            // use given Drho/rho to set gamma and epsilon
            else if(inp.FH.gamma_dp<=0.0 && inp.FH.eps_dp<=0.0 && inp.FH.Drho_rho_d!=0.0)
            {
                // assumes small Drho_rho and interprets the given value as Drho/rho|dist>0 for gamma_dp>0
                inp.FH.gamma_dp=-inp.FH.Drho_rho_d/(G21_Int_pl/G31_Int_pl-4.0/3.0*G11_Int_pl/G21_Int_pl);
                inp.FH.eps_dp=convert_gamma_to_eps(inp.FH.gamma_dp, inp.FH.zcon, inp.FH.m_dp, cosm, "dark-photon");
            }
            else throw_error("initial_setup", "check gamma_dp, eps_dp and/or Drho_rho_d", 1);
            
            // if at high z use single conversion with initial condition TODO: I think it ia only for multiple conversions
            // if(inp.FH.zcon>=inp.FH.zcon_crit) inp.SPDE_pars.zs=inp.FH.zcon;
            // otherwise start before the critical redshift
            // else inp.SPDE_pars.zs=max(5.0e+4, inp.FH.zcon_crit*1.2);
        }
        
        if(inp.FH.source_mode=="Acoustic_heating")
        {
            inp.FH.init_PS();

            // need to set the heater which then is copied to the heating constructurs
            inp.FH.HH=new Heater_mixing(cosm, inp.FH.PSM, 0.01, -5);
            inp.FH.HH->load_Heating_rate_Database(inp.FH.TDB_tag, inp.FH.damping_lmax, inp.FH.use_TC_approx);
        }
    }
    
    return;
}

 

//==================================================================================================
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
                   Cosmos &cosm)
{
    //==============================================================================================
    // determine heating mode and give message
    //==============================================================================================
    if(inp.verbosity>=0 && inp.runmode.compare(0, 7, "default")==0)
        print_message(" Heating-mode #" + int_to_string(dPDE.heating_mode));

    if(inp.verbosity>=0)
    {
        if(vars_C.Rec.reion_model>0)
            cout << " Adding simple reionization treatment model " << vars_C.Rec.reion_model << endl;

        //------------------------------------------------------------------------------------------
        // JDMOD: Added 21cm reionization model output
        //------------------------------------------------------------------------------------------
        if(vars_C.Rec.reion_model==3 || vars_C.Rec.reion_model==4)
            cout << " Reionization model: " << vars_C.Rec.reion_model
                << ", f_star = " << inp.P21cm.f_star
                << ", N_ion = " << inp.P21cm.N_ion
                << ", f_esc = " << inp.P21cm.f_esc
                << ", f_X = " << inp.P21cm.f_X
                << ", f_alpha = " << inp.P21cm.f_alpha << endl;

        if(vars_C.Rec.reion_model==5)
            cout << " tanh-switch reionization " << endl;
    }

    if(inp.verbosity>=0 && inp.runmode.compare(0, 7, "default")==0)
    {
        if(dPDE.heating_mode==0)
            cout << " No external heating is included into computation." << endl;

        else if(dPDE.heating_mode==1)
        {
            cout << " Heating by annihilating particles."
                 << "\n Injection efficiency f_ann = " << dPDE.f_ann << " eV s^-1"  << endl;

            if(dPDE.f_ann>1.0e-23)
                cout << " WARNING: You are exceeding the Planck limit from CMB." << endl;
        }
        else if(dPDE.heating_mode==2)
        {
            cout << " Heating by decaying particles."
                 << "\n Effective lifetime of particle 1/Gamma_X = " << cosm.t(dPDE.z_X)
                 << " sec (or z_X = " << dPDE.z_X << ")" << endl;

            if(dPDE.Drho_rho==0.0)
                cout << " Assumed efficiency parameter f_X = " << dPDE.f_X << " eV"
                     << " or f_X/z_X= " << dPDE.f_X/dPDE.z_X << endl;
            else cout << " Will determine f_X to yield Drho/rho = " << dPDE.Drho_rho << endl;

            if(dPDE.Drho_rho==0.0 && dPDE.f_X/dPDE.z_X>160.0)
                cout << " WARNING: You are exceeding the recommended values by a lot."
                     << " No garantee for results can be given...." << endl;
        }
        else if(dPDE.heating_mode==3)
        {
            cout << " Quasi-instantaneous heating";

            if(dPDE.variable_h=="time") cout << " in time." << endl;
            else if(dPDE.variable_h=="redshift") cout << " in redshift." << endl;
            else throw_error("set_startup_data", "delta variable not allowed", 1);

            cout << " Injection occurs at z_h = " << dPDE.z_h << endl;
            cout << " Assumed efficiency parameter f_h [==Drho_rho] = " << dPDE.f_h << endl;
        }
        else if(dPDE.heating_mode==4)
        {
            cout << " Damping of accousting modes with power spectrum parameters "
                 << "\n A0 = " << dPDE.A0 << " k0 = " << dPDE.k0 << endl;
            cout << " nS = " << dPDE.nS << " nrun = " << dPDE.nrun << endl;
            cout << " treatment = " << dPDE.treatment << endl;
        }
        else if(dPDE.heating_mode==5)
        {
            cout << " Loading external heating function from file = "
                 << dPDE.heating_file_name << endl;
        }
        else if(dPDE.heating_mode==6)
        {
            cout << " Initializing with constant mu."
                 << "\n Injection occurs at z_in = " << inp.SPDE_pars.zs << endl;
            cout << " Assumed initial mu = " << dPDE.mu_in << endl;
        }
        else if(dPDE.heating_mode==7)
        {
            cout << " Photon injection problem with"
                 << " xinj = " << dPDE.xinj << endl;
            cout << " and DN/N_inj = " << dPDE.DN_N << endl;
        }
        else if(dPDE.heating_mode==8) dPDE.SEpars.show_input();
        
        else if(dPDE.heating_mode==9) dPDE.CSpars.show_input();

        else if(dPDE.heating_mode==10){ dPDE.PCpars.show_input(); dPDE.PCpars_m.show_input(); }
        
        if(dPDE.include_photon_injection_decay) dPDE.PIpars.show_input();
    }

    //----------------------------------------------------------------------------------------------
    // JDMOD: Added 21cm modeling output
    //----------------------------------------------------------------------------------------------
    if(inp.verbosity>=0)
    {
        if(inp.P21cm.model_21cm)
            print_message(" Modelling global 21cm signal = True ");
    }

    //==============================================================================================
    // to check parameters if needed
    //==============================================================================================
    if(inp.verbosity>1) inp.show();
    if(inp.verbosity>2) inp.SPDE_pars.show();

    if(inp.verbosity>=0) cout << endl;

    return;
}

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
 * @param cosm  The @ref Cosmos object to build (output).
 * @param wait  If 1, pause for a key press after printing the summary.
 */
void set_startup_data(Parameters_from_initfile &inp, Cosmos &cosm, int wait)
{
    const initial_def_PDE_vars &dPDE=inp.SPDE_pars.def_PDE_vars;
    string filename=inp.parameter_file;
    
    if(inp.verbosity>=0)
    {
        cout << endl;
        cout << " output-path: " << inp.path << endl;
        cout << " addname    : " << inp.addname << endl;
        
        if(filename!="") cout << " Using parameters corresponding to " << filename << endl;
    }
    
    //==============================================================================================
    // setting cosmology object using cosmology parameters
    //==============================================================================================
    double fDM_cosmo=(dPDE.heating_mode==1 ? dPDE.f_ann : 0.0);
    inp.cosm_pars.Rec.f_ann=fDM_cosmo;
    inp.cosm_pars.Rec.include_CF=1;
    inp.cosm_pars.Rec.eval_ion_Tr=1;
    
    //----------------------------------------------------------------------------------------------
    // reionization
    //----------------------------------------------------------------------------------------------
    if(inp.cosm_pars.Rec.reion_model>0)
    {
        inp.cosm_pars.Rec.eval_ion_Tr=1;
        //inp.cosm_pars.Rec.do_separate_H_He=1;
        inp.cosm_pars.Rec.collisions=2;
    }
    
    //inp.cosm_pars.Saha_recombination=1;
    set_cosmology(inp.cosm_pars, cosm, inp.verbosity);
    
    //==============================================================================================
    // reset some of the variables that depend on cosmology object
    //==============================================================================================
    update_settings(inp, cosm);

    //==============================================================================================
    // give information about settings
    //==============================================================================================
    show_settings(inp, dPDE, inp.cosm_pars, cosm);
    
    if(wait==1) wait_f_r();

    return;
}

//==================================================================================================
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
void reset_startup_data(Parameters_from_initfile &inp, Cosmos &cosm, int wait)
{
    const initial_def_PDE_vars &dPDE=inp.SPDE_pars.def_PDE_vars;
    string filename=inp.parameter_file;
    
    if(inp.verbosity>=0)
    {
        cout << endl;
        cout << " output-path: " << inp.path << endl;
        cout << " addname    : " << inp.addname << endl;
        
        if(filename!="") cout << " Using parameters corresponding to " << filename << endl;
    }
    
    //==============================================================================================
    // reset some of the variables that depend on cosmology object
    //==============================================================================================
    update_settings(inp, cosm);

    //==============================================================================================
    // give information about settings
    //==============================================================================================
    show_settings(inp, dPDE, inp.cosm_pars, cosm);
    
    if(wait==1) wait_f_r();

    return;
}

//==================================================================================================
/**
 * @brief Copy every value present in the parsed file into the parameter struct.
 *
 * The central runfile-to-parameters mapping: for each supported runfile key it reads the
 * value (if the key appears) and stores it in the matching field of @p inp; keys left
 * out of the file keep their existing defaults. This is the one place that knows the
 * full set of `.ini` keys, so it doubles as the reference for what every key does.
 *
 * @param pfc          Parsed contents of the parameter file.
 * @param inp          Parameter struct to fill in (defaults preserved where a key is absent).
 * @param show_params  If true, echo each key as it is read (used at higher verbosity).
 */
void convert_entries(const struct file_content &pfc,
                     Parameters_from_initfile &inp,
                     bool show_params=0)
{
    //==============================================================================================
    // read values (if given) from file
    //==============================================================================================
    int ival;
    bool found;
    double dval; vector<double> dvals;
    string sval; vector<string> svals;
    initial_def_PDE_vars &vars=inp.SPDE_pars.def_PDE_vars;

    //==============================================================================================
    // run mode
    //==============================================================================================
    parser_read(pfc, "runmode", sval, found, show_params);
    if(found) inp.runmode=sval;

    //==============================================================================================
    // reset verbosity level
    //==============================================================================================
    parser_read(pfc, "verbosity level CosmoTherm", ival, found, show_params);
    if(found) inp.verbosity=ival;

    //==============================================================================================
    // anisotropy mode
    //==============================================================================================
    parser_read(pfc, "Anisotropy: mode", ival, found, show_params);
    if(found) inp.pertmode=ival;

    parser_read(pfc, "Anisotropy: lmax", ival, found, show_params);
    if(found) inp.lmax=ival;

    parser_read(pfc, "Anisotropy: zpts", ival, found, show_params);
    if(found) inp.zpts=ival;

    parser_read(pfc, "Anisotropy: kpts", ival, found, show_params);
    if(found) inp.kpts=ival;

    parser_read(pfc, "Anisotropy: k in Mpc^-1", dval, found, show_params);
    if(found) inp.k=dval;

    parser_read(pfc, "Anisotropy: kmin in Mpc^-1", dval, found, show_params);
    if(found) inp.kmin=dval;

    parser_read(pfc, "Anisotropy: kmax in Mpc^-1", dval, found, show_params);
    if(found) inp.kmax=dval;

    //==============================================================================================
    // Freq_hierarchy mode
    //==============================================================================================
    if(inp.runmode.compare(0, 14, "Freq_hierarchy")==0)
    {
        parser_read(pfc, "FH: ode_def", sval, found, show_params);
        if(found) inp.FH.ode_def=sval;
        
        parser_read(pfc, "FH: heating_mode", sval, found, show_params);
        if(found) inp.FH.heating_mode=sval;
        
        parser_read(pfc, "FH: source_mode", sval, found, show_params);
        if(found) inp.FH.source_mode=sval;
        
        parser_read(pfc, "FH: yn_max", ival, found, show_params);
        if(found) inp.FH.yn_max=ival;

        parser_read(pfc, "FH: initial distortion", ival, found, show_params);
        if(found) inp.FH.initial_distortion=(bool)ival;
        
        //==========================================================================================
        // always load settings as they also include other physics or may be required for testing
        //==========================================================================================
        parser_read(pfc, "FH: Drho_rho", dval, found, show_params);
        if(found) inp.FH.Drho_rho=dval;
        
        parser_read(pfc, "FH: normalize_Dlnrho", ival, found, show_params);
        if(found) inp.FH.normalize_Dlnrho=ival;
        if(inp.FH.normalize_Dlnrho && inp.FH.Drho_rho==0.0) inp.FH.Drho_rho=1.0e-5;
        
        parser_read(pfc, "FH: perturbed heating", ival, found, show_params);
        if(found) inp.FH.perturbed_heating=ival;
        
        parser_read(pfc, "FH: perturbed therm em", ival, found, show_params);
        if(found) inp.FH.perturbed_therm_em=ival;
        
        parser_read(pfc, "FH: perturbed therm sc", ival, found, show_params);
        if(found) inp.FH.perturbed_therm_sc=ival;
        
        parser_read(pfc, "FH: Potential driving", ival, found, show_params);
        if(found) inp.FH.Potential_driving=ival;
        
        parser_read(pfc, "FH: Doppler driving", ival, found, show_params);
        if(found) inp.FH.Doppler_driving=ival;

        parser_read(pfc, "FH: xc treatment", sval, found, show_params);
        if(found) inp.FH.xc_treatment=sval;
        
        parser_read(pfc, "FH: compute delta var", ival, found, show_params);
        if(found) inp.FH.calc_corrs=ival;

        parser_read(pfc, "FH: kinematic corrs", ival, found, show_params);
        if(found) inp.FH.kinematic_corrs=ival;

        parser_read(pfc, "FH: M treatment", sval, found, show_params);
        if(found) inp.FH.M_treatment=sval;

        //==============================================================================================
        // settings for acoustic heating rate computations
        //==============================================================================================
        parser_read(pfc, "FH: damping_lmax", ival, found, show_params);
        if(found) inp.FH.damping_lmax=ival;

        parser_read(pfc, "FH: use_TC_approx", ival, found, show_params);
        if(found) inp.FH.use_TC_approx=ival;
        
        parser_read(pfc, "FH: tag of TransferDB", sval, found, show_params);
        if(found) inp.FH.TDB_tag=sval;

        parser_read(pfc, "FH: dissipation mode", sval, found, show_params);
        if(found) inp.FH.dissipation_mode=sval;

        //==============================================================================================
        // heating modes
        //==============================================================================================
        if(inp.FH.heating_mode=="no_heating")
        {}
        else if(inp.FH.heating_mode=="Gaussian_heating")
        {
            parser_read(pfc, "FH: z_heat", dval, found, show_params);
            if(found) inp.FH.z_heat=dval;
            
            parser_read(pfc, "FH: relative_width_heat", dval, found, show_params);
            if(found) inp.FH.relative_width_heat=dval;
        }
        else if(inp.FH.heating_mode=="Decay_heating")
        {
            parser_read(pfc, "FH: fdm", dval, found, show_params);
            if(found) inp.FH.fdm=dval;
            
            parser_read(pfc, "FH: Gamma_X", dval, found, show_params);
            if(found) inp.FH.Gamma_X=dval;
        }
        else throw_error("convert_entries", "heating_mode " + inp.FH.heating_mode + " not recognized!", 1);
        
        //==============================================================================================
        // source modes
        //==============================================================================================
        if(inp.FH.source_mode=="no_source")
        {}
        else if(inp.FH.source_mode=="Dp_p_conversion")
        {
            parser_read(pfc, "photon-conversion: m_X", dval, found, show_params);
            if(found) inp.FH.m_dp=dval;
            
            parser_read(pfc, "photon-conversion: eps_X", dval, found, show_params);
            if(found) inp.FH.eps_dp=dval;
            
            parser_read(pfc, "photon-conversion: gamma_X", dval, found, show_params);
            if(found) inp.FH.gamma_dp=dval;
            
            //parser_read(pfc, "photon-conversion: zcon_crit", dval, found, show_params);
            //if(found) inp.FH.zcon_crit=dval;
            
            parser_read(pfc, "photon-conversion: Drho_rho_d", dval, found, show_params);
            if(found) inp.FH.Drho_rho_d=dval;

            parser_read(pfc, "photon-conversion: zcon", dval, found, show_params);
            if(found) inp.FH.zcon=dval;

            parser_read(pfc, "photon-conversion: Xe_evol", dval, found, show_params);
            if(found) inp.FH.Xe_evol=dval;

            parser_read(pfc, "FH: relative_width_heat", dval, found, show_params);
            if(found) inp.FH.relative_width_heat=dval;
        }
        else if(inp.FH.source_mode=="Inject_T_shift")
        {
            parser_read(pfc, "FH: z_heat", dval, found, show_params);
            if(found) inp.FH.zcon=dval;

            parser_read(pfc, "FH: relative_width_heat", dval, found, show_params);
            if(found) inp.FH.relative_width_heat=dval;

            parser_read(pfc, "FH: Drho_rho", dval, found, show_params);
            if(found) inp.FH.Drho_rho=dval;
            
            parser_read(pfc, "FH: T injection model", sval, found, show_params);
            if(found) inp.FH.model=sval;

            parser_read(pfc, "FH: T injection beta", dval, found, show_params);
            if(found) inp.FH.beta=dval;
            
            parser_read(pfc, "FH: T injection zstart", dval, found, show_params);
            if(found) inp.FH.zstart=dval;
        }
        else if(inp.FH.source_mode=="Acoustic_heating")
        {}
        else throw_error("convert_entries", "source_mode " + inp.FH.heating_mode + " not recognized!", 1);
        
        //==============================================================================================
        // settings for neutrino and photon hierarchy
        //==============================================================================================
        parser_read(pfc, "FH: include pol", ival, found, show_params);
        if(found) inp.FH.include_pol=ival;
        
        parser_read(pfc, "FH: ell_max_neutrino", ival, found, show_params);
        if(found) inp.FH.ell_max_neutrino=ival;
        
        parser_read(pfc, "FH: ell_max_theta", ival, found, show_params);
        if(found) inp.FH.ell_max_theta=ival;
        
        parser_read(pfc, "FH: ell_max_FH", ival, found, show_params);
        if(found) inp.FH.ell_max_FH=ival;
        
        parser_read(pfc, "FH: pert_mode", sval, found, show_params);
        if(found) inp.FH.pert_mode=sval;
        
        //==============================================================================================
        // modeling of electron fluctuations in anisotropy treatments
        //==============================================================================================
        parser_read(pfc, "FH: delta_e_model", sval, found, show_params);
        if(found) inp.FH.delta_e_model=sval;
        
        parser_read(pfc, "FH: stat_model", sval, found, show_params);
        if(found) inp.FH.stat_model=sval;
        
        parser_read(pfc, "FH: zeta_r", dval, found, show_params);
        if(found) inp.FH.zeta_r=dval;
        
        parser_read(pfc, "FH: Deta_r", dval, found, show_params);
        if(found) inp.FH.Deta_r=dval;
        
        parser_read(pfc, "FH: Deta_r_rs", dval, found, show_params);
        if(found) inp.FH.Deta_r_rs=dval;
        
        parser_read(pfc, "FH: tau_r", dval, found, show_params);
        if(found) inp.FH.tau_r=dval;
        
        parser_read(pfc, "FH: sigma_r", dval, found, show_params);
        if(found) inp.FH.sigma_r=dval;
        
        parser_read(pfc, "FH: gamma", dval, found, show_params);
        if(found) inp.FH.gamma=dval;
        
        parser_read(pfc, "FH: p_max_moments", ival, found, show_params);
        if(found) inp.FH.p_max_moments=ival;
        
        parser_read(pfc, "FH: moment_model", sval, found, show_params);
        if(found) inp.FH.moment_model=sval;
        
        parser_read(pfc, "FH: include_DXe", ival, found, show_params);
        if(found) inp.FH.include_DXe=ival;
        
        //==============================================================================================
        // mode parameters
        //==============================================================================================
        parser_read(pfc, "FH: ksing", dval, found, show_params);
        if(found) inp.FH.ksing=dval;
        
        parser_read(pfc, "FH: kmin", dval, found, show_params);
        if(found) inp.FH.kmin=dval;
        
        parser_read(pfc, "FH: kmax", dval, found, show_params);
        if(found) inp.FH.kmax=dval;
        
        parser_read(pfc, "FH: zstart", dval, found, show_params);
        if(found) inp.FH.zs=dval;
        
        parser_read(pfc, "FH: zend", dval, found, show_params);
        if(found) inp.FH.ze=dval;
        
        parser_read(pfc, "FH: kpts", ival, found, show_params);
        if(found) inp.FH.kpts=ival;
        
        parser_read(pfc, "FH: zpts", ival, found, show_params);
        if(found) inp.FH.zpts=ival;

        parser_read(pfc, "FH: PS_tight_coupling", ival, found, show_params);
        if(found) inp.FH.PS_tight_coupling=ival;
        
        //==============================================================================================
        // output parameters
        //==============================================================================================
        parser_read(pfc, "FH: screen_print", ival, found, show_params);
        if(found) inp.FH.screen_print=ival;
        
        parser_read(pfc, "FH: state_file", ival, found, show_params);
        if(found) inp.FH.state_file=ival;
        
        parser_read(pfc, "FH: spectrum_file", ival, found, show_params);
        if(found) inp.FH.spectrum_file=ival;
        
        parser_read(pfc, "FH: requested outputs", svals, found, show_params);
        if(found) inp.FH.custom_outputs=svals;
    }

    //==============================================================================================
    // cosmological parameters
    //==============================================================================================
    parser_read(pfc, "Reionization model", ival, found, show_params);
    if(found) inp.cosm_pars.Rec.reion_model=ival;

    parser_read(pfc, "Yp", dval, found, show_params);
    if(found) inp.cosm_pars.Yp=dval;

    parser_read(pfc, "T0", dval, found, show_params);
    if(found) inp.cosm_pars.T0=dval;

    parser_read(pfc, "Omega_m", dval, found, show_params);
    if(found) inp.cosm_pars.Omega_m=dval;

    parser_read(pfc, "Omega_b", dval, found, show_params);
    if(found) inp.cosm_pars.Omega_b=dval;

    parser_read(pfc, "Omega_L", dval, found, show_params);
    if(found) inp.cosm_pars.Omega_L=dval;

    parser_read(pfc, "Omega_k", dval, found, show_params);
    if(found) inp.cosm_pars.Omega_k=dval;

    parser_read(pfc, "h100", dval, found, show_params);
    if(found) inp.cosm_pars.h100=dval;

    parser_read(pfc, "omega_b", dval, found, show_params);
    if(found) inp.cosm_pars.Omega_b=dval/(inp.cosm_pars.h100*inp.cosm_pars.h100);

    parser_read(pfc, "omega_cdm", dval, found, show_params);
    if(found) inp.cosm_pars.Omega_m=dval/(inp.cosm_pars.h100*inp.cosm_pars.h100)+inp.cosm_pars.Omega_b;

    parser_read(pfc, "N_eff", dval, found, show_params);
    if(found) inp.cosm_pars.Nnu=dval;

    parser_read(pfc, "Fb", dval, found, show_params);
    if(found) inp.cosm_pars.Fb=dval;

    parser_read(pfc, "sigma_b", dval, found, show_params);
    if(found) inp.cosm_pars.sigma_b=dval;

    //==============================================================================================
    // power spectrum parameters
    //==============================================================================================
    parser_read(pfc, "amplitude of scalar perturbation A0", dval, found, show_params);
    if(found) vars.A0=inp.FH.A0=dval;

    parser_read(pfc, "pivot scale k0", dval, found, show_params);
    if(found) vars.k0=inp.FH.k0=dval;

    parser_read(pfc, "spectral index nS", dval, found, show_params);
    if(found) vars.nS=inp.FH.nS=dval;

    parser_read(pfc, "running of spectral index nrun", dval, found, show_params);
    if(found) vars.nrun=inp.FH.nrun=dval;

    parser_read(pfc, "tensor to scalar ratio r", dval, found, show_params);
    if(found) inp.FH.r=dval;

    parser_read(pfc, "tensor to scalar index nT", dval, found, show_params);
    if(found) inp.FH.nT=dval;

    parser_read(pfc, "curvature PS model M", sval, found, show_params);
    if(found) inp.FH.PS_model=sval;

    parser_read(pfc, "curvature PS model kp", dval, found, show_params);
    if(found) inp.FH.kp=dval;

    parser_read(pfc, "curvature PS model Ap", dval, found, show_params);
    if(found) inp.FH.Ap=dval;

    parser_read(pfc, "curvature PS model np", dval, found, show_params);
    if(found) inp.FH.np=dval;

    parser_read(pfc, "curvature PS model kc", dval, found, show_params);
    if(found) inp.FH.kc=dval;

    parser_read(pfc, "curvature PS model fNL", dval, found, show_params);
    if(found) inp.FH.fNL=dval;

    //==============================================================================================
    // frequency grid setup and solver settings
    //==============================================================================================
    parser_read(pfc, "npts", ival, found, show_params);
    if(found) inp.SPDE_pars.npts=ival;

    parser_read(pfc, "zstart", dval, found, show_params);
    if(found) inp.SPDE_pars.zs=dval;

    parser_read(pfc, "zend", dval, found, show_params);
    if(found) inp.SPDE_pars.ze=dval;

    parser_read(pfc, "zlate", dval, found, show_params);
    if(found) inp.SPDE_pars.zlate=vars.zlate=dval;

    parser_read(pfc, "xmin", dval, found, show_params);
    if(found) inp.SPDE_pars.xmin=dval;

    parser_read(pfc, "xmax", dval, found, show_params);
    if(found) inp.SPDE_pars.xmax=dval;

    parser_read(pfc, "Heating mode", ival, found, show_params);
    if(found) vars.heating_mode=ival;

    //---------------------------------------------------------------------------------------------
    // common settings for PDE problem
    //---------------------------------------------------------------------------------------------
    parser_read(pfc, "include Hubble cooling", ival, found, show_params);
    if(found) vars.include_Hubble=ival;

    parser_read(pfc, "emission/absorption mode", ival, found, show_params);
    if(found) vars.emission_mode=ival;

    parser_read(pfc, "switch off CMB background", ival, found, show_params);
    if(found) vars.exclude_CMB=(bool)ival;

    parser_read(pfc, "include Lyc absorption", ival, found, show_params);
    if(found) vars.include_Lyc_absorption=(bool)ival;

    parser_read(pfc, "evolve Xe", ival, found, show_params);
    if(found) vars.evolve_Xe=(bool)ival;

    parser_read(pfc, "include collisions", ival, found, show_params);
    if(found) vars.include_collisions=ival;

    parser_read(pfc, "solve DC emission integral", ival, found, show_params);
    if(found) vars.solve_Idc_integral=ival;

    parser_read(pfc, "branching ratios", sval, found, show_params);
    if(found) vars.branching_ratios=sval;
        
    parser_read(pfc, "solver selection", sval, found, show_params);
    if(found) inp.SPDE_pars.solver=sval;
    if(!(inp.SPDE_pars.solver=="PDE" ||
         inp.SPDE_pars.solver=="PDE-non-linear" ||
         inp.SPDE_pars.solver=="exact" ||
         inp.SPDE_pars.solver=="exact-Msc") )
        throw_error("read_startup_data_parser", "solver selection not available", 1);

    parser_read(pfc, "solver setup", sval, found, show_params);
    if(found) inp.SPDE_pars.setup=sval;
    if(!(inp.SPDE_pars.setup=="single" ||
         inp.SPDE_pars.setup=="PDE_treatments" ||
         inp.SPDE_pars.setup=="PDE_lin_nonlin" ||
         inp.SPDE_pars.setup=="PDE_kernel" ||
         inp.SPDE_pars.setup=="convergence") )
        throw_error("read_startup_data_parser", "solver setup not available", 1);

    //---------------------------------------------------------------------------------------------
    // runmode specific variables
    //---------------------------------------------------------------------------------------------
    if(inp.runmode.compare(0, 7, "default")==0)
    {
        //-----------------------------------------------------------------------------------------
        // important solver settings (for experts).
        //-----------------------------------------------------------------------------------------
        parser_read(pfc, "solver do T shift", ival, found, show_params);
        if(found) inp.SPDE_pars.RP.do_temperature_shift=ival;

        parser_read(pfc, "solver T shift eps T", dval, found, show_params);
        if(found) inp.SPDE_pars.RP.eps_thresh=dval;

        parser_read(pfc, "solver T shift eps dis", dval, found, show_params);
        if(found) inp.SPDE_pars.RP.eps_dis=dval;

        parser_read(pfc, "solver careful initial part", ival, found, show_params);
        if(found) inp.SPDE_pars.RP.do_fine_start=ival;

        parser_read(pfc, "solver overshooting", ival, found, show_params);
        if(found) inp.SPDE_pars.RP.overshoot=ival;

        //-----------------------------------------------------------------------------------------
        // annihilation cases
        //-----------------------------------------------------------------------------------------
        if(vars.heating_mode==1)
        {
            parser_read(pfc, "f_ann", dval, found, show_params);
            if(found) vars.f_ann=dval;
        }

        //-----------------------------------------------------------------------------------------
        // decaying particle cases
        //-----------------------------------------------------------------------------------------
        if(vars.heating_mode==2)
        {
            parser_read(pfc, "f_X", dval, found, show_params);
            if(found) vars.f_X=dval;

            parser_read(pfc, "z_X", dval, found, show_params);
            if(found) vars.z_X=dval;

            parser_read(pfc, "decay: include Hubble change", ival, found, show_params);
            if(found) vars.include_hubble_change=ival;

            parser_read(pfc, "decay: Drho/rho_CMB", dval, found, show_params);
            if(found) { vars.f_X=vars.z_X; vars.Drho_rho=dval; }
            else
            {
                parser_read(pfc, "decay: Drho/rho_initial", dval, found, show_params);
                if(found) { vars.f_X=vars.z_X; vars.Drho_rho=dval/(1.0+dval); }
            }
        }

        //-----------------------------------------------------------------------------------------
        // delta-function energy release around heating redshift z_h (in time)
        //-----------------------------------------------------------------------------------------
        if(vars.heating_mode==3)
        {
            parser_read(pfc, "f_h", dval, found, show_params);
            if(found) vars.f_h=dval;

            parser_read(pfc, "z_h", dval, found, show_params);
            if(found) vars.z_h=dval;

            parser_read(pfc, "delta: variable", sval, found, show_params);
            if(found) vars.variable_h=sval;
        }

        //-----------------------------------------------------------------------------------------
        // acoustic heating cases using approximations
        //-----------------------------------------------------------------------------------------
        if(vars.heating_mode==4)
        {
            parser_read(pfc, "amplitude of scalar perturbation A0", dval, found, show_params);
            if(found) vars.A0=dval;

            parser_read(pfc, "pivot scale k0", dval, found, show_params);
            if(found) vars.k0=dval;

            parser_read(pfc, "spectral index nS", dval, found, show_params);
            if(found) vars.nS=dval;

            parser_read(pfc, "running of spectral index nrun", dval, found, show_params);
            if(found) vars.nrun=dval;

            parser_read(pfc, "treatment", sval, found, show_params);
            if(found) vars.treatment=sval;
        }

        //-----------------------------------------------------------------------------------------
        // file for external heating rate
        //-----------------------------------------------------------------------------------------
        if(vars.heating_mode==5)
        {
            parser_read(pfc, "file with heating rate", sval, found, show_params);
            if(found) vars.heating_file_name=sval;
        }

        //-----------------------------------------------------------------------------------------
        // constant initialization for mu
        //-----------------------------------------------------------------------------------------
        if(vars.heating_mode==6)
        {
            parser_read(pfc, "initial mu-parameter", dval, found, show_params);
            if(found) vars.mu_in=dval;
        }

        //-----------------------------------------------------------------------------------------
        // photon injection problems
        //-----------------------------------------------------------------------------------------
        if(vars.heating_mode==7)
        {
            parser_read(pfc, "injection frequency xinj", dval, found, show_params);
            if(found) vars.xinj=dval;

            parser_read(pfc, "fractional DN/N around xinj", dval, found, show_params);
            if(found) vars.DN_N=dval;
        }

        //-----------------------------------------------------------------------------------------
        // soft emission + heat problem setup
        //-----------------------------------------------------------------------------------------
        if(vars.heating_mode==8)
        {
            parser_read(pfc, "soft emission: model", sval, found, show_params);
            if(found) vars.SEpars.model=sval;
            
            parser_read(pfc, "soft emission: emission model", sval, found, show_params);
            if(found) vars.SEpars.emission_model=sval;

            parser_read(pfc, "soft emission: cutoff frequency xinj0", dval, found, show_params);
            if(found) vars.SEpars.xinj=dval;

            parser_read(pfc, "soft emission: fdm", dval, found, show_params);
            if(found) vars.SEpars.fdm=dval;

            if(vars.SEpars.fdm<=0.0)
            {
                parser_read(pfc, "soft emission: Drho_rho", dval, found, show_params);
                if(found) vars.SEpars.Drho_rho=dval;
            }

            parser_read(pfc, "soft emission: eps_soft", dval, found, show_params);
            if(found) vars.SEpars.eps_soft=dval;

            parser_read(pfc, "soft emission: gamma", dval, found, show_params);
            if(found) vars.SEpars.gamma=dval;

            parser_read(pfc, "soft emission: ion-exc-heat", ival, found, show_params);
            if(found) vars.SEpars.ion_exc_heat=ival;

            if(vars.SEpars.gamma>=4.0)
                throw_error("read_startup_data_parser", "soft emission gamma > 4", 1);
            
            if(vars.SEpars.model=="decay")
            {
                parser_read(pfc, "soft emission: Gamma_inj", dval, found, show_params);
                if(found) vars.SEpars.Gamma_inj=dval;
            }

            if(vars.SEpars.model=="power")
            {
                parser_read(pfc, "soft emission: f(z) power-law index", dval, found, show_params);
                if(found) vars.SEpars.power=dval;
            }
                
            if(vars.SEpars.model=="single")
            {
                parser_read(pfc, "soft emission: f(z) zinj", dval, found, show_params);
                if(found)
                {
                    vars.SEpars.zinj=dval;
                    vars.z_h=dval; // to make the energy integrals more accurate
                    vars.f_h=vars.SEpars.Drho_rho;
                }
            }
            
            if(vars.SEpars.emission_model=="M2") vars.SEpars.xinj=1.0;
        }

        //-----------------------------------------------------------------------------------------
        // Cosmic string
        //-----------------------------------------------------------------------------------------
        if(vars.heating_mode==9)
        {
            parser_read(pfc, "cosmic-string: Gmu", dval, found, show_params);
            if(found) vars.CSpars.Gmu=dval;

            parser_read(pfc, "cosmic-string: cur", dval, found, show_params);
            if(found) vars.CSpars.cur=dval;

            parser_read(pfc, "cosmic-string: alpha", dval, found, show_params);
            if(found) vars.CSpars.alpha=dval;

            parser_read(pfc, "cosmic-string: gamma_grav", dval, found, show_params);
            if(found) vars.CSpars.gamma_grav=dval;

            parser_read(pfc, "cosmic-string: gamma_gamma", dval, found, show_params);
            if(found) vars.CSpars.gamma_gamma=dval;
            
            parser_read(pfc, "cosmic-string: add_matter_CS", ival, found, show_params);
            if(found) vars.CSpars.add_matter_CS=ival;
            
            parser_read(pfc, "cosmic-string: ion-exc-heat", ival, found, show_params);
            if(found) vars.CSpars.ion_exc_heat=ival;
        }

        //-----------------------------------------------------------------------------------------
        // photon conversion
        //-----------------------------------------------------------------------------------------
        if(vars.heating_mode==10)
        {
            vars.PCpars.verbosity=vars.PCpars_m.verbosity=inp.verbosity;

            parser_read(pfc, "photon-conversion: case", sval, found, show_params);
            if(found) vars.PCpars.con_case=vars.PCpars_m.con_case=sval;

            parser_read(pfc, "photon-conversion: m_X", dval, found, show_params);
            if(found) vars.PCpars.m_X=vars.PCpars_m.m_X=dval;

            parser_read(pfc, "photon-conversion: eps_X", dval, found, show_params);
            if(found) vars.PCpars.eps_X=vars.PCpars_m.eps_X=dval;

            parser_read(pfc, "photon-conversion: gamma_X", dval, found, show_params);
            if(found) vars.PCpars.gamma_X=vars.PCpars_m.gamma_X=dval;

            parser_read(pfc, "photon-conversion: zcon_crit", dval, found, show_params);
            if(found) vars.PCpars_m.zcon_crit=dval;

            parser_read(pfc, "photon-conversion: shift G2", ival, found, show_params);
            if(found) vars.PCpars_m.shift_G2=(bool)ival;
        }
    }

    //---------------------------------------------------------------------------------------------
    // atomic transition physics
    //---------------------------------------------------------------------------------------------
    parser_read(pfc, "atomic trans: include Atomic emission terms", ival, found, show_params);
    if(found) vars.include_Atomic_Source_term=ival;

    if(vars.include_Atomic_Source_term)
    {
        parser_read(pfc, "atomic trans: Atomic frequency points", ival, found, show_params);
        if(found) vars.nptsx=ival;

        parser_read(pfc, "atomic trans: number of Shells", ival, found, show_params);
        if(found) vars.nShells=ival;

        parser_read(pfc, "atomic trans: include bound-bound transitions", ival, found, show_params);
        if(found) vars.bb_trans=ival;

        parser_read(pfc, "atomic trans: include free-bound transitions", ival, found, show_params);
        if(found) vars.fb_trans=ival;

        parser_read(pfc, "atomic trans: include helium II", ival, found, show_params);
        if(found) vars.include_HeII=(bool)ival;
    }

    //---------------------------------------------------------------------------------------------
    // parameters for photon injection from decaying particles [added Boris Bolliet, May 2018]
    //---------------------------------------------------------------------------------------------
    parser_read(pfc, "include photon injection from decaying particle", ival, found, show_params);
    if(found) vars.include_photon_injection_decay=ival;

    if(vars.include_photon_injection_decay)
    {
        parser_read(pfc, "photon injection: f_dec", dval, found, show_params);
        if(found) vars.PIpars.f_dec=dval;

        if(vars.PIpars.f_dec==0.0)
        {
            parser_read(pfc, "photon injection: DN_N_dec", dval, found, show_params);
            if(found) vars.PIpars.DN_N=dval;

            if(vars.PIpars.DN_N==0.0)
            {
                parser_read(pfc, "photon injection: Drho_rho_dec", dval, found, show_params);
                if(found) vars.PIpars.Drho_rho=dval;
            }
        }

        parser_read(pfc, "photon injection: x_dec", dval, found, show_params);
        if(found) vars.PIpars.x_dec=dval;

        parser_read(pfc, "photon injection: mX_dec_in_eV", dval, found, show_params);
        if(found) vars.PIpars.x_dec=dval/(2.0*inp.cosm_pars.T0*const_kB/const_e);

        parser_read(pfc, "photon injection: Gamma_dec", dval, found, show_params);
        if(found) vars.PIpars.Gamma_dec=dval;

        parser_read(pfc, "photon injection: sig_dec", dval, found, show_params);
        if(found) vars.PIpars.sig_dec=dval;

        parser_read(pfc, "photon injection: HFdens", ival, found, show_params);
        if(found) vars.HFdens=ival;

        parser_read(pfc, "photon injection: energy norm", ival, found, show_params);
        if(found) vars.pi_energy_norm=ival;

        parser_read(pfc, "photon injection: stimulated", ival, found, show_params);
        if(found) vars.PIpars.stim=(bool)ival;
    }

    //==============================================================================================
    // energy injection Greens function mode
    //==============================================================================================
    if(inp.runmode=="Greens")
    {
        parser_read(pfc, "Greens: number of z points", ival, found, show_params);
        if(found) inp.Greens.nz=ival;

        parser_read(pfc, "Greens: upper heating redshift", dval, found, show_params);
        if(found) inp.Greens.zup=dval;

        parser_read(pfc, "Greens: lower heating redshift", dval, found, show_params);
        if(found) inp.Greens.zlow=dval;

        parser_read(pfc, "Greens: run ending redshift", dval, found, show_params);
        if(found) inp.Greens.zend=dval;

        parser_read(pfc, "Greens: Drho/rho", dval, found, show_params);
        if(found) inp.Greens.Drho_rho=dval;
    }

    //-----------------------------------------------------------------------------------------
    // photon injection problems
    //-----------------------------------------------------------------------------------------
    if(inp.runmode=="Greens-nu" || inp.runmode=="Greens-nu-z")
    {
        parser_read(pfc, "injection frequency xinj", dval, found, show_params);
        if(found) vars.xinj=dval;

        parser_read(pfc, "fractional DN/N around xinj", dval, found, show_params);
        if(found) vars.DN_N=dval;
    }

    //==============================================================================================
    // visibility function mode
    //==============================================================================================
    if(inp.runmode=="visibility")
    {
        parser_read(pfc, "visibility: scenario", sval, found, show_params);
        if(found) inp.Vis.scenario=sval;

        parser_read(pfc, "visibility: number of z points", ival, found, show_params);
        if(found) inp.Vis.nz=ival;

        parser_read(pfc, "visibility: upper heating redshift", dval, found, show_params);
        if(found) inp.Vis.zup=dval;

        parser_read(pfc, "visibility: lower heating redshift", dval, found, show_params);
        if(found) inp.Vis.zlow=dval;

        parser_read(pfc, "visibility: run ending redshift", dval, found, show_params);
        if(found) inp.Vis.zend=dval;

        parser_read(pfc, "visibility: Drho/rho", dval, found, show_params);
        if(found) inp.Vis.Drho_rho=dval;

        parser_read(pfc, "visibility: include Hubble change", ival, found, show_params);
        if(found) vars.include_hubble_change=ival;
    }

    //==============================================================================================
    // Global 21cm signal modelling (JDMOD)
    //==============================================================================================
    parser_read(pfc, "Model 21cm signal", ival, found, show_params);
    if(found) inp.P21cm.model_21cm=(bool)ival;

    //Throwing error if reionization model 1 or 2 is selected
    if(inp.P21cm.model_21cm && (inp.cosm_pars.Rec.reion_model == 1
                             || inp.cosm_pars.Rec.reion_model == 2))
        throw_error("read_parameter_file","Reionization model =/= 3 or 4",1);

    if(inp.cosm_pars.Rec.reion_model==3 || inp.cosm_pars.Rec.reion_model==4)
    {
        inp.P21cm.reion = true;

        parser_read(pfc, "21cm modelling: f_star", dval, found, show_params);
        if(found) inp.P21cm.f_star=dval;

        parser_read(pfc, "21cm modelling: N_ion", dval, found, show_params);
        if(found) inp.P21cm.N_ion=dval;

        parser_read(pfc, "21cm modelling: f_esc", dval, found, show_params);
        if(found) inp.P21cm.f_esc=dval;

        parser_read(pfc, "21cm modelling: f_X", dval, found, show_params);
        if(found) inp.P21cm.f_X=dval;

        parser_read(pfc, "21cm modelling: f_alpha", dval, found, show_params);
        if(found) inp.P21cm.f_alpha=dval;

    }

    set_21cm_parameters(inp.P21cm); //Setting 21cm parameters global variable here

    //==============================================================================================
    // Settings for batch & loop modes
    //==============================================================================================
    parser_read(pfc, "batch: pname", sval, found, show_params);
    if(found) inp.batch.pname=sval;

    parser_read_fullstring(pfc, "batch: pcallid", sval, found, show_params);
    if(found) inp.batch.pcallid=sval;

    parser_read(pfc, "batch: pmin", dval, found, show_params);
    if(found) inp.batch.pmin=dval;

    parser_read(pfc, "batch: pmax", dval, found, show_params);
    if(found) inp.batch.pmax=dval;

    parser_read(pfc, "batch: np", ival, found, show_params);
    if(found) inp.batch.np=ival;

    parser_read(pfc, "batch: logscaling", ival, found, show_params);
    if(found) inp.batch.logscaling=ival;

    parser_read(pfc, "batch: pvals", dvals, found, show_params);
    if(found) inp.batch.pvals=dvals;

    parser_read(pfc, "batch: chunk", ival, found, show_params);
    if(found) inp.batch.chunk=ival;
    else inp.batch.chunk=(inp.batch.pvals.size()==0 ? inp.batch.np : inp.batch.pvals.size());

    parser_read(pfc, "batch: NUM_threads", ival, found, show_params);
    if(found) inp.batch.NUM_threads=ival;

    inp.batch.check();

    //==============================================================================================
    parser_read(pfc, "loop: pname", sval, found, show_params);
    if(found) inp.loop.pname=sval;

    parser_read_fullstring(pfc, "loop: pcallid", sval, found, show_params);
    if(found) inp.loop.pcallid=sval;

    parser_read(pfc, "loop: pmin", dval, found, show_params);
    if(found) inp.loop.pmin=dval;

    parser_read(pfc, "loop: pmax", dval, found, show_params);
    if(found) inp.loop.pmax=dval;

    parser_read(pfc, "loop: np", ival, found, show_params);
    if(found) inp.loop.np=ival;

    parser_read(pfc, "loop: logscaling", ival, found, show_params);
    if(found) inp.loop.logscaling=ival;

    parser_read(pfc, "loop: fixed pname", sval, found, show_params);
    if(found) inp.loop.fixed_pname=sval;

    parser_read(pfc, "loop: fixed val", dval, found, show_params);
    if(found) inp.loop.fixed_pval=dval;

    parser_read(pfc, "loop: pvals", dvals, found, show_params);
    if(found) inp.loop.pvals=dvals;
    
    inp.loop.check();

    //==============================================================================================
    // Settings for output
    //==============================================================================================
    parser_read(pfc, "write output", ival, found, show_params);
    if(found) inp.SPDE_pars.write_outputs=ival;

    parser_read(pfc, "special outputs", sval, found, show_params);
    if(found) inp.SPDE_pars.special_outputs=sval;

    parser_read(pfc, "path for output", sval, found, show_params);
    if(found) inp.SPDE_pars.path=inp.path=sval;

    parser_read(pfc, "addition to filename at end", sval, found, show_params);
    if(found) inp.SPDE_pars.addname=inp.addname=sval;

    //==============================================================================================
    // Settings for Grace output et al.
    //==============================================================================================
#ifdef GRACE_DEFINED
    parser_read(pfc, "show video", ival, found, show_params);
    if(found) inp.SPDE_pars.Grace_video=ival;

    if(inp.SPDE_pars.Grace_video)
    {
        parser_read(pfc, "save files from video", ival, found, show_params);
        if(found) inp.SPDE_pars.Grace_file_save=ival;

        parser_read(pfc, "save JPEG from video", ival, found, show_params);
        if(found) inp.SPDE_pars.Grace_JPEG_save=ival;

        parser_read(pfc, "Grace: plot type", sval, found, show_params);
        if(found) inp.SPDE_pars.Grace_print_sel=sval;

        if(!(inp.SPDE_pars.Grace_print_sel=="DIx" || inp.SPDE_pars.Grace_print_sel=="Ix"))
            throw_error("read_startup_data_parser", "Plot type not available", 14);
    }
#endif

    //==============================================================================================
    // create directories if they do not exist
    //==============================================================================================
    if(inp.SPDE_pars.write_outputs<1) inp.SPDE_pars.Grace_file_save=inp.SPDE_pars.Grace_JPEG_save=0;

    bool dir_message=(inp.verbosity>1 ? 1 : 0);
    if(inp.SPDE_pars.write_outputs>0)
        create_directory_if_it_does_not_exist(inp.path, dir_message);

    return;
}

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
void read_startup_data_parser(string filename, Parameters_from_initfile &inp)
{
    //==============================================================================================
    // open parameter file
    //==============================================================================================
    inp.parameter_file=filename;
    file_content pfc;
    parser_read_file(filename, pfc, 0);

    bool show_params=(inp.verbosity>0 ? 1 : 0);
    convert_entries(pfc, inp, show_params);

    //==============================================================================================
    // cleanup
    //==============================================================================================
    parser_free(pfc);
}

//==================================================================================================
//==================================================================================================
