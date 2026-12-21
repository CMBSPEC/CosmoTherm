// Author: Jens Chluba
// Contributors: Bryce Cyr

//==================================================================================================
// The native solver and the Python interface use the same emission settings.
//==================================================================================================
string initial_def_PDE_vars::emission_mode_error() const
{
    if(emission_mode>5) return "Unknown emission/absorption mode. Choose 0 to 5 or a negative value to switch off emission.";
    if(emission_mode!=5) return "";

    if(DCpack_treatment=="gould" || DCpack_treatment=="full")
        return "DCpack: treatment = "+DCpack_treatment+" is recognized, but its thermalization solver "
               "implementation is pending. Use DC-equivalent, emissivity_only or emissivity_Y.";
    if(!DCpack_equivalent() && !DCpack_uses_TC())
        return "Unknown DCpack: treatment = "+DCpack_treatment+". Choose DC-equivalent, emissivity_only "
               "or emissivity_Y. Solver support for gould and full is pending.";

#ifndef COSMOTHERM_HAS_DCPACK
    return "Mode 5 requires DCpack. Run 'make DCpack' and rebuild CosmoTherm or reinstall the Python interface.";
#else
    return "";
#endif
}

//==================================================================================================
// setup for frequecy-dependent functions to improve performance
//==================================================================================================
void initialze_PDE_def_vars_x(vars_PDE_def &DEF, const vector<double> &xa, bool show_mess)
{
    const string error=DEF.inputs.initial.emission_mode_error();
    if(!error.empty()) throw_error("initialze_PDE_def_vars_x", error);
    if(DEF.inputs.initial.emission_mode<0) DEF.runflags.emission=0;

    if(show_mess) cout << " initialze_PDE_def_vars_x:: entering x-dependent setup." << endl;

    //==============================================================================================
    // set exp(-x) and n_lp(x) etc
    //==============================================================================================
    Frequency_functions_on_grid F(xa, DEF.inputs.initial.exclude_CMB);
    DEF.Fx=F;

    //==============================================================================================
    // add Ci, Di for matter-photon emission processes to handle derivatives and integrals better
    //==============================================================================================
    int nx=xa.size();
    DEF.Asc.resize(nx, 0.0); DEF.Bsc.resize(nx, 0.0);
    DEF.Csc.resize(nx, 0.0); DEF.Dsc.resize(nx, 0.0);
    DEF.Esc.resize(nx, 0.0); DEF.Fsc.resize(nx, 0.0);  // for non-linear terms [SKA]
    DEF.fsc.resize(nx, 0.0);
    DEF.Gdc.resize(nx, 0.0); DEF.Gbr.resize(nx, 0.0); DEF.Gtot.resize(nx, 0.0);
    DEF.DCpack_Th_g=-1.0;  // A new grid needs a new emissivity even at the same temperature.
    DEF.Cem.resize(nx, 0.0); DEF.Dem.resize(nx, 0.0);
    DEF.dCem_drho.resize(nx, 0.0); DEF.dDem_drho.resize(nx, 0.0);
    DEF.dCem_dXi.resize(nx, 0.0); DEF.dDem_dXi.resize(nx, 0.0);
    DEF.dCemtemp.resize(nx, 0.0); DEF.dDemtemp.resize(nx, 0.0);
    // external source terms;
    DEF.Csrc.resize(nx, 0.0);
    DEF.Dsrc.resize(nx, 0.0);

    //==============================================================================================
    // BR, DC and Ly-c emission
    //==============================================================================================
    DEF.Cx_HI1s.resize(nx, 0.0);
    DEF.Cx_HeI1s.resize(nx, 0.0);
    DEF.Cx_HeII1s.resize(nx, 0.0);

    DEF.Dx_HI1s.resize(nx, 0.0);
    DEF.Dx_HeI1s.resize(nx, 0.0);
    DEF.Dx_HeII1s.resize(nx, 0.0);

    DEF.dCx_HI1s_Drho.resize(nx, 0.0);
    DEF.dCx_HeI1s_Drho.resize(nx, 0.0);
    DEF.dCx_HeII1s_Drho.resize(nx, 0.0);

    DEF.dDx_HI1s_Drho.resize(nx, 0.0);
    DEF.dDx_HeI1s_Drho.resize(nx, 0.0);
    DEF.dDx_HeII1s_Drho.resize(nx, 0.0);

    return;
}

//==================================================================================================
void compute_derived_vars_and_update_settings(double zs, double ze,
                                              double &Drho_rho,
                                              Cosmos &cosm,
                                              inputs_def_PDE &startup,
                                              double xmin, vector<double> &xarr)
{
    //==============================================================================================
    // general parameters
    //==============================================================================================
    initial_def_PDE_vars &inpI=startup.initial;
    int heating_mode=inpI.heating_mode;

    // some useful general information
    startup.derived.t_cosmic_in=cosm.t(zs);
    startup.derived.t_cosmic_end=cosm.t(ze);

    //==============================================================================================
    // computing derived parameters (as required) and converting variables
    //==============================================================================================
    // annihilation case
    //----------------------------------------------------------------------------------------------
    if(heating_mode==1) { }

    //----------------------------------------------------------------------------------------------
    // decaying particle parameters
    //----------------------------------------------------------------------------------------------
    else if(heating_mode==2)
    {
        if(inpI.f_X==0 || inpI.z_X <= 0.0)
        {
            cerr << " compute_derived_vars_and_update_settings::check decay parameters "
                 << " f_X = " << inpI.f_X << " z_X = " << inpI.z_X << endl;
            exit(1);
        }

        startup.derived.t_X=cosm.t(inpI.z_X);
        startup.derived.Gamma_X=1.0/startup.derived.t_X;
    }

    //----------------------------------------------------------------------------------------------
    // delta-function energy injection cases in time or redshift
    //----------------------------------------------------------------------------------------------
    else if(heating_mode==3)
    {
        if(inpI.f_h<=0 || inpI.z_h <= 0.0)
            throw_error("compute_derived_vars_and_update_settings", "set parameters", 1);
            
        if(inpI.variable_h=="time")
        {
            startup.derived.t_h=cosm.t(inpI.z_h);
            startup.derived.sig_h=0.025*startup.derived.t_h;
            startup.derived.dz_h=fabs(sqrt(2.4e+19/(startup.derived.t_h-startup.derived.sig_h))-inpI.z_h);
        }
        else if(inpI.variable_h=="redshift")
        {
            startup.derived.t_h=cosm.t(inpI.z_h);
            startup.derived.sig_h=0.001*inpI.z_h;
            startup.derived.dz_h=startup.derived.sig_h;
        }
        else throw_error("compute_derived_vars_and_update_settings", "time variable unknown", 1);
    }
        
    //----------------------------------------------------------------------------------------------
    // acoustic heating using CKS 2012 approximation for heating rate
    //----------------------------------------------------------------------------------------------
    else if(heating_mode==4) { }

    //----------------------------------------------------------------------------------------------
    // loaded external heating function. No setting required here
    //----------------------------------------------------------------------------------------------
    if(heating_mode==5) { }

    //----------------------------------------------------------------------------------------------
    // constant initial mu case. No extra heating after initial moment
    //----------------------------------------------------------------------------------------------
    if(heating_mode==6){ Drho_rho=inpI.mu_in/1.401; }

    //----------------------------------------------------------------------------------------------
    // for delta-function in N_nu
    //----------------------------------------------------------------------------------------------
    if(heating_mode==7)
    {
        // to keep constant height in DT rescale...
        if(inpI.DN_N<0) startup.initial.DN_N*=-pow(inpI.xinj, 2);
        // -->
        startup.derived.sig_inj=0.01*inpI.xinj;
        Drho_rho=G21_Int_pl/G31_Int_pl*inpI.xinj*inpI.DN_N;

        cout << " N-injection parameters: xinj= " << inpI.xinj
             << " DN/N= " << inpI.DN_N << " Drho/rho= " << Drho_rho << endl;
    }

    //----------------------------------------------------------------------------------------------
    // for soft emission + heating setup
    //----------------------------------------------------------------------------------------------
    if(heating_mode==8)
    {
        // the integrals all come from Ncdm / rho_CMB * f(z) ~ f(z)/(1+z)
        double Ir=1.0;
        // f(z) = Gamma exp(-Gamma t) /(1+z)
        if(inpI.SEpars.model=="decay") Ir=cosm.Drho_rho_dec_int(inpI.SEpars.Gamma_inj, ze);
        // f(z) = (1+z)^pow / (1+z)
        else if(inpI.SEpars.model=="power") Ir=cosm.E_Int(zs, ze, inpI.SEpars.power-1);
        // f(z) = Gaussian(z, zinj)/(1+z);
        else if(inpI.SEpars.model=="single") Ir=pow(1.0+inpI.SEpars.zinj, -1)*(-cosm.dt_dz(inpI.SEpars.zinj));

        inpI.SEpars.set_params(Ir, cosm.Get_O_DM()/cosm.Get_O_g());
        
        // copy some of the parameters
        inpI.xinj=inpI.SEpars.xinj;
        inpI.Drho_rho=inpI.SEpars.Drho_rho;
        Drho_rho=inpI.Drho_rho;
        //
        startup.derived.finj=inpI.SEpars.finj_N;
        startup.derived.f_dm=inpI.SEpars.fdm;
        //
        if(inpI.SEpars.model=="single")
        {
            startup.derived.t_h=cosm.t(inpI.z_h);
            startup.derived.sig_h=0.01*inpI.z_h;
            startup.derived.dz_h=startup.derived.sig_h;
        }
    }

    //----------------------------------------------------------------------------------------------
    // cosmic strings
    //----------------------------------------------------------------------------------------------
    if(heating_mode==9) inpI.CSpars.set_params();

    //----------------------------------------------------------------------------------------------
    // photon conversion
    //----------------------------------------------------------------------------------------------
    if(heating_mode==10)
    {
        string lpath="./Dark-photon-Figures/";

        if(inpI.PCpars.zcon>=inpI.PCpars_m.zcon_crit)
        {
            inpI.PCpars.set_params(inpI.PCpars.zcon, cosm);
            if(inpI.PCpars.verbosity>=0) inpI.PCpars.show();

            // maximal conversion redshift
            inpI.zcon_max=inpI.zcon_min=inpI.PCpars.zcon;

            // to get proper initial condition [cases are handled inside class]
            Drho_rho=inpI.PCpars.Drho_rho/(1.0+inpI.PCpars.Drho_rho); // Drho/rho|in --> Drho/rho|CMB

            // some checks
            //cout << inpI.PCpars.DTin_TCMB() << " " << Drho_rho << " " << inpI.PCpars.Drho_rho << endl;
            //cout << (1.0+inpI.PCpars.DTin_TCMB())*pow(1.0+inpI.PCpars.Drho_rho, 0.25) << endl;
            //wait_f_r();

            //inpI.PCpars.output_Px(lpath, 1.0e-8, 1.0e+2, 300);
            //inpI.PCpars.output_Drho_DN_int(lpath, 1.0e-8, 10.0, 200);
            //inpI.PCpars.output_Initial_condition(lpath, 1.0e-3, 1.0e+4, 300);
            //exit(1);
        }
        else
        {
            //vector<double> xa={0.001, 0.01, 0.1, 1.0, 5.0, 10.0, 100.0}; xarr=xa;
            //vector<double> xa;
            //init_xarr(1.0e-4, 1.0e+4, xa, 200, 1, 0); xarr=xa;
            
            inpI.PCpars_m.set_params(xarr, cosm);
            if(inpI.PCpars_m.verbosity>=0) inpI.PCpars_m.show();
            
            // maximal conversion redshift
            inpI.zcon_max=inpI.PCpars_m.zcon_max;
            inpI.zcon_min=inpI.PCpars_m.zcon_min;

            // assume initial temperature change is small (definitely ok for early times)
            Drho_rho=0.0;
            
            inpI.PCpars_m.output_dtau_con_dz(lpath, 1.0, 1.0e+5);
            inpI.PCpars_m.output_Px(lpath);
            inpI.PCpars_m.output_approx_solution(lpath);
            //exit(1);
        }

        // some general outputs
        //output_PC_gamma_functions(lpath, 1.0e-5, 1.0e+3, 500, inpI.PCpars.con_case);
        //output_epsilon_for_const_Drho_rho(lpath, cosm, inpI.PCpars.con_case);
        //output_epsilon_for_const_gamma(lpath, cosm, inpI.PCpars.con_case);
        //output_DT_TCMB_const_epsilon(lpath, cosm, inpI.PCpars.con_case);
        //output_epsilon_for_const_TCMB(lpath, cosm, inpI.PCpars.con_case);
        //output_limits_m_X(lpath, cosm, inpI.PCpars.con_case); // constraint Fig of axion paper
        //output_Px_var_m(lpath, cosm, inpI.PCpars.con_case);   // Fig. 8 of axion paper
        
        //output_x_gamma_crit(lpath+"x_gamma_crit.dat", cosm);
        //output_m_X(lpath+"m_X_zcon.dat", cosm);
        //output_m2_dp(lpath+"m2_dp_zcon.dat", cosm);
        //output_zcon_x(lpath, cosm);
        //exit(1);
    }

    //----------------------------------------------------------------------------------------------
    // photon injection for decaying particles
    //----------------------------------------------------------------------------------------------
    if(startup.initial.include_photon_injection_decay)
    {
        double G2 = G21_Int_pl, G3 = G31_Int_pl;
        double x_dec    =inpI.PIpars.x_dec;
        double Gamma_dec=inpI.PIpars.Gamma_dec;

        inpI.PIpars.set_params(xmin);
        
        //------------------------------------------------------------------------------------------
        // set normalization of injection profile using f_dec or DN_N or Drho_rho
        //------------------------------------------------------------------------------------------
        if(inpI.PIpars.f_dec==0.0)
        {
            if(inpI.PIpars.DN_N!=0.0)
            {
                double Dt_tot = abs(startup.derived.t_cosmic_end-startup.derived.t_cosmic_in);
                inpI.PIpars.f_dec=inpI.PIpars.DN_N/one_minus_exp_mx(Gamma_dec*Dt_tot);
            }
            else if(inpI.PIpars.Drho_rho!=0.0)
            {
                double Drho_rho_loc = inpI.PIpars.Drho_rho;

                //Guess for finj using various normalization conditions on Drho/rho_tot
                if (startup.initial.pi_energy_norm == 0) // Boris Bolliet convention
                {
                    double Ir=cosm.Drho_rho_dec_int(Gamma_dec, zs, ze);
                    
                    inpI.PIpars.f_dec=G3/G2*Drho_rho_loc/(x_dec*Ir);
                }
                else if (startup.initial.pi_energy_norm == 1) // JC
                {
                    double zCMB;
                    if(x_dec<startup.initial.PIpars.x_crit) zCMB=1.0e+3;
                    //else zCMB=(x_dec<=100.0 ? 0.0 : min(800.0, x_dec/100.0));
                    else zCMB=(x_dec<=100.0 ? 0.0 : min(10.0, x_dec/100.0));
                    
                    double Ir=cosm.Drho_rho_dec_int(Gamma_dec, zCMB);
                    // late injection hardly reaches CMB

                    inpI.PIpars.f_dec=G3/G2*Drho_rho_loc/(x_dec*Ir);
                }
                else if(startup.initial.pi_energy_norm == 2 && startup.derived.Dlnrho_finj1!=0.0)
                {
                    inpI.PIpars.f_dec=Drho_rho_loc/startup.derived.Dlnrho_finj1;
                }
                else throw_error("compute_derived_vars_and_update_settings", "norm wrong", 3);
            }
            else throw_error("compute_derived_vars_and_update_settings", "no injection rate set", 1);
        }

        // copy some of the parameters
        inpI.xinj=inpI.PIpars.x_dec;
        inpI.Drho_rho=inpI.PIpars.Drho_rho;
        Drho_rho=inpI.Drho_rho;
        // set f_dm from f_inj
        startup.derived.finj=inpI.PIpars.f_dec;
        startup.derived.f_dm=(G2/G3)*startup.derived.finj*x_dec/( cosm.Get_O_DM()/cosm.Get_O_g() );
    }

    //==============================================================================================
    // modify settings for Recfast++ calls
    //==============================================================================================
    startup.derived.RF_Settings.include_CF=0; // no correction function
    startup.derived.RF_Settings.reion_model=cosm.Get_RecRF().reion_model;
    startup.derived.RF_Settings.collisions=0; // collisions are added separately
    startup.derived.RF_Settings.eval_ion_Tr=1;

    //----------------------------------------------------------------------------------------------
    // give details of Recfast++ settings
    //----------------------------------------------------------------------------------------------
    //cosm.Get_RecRF().show();
    //startup.derived.RF_Settings.show();

    return;
}

//==================================================================================================
void vars_PDE_def::initialize_distortion()
{
    //==============================================================================================
    // general parameters
    //==============================================================================================
    const inputs_def_PDE &inp=inputs;
    int heating_mode=inp.initial.heating_mode;

    //==============================================================================================
    //
    // initial spectrum
    //
    //==============================================================================================
    for(int i=0; i<nx; i++) Dnx[i]=0.0; // no distortion

    if(heating_mode==6) // const mu with x==xe
    {
        double mu_in=inp.initial.mu_in;

        for(int i=0; i<nx; i++)
        {
            double xg=x[i], xe=Tg_Tz*xg;
            // Dn = 1/[exp(xe+mu)-1] - 1/[exp(x)-1]
            Dnx[i]=( exp(-mu_in)/one_minus_exp_mx(xe+mu_in)-exp(xe-xg)/one_minus_exp_mx(xg) )*exp(-xe);
        }
    }

    if(heating_mode==7) // injection at x0 using a narrow Gaussian
    {
        double xinj=inp.initial.xinj, sig_inj=inp.derived.sig_inj;
        double DN_inj=G21_Int_pl*inp.initial.DN_N;

        for(int i=0; i<nx; i++) Dnx[i]=DN_inj/pow(x[i], 2)*Gaussian(x[i], xinj, sig_inj);

        cout << " Dn_max= " << DN_inj/pow(xinj, 2) * Gaussian(xinj, xinj, sig_inj) << endl;
    }

    if(heating_mode==10) // photon conversion case
    {
        if(inp.initial.PCpars.P1==0) return;
        
        // This part used TN as a reference temperature.
        // remember Tg==TN is refernce and Tz == TCMB(z)
        double Tg_TCMB =Get_Tg_Tz(); // == TN/TCMB
        double Tin_TCMB=1.0+inp.initial.PCpars.DT_TCMB;
        double Tg_Tin = Tg_TCMB/Tin_TCMB;
        double DT_Tin  =Tg_Tin-1.0;

        // this assumes that x=hnu/kTg with Tg==Tin > TCMB [==Tz] at the beginning
        for(int i=0; i<nx; i++)
        {
            double xg =x[i];       // xg  = hnu/kTg
            double xin=xg*Tg_Tin;  // xin = hnu/kTin
            double P=inputs.initial.PCpars.P_con(xin);
            double Dnpl=temperature_shift(xg, DT_Tin); // == nbb(xin)-nbb(xg)
            
            Dnx[i]=Dnpl - P*nbb_func(xin);
        }
    }

    return;
}

//==================================================================================================
void compute_initial_runtime_parameters(double zs, double Drho_rho,
                                        vars_PDE_def &DEF,
                                        bool show_mess)
{
    //==============================================================================================
    // general parameters
    //==============================================================================================
    const inputs_def_PDE &inp=DEF.inputs;
    int heating_mode=inp.initial.heating_mode;

    //==============================================================================================
    // compute the initial temperature and rescale if requested
    //==============================================================================================
    if(Drho_rho>=1.0) throw_error("compute_initial_runtime_parameters", "Drho_rho not allowed", 1);
    double Tz=DEF.cosm->TCMB(zs), Teff=Tz*pow(1.0-Drho_rho, 0.25), Te;
    double Tref=Teff; // initial reference blackbody temperature
    
    if(DEF.runflags.rescale_Tg)
    {
        DEF.Tg_Tz=Tref/Tz;
        Te=Tref;
    }
    else
    {
        Tref=Tz;
        DEF.Tg_Tz=1.0;
        Te=Tz;
    }

    if(heating_mode==6) // const mu with x==xe
    {
        double mu_in=inp.initial.mu_in;
        Teff=Tref=Tz/pow(1.-1.110626535*mu_in + 0.7599088773*mu_in*mu_in, 0.25); // 2. order approx
        DEF.Tg_Tz=Tref/Tz;
        Te=Tz;
    }

    if(heating_mode==7) // photon injection
    {
        Tref=Tz;
        DEF.Tg_Tz=1.0;
        Te=Tz;
    }

    if(heating_mode==10) // photon conversion
    {
        // Teff based on energy density is Tin
        double Tin=Teff;
        // Tin --> scale to TN
        Tref=Tin*(1.0+inp.initial.PCpars.DTN_Tin);
        DEF.Tg_Tz=Tref/Tz;
        Te=Tin;
    }

    //==============================================================================================
    //
    // update simple functions and starting values for solver
    //
    //==============================================================================================
    DEF.update_densities_cosm(zs);
    DEF.update_temperatures(zs, Te/Tz/DEF.Tg_Tz-1.0);

    DEF.Tg_in=Tref/(1.0+zs);     // initial value for reference blackbody saved
    DEF.Tg_rho_in=Teff/(1.0+zs);
    DEF.Tg_N_in=Teff/(1.0+zs)*pow(1.0+DEF.inputs.initial.DN_N, 1.0/3.0);

    DEF.DT_Tg_shift_tot=0.0;     // cumulative temperature shift (initially == 0)
    DEF.DTg_Tz_rho_in=DEF.Tg/DEF.Tz-1.0;
    DEF.DTg_Tz_N_in=DEF.inputs.initial.DN_N/3.0-Drho_rho/4.0;

    DEF.yg_temp = DEF.Th_g*DEF.dtau_C_dt/(1.0+zs)/DEF.Hz;
    DEF.ye_temp = DEF.rho*DEF.yg_temp;
    DEF.Dye_temp= DEF.Drho*DEF.yg_temp;
    DEF.ye=DEF.Dye=DEF.yg=0.0;

    //==============================================================================================
    if(show_mess)
    {
        cout << " compute_initial_runtime_parameters():" << endl;
        cout << " initial Tg = " << DEF.Tg  << " Te= " << DEF.Te
             << " Te/Tg= " << DEF.rho << " Drho==DTe/Tg = " << DEF.Drho
             << " DT_eff/Tz= " << Teff/Tz-1.0 << endl;
        //cout << endl;
        //wait_f_r();
    }

    return;
}

//==================================================================================================
void vars_PDE_def::init(double zs, double ze,
                        Cosmos &cosm, inputs_def_PDE startup,
                        double &Drho_rho, bool show_mess)
{
    //==============================================================================================
    // set pointer to Cosmos object, which was initialized outside
    //==============================================================================================
    vars_PDE_def &DEF=*this;
    DEF.cosm=&cosm;
    double xmin=(DEF.x.size()>0 ? DEF.x[0] : 1.0e-30);

    //==============================================================================================
    // update startup parameters according to settings and compute derived parameters
    //==============================================================================================
    compute_derived_vars_and_update_settings(zs, ze, Drho_rho, cosm, startup, xmin, DEF.x);

    // copy everything after changing settings
    DEF.inputs=startup;
    DEF.inputs_set=1;

    //==============================================================================================
    // compute estimate for total Drho/rho [has to be done after setting startup data]
    //==============================================================================================
    double Drho_rho_est=compute_Drho_rho(DEF, ze, zs);
    if(Drho_rho==0.0) Drho_rho=Drho_rho_est;

    // save info for distortion visibility
    DEF.inputs.derived.Drho_rho_inj=Drho_rho;

    //==============================================================================================
    // compute initial runtime parameters needed for simplest computations
    //==============================================================================================
    compute_initial_runtime_parameters(zs, Drho_rho, DEF, show_mess);

    //==============================================================================================
    // display input variables and derived parameters as needed
    //==============================================================================================
    if(show_mess)
    {
        cout << " Drho/rho= " << Drho_rho
             << " Drho/rho|_est= " << Drho_rho_est << " [may include Hubble cooling] " << endl;
        cout << endl;
        //DEF.inputs.show();
        //exit(0);
        //wait_f_r();
    }

    return;
}

// Normalise the linear Y shape on the same active grid as the soft DC source.
// Subtract the small residual photon number along G before fixing the energy.
void vars_PDE_def::init_DCpack_Y()
{
    const int nl=runflags.buf, nu=nx-nl;
    long double number_G=0.0, number_Y=0.0;
    for(int i=nl; i<nu; i++)
    {
        number_G+=Int_wx2[i]*Fx.G[i];
        number_Y+=Int_wx2[i]*Fx.Y[i];
    }
    if(!(number_G>0.0)) throw_error("init_DCpack_Y", "Frequency grid does not resolve the blackbody.");

    const double shift=number_Y/number_G;
    DC_Y.assign(nx, 0.0);
    long double energy=0.0;
    for(int i=nl; i<nu; i++)
    {
        DC_Y[i]=Fx.Y[i]-shift*Fx.G[i];
        energy+=Int_wx3[i]*DC_Y[i];
    }
    if(!(energy>0.0 && isfinite(energy)))
        throw_error("init_DCpack_Y", "Frequency grid does not resolve the Y energy integral.");
    for(int i=nl; i<nu; i++) DC_Y[i]/=energy;
}

// Initialise the active constraints from the actual spectrum, also after a change of reference.
void vars_PDE_def::init_DCpack_temperatures(vector<double> &y)
{
    const bool use_TC=inputs.initial.DCpack_uses_TC();
    double dTC=0.0, dN=0.0;
    for(int i=runflags.buf; i<nx-runflags.buf; i++)
    {
        const double dn=Int_wx3[i]*y[i];
        if(use_TC) dTC+=dn*Fx.nY[i];
        dN+=dn/x[i];
    }
    if(use_TC) y[neq-2]=dTC/I4_Int_pl;
    y[neq-1]=special_func_photon_integrals(dN/G21_Int_pl, 1.0/3.0);

#ifdef COSMOTHERM_HAS_DCPACK
    if(inputs.initial.DCpack_emissivity_Y())
    {
        y[neq-3]=0.0;
        if(!runflags.emission || z<=2.0e+3) return;
        update_DCpack_emissivity(*this, 1.0+y[neq-1]);
        for(int i=runflags.buf; i<nx-runflags.buf; i++)
        {
            if(Gdc[i]==0.0) continue;
            const double rate=Gdc[i]/(x[i]*x[i]*Fx.one_m_exp_mx[i]);
            y[neq-3]+=Int_wx3[i]*rate*(y[neq-2]-y[i]/Fx.G[i]);
        }
        y[neq-3]/=const_kappa_dc*Th_g*Th_g*I4_Int_pl;
    }
#endif
}

void vars_PDE_def::update_Solution(double z, const double *y)
{
    Solution_Data::update_Solution(z, y, nx+nODE);

    // update main fractions using cosmology output if y was not used
    if(nODE==1)
    {
        XHI   =cosm->X1s(z)    ;
        XHeI  =cosm->XHeI1s(z) ;
        XHeII =cosm->XHeII1s(z);
    }

    if(inputs.initial.emission_mode==5)
    {
        if(inputs.initial.DCpack_emissivity_Y()) DC_soft_energy=y[neq-3];
        if(inputs.initial.DCpack_uses_TC()) Theta_C=y[neq-2];
        Theta_N=y[neq-1];
    }
    else if(nOAE==1) Idc=y[neq-1];

    return;
}

//==================================================================================================
void init_PDE_Solver(vector<double> &xarr, PDE_Stepper_Data &PDE_D)
{
    init_PDE_Stepper_Data(PDE_D, xarr.size());
    setup_Lagrange_interpolation_coefficients_O2_CODE(PDE_D, xarr, 1);

    return;
}

//==================================================================================================
// initialize Integral_weights
//==================================================================================================
void initialze_PDE_Integral_weights(vars_PDE_def &DEF,
                                    const vector<double> &xa,
                                    const vector<double> &Int_w)
{
    DEF.Int_w=Int_w; DEF.Int_wx2=Int_w; DEF.Int_wx3=Int_w;

    for(int i=0; i<(int)DEF.Int_w.size(); i++)
    {
        DEF.Int_wx2[i]*=pow(xa[i], 2);
        DEF.Int_wx3[i]*=pow(xa[i], 3);
    }

    return;
}

//==================================================================================================
// test convergence properties of integral weight. Compute int x^p dx ~ sum wi xi^p
//==================================================================================================
void test_weights(int p,
                  const vector<double> &x,
                  const vector<double> &Int_w)
{
    double sum=0.0, sum2=0.0;

    // explicitly use precomputed weights...
    for(int k=0; k<(int)x.size(); k++)
        sum +=Int_w[k]*pow(x[k], p);

    // simple trapezoidal rule
    for(int k=1; k<(int)x.size(); k++)
        sum2+=(pow(x[k], p)+pow(x[k-1], p))/2.0*(x[k]-x[k-1]);

    // output results
    cout.precision(16);
    cout << x[0] << " " << x.back() << " " << x.size() << endl;
    cout << sum << " " << sum2 << " " << (pow(x.back(), p+1)-pow(x[0], p+1))/(1.0+p) << endl;
    exit(1);

    return;
}

//==================================================================================================
//double weight_func(double x, void *p){ return pow(x, 2); }          // optimized for number integral
double weight_func(double x, void *p){ return pow(x, 3); }          // optimized for energy integral

void vars_PDE_def::initialize_x_vars(string mode, bool show_mess)
{
    //==============================================================================================
    // setup for frequency-dependent functions
    //==============================================================================================
    initialze_PDE_def_vars_x(*this, x, show_mess);

    //==============================================================================================
    // setup PDE discretization [this is not used in kernel mode but it is good to have it anyways]
    //==============================================================================================
    init_PDE_Solver(x, PDE_D);             // TODO: check if using dn/dlnx and d^2n/dlnx^2 is better

    //if(mode.compare(0, 3, "PDE")!=0) // explicitly compute integral weights
    {
        //Integral_weights_trapz(x, PDE_D.LG.Int_li);
        //Integral_weights(x, PDE_D.LG.Int_li);
        //Integral_weights_logx(x, PDE_D.LG.Int_li);
        //compute_all_Lagrange_Polynomial_weights(4, x, PDE_D.LG.Int_li);
        compute_all_Lagrange_Polynomial_weights(5, x, PDE_D.LG.Int_li, weight_func);
        //test_weights(5, x, PDE_D.LG.Int_li);
    }

    initialze_PDE_Integral_weights(*this, x, PDE_D.LG.Int_li);
    if(inputs.initial.DCpack_emissivity_Y()) init_DCpack_Y();

    return;
}

//==================================================================================================
void vars_PDE_def::reinitialize_vars_PDE_def(string mode, double zrein,
                                             vector<double> &ya, bool show_mess)
{
    //==============================================================================================
    // temperature solutions at zrein
    //==============================================================================================
    // shift temperature Tg --> Tg* = Teff_Num (set by number conservation)
    double Tref=Get_Tg_eff_N();
    double DTref_Tg=Get_DTg_Tg_eff_N(); // T_{s+1}/T_s-1 == (1+DG2/G2^pl)^{1/3}-1

    Tg_Tz=Tref/Tz;
    Tg=Tref;
    Th_g=const_kb_mec2*Tg;  // The DC energy constraint already needs the shifted reference.

    //----------------------------------------------------------------------------------------------
    // starting point is current DT_Tg_shift_tot = Ts/Tin-1 --> 1/Tin == (1+DT_Tg_shift_tot)/Ts
    // want T_{s+1}/Tin-1 = T_{s+1}/T_s (1+DT_Tg_shift_tot) - 1
    //                    = DTref_Tg + T_{s+1}/T_s * DT_Tg_shift_tot
    //                    = DTref_Tg + (1+DTref_Tg) * DT_Tg_shift_tot
    // --> add DTref_Tg*(1 + DT_Tg_shift_tot) to old value
    //----------------------------------------------------------------------------------------------
    DT_Tg_shift_tot+=DTref_Tg*(1.0 + DT_Tg_shift_tot);

    // prepare interpolation on old x-array
    int mem=calc_spline_coeffies_JC(nx, &x[0], &ya[0], "spec");

    for(int i=0; i<nx; i++)
    {
        // x^*=x(1+DT_T)
        double xv=x[i], xs=xv*(1.0+DTref_Tg);
        //double Dn_pl=temperature_shift_pre(xv, DTref_Tg);
        double Dn_pl=temperature_shift(xv, DTref_Tg);

        // interpolate spectrum Dn(x) at xs
        if(xs<x[0]) ya[i]=Dn_pl+ya[0]+(ya[1]-ya[0])*log(xs/x[0])/log(x[1]/x[0]);
        else if(xs>x[nx-1]) ya[i]=Dn_pl+ya[nx-1]+(ya[nx-1]-ya[nx-2])*log(xs/x[nx-1])/log(x[nx-1]/x[nx-2]);
        else ya[i]=Dn_pl+calc_spline_JC(xs, mem);
    }

    free_spline_JC(mem);

    // set new temperature shift after transformation [ JC: checked May 2015 ]
    if((int)ya.size()==nx) throw_error("reinitialize_vars_PDE_def", "very unusual!", 1);
    ya[nx]=(Drho-DTref_Tg)/(1.0+DTref_Tg); // == Te/T_{s+1}-1

    //==============================================================================================
    // update simple functions
    //==============================================================================================
    if(inputs.initial.emission_mode==5) init_DCpack_temperatures(ya);
    update_Solution(zrein, &ya[0]);
    update_densities(zrein);
    update_temperatures(zrein);
    update_Gaunt_factors();

    //==============================================================================================
    if(show_mess)
    {
        cout << " shifted temperature (" << mode << ") at z= " << zrein
             << "\n New temperatures are Tg = " << Tg  << " Te= " << Te
             << " Te/Tg= " << rho << " Drho==DTe/Tg = " << Drho
             << "\n with shift DTref_Tg= " << DTref_Tg
             << " and total shift DT_Tin= " << DT_Tg_shift_tot << endl << endl;
    }

    return;
}

//==================================================================================================
//==================================================================================================
