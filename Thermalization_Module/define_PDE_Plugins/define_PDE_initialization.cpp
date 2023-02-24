//==================================================================================================
// setup for frequecy-dependent functions to improve performance
//==================================================================================================
void initialze_PDE_def_vars_x(vars_PDE_def &DEF, const vector<double> &xa, bool show_mess)
{
    int emission_mode=DEF.inputs.initial.emission_mode;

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
    DEF.Cem.resize(nx, 0.0); DEF.Dem.resize(nx, 0.0);
    DEF.dCem_drho.resize(nx, 0.0); DEF.dDem_drho.resize(nx, 0.0);
    DEF.dCem_dXi.resize(nx, 0.0); DEF.dDem_dXi.resize(nx, 0.0);
    DEF.dCemtemp.resize(nx, 0.0); DEF.dDemtemp.resize(nx, 0.0);
    // external source terms;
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

    if(emission_mode<0){ DEF.runflags.emission=0; }
    else if(emission_mode>4)
        throw_error("initialze_PDE_def_vars_x", "Sorry this emission mode does not exist.");

    return;
}

//==================================================================================================
void compute_derived_vars_and_update_settings(double zs, double ze,
                                              double &Drho_rho,
                                              Cosmos &cosm,
                                              inputs_def_PDE &startup,
                                              double xmin)
{
    //==============================================================================================
    // general parameters
    //==============================================================================================
    const initial_def_PDE_vars &inpI=startup.initial;
    int heating_mode=inpI.heating_mode;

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
    else if(heating_mode==3 && inpI.variable=="time")
    {
        startup.derived.t_h=cosm.t(inpI.z_h);
        startup.derived.sig_h=0.025*startup.derived.t_h;
        startup.derived.dz_h=fabs(sqrt(2.4e+19/(startup.derived.t_h-startup.derived.sig_h))-inpI.z_h);
    }
    else if(heating_mode==3 && inpI.variable=="redshift")
    {
        startup.derived.t_h=cosm.t(inpI.z_h);
        startup.derived.sig_h=0.001*inpI.z_h;
        startup.derived.dz_h=startup.derived.sig_h;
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
        Drho_rho=inpI.Drho_rho;

        double G2 = G21_Int_pl, G3 = G31_Int_pl;
        double xinj0=startup.initial.xinj;
        double Gamma_dec=startup.initial.Gamma_dec;
        // total integral over redshift function Ir == int Gamma exp(-Gamma t) dt
        double Ir=cosm.Drho_rho_dec_int(Gamma_dec, ze);

        startup.derived.Gamma_norm = Gamma_JC(4.0-startup.initial.gamma);
        startup.derived.finj = Drho_rho/(xinj0*Ir);

        //TODO: Sandeep: is this used? need to fix to correct values...
        startup.derived.f_dm=startup.derived.finj*xinj0 /( G3/G2*cosm.Get_O_DM()/cosm.Get_O_g() );
    }

    //----------------------------------------------------------------------------------------------
    // cosmic strings
    //----------------------------------------------------------------------------------------------
    if(heating_mode==9)
    {
      double Gmu           = inpI.Gmu;
      double cur           = inpI.cur;
      double gamma_grav    = inpI.gamma_grav;
      double gamma_gamma   = inpI.gamma_gamma;

      double lc = 1.31418;      // == ((7/6)*Finf)^{-7/6}, for defining omega_c coefeccieint

      startup.derived.crit_cur = (gamma_grav/gamma_gamma) * pow(Gmu, 1.5) * pow(const_G_GeV, -0.5);
      startup.derived.gamma_tot =  gamma_grav * (1.0+(cur/startup.derived.crit_cur));
      startup.derived.zeta_rho_CS = cur * pow(startup.derived.gamma_tot, -3.0/2.0) / Gmu ;
      startup.derived.zeta_N_CS = cur * pow(startup.derived.gamma_tot, 1.0/3.0) * pow(Gmu, -1.0/6.0);
      startup.derived.omega_c_coef = pow(Gmu, 0.5) / (pow(const_G_GeV, 1.5) * pow(cur, 3.0) * lc * startup.derived.gamma_tot);


      // add derived parameters Dude
    }

    //----------------------------------------------------------------------------------------------
    // photon injection for decaying particles
    //----------------------------------------------------------------------------------------------
    if(startup.initial.include_photon_injection_decay)
    {
        double G2 = G21_Int_pl, G3 = G31_Int_pl;
        double xinj0=startup.initial.x_dec;

        startup.derived.t_cosmic_in=cosm.t(zs);
        startup.derived.t_cosmic_end=cosm.t(ze);

        // for very low frequency injection use effective heating until recombination
        startup.derived.x_crit=xmin*3.0;
        //startup.derived.z_crit=max(1.0e+3, xinj0/startup.derived.x_crit-1.0);
        startup.derived.z_crit=xinj0/startup.derived.x_crit-1.0;

        // set normalization of injection profile using f_dec or DN_N
        startup.derived.finj=startup.initial.f_dec;
        //startup.derived.finj=G3/G2*cosm.Get_O_DM()/cosm.Get_O_g()*startup.initial.f_dec/xinj0;

        if(startup.derived.finj==0.0)
        {
            double Gamma_dec=startup.initial.Gamma_dec;
            if(startup.initial.DN_N!=0.0)
            {
                double delta_t_tot = abs(startup.derived.t_cosmic_end-startup.derived.t_cosmic_in);
                startup.derived.finj=startup.initial.DN_N/one_minus_exp_mx(Gamma_dec*delta_t_tot);
            }
            else if(startup.initial.Drho_rho!=0.0)
            {
                double Drho_rho = startup.initial.Drho_rho;

                //Guess for finj using various normalization conditions on Drho/rho_tot
                if (startup.initial.pi_energy_norm == 0) // Boris Bolliet convention
                {
                    double Mpc_over_km = 3.08567782e19;
                    double Gamma_70 = Gamma_dec*Mpc_over_km/70.;
                    double h_70 = cosm.Get_h100()*(100./70.);
                    double barI = cosm.PI_barI_int(Gamma_dec,zs,ze);

                    startup.derived.finj = G3/G2*Drho_rho/(xinj0*barI)*h_70/Gamma_70;
                }
                else if (startup.initial.pi_energy_norm == 1) // JC
                {
                    double zCMB;
                    if(xinj0<startup.derived.x_crit) zCMB=1.0e+3;
                    //else zCMB=(xinj0<=100.0 ? 0.0 : min(800.0, xinj0/100.0));
                    else zCMB=(xinj0<=100.0 ? 0.0 : min(10.0, xinj0/100.0));
                    double Ir=cosm.Drho_rho_dec_int(Gamma_dec, zCMB); // late injection hardly reaches CMB

                    startup.derived.finj = G3/G2*Drho_rho/(xinj0*Ir);
                }
                else if(startup.initial.pi_energy_norm == 2 && startup.derived.Dlnrho_finj1!=0.0)
                {
                    startup.derived.finj = Drho_rho/startup.derived.Dlnrho_finj1;
//
//                    cout << startup.derived.finj << " " << startup.derived.Dlnrho_finj1 << endl;
//
//                    double Mpc_over_km = 3.08567782e19;
//                    double Gamma_70 = Gamma_dec*Mpc_over_km/70.;
//                    double h_70 = cosm.Get_h100()*(100./70.);
//                    double barI = cosm.PI_barI_int(Gamma_dec,zs,ze);
//
//                    cout << G3/G2*Drho_rho/(xinj0*barI)*h_70/Gamma_70 << endl;
//
//                    double Ir=cosm.Drho_rho_dec_int(Gamma_dec, ze);
//                    cout << G3/G2*Drho_rho/(xinj0*Ir) << endl;
                }
                else throw_error("compute_derived_vars_and_update_settings", "norm wrong", 3);
            }
            else throw_error("compute_derived_vars_and_update_settings", " no injection rate set", 1);
        }

        // set f_dm from f_inj
        startup.derived.f_dm=startup.derived.finj*xinj0 /( G3/G2*cosm.Get_O_DM()/cosm.Get_O_g() );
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

    if(DEF.runflags.rescale_Tg)
    {
        DEF.Tg_Tz=Teff/Tz;
        Te=Teff;
    }
    else
    {
        Teff=Tz;
        DEF.Tg_Tz=1.0;
        Te=Tz;
    }

    if(heating_mode==6) // const mu with x==xe
    {
        double mu_in=inp.initial.mu_in;
        Teff=Tz/pow(1.-1.110626535*mu_in + 0.7599088773*mu_in*mu_in, 0.25); // 2. order approx
        DEF.Tg_Tz=Teff/Tz;
        Te=Tz;
    }

    if(heating_mode==7) // photon injection
    {
        Teff=Tz;
        DEF.Tg_Tz=Teff/Tz;
        Te=Tz;
    }

    //==============================================================================================
    //
    // update simple functions and starting values for solver
    //
    //==============================================================================================
    DEF.update_densities_cosm(zs);
    DEF.update_temperatures(zs, Te/Tz/DEF.Tg_Tz-1.0);

    DEF.Tg_in=Teff/(1.0+zs);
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
                        double &Drho_rho, bool Sac_on, bool show_mess)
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
    compute_derived_vars_and_update_settings(zs, ze, Drho_rho, cosm, startup, xmin);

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
    // for cosmological dissipation problem
    //==============================================================================================
    if(!Sac_on) source_Sac_ptr=source_Sac_zero; //1.58689e-09
    else source_Sac_ptr=source_Sac_heat;

    //==============================================================================================
    // compute initial runtime parameters needed for simplest computations
    //==============================================================================================
    compute_initial_runtime_parameters(zs, Drho_rho, DEF, show_mess);

    //==============================================================================================
    // display input variables and derived parameters as needed
    //==============================================================================================
    if(show_mess)
    {
        cout << " Drho/rho= " << Drho_rho << " Drho/rho|_est= " << Drho_rho_est << endl;
        cout << endl;
        //DEF.inputs.show();
        //exit(0);
        //wait_f_r();
    }

    return;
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

    if(nOAE==1) Idc=y[neq-1];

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

    return;
}

//==================================================================================================
void vars_PDE_def::reinitialize_vars_PDE_def_old(string mode, double zrein,
                                                 vector<double> &ya, bool show_mess)
{
    //==============================================================================================
    // temperature solutions at zrein
    //==============================================================================================
    double Tg_old=Tg, Teff=Get_Tg_eff_N();
    double DTref_Tg=Get_DTg_Tg_eff_N(); // == (1+DG2/G2^pl)^{1/3}-1

    // rescale temperature Tg --> Tg* = Teff_Num (set by number conservation)
    double Tref=Teff;

    Tg_Tz=Tref/Tz;
    Tg=Tref;
    DT_Tg_shift_tot+=DTref_Tg + DT_Tg_shift_tot*DTref_Tg;  // Tg*/Tgin=(1+D)=(1+D1)*(1+D2)

    //==============================================================================================
    // shift spectrum from one blackbody to the other. This means Dn(x) == n(x)-npl(x) has to be
    // replaced by Dn'(x) = n(x)-npl(x') == Dn(x) - [npl(x')-npl(x)], where x'=x/(1+DT_T). However,
    // then one still needs to transform from x to x' coordinates to keep the solution in the same
    // range of the x-array, which afterwards is interpreted as x'-array. This is done as a second
    // step using interpolation of the old Dn'(x) tables to finally obtain Dn'(x').
    //==============================================================================================
    // 1) shift temperature of reference blackbody
    for(int i=0; i<nx; i++) ya[i]+=-temperature_shift_pre(x[i], DTref_Tg);

    // 2) prepare interpolation and then do a shift on the x-array
    int mem=calc_spline_coeffies_JC(nx, &x[0], &ya[0], "spec");

    for(int i=0; i<nx; i++)
    {
        // remember that in the new coordinates x now represents x' = x/(1+DT_T) or x = x' (1+DT_T)
        double xp=x[i], xv=xp*Tref/Tg_old;

        // interpolate spectrum Dn(x) --> Dn(x') [which does nothing but shift the x-axis]
        if(xv<x[0]) ya[i]=ya[0];
        else if(xv>x[nx-1]) ya[i]=ya[nx-1];
        else ya[i]=calc_spline_JC(xv, mem);
    }

    free_spline_JC(mem);

    // set new temperature shift after transformation [ JC: checked May 2015 ]
    if((int)ya.size()==nx) throw_error("reinitialize_vars_PDE_def", "very unusual!", 1);
    ya[nx]=(Drho-DTref_Tg)/(1.0+DTref_Tg);

    //==============================================================================================
    // update simple functions
    //==============================================================================================
    update_Solution(zrein, &ya[0]);
    update_densities(zrein);
    update_temperatures(zrein);

    //==============================================================================================
    if(show_mess)
    {
        cout << " shifted temperature (" << mode << ") at z= " << zrein
             << "\n Temperatures were Tg = " << Tg  << " Te= " << Te
             << " Te/Tg= " << rho << " Drho==DTe/Tg = " << Drho
             << " DTref_Tg= " << DTref_Tg
             << " DT_Tg_shift = " << (Drho-DTref_Tg)/(1.0+DTref_Tg)
             << endl << endl;
    }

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
