// Author: Jens Chluba

//==================================================================================================
//
// control of stepper variables (step-size, order of scheme etc)
//
//==================================================================================================
struct Temperature_Shift_Data
{
    int last_reset, count_T_reset;
    double z_last_Tshift, eps;

    double Tgin0;    // initial temperature Tg
    double Tglast0;  // temperature at last shift
    double DTgin0;   //
    double DTgcurr0; //

    bool do_shift;

    void init(double zs, const vars_PDE_def &DEF)
    {
        last_reset=count_T_reset=0;
        Tgin0   =DEF.Get_Tg()/(1.0+zs);
        Tglast0 =DEF.Get_Tg()/(1.0+zs);
        DTgin0  =(DEF.Get_Tg()-DEF.Get_Tz())/(1.0+zs);
        DTgcurr0=DEF.Get_DTg_eff_N()/(1.0+zs);
        do_shift=0;
    }

    Temperature_Shift_Data(){}
    Temperature_Shift_Data(double zs, const vars_PDE_def &DEF)
    { this->init(zs, DEF); }
};

//==================================================================================================
struct Step_Size_Data
{
    double zs, ze;                 // overall starting and ending redshifts
    double zin, zout;              // current initial and final redshifts for run
    double dz, dz_z, dz_z_curr;    // control of steps
    double time_fac;               // increase time factor to have more intermediate outputs
    double Dzmin, Dzmax, zcrit;    // minimal & maximal step internally used for solver + zcrit
    int stops;

    void init(double zs, double ze)
    {
        this->zs=zs; this->ze=ze;
        zin=zs; zout=zs;
        dz=0.0;
        dz_z=1.0e-4;
        dz_z_curr=dz_z;
        time_fac=10.0; // JC: use 2.0 for more conservative setting
        Dzmin=1.0e-8; Dzmax=1.0;
        zcrit=ze;
        stops=0;
    }

    Step_Size_Data(){ this->init(2.0e+6, 200.0); };

    Step_Size_Data(double zs, double ze)
    {
        this->init(zs, ze);
    }

    void update_Solver_Timestep()
    {
        dz=-dz_z_curr*zin/time_fac;
        zout=max(ze, zin+dz);

        //Dzmax=fabs(0.25*zin);    // maximal and minimal step;
        Dzmax=fabs(zin);           // maximal and minimal step;
        Dzmin=fabs(dz)/1.0e+4;     // usually enough to just use dz

        return;
    }

    //==============================================================================================
    //
    // step-size control
    //
    //==============================================================================================
    void set_dz_z_curr(Solver_Run_parameters &RP,
                       const vars_PDE_def &DEF,
                       const Temperature_Shift_Data &TSD,
                       const inputs_def_PDE &inp_def_PDE)
    {
        int heating_mode=inp_def_PDE.initial.heating_mode;

        //================================================================================
        // if termperature shift is coming then reset time-step [if needed...]
        //================================================================================
        if(TSD.do_shift) dz_z_curr=dz_z;
        
        //================================================================================
        // start with smaller steps initally [if wanted / needed]
        //================================================================================
        //if(RP.do_fine_start && zout>zs*min(0.98, 1.0 - 2*dz_z) && heating_mode!=7)
        //{
        //    //dz_z_curr=dz_z/20.0; // very safe. This was used previously
        //    dz_z_curr=dz_z/5.0;
        //}

        //================================================================================
        // if there is some quasi-instantaneous energy release: resolve well in z
        //================================================================================
        double z_h=inp_def_PDE.initial.z_h, dz_h=inp_def_PDE.derived.dz_h, dsig_zh=fabs(dz_h/z_h);
        dsig_zh/=inp_def_PDE.derived.sig_scale;
        
        if(dz_h!=0.0)
        {
            // to make sure one is not missing the peak of heating
            if(fabs(zout-z_h)<=50.0*dz_h) dz_z_curr=dsig_zh;

            if(fabs(zout-z_h)<=5.0*dz_h)
            {
                dz_z_curr=dsig_zh/4.0;
                //dz_z_curr=dsig_zh;

                if(RP.glob_message_injection==0)
                {
                    cout << " beginning of energy injection epoch" << endl << endl;
                    RP.glob_message_injection=1;
                }
            }
            else if(RP.glob_message_injection==1)
            {
                cout << " end of energy injection epoch" << endl << endl;
                RP.glob_message_injection=2;
            }
        }

        //================================================================================
        // sample finely at the initial stages for delta(x-x0) injection. This criterion
        // is based on the y-parameter.
        //================================================================================
        if(heating_mode==7) dz_z_curr=max(0.1*DEF.Get_yg(), 1.0e-3)/DEF.Get_dyg_dlnz();

        //================================================================================
        // sample finely around Helium recombination era
        //================================================================================
        if(inp_def_PDE.initial.include_Atomic_Source_term && zout<=1.0e+4 && zout>=1.0e+3)
            dz_z_curr=min(dz_z_curr, 0.005);

        //================================================================================
        // check if a smaller / larger step-size is better. This uses the dependence on
        // the speed at which the temperature shift increases as criterion
        //================================================================================
        double Dz_fac=1.4;
        
        // temperature shifting estimate
        if(zin>=1.0e+3 && zin<zs*0.9999 && heating_mode!=7 && zin!=TSD.z_last_Tshift)
        {
            double deps_dz=TSD.eps/(zin-TSD.z_last_Tshift);

            double dz_est=-RP.eps_thresh/fabs(deps_dz);
            Dz_fac=max(min(dz_est/dz, 1.5), 0.5);
            if(Dz_fac<1.1 && Dz_fac>0.9) Dz_fac=1.0;

            if(RP.show_messages>=2)
                cout << " estimated Dz " << dz_est << " " << dz << " " << Dz_fac << endl << endl;
        }

        dz_z_curr=max(min(dz_z_curr*Dz_fac, 0.15), dz_z); // for 0.1 there was noise around z~2x10^3

        if(inp_def_PDE.initial.include_Atomic_Source_term && zout<1.8e+3) dz_z_curr=0.01;

        //================================================================================
        // at late times when comptonization is slow, determine things using position
        // of photon injection line, if this mode is activated
        //================================================================================
        //if(zin<5.0e+4) dz_z_curr=min(dz_z_curr, 0.1);
        //if(zin<1.0e+4) dz_z_curr=min(dz_z_curr, 0.05);
        if(zin<2.0e+2) dz_z_curr=min(dz_z_curr, 0.30);
        
        // to get better sampling of reionization
        if(inp_def_PDE.derived.RF_Settings.reion_model>0 &&
           5.0<zin && zin<15.0) dz_z_curr=min(dz_z_curr, 0.025);

        if((inp_def_PDE.initial.include_Lyc_absorption ||
            inp_def_PDE.initial.include_photon_injection_decay) && zin<=1.0e+4)
            //if((inp_def_PDE.initial.include_Lyc_absorption ||
            //    inp_def_PDE.initial.include_photon_injection_decay) &&
            //   (zin<=1.5e+5 && inp_def_PDE.initial.x_dec/(1.0+zin)>1.0e+3))
        {
            int nx=DEF.nx, nref=nx-30, Dnref=4;
            double xfac=DEF.x[nref]/DEF.x[nref-Dnref];
            //(1+zin)/(1+zout)==xfac <--> zout == (1+zin)/xfac-1.0
            dz_z_curr=(xfac-1.0)/xfac*(1.0+zin)/zin;
        }

        //================================================================================
        // sample finely when using time-dependent photon conversion
        //================================================================================
        if(heating_mode==10 && inp_def_PDE.initial.PCpars_m.zcon.size()>0)
        {
            double zcon_start=inp_def_PDE.initial.PCpars_m.zcon_max*(1.0+inp_def_PDE.initial.PCpars_m.sig*5.0);
            double zcon_end=inp_def_PDE.initial.PCpars_m.zcon_min/(1.0+inp_def_PDE.initial.PCpars_m.sig*5.0);

            if(zcon_end<zin && zin<=zcon_start) dz_z_curr=inp_def_PDE.initial.PCpars_m.sig/2.0;
            //if(zcon_end<zin && zin<=zcon_start) dz_z_curr=inp_def_PDE.initial.PCpars_m.sig;
        }

        //================================================================================
        // to slow things down for movies...
        //================================================================================
        //dz_z_curr=min(dz_z_curr, 0.05);

        return;
    }

    void set_dz_z_curr_yparameter(Cosmos &cosm, double ye)
    {
        double Dy_y  =2.5e-1;
        double Dymin =5.0e-7;  // for initial parts this number is quite crucial at high z!

        double dtau_dz=cosm.dtau_C_dz(zin);
        double Thz=cosm.ThetaCMB(zin);

        double Dy=max(Dymin, ye*Dy_y);
        double dy_dz=dtau_dz*Thz;

        dz_z_curr=fabs(max(Dy/dy_dz, ze-zin)/zin);

        return;
    }

    //==================================================================================================
    //
    // step-size control
    //
    //==================================================================================================
    void set_time_fac(const vars_PDE_def &DEF)
    {
        //if(zin<=3000.0) time_fac=100.0;
        //if(zin<=1500.0) time_fac=4.0;

        const initial_def_PDE_vars &inp_dPDE=DEF.inputs.initial;

        if(inp_dPDE.include_Lyc_absorption)
        {
            if(zin<=5.0e+5) time_fac=10.0;
            if(zin<=1.5e+3) time_fac=15.0;
        }
//
//        if(inp_dPDE.include_photon_injection_decay)
//        {
//            if(zin<=5.0e+5) time_fac=5.0;
//            if(zin<=1.5e+3) time_fac=10.0;
//            if(zin<=2.0e+2) time_fac=15.0;
//        }
//
        if((inp_dPDE.include_Lyc_absorption || inp_dPDE.include_photon_injection_decay) && zin<=1.0e+4)
            //if((inp_dPDE.include_Lyc_absorption || inp_dPDE.include_photon_injection_decay) &&
            //   (zin<=1.5e+5 && inp_dPDE.PIpars.x_dec/(1.0+zin)>1.0e+3))
        {
            time_fac=1.0;
        }

//        double sfac=1.0;
//        time_fac=25.0;
//        if(zin<=1.0e+6) time_fac=10.0;
//        if(zin<=5.0e+4) time_fac=5.0;
//        if(zin<=1000.0) time_fac=2.0;
//        time_fac*=sfac;
//
//        if(stops==0){ stops++; wait_f_r(); }
//        if(zin<9.9e+6 && stops==1){ stops++; wait_f_r(); }
//        if(zin<1.0e+6 && stops==2){ stops++; wait_f_r(); }
//        if(zin<2.0e+5 && stops==3){ stops++; wait_f_r(); }
//        //if(zin<1.0e+4 && stops==4){ stops++; wait_f_r(); }

//        if(zin<1.0e+6){ wait_f_r(); }

        return;
    }

    //==================================================================================================
    //
    // overshooting settings
    //
    //==================================================================================================
    void Set_zcrit_ODE(const vars_PDE_def &DEF,
                       const Solver_Run_parameters &RP)
    {
        if(!RP.overshoot){ zcrit=zout; return; }

        zcrit=max(ze, zout/1.0e+1); // ze; // zout; //

        if(DEF.inputs.initial.include_Lyc_absorption && zin<=1.5e+4) zcrit=zout;
        if(DEF.inputs.initial.include_photon_injection_decay && zin<=1.5e+4) zcrit=zout;

        // to make sure one is not missing the peak of heating
        // dz_h and z_h can be more generally used to defined critical points in redshift
        double z_h=DEF.inputs.initial.z_h, dz_h=DEF.inputs.derived.dz_h;
        if(dz_h!=0.0) if(fabs(zout-z_h)<=50.0*dz_h) zcrit=zout;

        if(DEF.inputs.initial.PCpars_m.zcon.size()!=0 &&
           DEF.inputs.initial.PCpars_m.zcon_max*1.1>zout) zcrit=zout;
            
        return;
    }

    //==================================================================================================
    //
    // show settings
    //
    //==================================================================================================
    void show()
    {
        cout << " Step_Size_Data::show(): " << endl
             << scientific
             << " zs= " << zs << " ze= " << ze
             << "\n zin= " << zin << " zout= " << zout
             << "\n dz_z_curr = " << dz_z_curr << " dz_z = " << dz_z
             << "\n Dzmin = " << Dzmin << " Dzmax = " << Dzmax << " zcrit= " << zcrit
             << endl << endl;
    }
};

//==================================================================================================
//
// shift spectrum from one reference temperature to the other
//
//==================================================================================================
void reset_CMB_temperature(const Solver_Run_parameters &RP,
                           ODE_PDE_info &ASD,
                           ODE_solver_Solution &Sz,
                           ODE_solver_accuracies &tols,
                           ODE_Solver_data &ODE_info)
{
    //==============================================================================================
    // Reset the grid reference Tg to Tg_N and express the same spectrum on the new grid.
    //==============================================================================================
    bool show_mess=(RP.show_messages>=0 ? 1 : 0);
    ASD.V.reinitialize_vars_PDE_def(ASD.mode, Sz.z, Sz.y, show_mess);

    //==============================================================================================
    // Setup ODE solver infor
    //==============================================================================================
    ODE_info.clear(); // memory was wasted when resetting Tg [JC: Nov 8th 2017]
    ODE_info.reset_Solver_Info();
    ODE_Solver_set_up_solution_and_memory(Sz, tols, ODE_info, ASD.fcn, RP.num_jac_PDE);

    return;
}

//==================================================================================================
//
// Check the temperature-shift contribution to the energy against the reset threshold.
//
//==================================================================================================
void check_temperature_shift(const Step_Size_Data &SSD,
                             const Solver_Run_parameters &RP,
                             vars_PDE_def &DEF,
                             Temperature_Shift_Data &TSD)
{
    double zs=SSD.zs, zin=SSD.zin;

    TSD.DTgcurr0=DEF.Get_DTg_eff_N()/(1.0+zin);
    
    // use G(x) = x exp(x)/(exp(x)-1)^2 to estimate temperature shift contribution
    //TSD.eps=DEF.Get_DTg_Tg_eff_N()*nG_func(DEF.x5())/(1.0e-300+DEF.Dnx5());

    // use energy densities as criterion [comment: should all give quite similar results...]
    TSD.eps=(DEF.Get_Drho_rho_T())/(1.0e-300+DEF.Get_Drho_rho());
    //TSD.eps=(DEF.Get_Drho_rho_T())/(1.0e-300+DEF.Get_Drho_rho_d());

    // check if expected shift is too large for re-interpolation
    double DTref_Tg=DEF.Get_DTg_Tg_eff_N();
    if(fabs(DTref_Tg)>=0.03) TSD.eps=RP.eps_thresh;

    // stop resetting the temperature when distortion below threshold
    if(fabs(DEF.Get_Drho_rho_d())<=RP.eps_dis) TSD.eps=RP.eps_thresh/2.0;
    
    //================================================================================
    // remove temperature shift if deemed best
    //================================================================================
    if(TSD.last_reset==0 && zs>5.0e+4 && zin!=zs && RP.do_temperature_shift)
    {
        if(RP.show_messages>=1) cout << " eps = " << fabs(TSD.eps)
                                     << " thresh = " << RP.eps_thresh << endl;

        if(zin>=8.0e+4 && fabs(TSD.eps)>=RP.eps_thresh)
        {
            TSD.do_shift=1;
            TSD.Tglast0=DEF.Get_Tg()/(1.0+zin);
            TSD.z_last_Tshift=zin;
        }
        else if(zin<8.0e+4 && fabs(TSD.eps)!=0.0)
        {
            TSD.do_shift=1;
            TSD.Tglast0=DEF.Get_Tg()/(1.0+zin);
            TSD.z_last_Tshift=zin;
            TSD.last_reset=1;
        }
    }
}

//==================================================================================================
void show_message_temperature_shift(double zs, double zout,
                                    const vars_PDE_def &DEF,
                                    const Solver_Run_parameters &RP,
                                    const Temperature_Shift_Data &TSD,
                                    const General_Solution_info &GSI)
{
    double y_lower=DEF.Dnx[0];
    double y_upper=DEF.Dnx.back();

    cout << " " << zs << " --> " << zout << " # " << RP.output_count
         << " " << y_lower << " " << y_upper
         << " " << DEF.Drho << " " << GSI.Te
         << scientific
         << "\n Teff = " << DEF.Get_Tg_eff_rho()
         << " TeffN = " << DEF.Get_Tg_eff_N()
         << " Tgin0 = " << TSD.Tgin0 << " Tglast0 " << TSD.Tglast0
         << " Tz0  = " << GSI.Tz/(1.0+zout)
         << "\n DTgin0 = " << TSD.DTgin0 << " DTgcurr0 = " << TSD.DTgcurr0
         << endl << endl ;

    return;
}

//==================================================================================================
//
// maximal order of ODE solver
//
//==================================================================================================
int Set_maxorder_ODE(double zin, const initial_def_PDE_vars &inp_dPDE, string mode)
{
    int maxorder=(mode.compare(0, 3, "PDE")==0 ? 5 : 5);         // maximal order of implicit scheme

    if(inp_dPDE.include_Lyc_absorption && zin<1.0e+5) maxorder=4;
    if(inp_dPDE.include_Lyc_absorption && zin<1.0e+4) maxorder=3;
    if(inp_dPDE.include_Lyc_absorption && zin<5.0e+3) maxorder=2;
//    if(inp_dPDE.include_photon_injection_decay && zin<1.0e+5) maxorder=4;
//    if(inp_dPDE.include_photon_injection_decay && zin<1.5e+4) maxorder=3;
//    //if(inp_dPDE.include_photon_injection_decay && zin<2.0e+3) maxorder=2;

//    if(zin<8.0e+2) maxorder=4;
    
    return maxorder;
}

//==================================================================================================
void show_stepper_info(double zs,
                       const Step_Size_Data &SSD,
                       const Solver_Run_parameters &RP,
                       const Temperature_Shift_Data &TSD,
                       const ODE_PDE_info &ASD,
                       const General_Solution_info &SI)
{
    inputs_def_PDE settings=ASD.V.inputs;

    //================================================================================
    if(RP.show_messages>=3)

        show_message_temperature_shift(zs, SSD.zout, ASD.V, RP, TSD, SI);

    //================================================================================
    // some general info from run
    //================================================================================
    if(RP.show_messages>=2)
    {
        cout << " ====================================================="
             << "===================================================== \n" << endl;

        cout << " z= " << SSD.zout
             << " DG21_G21= " << SI.DN_N_ints
             << " DG31_G31= " << SI.Drho_rho_ints << endl;

        cout << " DT_Tg_shift= " << ASD.V.Get_DT_Tg_shift_tot()
             << " DTg_Tz_rho_in= " << ASD.V.Get_DTg_Tz_rho_in()
             << " DTg_Tz_N_in= " << ASD.V.Get_DTg_Tz_N_in()
             << " DN_N_i= " << settings.initial.DN_N << endl;

        if(settings.initial.emission_mode==5)
            cout << " DCpack (Tg_N/Tg)^5-1 = " << ASD.V.DIdc/I4_Int_pl << endl;
        else
            cout << " DIdc/Idc_pl = " << ASD.V.DIdc/I4_Int_pl
                 << " (Th_g/ThCMB)^2 Idc/Idc_pl-1 = "
                 << pow(ASD.V.Th_g/ASD.V.Th_z, 2)*ASD.V.Idc/I4_Int_pl-1.0<< endl;

        cout << "\n ====================================================="
             << "===================================================== "
             << endl << endl;
    }

    if(RP.show_messages>=5) wait_f_r();

    return;
}

//==================================================================================================
//==================================================================================================
