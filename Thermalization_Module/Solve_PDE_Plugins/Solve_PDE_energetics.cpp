// Author: Jens Chluba

//==================================================================================================
//
// Solve simple coupled equation for total energetics of problem
//
//==================================================================================================
double Solve_global_energetics(double zs, double ze, Cosmos &cosm,
                               inputs_def_PDE &startup,
                               bool write_file, string path, string endname,
                               int verbosity=0)
{
    if(verbosity>=0)
        cout << " Solve_global_energetics ::"
             << " Computing solution for total energetics of the Universe. " << endl;

    vars_PDE_def DEF;
    double Drho_rho=startup.initial.Drho_rho;
    DEF.init(zs, ze, cosm, startup, Drho_rho, 0);

    int neq=6;
    ODE_solver_Solution Sz_e(neq);
    ODE_solver_accuracies tols_e(neq);
    ODE_Solver_data ODE_Solver_info_PDE_e;

    tols_e.rel.resize(neq, 1.0e-6);
    tols_e.abs.resize(neq, 1.0e-80);

    Sz_e.z=zs;
    Sz_e.y[0]=0.0;  // y ==a^3 rho_x
    Sz_e.y[1]=0.0;  // y ==a^4 Drho_g
    Sz_e.y[2]=0.0;  // y ==rho-1; rho=Te/Tg
    Sz_e.y[3]=0.0;  // y == ln NX a^3  well before decay
    Sz_e.y[4]=0.0;  // y == ln NX a^3  well before decay
    Sz_e.y[5]=0.0;  // y == Drho/rho_tot

    ODE_Solver_info_PDE_e.p=&DEF;
    ODE_Solver_set_up_solution_and_memory(Sz_e, tols_e, ODE_Solver_info_PDE_e, fcn_jac_energy, 0);

    ofstream ofile;
    if(write_file)
    {
        string fname=path+"./energetics"+endname;
        ofile.open(fname.c_str());
        ofile.precision(16);
    }

    double dz_z=5.0e-4;
    double zin=zs, zout, dz;
    do
    {
        //================================================================================
        // set step-size
        //================================================================================
        dz=-dz_z*zin;
        zout=max(ze, zin+dz);
        if(ze<=1.0 && zout-ze<1.0e-2) zout=ze;

        //================================================================================
        // do time-step
        //================================================================================
        // comment JC: might have to do finer resolution for Greens function cases
        //================================================================================
        ODE_Solver_Solve_history(zin, zout, 1.0e-8*zin, fabs(zin-ze), Sz_e, ODE_Solver_info_PDE_e);

        if(write_file)
        {
            ofile << zout
                  << " " << fabs(Sz_e.y[0])
                  << " " << const_me_gr*fabs(Sz_e.y[0])*pow(1.0+zout, 3)
                  << " " << Sz_e.y[1] << " " << fabs(Sz_e.y[1])
                  << " " << const_me_gr*Sz_e.y[1]*pow(1.0+zout, 4)
                  << " " << const_me_gr*fabs(Sz_e.y[1])*pow(1.0+zout, 4)
                  << " " << Sz_e.y[2] << " " << fabs(Sz_e.y[2])
                  << " " << compute_Drho_rho(DEF, zout, zs)*cosm.rho_g_1_cm3(0.0) << " ";

            // decay scenarios
            Photon_Injection_pars PIpars=DEF.inputs.initial.PIpars;
            double Gamma_dec=PIpars.Gamma_dec;
            double xav=PIpars.x_dec/(1.0+zout);
            double ninj=exp(-xav)/one_minus_exp_mx(xav);
            double fac=G21_Int_pl/G31_Int_pl * xav * Gamma_dec / cosm.H(zout) // /(1.0+zout)
                                             * exp( -pow((1.0+zout)/1.98e+6, 2.5) );
            double NXa3=exp(Sz_e.y[3]), NXa3stim=exp(Sz_e.y[4]);

            // NX solutions
            ofile  << NXa3 << " " << NXa3stim << " "
            // t_cos and t_dec which are essentially the integrals of dln NX a^3 / dz
                   << -Sz_e.y[3]/Gamma_dec << " " << cosm.t(zout) << " "
                   << -Sz_e.y[4]/Gamma_dec << " " << PIpars.t_dec_stim(zout, cosm) << " "
            // dln rho a^4 / ln z for finj=1
                   << fac*NXa3 << " " << fac*(1.0+2.0*ninj)*NXa3stim << " "
            // ln rho a^4 for finj=1
                   << Sz_e.y[5]
                   << endl;
        }

        zin=zout;
    }
    while(zout>ze);

    if(write_file) ofile.close();
    ODE_Solver_info_PDE_e.clear();

    // save Dlnrho_finj1
    startup.derived.Dlnrho_finj1=Sz_e.y[5];

    if(verbosity>=0) cout << " Solve_global_energetics :: Done. " << endl;

    return Sz_e.y[1]*pow(1.0+zout, 4)/cosm.rho_g_1_cm3(zout); // Drho_rho
}

//==================================================================================================
//
// properly solve the initial condition from total energetics of problem
//
//==================================================================================================
struct Solve_energetics_Data
{
    bool show;
    double zs, ze, Drho_rho_CMB;
    Cosmos *cosm;
    const inputs_def_PDE *startup;
    vars_PDE_def DEF;

    vector<double> lza, ta, DH_H, H;
    vector<double> rho_X, Drho_g, Dlnrho_CMB;

    Solve_energetics_Data()
    {
        show=0;
        cosm=NULL;
        startup=NULL;
    }

    void clear_z_info()
    {
        lza.clear();
        ta.clear();
        DH_H.clear();
        H.clear();
        rho_X.clear();
        Drho_g.clear();
        Dlnrho_CMB.clear();
    }
};

double func_Solve_energetics(double *f_X, void *p)
{
    Solve_energetics_Data &D=*(Solve_energetics_Data *)p;
    D.DEF.inputs.initial.f_X=*f_X;
    D.clear_z_info();

    int neq=4;
    ODE_solver_Solution Sz_e(neq);
    ODE_solver_accuracies tols_e(neq);
    ODE_Solver_data ODE_Solver_info_PDE_e;

    tols_e.rel.resize(neq, 1.0e-7);
    tols_e.abs.resize(neq, 1.0e-80);

    Sz_e.z=D.zs;
    double f_eV_to_g=const_me_gr/(const_me*1.0e+3);
    // y ==a^3 rho_X [in g / cm^3 ]
    Sz_e.y[0]=f_eV_to_g*D.DEF.inputs.initial.f_X*D.DEF.cosm->NH(0);
    // y ==a^4 Drho_g [with respect to rho_g_in < rho_CMB(z_in)]
    Sz_e.y[1]=0.0;
    // cosmic time variable
    // comment: t=t_start assumption is that t_start << t_X so the exact time does not matter [JC]
    Sz_e.y[2]=D.DEF.cosm->t(D.zs);
    // modification to Hubble (if include_hubble_change==1)
    Sz_e.y[3]=compute_DH_H(D.zs, &Sz_e.y[0], D.DEF); // will model this using OAE

    ODE_Solver_info_PDE_e.p=&D.DEF;
    ODE_Solver_info_PDE_e.LA_solver="Gaussian";
    ODE_Solver_set_up_solution_and_memory(Sz_e, tols_e, ODE_Solver_info_PDE_e, fcn_jac_large_energy, 0);

    double dz_z, dz_z_0=5.0e-3;
    double zin=D.zs, zout, dz;
    do
    {
        //================================================================================
        // set step-size
        //================================================================================
        if(fabs(D.zs/zin-1.0)<0.001) dz_z=1.0e-6;
        else dz_z=dz_z_0;

        dz=-dz_z*zin;
        zout=max(D.ze, zin+dz);
        if(D.ze<=1.0 && zout-D.ze<1.0e-2) zout=D.ze;

        //================================================================================
        // do time-step
        //================================================================================
        // comment JC: might have to do finer resolution for Greens function cases
        //================================================================================
        ODE_Solver_Solve_history_PDE_ODE_OAE(zin, zout, zout,
                                             1.0e-8*zin, fabs(zin-zout),
                                             Sz_e, ODE_Solver_info_PDE_e,
                                             neq-1, 1, 5);

        // save information for calling program
        D.lza.push_back(log(zout));
        D.ta.push_back(Sz_e.y[2]);
        D.DH_H.push_back(Sz_e.y[3]);
        D.H.push_back(D.DEF.Hz*(1.0+Sz_e.y[3]));

        D.Drho_g.push_back(Sz_e.y[1]);
        D.rho_X.push_back(Sz_e.y[0]);
        // save Drho_rho_CMB(z). This will be used to compute exact initial condition
        D.Dlnrho_CMB.push_back(Sz_e.y[1]/D.cosm->rho_g_g_cm3(0.0));

        zin=zout;
    }
    while(zout>D.ze);

    double rho_CMB_fin=D.cosm->rho_g_g_cm3(zout);
    double Drho_g=Sz_e.y[1]*pow(1.0+zout, 4);     // this is the total injected Drho_g
    double Drho_rhoCMB=Drho_g/rho_CMB_fin;

    if(D.show) cout << " func_Solve_energetics:: called with f_X = " << *f_X
                    << " Got Drho/rho_CMB = " << Drho_rhoCMB
                    << "\t with g(f_X) = " << Drho_rhoCMB-D.Drho_rho_CMB << endl;

    ODE_Solver_info_PDE_e.clear();
    Sz_e.clear(); tols_e.clear();

    return Drho_rhoCMB-D.Drho_rho_CMB; // these should start to agree if everything is done correctly
}

//==================================================================================================
double Solve_global_energetics_large(double zs, double ze,
                                     Cosmos &cosm,
                                     inputs_def_PDE &startup, bool save_results, int verbosity=0)
{

    string func=" Solve_global_energetics_large ::";

    if(verbosity>=0)
        cout << func << " Computing f_X from total energetics of the Universe " << endl;

    double Drho_rho_CMB=startup.initial.Drho_rho;

    Solve_energetics_Data D;
    D.ze=ze;
    D.zs=min(startup.initial.z_X*1.0e+5, 1.0e+13);    // start the computation at z>>zX
    D.Drho_rho_CMB=Drho_rho_CMB;                      // f_X will be determined to fit this
    D.cosm=&cosm;
    D.startup=&startup;
    // Per-iteration messages follow the same verbosity as the other messages here.
    D.show=(verbosity>=0);
    D.DEF.init(D.zs, D.ze, *D.cosm, *D.startup, Drho_rho_CMB, D.show);

    // this is Drho/rho_CMB without hubble changes
    double f_X_ref=D.DEF.inputs.initial.f_X;
    double Drho_rho_ref=compute_Drho_rho(D.DEF, D.ze, D.zs);
    
    double f_X_est=f_X_ref*Drho_rho_CMB/Drho_rho_ref; // works no matter which f_X was initially used
    double f_X_min=f_X_est/10.0, f_X_max=f_X_est*10.0;
    double f_X_err=1.0e-5;

    if(verbosity>=0)
        cout << func << " matching Dlnrho_CMB = " << Drho_rho_CMB << " at z < " << D.zs << endl << endl;

    double f_X=find_root_brent(func_Solve_energetics, &D,
                               f_X_min, f_X_max, f_X_err,
                               "Solve_global_energetics_large");

    // correct Drho_rho_CMB value by part z>zs (which is assumed to thermalize)
    int nz=D.lza.size();
    double Drho_rho_CMB_early;        // part of release before z=zs
    polint_JC(&D.lza[0], &D.Dlnrho_CMB[0], nz, log(zs), 4, &Drho_rho_CMB_early, &f_X_err);
    Drho_rho_CMB-=Drho_rho_CMB_early; // subtract from final values (assuming perfect thermalization)

    // setup splines for t(z) and DH_H(z) interpolation
    if(startup.initial.include_hubble_change)
    {
        vector<double> xa(nz), ya(nz);
        for(int k=0; k<nz; k++){ xa[nz-1-k]=D.lza[k]; ya[nz-1-k]=log(D.ta[k]); }
        startup.derived.mem_tz  =calc_spline_coeffies_JC(nz, &xa[0], &ya[0], "lnta");

        for(int k=0; k<nz; k++){ ya[nz-1-k]=log(D.H[k]); }
        startup.derived.mem_DH_H=calc_spline_coeffies_JC(nz, &xa[0], &ya[0], "H");

        startup.derived.zu=zs/1.01;
        startup.derived.zl=ze*1.01;
    }

    // update value f_X
    startup.initial.f_X=f_X;

    // show results
    if(verbosity>=0)
    {
    cout << "\n" << func << " estimated f_X_est= " << f_X_est << endl;
    cout << func << " required  f_X    = " << f_X << endl;
    cout << func << " total Dlnrho_CMB = " << Drho_rho_CMB << " at z < zs = " << zs
         << " --> DTeff/TCMB_initial = " << pow(1.0-Drho_rho_CMB, 0.25)-1.0 << endl;
    cout << func << " Done. " << endl << endl;
    }

    // Match the ordinary preliminary energetics output (write_outputs > 3).
    if(save_results)
    {
        // output results to file
        create_directory_if_it_does_not_exist("./temp/", 1);
        ofstream ofile("./temp/test_Hubble.dat");
        ofile.precision(10);

        for(int k=0; k<nz; k++)
        {
            double z=exp(D.lza[k]), Hz=cosm.H(z), H=D.H[k];
            ofile << z << " " << D.ta[k] << " " << D.DH_H[k] << " "
                  << H << " " << Hz << " " << H/Hz << " "
                  << D.rho_X[k] << " " << D.Drho_g[k] << " " << D.Dlnrho_CMB[k] << endl;
        }

        ofile.close();
    }

    // clean things up
    D.clear_z_info();

    return Drho_rho_CMB;
}

//==================================================================================================
//==================================================================================================
