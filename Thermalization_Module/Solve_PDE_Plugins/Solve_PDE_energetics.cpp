//==================================================================================================
//
// Solve simple coupled equation for total energetics of problem
//
//==================================================================================================
double Solve_global_energetics(double zs, double ze, Cosmos &cosm,
                               inputs_def_PDE &startup,
                               bool write_file, string path, string endname,
                               bool Sac_on)
{
    cout << " Solve_global_energetics ::"
         << " Computing solution for total energetics of the Universe. " << endl;

    vars_PDE_def DEF;
    double Drho_rho=1.0e+300;
    DEF.init(zs, ze, cosm, startup, Drho_rho, 0, 1);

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

    double dz_z=1.0e-3;
    double zin=zs, zout, dz;
    do
    {
        //================================================================================
        // set step-size
        //================================================================================
        dz=-dz_z*zin;
        zout=max(ze, zin+dz);
        if(ze<=1.0 && zout-ze<1.0e-3) zout=ze;

        //================================================================================
        // do time-step
        //================================================================================
        // comment JC: might have to do finer resolution for Greens function cases
        //================================================================================
        ODE_Solver_Solve_history(zin, zout, 1.0e-8*zin, 0.2*fabs(zin-ze), Sz_e, ODE_Solver_info_PDE_e);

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
            double Gamma_X=DEF.inputs.initial.Gamma_dec;
            double xav=DEF.inputs.initial.x_dec/(1.0+zout);
            double ninj=exp(-xav)/one_minus_exp_mx(xav);
            double fac=G21_Int_pl/G31_Int_pl * xav * Gamma_X / cosm.H(zout) // /(1.0+zout)
                                             * exp( -pow((1.0+zout)/1.98e+6, 2.5) );
            double NXa3=exp(Sz_e.y[3]), NXa3stim=exp(Sz_e.y[4]);

            // NX solutions
            ofile  << NXa3 << " " << NXa3stim << " "
            // t_cos and t_dec which are essentially the integrals of dln NX a^3 / dz
                   << -Sz_e.y[3]/Gamma_X << " " << cosm.t(zout) << " "
                   << -Sz_e.y[4]/Gamma_X << " " << t_dec_stim(zout, DEF.inputs.initial.x_dec, cosm) << " "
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

    cout << " Solve_global_energetics :: Done. " << endl << endl;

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
    double zs, ze;
    Cosmos *cosm;
    inputs_def_PDE *startup;

    Solve_energetics_Data()
    {
        show=0;
        cosm=NULL;
        startup=NULL;
    }
};

double func_Solve_energetics(double *Drho_rho, void *p)
{
    Solve_energetics_Data &D=*(Solve_energetics_Data *)p;

    vars_PDE_def DEF;
    DEF.init(D.zs, D.ze, *D.cosm, *D.startup, *Drho_rho, 0, D.show);

    //int neq=6;
    int neq=2;
    ODE_solver_Solution Sz_e(neq);
    ODE_solver_accuracies tols_e(neq);
    ODE_Solver_data ODE_Solver_info_PDE_e;

    tols_e.rel.resize(neq, 1.0e-7);
    tols_e.abs.resize(neq, 1.0e-80);

    Sz_e.z=D.zs;
//    Sz_e.y[0]=0.0;  // y ==a^3 rho_x
//    Sz_e.y[1]=0.0;  // y ==a^4 Drho_g [with respect to rho_g_in < rho_CMB(z_in)]
//    Sz_e.y[2]=0.0;  // y ==rho-1; rho=Te/Tg
//    Sz_e.y[3]=0.0;  // y == ln NX a^3  well before decay
//    Sz_e.y[4]=0.0;  // y == ln NX a^3  well before decay
//    Sz_e.y[5]=0.0;  // y == Drho/rho_tot

    double f_eV_to_g=const_me_gr/(const_me*1.0e+3);
    // y ==a^3 rho_X [in g / cm^3 ]
    Sz_e.y[0]=f_eV_to_g*DEF.inputs.initial.f_X*DEF.cosm->NH(0);
    // y ==a^4 Drho_g [with respect to rho_g_in < rho_CMB(z_in)]
    Sz_e.y[1]=0.0;
    
    ODE_Solver_info_PDE_e.p=&DEF;
    //ODE_Solver_set_up_solution_and_memory(Sz_e, tols_e, ODE_Solver_info_PDE_e, fcn_jac_energy, 0);
    ODE_Solver_set_up_solution_and_memory(Sz_e, tols_e, ODE_Solver_info_PDE_e, fcn_jac_large_energy, 0);

//    ofstream ofile("./test.dat");
//    ofile.precision(10);
    
    double dz_z=1.0e-3;
    double zin=D.zs, zout, dz;
    do
    {
        //================================================================================
        // set step-size
        //================================================================================
        dz=-dz_z*zin;
        zout=max(D.ze, zin+dz);
        if(D.ze<=1.0 && zout-D.ze<1.0e-3) zout=D.ze;

        //================================================================================
        // do time-step
        //================================================================================
        // comment JC: might have to do finer resolution for Greens function cases
        //================================================================================
        ODE_Solver_Solve_history(zin, zout, 1.0e-8*zin, 0.2*fabs(zin-D.ze), Sz_e, ODE_Solver_info_PDE_e);

        zin=zout;

//        ofile << zout << " " << Sz_e.y[0]/(1.0+zout) << " " << Sz_e.y[1] << " "
//              << Sz_e.y[1]+D.cosm->rho_g_g_cm3(0.0)*pow(DEF.Tg_fac, 4) << " " << D.cosm->rho_g_g_cm3(0.0)<< endl;
    }
    while(zout>D.ze);

    ODE_Solver_info_PDE_e.clear();
    Sz_e.clear(); tols_e.clear();

    double rho_CMB_fin=D.cosm->rho_g_g_cm3(zout);
    double rho_g_ref_fin  =rho_CMB_fin*pow(DEF.Tg_fac, 4);
    double Drho_g=Sz_e.y[1]*pow(1.0+zout, 4)+rho_g_ref_fin-rho_CMB_fin; // this is the total Drho_g
    double Drho_rhoCMB=Drho_g/rho_CMB_fin;
    double Drho_rhoin =Drho_g/rho_g_ref_fin;

    if(D.show) cout << " func_Solve_energetics:: called with Drho/rho = " << *Drho_rho
                    << " Got Drho/rho_in = " << Drho_rhoin
                    << " and Drho/rho_CMB = " << Drho_rhoCMB
                    << " DTeff/TCMB " << DEF.Tg_fac-1.0 << endl;
    //wait_f_r();
//    ofile.close();

    return Sz_e.y[1]+D.cosm->rho_g_g_cm3(0.0)*pow(DEF.Tg_fac, 4)-D.cosm->rho_g_g_cm3(0.0);
    //return *Drho_rho-Drho_rhoin; // these should start to agree if everything is done correctly
}

//==================================================================================================
double Solve_global_energetics_large(double zs, double ze, Cosmos &cosm, inputs_def_PDE &startup)
{
    cout << " Solve_global_energetics_large ::"
         << " Computing solution for total energetics of the Universe. " << endl;

    Solve_energetics_Data D;
    D.ze=ze;
    D.zs=zs;
    D.cosm=&cosm;
    D.startup=&startup;
    D.show=0;

    vars_PDE_def DEF;
    double Drho_rho_s=1.0e+300;
    DEF.init(D.zs, D.ze, *D.cosm, *D.startup, Drho_rho_s, 0, D.show);

    // this really is like Drho/rho_CMB
    double Drho_rho_est=compute_Drho_rho(DEF, ze, zs);

    //double Drho_rho_min=Drho_rho_est/100.0, Drho_rho_max=min(Drho_rho_est*100.0, 1.0-1.0e-6);
    double Drho_rho_min=Drho_rho_est/100.0, Drho_rho_max=Drho_rho_est*1.0e+2;
    double err=Drho_rho_est*2.5e-5;

    double Drho_rho_result=find_root_brent(func_Solve_energetics, &D,
                                           Drho_rho_min, Drho_rho_max, err,
                                           "Solve_global_energetics_large");

    cout << " Solve_global_energetics_large :: estimated Drho/rho_in= " << Drho_rho_est
         << "\t --> DTeff/TCMB_initial = " << 1.0/pow(1.0+Drho_rho_est, 0.25)-1.0 << endl;
    cout << " Solve_global_energetics_large :: actual    Drho/rho_in= " << Drho_rho_result
         << "\t --> DTeff/TCMB_initial = " << 1.0/pow(1.0+Drho_rho_result, 0.25)-1.0 << endl;
    cout << " Solve_global_energetics_large :: Done. " << endl << endl;

    return Drho_rho_result;
}

//==================================================================================================
//==================================================================================================
