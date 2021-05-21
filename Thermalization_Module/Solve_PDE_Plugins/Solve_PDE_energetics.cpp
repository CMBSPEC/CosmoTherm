//==================================================================================================
//
// Solve simple coupled equation for total energetics of problem
//
//==================================================================================================
double Solve_global_energetics(double zs, double ze, Cosmos &cosm,
                               string path, string endname,
                               inputs_def_PDE &startup,
                               bool write_file,
                               bool Sac_on)
{
    cout << " Computing solution for total energetics of the Universe. " << endl;

    vars_PDE_def DEF;
    double Drho_rho=1.0e+300;
    DEF.init(zs, ze, 1.0e-40, cosm, startup, Drho_rho, 0, 1);

    int neq=6;
    ODE_solver_Solution Sz_e(neq);
    ODE_solver_accuracies tols_e(neq);
    ODE_Solver_data ODE_Solver_info_PDE_e;

    tols_e.rel.resize(neq, 1.0e-6);
    tols_e.abs.resize(neq, 1.0e-80);

    Sz_e.z=zs;
    Sz_e.y[0]=0.0;
    Sz_e.y[1]=0.0;
    Sz_e.y[2]=0.0;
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

    double dz_z=1.0e-2;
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

    cout << "\n Done. " << endl << endl;

    cout << Sz_e.y[1]*pow(1.0+zout, 4)/cosm.rho_g_1_cm3(zout) << endl;

    return Sz_e.y[1]*pow(1.0+zout, 4)/cosm.rho_g_1_cm3(zout); // Drho_rho
}

//==================================================================================================
//==================================================================================================
