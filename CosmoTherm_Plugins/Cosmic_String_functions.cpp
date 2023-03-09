Results_Data run_CosmoTherm_default(const Parameters_from_initfile &pars, Cosmos &cosm);

//==================================================================================================
// To create Cosmic String database [26.02.2023 JC]
//==================================================================================================
void run_Cosmic_string_database(Parameters_from_initfile &parameters)
{
    parameters.runmode="default";

    //===========================================================================
    // setup grid in log Gmu and log Ic
    //===========================================================================
    vector<double> Gmu, Ic;
    
    init_xarr(1.0e-18, 1.0e-8  , Gmu, 20, 1, 0);
    init_xarr(1.0e-2 , 1.0e+12 , Ic , 20, 1, 0);

    //===========================================================================
    // setup cosmology objects for looping over Gmu
    //===========================================================================
    vector<Cosmos> cosmv(Gmu.size());
    for(int g=0; g<(int) Gmu.size(); g++) set_startup_data(parameters, cosmv[g]);
    
    //===========================================================================
    // CosmoTherm call for reference Xe
    //===========================================================================
    Parameters_from_initfile pref=parameters;
    pref.SPDE_pars.solver="PDE";
    pref.SPDE_pars.def_PDE_vars.heating_mode=0;
    pref.SPDE_pars.Grace_video=0;
    pref.SPDE_pars.write_outputs=0;
    pref.verbosity=-1;

    Results_Data res0=run_CosmoTherm_default(pref, cosmv[0]);

    //===========================================================================
    // standard call over multiple cosmic string models
    //===========================================================================
    vector<Results_Data> dumv(Ic.size());
    vector<vector<Results_Data>> resv(Gmu.size(), dumv);

    //===========================================================================
    // Sadly, the cosmology object is not threadsafe after all... [JC]
    //===========================================================================
//#ifdef OPENMP_ACTIVATED
//#pragma omp parallel for default(shared)
//#endif
    for(int g=0; g<(int) Gmu.size(); g++)
    {
        for(int i=0; i<(int) Ic.size(); i++)
        {
            Parameters_from_initfile pvar=parameters;
            pvar.SPDE_pars.def_PDE_vars.CSpars.Gmu=Gmu[g];
            pvar.SPDE_pars.def_PDE_vars.CSpars.cur=Ic [i];
            pvar.SPDE_pars.Grace_video=0;
            pvar.SPDE_pars.write_outputs=0;
            pvar.verbosity=-1;
            
            cout << " Gmu = " << Gmu[g] << " Ic = " << Ic[i] << endl;
            resv[g][i]=run_CosmoTherm_default(pvar, cosmv[g]);
        }
    }

    //===========================================================================
    // output distortion spectra
    //===========================================================================
    string root  =pref.path+"./Cosmic_string_database/";
    string rootDI=pref.path+"./Cosmic_string_database/DI/";
    string rootXe=pref.path+"./Cosmic_string_database/Xe/";
    
    create_directory_if_it_does_not_exist(root  , 1);
    create_directory_if_it_does_not_exist(rootDI, 1);
    create_directory_if_it_does_not_exist(rootXe, 1);

    ofstream ofileDI((rootDI+"./DI.dat").c_str());
    ofileDI.precision(16);
    ofileDI << "# x | DIref | DI1 | ... | DIN [Jy/sr] " << endl;
    
    for(int ix=0; ix<(int)resv[0][0].pyRes.x.size(); ix++)
    {
        ofileDI << resv[0][0].pyRes.x[ix] << " " << res0.DI[ix] << " ";
        
        for(int g=0; g<(int) Gmu.size(); g++)
            for(int i=0; i<(int) Ic.size(); i++)
                ofileDI << resv[g][i].DI[ix] << " ";
        
        ofileDI << endl;
    }

    ofileDI.close();

    //===========================================================================
    // output recombination histories spectra
    //===========================================================================
    long int count=1;
    for(int g=0; g<(int) Gmu.size(); g++)
        for(int i=0; i<(int) Ic.size(); i++)
        {
            ofstream ofileXe((rootXe+"./Xe_"+int_to_string(count++, 4)+pref.addname).c_str());
            ofileXe.precision(16);
            ofileXe << "# z | Xe | DXe_ref " << endl;
            
            for(int iz=0; iz<(int)resv[g][i].pyRes.z.size(); iz++)
                ofileXe << resv[g][i].pyRes.z [iz] << " "
                        << resv[g][i].pyRes.Xe[iz] << " "
                        << resv[g][i].pyRes.Xe[iz]-res0.pyRes.Xe[iz] << endl;

            ofileXe.close();
        }

    //===========================================================================
    // PCA projection
    //===========================================================================
    cout << "\n Performing PCA projection & other data checks" << endl;
    
    Xe_PCA_basis XePCA;
    FIRAS_Data FIRAS;
    PIXIE_Data PIXIE;
    ARCADE_Data ARC;
    LLFSS_Data Dow;

    ofstream ofileGmuIc((root+"./Gmu_Ic_Like_vals.dat").c_str());
    ofileGmuIc.precision(8);
    ofileGmuIc << "# model number | Gmu | Ic [GeV] |"
               << " Xe-Like | FIRAS-Like | PIXIE-Like | ARCADE-Like | Dowell-Like " << endl;
    count=1;
    
    for(int g=0; g<(int) Gmu.size(); g++)
    {
        for(int i=0; i<(int) Ic.size(); i++)
        {
            ofileGmuIc << count++ << " " << Gmu[g] << " " << Ic[i] << " ";
            
            vector<double> mui=XePCA.convert(resv[g][i].pyRes.z, resv[g][i].pyRes.Xe,
                                             res0      .pyRes.z, res0      .pyRes.Xe);
            
            vector<double> lnL=XePCA.lnLike(mui);
            
            //=======================================================================
            // checking other data tensions
            //=======================================================================
            // subtract reference distortion
            vector<double> DI=resv[g][i].DI;
            for(int i=0; i<(int) DI.size(); i++) DI[i]-=res0.DI[i];
            
            double lnLFIRAS =FIRAS.lnLike(resv[g][i].nu, DI);
            double lnLPIXIE =PIXIE.lnLike(resv[g][i].nu, DI);
            double lnLARCADE=ARC  .lnLike(resv[g][i].nu, DI);
            double lnLDowell=Dow  .lnLike(resv[g][i].nu, DI);
            
            ofileGmuIc << lnL.back() << " "
                       << lnLFIRAS << " " << lnLPIXIE << " "
                       << lnLARCADE << " " << lnLDowell << endl;
        }
    }
    
    ofileGmuIc.close();
}

//==================================================================================================
// To create script for Cosmic String database [26.02.2023 JC]
//==================================================================================================
void run_Cosmic_string_database_batch(Parameters_from_initfile &parameters,
                                      double Gmul, double Gmuu, int nGmu)
{
    // this is the basic parameter file as it is present
    file_content pfc;
    parser_read_file(parameters.parameter_file, pfc, 0);

    // setup computation for various values of Gmu
    vector<double> Gmu;
    init_xarr(Gmul, Gmuu, Gmu, nGmu, 1, 0);

    string path="./runfiles-Cosmic-Strings/";
    create_directory_if_it_does_not_exist(path, 1);
    string filejob=path+"job.batch";
    ofstream call_file(filejob.c_str());
    call_file << "echo '\n executing file" + path + "job.batch \n'" << endl;
    call_file << "cd .." << endl;
    call_file << "export OMP_NUM_THREADS=1" << endl;

    for(int r=0; r<nGmu; r++)
    {
        std::ostringstream str;
        str.clear();
        string npfile=path+"parameters."+int_to_string(r, 3)+parameters.addname;
        ofstream pfile(npfile.c_str());

        // run setups for single value of Gmu looping over Ic
        pfile << "runmode = default-Cosmic-string-database-Gmu " << endl;

        for(int l=1; l<(int)pfc.lines.size(); l++)
            pfile << pfc.lines[l] << endl;

        str << endl << "cosmic-string: Gmu = " << Gmu[r] << endl;
        str << "addition to filename at end = .Gmu_" << int_to_string(r+1, 3)
            << parameters.addname << endl;

        pfile << str.str();
        pfile.close();

        call_file << "echo ' ./CosmoTherm " + npfile << " > " +npfile+"-log &'" << endl;
        call_file << "./CosmoTherm " + npfile << " > " +npfile+"-log &" << endl;
    }

    call_file.close();

    // make runfile executable
    change_to_executable(filejob);

    // submit runfiles
    system(("cd "+path+"; ./job.batch").c_str());
}

//==================================================================================================
// To create Cosmic String database using batch run at fixed Gmu [26.02.2023 JC]
//==================================================================================================
void run_Cosmic_string_database_Gmu(Parameters_from_initfile &parameters,
                                    double Icl, double Icu, int nIc)
{
    parameters.runmode="default";
    
    //===========================================================================
    // setup grid in log Gmu and log Ic
    //===========================================================================
    vector<double> Ic;
    init_xarr(Icl, Icu, Ic, nIc, 1, 0);
    
    //===========================================================================
    // setup cosmology object
    //===========================================================================
    Cosmos cosm;
    set_startup_data(parameters, cosm);
    
    //===========================================================================
    // CosmoTherm call for reference Xe
    //===========================================================================
    Parameters_from_initfile pref=parameters;
    pref.SPDE_pars.solver="PDE";
    pref.SPDE_pars.def_PDE_vars.heating_mode=0;
    pref.SPDE_pars.Grace_video=0;
    pref.SPDE_pars.write_outputs=0;
    pref.verbosity=-1;
    
    Results_Data res0=run_CosmoTherm_default(pref, cosm);
    
    //===========================================================================
    // prepare directories
    //===========================================================================
    string root  =pref.path+"./Cosmic_string_database_Gmu/";
    string rootDI=pref.path+"./Cosmic_string_database_Gmu/DI/";
    string rootXe=pref.path+"./Cosmic_string_database_Gmu/Xe/";
    
    create_directory_if_it_does_not_exist(root  , 1);
    create_directory_if_it_does_not_exist(rootDI, 1);
    create_directory_if_it_does_not_exist(rootXe, 1);
    
    //===========================================================================
    // analysis settings
    //===========================================================================
    Xe_PCA_basis XePCA;
    FIRAS_Data FIRAS;
    PIXIE_Data PIXIE;
    ARCADE_Data ARC(1), ARCD(0);
    LLFSS_Data Dow(1), DowD(0);
    
    //===========================================================================
    // standard call over multiple cosmic string models
    //===========================================================================
    vector<Results_Data> resv(Ic.size());
    
    cout << "\n Will perform PCA projection & other data checks" << endl;
    
    ofstream ofileGmuIc((root+"./Like_Ic"+pref.addname).c_str());
    ofileGmuIc.precision(8);
    ofileGmuIc << "# model number | Gmu | Ic [GeV] |"
               << " Xe | FIRAS | PIXIE |"
               << " ARCADE-lim | Dowell-lim |"
               << " ARCADE-lim + Dowell-lim |"
               << " ARCADE-det | Dowell-det |"
               << " ARCADE-det + Dowell-det " << endl;
    
    double Gmu=pref.SPDE_pars.def_PDE_vars.CSpars.Gmu;
    for(int i=0; i<(int) Ic.size(); i++)
    {
        //=======================================================================
        // main call
        //=======================================================================
        Parameters_from_initfile pvar=parameters;
        pvar.SPDE_pars.def_PDE_vars.CSpars.cur=Ic [i];
        pvar.SPDE_pars.Grace_video=0;
        pvar.SPDE_pars.write_outputs=0;
        pvar.verbosity=-1;
        
        cout << " Gmu = " << Gmu << " Ic = " << Ic[i] << endl;
        resv[i]=run_CosmoTherm_default(pvar, cosm);
        
        //=======================================================================
        // output recombination histories spectra
        //=======================================================================
        ofstream ofileXe((rootXe+"./Xe_Ic_"+int_to_string(i+1, 3)+pref.addname).c_str());
        ofileXe.precision(10);
        ofileXe << "# z | Xe | DXe_ref " << endl;
        
        for(int iz=0; iz<(int)resv[i].pyRes.z.size(); iz++)
            ofileXe << resv[i].pyRes.z [iz] << " "
                    << resv[i].pyRes.Xe[iz] << " "
                    << resv[i].pyRes.Xe[iz]-res0.pyRes.Xe[iz]<< endl;
        
        ofileXe.close();
        
        //=======================================================================
        // PCA projection
        //=======================================================================
        ofileGmuIc << i+1 << " " << Gmu << " " << Ic[i] << " ";
        
        vector<double> mui=XePCA.convert(resv[i].pyRes.z, resv[i].pyRes.Xe,
                                         res0   .pyRes.z, res0   .pyRes.Xe);
        
        vector<double> lnL=XePCA.lnLike(mui);
        
        //=======================================================================
        // checking other data tensions
        //=======================================================================
        // subtract reference distortion
        vector<double> DI=resv[i].DI;
        for(int i=0; i<(int) DI.size(); i++) DI[i]-=res0.DI[i];
        
        double lnLFIRAS  =FIRAS.lnLike(resv[i].nu, DI);
        double lnLPIXIE  =PIXIE.lnLike(resv[i].nu, DI);
        double lnLARCADE =ARC  .lnLike(resv[i].nu, DI);
        double lnLDowell =Dow  .lnLike(resv[i].nu, DI);
        double lnLARCADED=ARCD  .lnLike(resv[i].nu, DI);
        double lnLDowellD=DowD  .lnLike(resv[i].nu, DI);

        ofileGmuIc << lnL.back() << " "
                   << lnLFIRAS << " " << lnLPIXIE << " "
                   << lnLARCADE << " " << lnLDowell << " "
                   << lnLARCADE+lnLDowell << " "
                   << lnLARCADED << " " << lnLDowellD << " "
                   << lnLARCADED+lnLDowellD << " "
                   << endl;
        
        // free memory
        resv[i].pyRes.clear();
    }
    
    ofileGmuIc.close();
    
    //===========================================================================
    // output distortion spectra
    //===========================================================================
    ofstream ofileDI((rootDI+"./DI_Ic"+pref.addname).c_str());
    ofileDI.precision(10);
    ofileDI << "# Gmu = " << Gmu << endl;
    ofileDI << "# Ic = 0.0 ";
    for(int i=0; i<(int) Ic.size(); i++) ofileDI << Ic[i] << " ";
    ofileDI << endl;
    ofileDI << "# x | DIref | DI1 | ... | DIN [Jy/sr] " << endl;
    
    for(int ix=0; ix<(int)res0.pyRes.x.size(); ix++)
    {
        ofileDI << res0.pyRes.x[ix] << " " << res0.DI[ix] << " ";
        
        for(int i=0; i<(int) Ic.size(); i++)
            ofileDI << resv[i].DI[ix] << " ";
        
        ofileDI << endl;
    }
    
    ofileDI.close();

    return;
}

//==================================================================================================
// cosmic string functions [add Bryce Cyr and JC]
//==================================================================================================
void output_cosmic_string_analytics(string path, Cosmos &cosm)
{
    create_directory_if_it_does_not_exist(path, 1);

    string fname=path+"./Cosmic_String_outputs.dat";
    ofstream ofile(fname.c_str());
    ofile.precision(8);

    // Initializes grid. init_xarr(starting redshift, end redshift, vector to initizalize
    // number of gridpoints, 1 = log-log (= 0 linear, 2 for log-linear), messflag). in routines.cpp
    vector<double> zarr;
    init_xarr(1.0e+1, 1.0e+7, zarr, 500, 1, 0);

    for(int i=0; i<(int)zarr.size(); i++)
    {
        double z=zarr[i];

        // SI units
        double tcos=cosm.t(z);
        double z_eq=cosm.get_z_eq();
        double dt_dz=cosm.dt_dz(z);

        // particle physics units
        double norm = 1.0e+11;       // == I/[Gamma^(3/2) Gmu]
        double alpha_cs=0.18;
        double Gamma_gamma=10.0;
        double dt_dz_GeV=dt_dz/const_hbar_GeV;
        double TCMB_GeV=cosm.Get_T_CMB0_eV()/1.0e+9;
        double rho_CMB_0=PI2/15.0*pow(TCMB_GeV, 4);

        // here G31_Int_pl == Pi^4/15
        double coefficient=(2.0/3.0)*alpha_cs*Gamma_gamma/sqrt(const_G_GeV)/rho_CMB_0;
        double Qdot_rhoCMB=- norm * coefficient * dt_dz_GeV/pow(tcos/const_hbar_GeV, 3)/pow((1.0+z), 4);

        // here G21_Int_pl == 2 \zeta(3)
        double Nnorm = 1.0e+8;      // == I*Gamma^{1/3}/Gmu^{1/6} (whats a good value?)
        // Note: Nnorm and norm are both normalized to I == 1.2 10^5 GeV and Gmu = 1.5 10^-11
        double NGammaApprox = 0.843876;   // == \Gamma(2/3)*\Gamma(7/6)*\Gamma(7/3)/\sqrt(pi)
        double Ncmb_0 = pow(TCMB_GeV, 3)*G21_Int_pl/PI2;
        double xmin = 8.6e-3*pow((1.0+z)/2.0e+6, 0.5)*pow(1.0+pow((1.0+z)/3.8e+5, -2.344), 0.5);

        double Ncoefficient = (1.0/3.0)*NGammaApprox*alpha_cs*Gamma_gamma*pow(TCMB_GeV, -2.0/3.0)*pow(Ncmb_0, -1.0);
        double Ndot_NCMB =- norm*Nnorm * Ncoefficient * pow(xmin, -2.0/3.0) * pow(tcos/const_hbar_GeV, -8.0/3.0) * pow(1.0+z, -2.0/3.0) * dt_dz_GeV * pow((1.0+z), -3.0);

        if(z<=z_eq)
        {
            double t_eq=cosm.t(z_eq);
            Qdot_rhoCMB *= sqrt(t_eq/tcos);

            Ndot_NCMB *= sqrt(t_eq/tcos);
        }
        // Below, multiplying by 1+z gives us dQ/dln(z)
        ofile << z << " " << Qdot_rhoCMB*(1+z) << " " << Ndot_NCMB*(1+z) << endl;
    }

    ofile.close();

    return;
}


//==================================================================================================
//==================================================================================================
