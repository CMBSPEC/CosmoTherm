Results_Data run_CosmoTherm_default(const Parameters_from_initfile &pars, Cosmos &cosm);

//==================================================================================================
// To create script for soft photon injection database [March 2023 SA]
//==================================================================================================
void run_Soft_Photon_database_batch(Parameters_from_initfile &parameters,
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
        string npfile=path+"parameters."+int_to_string(r, 3)+".dat";
        ofstream pfile(npfile.c_str());

        // run setups for single value of Gmu looping over Ic
        pfile << "runmode = default-Cosmic-string-database-Gmu " << endl;

        for(int l=1; l<(int)pfc.lines.size(); l++)
            pfile << pfc.lines[l] << endl;

        str << endl << "cosmic-string: Gmu = " << Gmu[r] << endl;
        str << "addition to filename at end = .Gmu_" << int_to_string(r+1, 3) << ".dat" << endl;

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
// To create soft photon injection database using batch run at fixed xinj [March 2023 SA]
//==================================================================================================
void run_Soft_Photon_database_xinj(Parameters_from_initfile &parameters,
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
    ARCADE_Data ARC;
    LLFSS_Data Dow;
    
    //===========================================================================
    // standard call over multiple cosmic string models
    //===========================================================================
    vector<Results_Data> resv(Ic.size());
    
    cout << "\n Will perform PCA projection & other data checks" << endl;
    
    ofstream ofileGmuIc((root+"./Like_Ic"+pref.addname).c_str());
    ofileGmuIc.precision(8);
    ofileGmuIc << "# model number | Gmu | Ic [GeV] |"
               << " Xe-Like | FIRAS-Like | PIXIE-Like |"
               << " ARCADE-Like | Dowell-Like " << endl;
    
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
        
        double lnLFIRAS =FIRAS.lnLike(resv[i].nu, DI);
        double lnLPIXIE =PIXIE.lnLike(resv[i].nu, DI);
        double lnLARCADE=ARC  .lnLike(resv[i].nu, DI);
        double lnLDowell=Dow  .lnLike(resv[i].nu, DI);
        
        ofileGmuIc << lnL.back() << " "
                   << lnLFIRAS << " " << lnLPIXIE << " "
                   << lnLARCADE << " " << lnLDowell << endl;
        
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
//==================================================================================================
