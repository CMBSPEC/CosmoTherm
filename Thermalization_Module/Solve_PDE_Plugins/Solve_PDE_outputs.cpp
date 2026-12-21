// Author: Jens Chluba
// Contributors: Boris Bolliet

//==================================================================================================
//
// decide which outputs
//
//==================================================================================================
struct File_outputs
{
    string path, exten;

    bool save_final_spec;
    bool save_temp_sol;
    bool save_Xi_Drho_sol;
    bool save_rest;
    bool save_Xe_etc;
    bool save_Lyc_info;
    bool save_g21cm_info;
    bool save_spectrum_21cm;
    bool save_CS_etc;

    ofstream Dn_file_f;  // final distortion output
    ofstream Dn_file_i;  // initial distortion output
    ofstream Te_file;    // temperatures
    ofstream ye_file;    // solution for y(z)
    ofstream drhodz_file;// output heating rates
    ofstream f_z_file;   // general redshift dependent functions
    ofstream Xi_file;    // solutions to populations
    ofstream rho_file;   // energy densities
    ofstream Xe_file;    // Xe, Xp, etc
    //ofstream DXi_file;   // DXi from iteration
    ofstream Lyc_file;   // Lyc-info
    ofstream g21cm_file; // 21cm-info
    ofstream spectrum_21cm_file;   //Intensity at 1.4 GHz at z
    ofstream CS_file;    // cosmic string outputs if in this mode

    // default values
    File_outputs()
    {
        path="./";
        exten="";
        save_final_spec=1;
        save_temp_sol=save_Xi_Drho_sol=save_rest=save_Xe_etc=save_Lyc_info=save_g21cm_info=0;
        save_CS_etc=0;
        save_spectrum_21cm=0;
    }

    void open_files();
    void close_files();
};

//==================================================================================================
//
// simple prep
//
//==================================================================================================
void open_file(ofstream &f, string fname, int prec)
{
    f.open(fname.c_str());
    f.precision(prec);
    return;
}

void File_outputs::open_files()
{
    File_outputs &outs=*this;

    create_directory_if_it_does_not_exist(outs.path, 1);
    
    // for movie outputs if needed
    create_directory_if_it_does_not_exist(outs.path+"./temp", 1);
    create_directory_if_it_does_not_exist(outs.path+"./temp/Sol", 1);
    create_directory_if_it_does_not_exist(outs.path+"./temp/JPEG", 1);

    if(outs.save_final_spec)
    {
        open_file(outs.Dn_file_f, outs.path+"Dn_final"+outs.exten, 16);
        open_file(outs.Dn_file_i, outs.path+"Dn_initial"+outs.exten, 16);
    }
    
    if(outs.save_temp_sol)
    {
        open_file(outs.Te_file, outs.path+"Temperatures"+outs.exten, 16);
        open_file(outs.ye_file, outs.path+"ye"+outs.exten, 16);
        open_file(outs.drhodz_file, outs.path+"Heating_rates"+outs.exten, 16);
    }

    if(outs.save_Xi_Drho_sol)
    {
        open_file(outs.rho_file, outs.path+"Energies"+outs.exten, 16);
        open_file(outs.Xi_file, outs.path+"Xi"+outs.exten, 16);
    }

    if(outs.save_rest)
        open_file(outs.f_z_file, outs.path+"functions_z"+outs.exten, 16);

    if(outs.save_Xe_etc)
        open_file(outs.Xe_file, outs.path+"Xe_Xp_etc"+outs.exten, 16);
    
    //if(outs.DXi_file)
    //    open_file(outs.DXi_file, outs.path+"Xi_Sols"+outs.exten, 16);

    if(outs.save_Lyc_info)
        open_file(outs.Lyc_file, outs.path+"Lyc_Info"+outs.exten, 16);

    if(outs.save_g21cm_info)
        open_file(outs.g21cm_file, outs.path+"Global_21cm_modelling"+outs.exten, 16);

    if(outs.save_spectrum_21cm)
        open_file(outs.spectrum_21cm_file, outs.path+"21cm_z"+outs.exten, 16);

    if(outs.save_CS_etc)
        open_file(outs.CS_file, outs.path+"Cosmic_string_info"+outs.exten, 16);

    return;
}

void File_outputs::close_files()
{
    File_outputs &outs=*this;

    outs.Dn_file_f.close();
    outs.Dn_file_i.close();
    outs.Te_file.close();
    outs.ye_file.close();
    outs.drhodz_file.close();
    outs.rho_file.close();
    outs.Xi_file.close();
    outs.f_z_file.close();
    outs.Xe_file.close();
    //outs.DXi_file.close();
    outs.Lyc_file.close();
    outs.g21cm_file.close();
    outs.spectrum_21cm_file.close();
    outs.CS_file.close();
}

//==================================================================================================
//
// dump all parameter info
//
//==================================================================================================
void write_parameter_info(string path, string exten,
                          const Cosmos &cosm,
                          const inputs_Solve_PDE &sPDE,
                          const inputs_def_PDE &dPDE)
{
    std::ostringstream str;
    cosm.create_sstring(str);
    sPDE.create_sstring(str, 0);
    dPDE.create_sstring(str);

    create_directory_if_it_does_not_exist(path+"run_info", 1);

    ofstream ofile((path+"run_info/"+"parameter_info"+exten).c_str());
    ofile << str.str();
    ofile.close();

    return;
}

//==================================================================================================
//
// create header for runmode
//
//==================================================================================================
string create_parameter_info(const inputs_def_PDE &settings, double T0)
{
    std::ostringstream str;

    if(settings.initial.include_photon_injection_decay)
    {
        str << "########################################################################" << endl;
        str << "# x_dec = " << settings.initial.PIpars.x_dec << endl;
        str << "# m_X = " << settings.initial.PIpars.x_dec*2.0*const_kB/const_e*T0 << " eV" << endl;
        str << "# Gamma_dec = " << settings.initial.PIpars.Gamma_dec << endl;
        str << "# f_dec = " << settings.initial.PIpars.f_dec << endl;
        str << "# f_dm = " << settings.derived.f_dm << endl;
        str << "# stimulated decay = " << settings.initial.PIpars.stim << endl;
        str << "########################################################################" << endl;
    }

    return str.str();
}

//==================================================================================================
//
// temperature and ye output
//
//==================================================================================================
void output_temperature_solution(ofstream &ofile,
                                 const General_Solution_info &SI,
                                 const vars_PDE_def &DEF,
                                 bool write_header=0)
{
    double zout=SI.z, Te=SI.Te, Tg=SI.Tg, Tz=SI.Tz;
    double Tg_rho=DEF.Get_Tg_eff_rho();
    double Tg_N=DEF.Get_Tg_eff_N();
    const bool dcpack=DEF.inputs.initial.emission_mode==5;

    if(write_header) {
        ofile << "########################################################################" << endl;
        ofile << "# Output generated by " << CosmoThermVersion << endl;
        ofile << "# Output function is 'output_temperature_solution' " << endl;
        ofile << "# The columns are: " << endl;
        ofile << "# z ";
        // 2-6
        ofile << "| Tz | Te | Tg | Tg_rho | Tg_N  ";
        // 7-12
        ofile << "| Te/Tz-1.0 | fabs(Te/Tz-1.0) ";
        ofile << "| Tg_rho/Tz-1.0 | fabs(Tg_rho/Tz-1.0) ";
        ofile << "| Tg_N/Tz-1.0 | fabs(Tg_N/Tz-1.0) ";
        // 13-18
        ofile << "| Te/Tg-1.0 | fabs(Te/Tg-1.0) ";
        ofile << "| Tg_rho/Tg-1.0 | fabs(Tg_rho/Tg-1.0) ";
        ofile << "| Tg_N/Tg-1.0 | fabs(Tg_N/Tg-1.0) ";
        // 19-20
        ofile << "| cosm->Te | cosm->TCMB ";
        // 21-23
        if(dcpack) ofile << "| Th_g^2*I4_Int_pl | Th_g^2*Idc | (Tg_N/Tg)^5-1.0 " << endl;
        else ofile << "| Th_z^2*I4_Int_pl | Th_g^2*Idc | (Th_g/Th_z)^2*Idc/I4_Int_pl-1.0 " << endl;
        ofile << "########################################################################" << endl;
        return;
    }
    
    ofile << zout << " "
          // 2-6: individual temperatures in Kelvin
          << Tz << " " << Te << " " << Tg << " " << Tg_rho << " " << Tg_N << " "
          // 7-12: temperature with respect to Tz=T0(1+z), aka the standard CMB temperature
          << Te/Tz-1.0 << " " << fabs(Te/Tz-1.0) << " "
          << Tg_rho/Tz-1.0 << " " << fabs(Tg_rho/Tz-1.0) << " "
          << Tg_N/Tz-1.0 << " " << fabs(Tg_N/Tz-1.0) << " "
          // 13-18: temperatures with respect to the momentary reference temperature Tg
          << Te/Tg-1.0 << " " << fabs(Te/Tg-1.0) << " "
          << Tg_rho/Tg-1.0 << " " << fabs(Tg_rho/Tg-1.0) << " "
          << Tg_N/Tg-1.0 << " " << fabs(Tg_N/Tg-1.0) << " "
          // 19-20: individual temperatures
          << DEF.cosm->Te(zout) << " " << DEF.cosm->TCMB(zout) << " "
          // 21-23: DC emissivity info
          << pow(dcpack ? DEF.Th_g : DEF.Th_z, 2)*I4_Int_pl << " "
          << pow(DEF.Th_g, 2)*DEF.Idc << " "
          << (dcpack ? DEF.DIdc/I4_Int_pl : pow(DEF.Th_g/DEF.Th_z, 2)*DEF.Idc/I4_Int_pl-1.0)
          << " " << endl;

    return;
}

void output_ye_solution(ofstream &ofile, const General_Solution_info &SI,
                        bool write_header=0)
{
    if(write_header) {
        ofile << "########################################################################" << endl;
        ofile << "# Output generated by " << CosmoThermVersion << endl;
        ofile << "# Output function is 'output_ye_solution' " << endl;
        ofile << "# The columns are: " << endl;
        ofile << "# z | ye | Dye | yg " << endl;
        ofile << "########################################################################" << endl;
        return;
    }
    
    ofile << SI.z << " " << SI.ye << " " << SI.Dye << " " << SI.yg << endl;

    return;
}

void output_rho_solution(ofstream &ofile, double zout, const vars_PDE_def &DEF,
                         bool write_header=0)
{
    if(write_header) {
        ofile << "########################################################################" << endl;
        ofile << "# Output generated by " << CosmoThermVersion << endl;
        ofile << "# Output function is 'output_rho_solution' " << endl;
        ofile << "# The columns are: " << endl;
        ofile << "# z | Get_DG21_G21 | Get_DG31_G31 | Get_DT_Tg_shift_tot ";
        ofile << "| Get_DTg_Tz_rho_in | Get_DTg_Tz_N_in " << endl;
        ofile << "########################################################################" << endl;
        return;
    }
    
    ofile << zout << " "
          << DEF.Get_DG21_G21() << " " << DEF.Get_DG31_G31() << " "
          << DEF.Get_DT_Tg_shift_tot() << " " << DEF.Get_DTg_Tz_rho_in() << " "
          << DEF.Get_DTg_Tz_N_in()
          << endl;

    return;
}

void output_heating_rates(ofstream &ofile,
                          const General_Solution_info &SI,
                          const vars_PDE_def &DEF, bool write_header=0)
{
    if(write_header) {
        ofile << "########################################################################" << endl;
        ofile << "# Output generated by " << CosmoThermVersion << endl;
        ofile << "# Output function is 'output_heating_rates' " << endl;
        ofile << "# The columns are: " << endl;
        ofile << "# z | drhodlnz_external | drhodlnz_Hubble | drhodlnz_CS | drhodlnz_em ";
        ofile << "| drhodlnz_Lyc | drhodlnz_reion ";
        ofile << "| drhodlnz_low | drhodlnz_high_heat " << endl;
        ofile << "########################################################################" << endl;
        return;
    }
    
    // Comment: negative net-rate means heating, since this is d(Te/Tg)/dz [JC]
    double f=(1.0+SI.z); // *DEF.alpha_h/DEF.NH;
    ofile << SI.z << " "
          // external heating & Hubble term
          << DEF.drhodz_external*f << " " << DEF.drhodz_Hubble*f << " "
          // Compton term
          << DEF.drhodz_CS*f << " "
          // heating/cooling form free-free & DC terms
          << DEF.drhodz_em*f << " "
          // Ly-c terms
          << DEF.drhodz_Lyc*f << " "
          // reionization module terms
          << DEF.drhodz_reion*f << " "
          // partial heating from photon sources
          << DEF.drhodz_low*f << " " << DEF.drhodz_high_heat*f << " "
          << endl;

    return;
}

//==================================================================================================
void output_Xi_solution(ofstream &ofile, double zout, const vars_PDE_def &DEF, bool write_header=0)
{
    if(write_header) {
        ofile << "########################################################################" << endl;
        ofile << "# Output generated by " << CosmoThermVersion << endl;
        ofile << "# Output function is 'output_Xi_solution' " << endl;
        ofile << "# The columns are: " << endl;
        ofile << "# z | Get_Xe | Get_Te_Tg | cosm->Xe | cosm->Te_Tg " << endl;
        ofile << "########################################################################" << endl;
        return;
    }
    
    ofile << zout << " "
          << DEF.Get_Xe() << " " << DEF.Get_Te_Tg() << " "
          << DEF.cosm->Xe(zout) << " " << DEF.cosm->Te_Tg(zout)
          << endl;

    return;
}

//==================================================================================================
void output_Xi_solution_full(ofstream &ofile,
                             const General_Solution_info &SI,
                             const Solver_Run_parameters &RP,
                             const vars_PDE_def &DEF)
{
    double z=SI.z, Tg=SI.Tg, Te=SI.Te;

    std::ostringstream str;
    str << z << " ";
    str << DEF.XHI << " " << DEF.Xp << " ";
    str << DEF.XHeI  << " " << DEF.XHeII << " " << DEF.XHeIII << " ";
    // Xe
    str << DEF.Xe << " " << DEF.cosm->Xe(z) << " ";
    // Te
    str << Te << " " << Te/Tg << " Drho= " << Te/Tg-1.0 << " ";
    // remaining solutions [if added]
    //for(int n=4; n<nODE; n++) str << Sz.y[nx+n] << " ";
    str << " Ly-c: "
        << DEF.Get_dXHI1s_dz_phot() << " "
        << DEF.Get_dXHeI1s_dz_phot() << " "
        << DEF.Get_dXHeII1s_dz_phot() << " ";
    
    if(RP.show_messages>=1) cout << " " << str.str() << endl;
    ofile << str.str() << endl;

    return;
}

//==================================================================================================
//
// to output solution for spectrum at 1.4 GHz at z
//
//==================================================================================================
void spectrum_21cm_z(ofstream &ofile,
                     const General_Solution_info &SI,
                     const vars_PDE_def &V)
{
    //double T0=SI.T0, Tg=SI.Tg, Te=SI.Te;
    int j=0;

    // TODO: Sandeep use simple distortion interpolation instead?
    if(SI.z<50.0)
    {
        for(int i=0; i<V.nx; i++)
        {
            double x=V.x[i];
            double xi=(1.4/56.75)/(1.0+SI.z);
            if(x<xi) j=i;
            else break;
        }
        double y=V.Dnx[j];
        double npl_x=nbb_func(V.x[j]);
        //double fac=2.0*const_h/const_cl/const_cl/pow(const_h_kb/T0, 3)*1.0e+23; // ~ 2.701e+8

        ofile << SI.z
              << " " << j << " "
              << " " << y*pow(V.x[j],3) << " " << (npl_x)*pow(V.x[j],3)
              << " " << fabs(y/npl_x) << " " << V.x[j] << " "
              << " " << fabs(y) << " "
              << endl;
    }
    return;
}

//==================================================================================================
void output_CS_info(ofstream &ofile,
                    const General_Solution_info &SI,
                    const Solver_Run_parameters &RP,
                    const vars_PDE_def &DEF, bool write_header=0)
{
    if(write_header) {
        ofile << "########################################################################" << endl;
        ofile << "# Output generated by " << CosmoThermVersion << endl;
        ofile << "# Output function is 'output_CS_info' " << endl;
        ofile << "# The columns are: " << endl;
        ofile << "# z | Cosmic_Strings_xabs | Drho_rho_r | Drho_rho_t-Drho_rho_r ";
        ofile << "| Drho_rho_t | DN_N_r | DN_N_t-DN_N_r | DN_N_t " << endl;
        ofile << "########################################################################" << endl;
        return;
    }
    
    vars_PDE_def V=DEF;
    Cosmic_String_pars CSpars=V.inputs.initial.CSpars;
    
    double zout=SI.z;
    double t_cos_GeV = V.cosm->t(zout)/const_hbar_GeV;
    double TCMB_GeV  = V.cosm->Get_T_CMB_eV(zout)/1.0e+9;
    double omega_c   = CSpars.omega_c(t_cos_GeV), x2y=TCMB_GeV/omega_c;

    // evaluate rad & mat contributions
    V.inputs.initial.CSpars.add_matter_CS=0;
    double Drho_rho_r=-compute_Drho_rho_cosmic_string(V, zout, 1.0e-10/x2y, 1.0e+5/x2y)*(1.0+zout);
    double DN_N_r    =-compute_DN_N_cosmic_string(V, zout, 1.0e+5/x2y)*(1.0+zout);

    V.inputs.initial.CSpars.add_matter_CS=1;
    double Drho_rho_t=-compute_Drho_rho_cosmic_string(V, zout, 1.0e-10/x2y, 1.0e+5/x2y)*(1.0+zout);
    double DN_N_t    =-compute_DN_N_cosmic_string(V, zout, 1.0e+5/x2y)*(1.0+zout);

    // outputs
    std::ostringstream str;
    str << zout << " " << Cosmic_Strings_xabs(zout) << " ";
    str << Drho_rho_r << " " << Drho_rho_t-Drho_rho_r << " " << Drho_rho_t << " ";
    str << DN_N_r << " " << DN_N_t-DN_N_r << " " << DN_N_t << " ";

    if(RP.show_messages>=1) cout << " " << str.str() << endl;
    ofile << str.str() << endl;

    return;
}

//==================================================================================================
// decomposition in G, mu and y
//==================================================================================================
vector<double> decompose_GMY(const vector<double> &x, const vector<double> &Dn)
{
    double Dnx6G=0.0, Gx6G=0.0;
    double Dnx6M=0.0, Gx6M=0.0, Mx6M=0.0;
    double Dnx6Y=0.0, Gx6Y=0.0, Mx6Y=0.0, Yx6Y=0.0;
    
    for(int i=0; i<(int)x.size(); i++)
    {
        double x6=pow(x[i], 6);
        double Gv=nG_func(x[i]); //temperature shift function
        double Mv=nM_func(x[i]); // mu distortion function
        double Yv=nY_func(x[i]); // y distortion function
        
        Dnx6G+=Dn[i]*x6*Gv;
        Dnx6M+=Dn[i]*x6*Mv;
        Dnx6Y+=Dn[i]*x6*Yv;
        
        Gx6G+=Gv*x6*Gv;
        Gx6M+=Gv*x6*Mv;
        Gx6Y+=Gv*x6*Yv;

        Mx6M+=Mv*x6*Mv;
        Mx6Y+=Mv*x6*Yv;

        Yx6Y+=Yv*x6*Yv;
    }
    
    // solve mini-system
    // Minimize least-squares errors over the full spectrum: M contains overlaps between the G, M, Y shapes; bv contains overlaps of Dn with each shape.
    vector<double> xv(3, 0.0), bv(3, 0.0);
    ODE_solver_matrix M;

    bv[0]=Dnx6G; bv[1]=Dnx6M; bv[2]=Dnx6Y;
    M.save_info(3, 0, 0, Gx6G); M.save_info(3, 0, 1, Gx6M); M.save_info(3, 0, 2, Gx6Y);
    M.save_info(3, 1, 0, Gx6M); M.save_info(3, 1, 1, Mx6M); M.save_info(3, 1, 2, Mx6Y);
    M.save_info(3, 2, 0, Gx6Y); M.save_info(3, 2, 1, Mx6Y); M.save_info(3, 2, 2, Yx6Y);

    ODE_Solver_Solve_LA_system_Gaussian(M, bv, xv); // solve the matrix system using gaussian elimination for (DT, mu, y)

    double D_T=xv[0], mu=xv[1], y=xv[2];

    //cout << " decompose_GMY: D_T = " << D_T << " mu = " << mu << " y= " << y << endl;
    
    return {D_T, mu, y};
}

//==================================================================================================
//
// to output solution for spectrum
//
//==================================================================================================
void output_solution(ofstream &ofile, string info,
                     const General_Solution_info &SI,
                     const vars_PDE_def &V)
{
    vector<double> sol=decompose_GMY(V.x, V.Dnx);

    // comment Jy/sr == 1e-26 W m^-2 Hz^-1 sr^-1 [JC]
    if(info!="") ofile << info << "#" << endl;
    else ofile << "########################################################################" << endl;
    ofile << "# Output generated by " << CosmoThermVersion << endl;
    ofile << "# spectral distortion at z= " << scientific << SI.z << endl;
    ofile << "# and                    yg= " << scientific << SI.yg << endl;
    ofile << "# D_T, mu, y decomposition = " << scientific << sol[0] << " " << sol[1] << " " << sol[2] << endl;
    //ofile << "# columns are: x, x^3*Dn_x, x^3*n_x, Dn_x/nPl_x";
    ofile << "# columns are: x, x^3*Dn_x, x^3*n_x,";
    //ofile << " (T-TCMB)/TCMB, DI [Jy/sr], DI_N [Jy/sr], DI_G [Jy/sr], mug, mue, ";
    ofile << " (T-TCMB)/TCMB, DI [Jy/sr], DI_N [Jy/sr], DI_G [Jy/sr], DI_GD [Jy/sr],";
    // new outputs added Aug 2024
    ofile << " nu [GHz], I_CMB [Jy/sr], I [Jy/sr], DI_CMB [Jy/sr], DI_MY [Jy/sr], DI_GMY [Jy/sr]" << endl;
    ofile << "########################################################################" << endl;

    double Tg_Tz=V.Get_Tg_Tz(); // factor between Tref and TCMB
    double T0=SI.T0;
    double Tz0=T0*Tg_Tz;
    //double Tg=SI.Tg, Te=SI.Te;
    double DT_T=Tg_Tz-1.0;
    double DT_T_N=V.Get_DTg_Tg_eff_N();

    double fac=2.0*const_h/const_cl/const_cl/pow(const_h_kb/Tz0, 3)*1.0e+23; // ~ 2.701e+8

    for(int i=0; i<V.nx; i++)
    {
        double x=V.x[i];
        double y=V.Dnx[i];
        double npl_x=nbb_func(x);
        double Dnpl_x=temperature_shift(x, DT_T);         // == npl[x*(1+DT_T)]-npl[(x)]
        double Dnpl_x_N=temperature_shift_pre(x, DT_T_N); // == npl[x/(1+DT_T)]-npl[(x)]
        double Dnpl_x_G=nG_func(x)*DT_T_N;                // == nG(x) * DT_T
        double Dnpl_x_GD=nG_func(x)*sol[0];               // == nG(x) * DT_T [deprojected]
        double Dnpl_x_MD=nM_func(x)*sol[1];               // == nM(x) * mu   [deprojected]
        double Dnpl_x_YD=nY_func(x)*sol[2];               // == nM(x) * y    [deprojected]

        ofile << x
              // colums 2-4 are code unit outputs
              << " " << pow(x, 3)* y
              << " " << pow(x, 3)*(y+npl_x)
//              << " " << (x*Tg_Tz<150.0 ? y/npl_x : 0.0)
              // colums 5 is DTg/Tg= (T_b - Tg)/Tg
              << " " << (x*Tg_Tz<150.0 ? compute_DTg_x(x, y, Tg_Tz) : 0.0)
              // colums 6-9 are physical DI in [Jy / sr]
              << " " << fac*pow(x, 3)* y
              << " " << fac*pow(x, 3)*(y-Dnpl_x_N)        // shifted relative to T_N [accurate]
              << " " << fac*pow(x, 3)*(y-Dnpl_x_G)        // shifted using G only
              << " " << fac*pow(x, 3)*(y-Dnpl_x_GD)       // shifted using G only [deprojected]
              // colums 10 & 11 chemical potential relative to Tg and Te
//              << " " << (x*Tg_Tz<150.0 ? compute_mu(x, y, Tg, Tg) : 0.0)
//              << " " << (x*Tg_Tz<150.0 ? compute_mu(x, y, Tg, Te) : 0.0)
              // new outputs added Aug 2024
              << " " << x/(const_h_kb/Tz0)/1.0e+9         // physical frequency in GHz
              << " " << fac*pow(x, 3)*nbb_func(x*Tg_Tz)   // CMB blackbody spectrum
              << " " << fac*pow(x, 3)*(y+npl_x)           // total photon spectrum
              << " " << fac*pow(x, 3)*(y-Dnpl_x)          // I-I_CMB
              // representation in G, mu and y
              << " " << fac*pow(x, 3)*(Dnpl_x_MD+Dnpl_x_YD)
              << " " << fac*pow(x, 3)*(Dnpl_x_GD+Dnpl_x_MD+Dnpl_x_YD)
              << endl;
    }

    ofile.close();

    return;
}

//==================================================================================================
void output_solution(int output_count, string path, string endname,
                     const General_Solution_info &SI,
                     const vars_PDE_def &V)
{
    string fname=path+"./temp/Sol/sol."+int_to_string(output_count, 6)+endname;
    ofstream ofile(fname.c_str());
    ofile.precision(16);

    output_solution(ofile, "", SI, V);

    //wait_f_r();

    return;
}

//==================================================================================================
void output_Greens(string path, string endname, double zs,
                   const General_Solution_info &SI,
                   vars_PDE_def &V)
{
    create_directory_if_it_does_not_exist(path, 1);
    path+="Greens/";
    create_directory_if_it_does_not_exist(path, 1);
    string fname=path+"Dn_0"+endname;
    ofstream ofile(fname.c_str());
    ofile.precision(16);

    inputs_def_PDE settings=V.inputs;
    double zh=settings.initial.z_h, ze=SI.z;
    double fh=settings.initial.f_h;
    
    double Tg=SI.Tg, Te=SI.Te, Tz=SI.Tz, T0=SI.T0;
    double Teffrho=V.Get_Tg_eff_rho();
    double TeffN=V.Get_Tg_eff_N();

    double Tg_Tz=V.Get_Tg_Tz(); // factor between Tref and TCMB
    double Tg0=Tg/(1.0+ze);
    double DT_T=Tg_Tz-1.0;
    double DT_T_N=V.Get_DTg_Tg_eff_N();
    double DT_T_shift=V.Get_DT_Tg_shift_tot(); // this is the removed blackbody part
    double DT_T_in=V.Get_Tg_in()/Tg0-1.0;      // this is the removed blackbody part

    double Drho_rho_g=V.Get_Drho_rho();
    double Drho_rho_d=V.Get_Drho_rho_d();
    double Drho_rho_T=V.Get_Drho_rho_T();
    
    double J_bb=Drho_rho_d/fh;
    double J_T =4.0*DT_T_shift/fh;
    double J_DC=exp(-pow(zh/1.98e+6, 2.5));

    vector<double> sol=decompose_GMY(V.x, V.Dnx);

    // comment Jy/sr == 1e-26 W m^-2 Hz^-1 sr^-1 [JC]
    ofile << "###############################################################################################" << endl;
    ofile << "# Output generated by " << CosmoThermVersion << endl;
    ofile << "# spectral distortion at z= " << scientific << ze << endl;
    ofile << "#----------------------------------------------------------------------------------------------" << endl;
    ofile << "# Additional info:" << endl;
    ofile << "#----------------------------------------------------------------------------------------------" << endl;
    ofile << "# zs || zh || ze " << endl;
    ofile << "# " << zs << " " << zh << " " << ze << endl;
    ofile << "#----------------------------------------------------------------------------------------------" << endl;
    ofile << "# Te || Tg || Tz [==TCMB] || Teffrho || TeffN || T0 || Tg0 [==Tg/(1+ze)] " << endl;
    ofile << "# " << Te << " " << Tg << " " << Tz << " " << Teffrho << " " << TeffN << " " << T0 << " " << Tg0 << endl;
    ofile << "#----------------------------------------------------------------------------------------------" << endl;
    ofile << "# DT_T_shift [==DTg_shift/Tg] || DT_T_in [==(Tin-Tg)/Tg] " << endl;
    ofile << "# " << DT_T_shift << " " << DT_T_in << endl;
    ofile << "#----------------------------------------------------------------------------------------------" << endl;
    ofile << "# Drho_rho_g || Drho_rho_d || Drho_rho_T || Drho_rho_inj " << endl;
    ofile << "# " << Drho_rho_g << " " << Drho_rho_d << " " << Drho_rho_T << " " << fh << endl;
    ofile << "#----------------------------------------------------------------------------------------------" << endl;
    ofile << "# J_bb [==Drho_rho_d/Drho_rho_inj] || J_T [==4.0*DT_T_shift/fh] || J_DC [==exp(-(z/zmu)^2.5)]  " << endl;
    ofile << "# " << J_bb << " " << J_T << " " << J_DC << endl;
    ofile << "#----------------------------------------------------------------------------------------------" << endl;
    ofile << "# D_T, mu, y decomposition = " << scientific << sol[0] << " " << sol[1] << " " << sol[2] << endl;
    ofile << "#----------------------------------------------------------------------------------------------" << endl;
    ofile << "# columns below are:" << endl;
    ofile << "# x, nu [GHz], x^3*Dn_x, (T-TCMB)/TCMB, DI [Jy/sr], DI_N [Jy/sr], DI_G [Jy/sr], DI_GD [Jy/sr],";
    ofile << "# DI_in [Jy/sr], DI_CMB [Jy/sr], DI_MY [Jy/sr], DI_GMY [Jy/sr]" << endl;
    ofile << "###############################################################################################" << endl;

    double fac=2.0*const_h/const_cl/const_cl/pow(const_h_kb/Tg0, 3)*1.0e+23; // ~ 2.701e+8

    for(int i=0; i<(int)V.x.size(); i++)
    {
        double x=V.x[i], nuGHz=x/(const_h_kb/Tg0)/1.0e+9;
        double y=V.Dnx[i];
        double Dnpl_x_N   =temperature_shift_pre(x, DT_T_N);  // == npl[x/(1+DT_T)]-npl[(x)]
        double Dnpl_x_G   =nG_func(x)*DT_T_N;                 // == nG(x) * DT_T
        double Dnpl_x_in  =temperature_shift_pre(x, DT_T_in); // == npl[x/(1+DT_T_in)]-npl[(x)]
        double Dnpl_x_CMB =temperature_shift(x, DT_T);        // == npl[x*(1+DT_T)]-npl[(x)]
        double Dnpl_x_GD=nG_func(x)*sol[0];                   // == nG(x) * DT_T [deprojected]
        double Dnpl_x_MD=nM_func(x)*sol[1];                   // == nM(x) * mu   [deprojected]
        double Dnpl_x_YD=nY_func(x)*sol[2];                   // == nM(x) * y    [deprojected]

        if(!(x<1.0e-3 || x>40.0))
            ofile << scientific << x 
                  << " " << nuGHz
                  << " " << pow(x, 3)*y                  // x^3 Dn
                  << " " << compute_DTg_x(x, y, Tg_Tz)
                  //<< " " << compute_mu(x, DEF.Dnx[i], Tg, Tg) // approximate chemical potential
                  // physical unit outputs
                  << " " << fac*pow(x, 3)* y             // DI     = I-I_g   [code units]
                  << " " << fac*pow(x, 3)*(y-Dnpl_x_N)   // DI_N   = I-I_N   [accurate]
                  << " " << fac*pow(x, 3)*(y-Dnpl_x_G)   // DI_G   = I-I_g - G * DT_T
                  << " " << fac*pow(x, 3)*(y-Dnpl_x_GD)  // DI_GD  = I-I_g - G * DT_T [decomposition]
                  // cases that include the temperature shift part
                  << " " << fac*pow(x, 3)*(y-Dnpl_x_in)  // DI_in  = I-I_in  [includes temperature shift]
                  << " " << fac*pow(x, 3)*(y-Dnpl_x_CMB) // DI_CMB = I-I_CMB [includes temperature shift]
                  // representation in G, mu and y
                  << " " << fac*pow(x, 3)*(Dnpl_x_MD+Dnpl_x_YD)
                  << " " << fac*pow(x, 3)*(Dnpl_x_GD+Dnpl_x_MD+Dnpl_x_YD)
                  << endl;
    }

    ofile.close();

    return;
}

//==================================================================================================
void output_Greens_nu(string path, string endname,
                      double zs, double x0,
                      const General_Solution_info &SI,
                      vars_PDE_def &DEF,
                      double Teff, double TeffN,
                      double J_bb, double Drho_rho_in,
                      vector<double> &xarr, vector<double> &yarr)
{
    create_directory_if_it_does_not_exist(path, 1);
    path+="Greens-nu/";
    create_directory_if_it_does_not_exist(path, 1);
    string fname=path+"Dn_0"+endname;
    ofstream ofile(fname.c_str());
    ofile.precision(8);

    double ze=SI.z, Tg=SI.Tg, Te=SI.Te, Tz=SI.Te, T0=SI.T0;

    ofile << "# spectral distortion at z= " << scientific << ze << endl;
    ofile << "# columns are: x, nu [GHz], x^3*Dn_x, (T-TCMB)/TCMB, ";
    ofile << " DI [1e-26 W m^-2 Hz^-1 sr^-1], mug\n#" << endl;

    double DN_N_in=DEF.inputs.initial.DN_N;

    ofile << "# below x0 || ze || Drho/rho || Te || Tg || Tz || Teff || TeffN || T0 || J_bb "
          << "|| DN_N_in || Drho_rho_in" << endl;
    ofile << "# " << x0 << " " << ze << " " << compute_Drho_rho(DEF, ze, zs)
          << " " << Te << " " << Tg << " " << Tz
          << " " << Teff << " " << TeffN << " " << T0 << " " << J_bb
          << " " << DN_N_in << " " << Drho_rho_in << "\n#" << endl;

    double fac=2.0*const_h/const_cl/const_cl/pow(const_h_kb/T0, 3)*1.0e+23; // ~ 2.701e+8
    double norm=DN_N_in;

    for(int i=0; i<(int)xarr.size(); i++)
    {
        double x=xarr[i], nuGHz=x/(const_h_kb/T0)/1.0e+9;

        if(!(x<1.0e-3 || x>40.0))
            ofile << scientific << x << " "
                  << nuGHz << " " << yarr[i]/norm*pow(x, 3) << " "
                  << yarr[i]/norm/x0*pow(x, 3) << " "
                  << compute_DTg_x(x, yarr[i], DEF.Get_Tg_Tz())/norm << " "
                  << compute_DTg_x(x, yarr[i], DEF.Get_Tg_Tz())/norm/x0 << " "
                  << fac*yarr[i]/norm*pow(x, 3) << " "
                  << fac*yarr[i]/norm/x0*pow(x, 3) << " "
                  << compute_mu(x, yarr[i], Tg, Tg)/norm << " "
                  << compute_mu(x, yarr[i], Tg, Tg)/norm/x0 << " "
                  << endl;
    }

    ofile.close();

    return;
}

//==================================================================================================
//
// output Jacobian matrix for checking
//
//==================================================================================================
void output_Jacobian(double z, int neq, double *y, ODE_PDE_info &d)
{
    vector<double> ff(neq);
    vector<vector<double> > Jac(neq, ff);

    d.V.update_Solution(z, y);

    for(int j=0; j<neq; j++)
    {
        PDE_CODE_def(neq, z, d.V, d.SD, &ff[0], j, d.mode);
        for(int i=0; i<neq; i++) Jac[i][j]=ff[i];
    }

    ofstream ofile("./Jacobian.dat");
    ofile.precision(16);

    for(int i=0; i<neq; i++)
    {
        for(int j=0; j<neq; j++) ofile << Jac[i][j] << " ";

        ofile << endl;
    }

    ofile.close();
    exit(1);
}

//==================================================================================================
//
// to outputs for approximiations and special functions
//
//==================================================================================================
void output_solution_with_analytics(int output_count, string path, string endname,
                                    const General_Solution_info &SI,
                                    const vars_PDE_def &V)
{
    return;

    //if(zout>5.0e+5) return;

    string fname=path+"./temp/Sol/Sol_ana.w_match.DK"+int_to_string(output_count, 6)+endname;
    ofstream ofile(fname.c_str());
    ofile.precision(16);

    double zout=SI.z, Tg=SI.Tg, Te=SI.Te;
    Cosmos &cosm=*V.cosm;

    ofile << "# spectral distortion at z= " << scientific << zout << endl;
    ofile << "# columns are: x, mu_num, mu_num_Te, mu_0, mu_1, ";
    ofile << "\n#" << endl;

    double xc=compute_xc(Tg, V.Get_Np(), V.Get_NHeII(), V.Get_NHeIII());

    cout << kappa_integral_O1(zout, cosm) << " " << xc << " " << zout << endl;
    cout << kappa_integral_O1_log_only(zout, cosm) << " " << xc << " " << zout << endl;

    double DN_N=V.Get_DG21_G21();
    double DE_E=V.Get_DG31_G31();
    double DelTeffN=V.Get_DTg_Tg_eff_N();

    double mu_norm=(3.0*DE_E-4.0*DN_N)/2.1419;

    cout << mu_norm << endl;

    //wait_f_r();

    for(int i=0; i<V.nx; i++)
    {
        double x=V.x[i];
        double y=V.Dnx[i];

        ofile << x
              << " " << compute_mu(x, y, Tg, Tg)
              << " " << compute_mu(x, y, Tg, Te)
              << " " << compute_mu(x, y+temperature_shift(x, DelTeffN), Tg*(1.0+DelTeffN), Te)/mu_norm
              << " " << mu_sol_O0(1.0, x, zout, cosm)
              << " " << mu_sol_O1_log_only(1.0, x, zout, cosm)
              << " " << mu_sol_O1(1.0, x, zout, cosm)
              << " " << mu_sol_Khatri(1.0, x, zout, cosm)
              << " " <<  D_em_func(x, xc, Tg,
                                   V.Get_Np(),
                                   V.Get_NHeII(),
                                   V.Get_NHeIII())
              << " " <<  D_em_func(x, compute_xc(Tg,
                                                 V.Get_Np(),
                                                 V.Get_NHeII(),
                                                 V.Get_NHeIII(), 0.5), Tg,
                                   V.Get_Np(),
                                   V.Get_NHeII(),
                                   V.Get_NHeIII())
              << endl;
    }

    ofile.close();

    wait_f_r();

    return;
}

//==================================================================================================
void output_all_files(File_outputs &outputs,
                      bool output_spec, int output_step_spec,
                      const vars_PDE_def &V,
                      const Step_Size_Data &SSD,
                      const Solver_Run_parameters &RP,
                      const General_Solution_info &SI,
                      string path, string exten)
{
    if(outputs.save_temp_sol)
    {
        output_temperature_solution(outputs.Te_file, SI, V, RP.output_headers);
        output_ye_solution(outputs.ye_file, SI, RP.output_headers);
        output_heating_rates(outputs.drhodz_file, SI, V, RP.output_headers);
    }

    if(outputs.save_Xi_Drho_sol)
    {
        output_rho_solution(outputs.rho_file, SSD.zout, V, RP.output_headers);
        output_Xi_solution(outputs.Xi_file, SSD.zout, V, RP.output_headers);
    }

    //================================================================================
    // output extra equations solution
    //================================================================================
    if(outputs.save_Xe_etc)

        output_Xi_solution_full(outputs.Xe_file, SI, RP, V);

    //================================================================================
    // output info about lyc
    //================================================================================
    if(outputs.save_Lyc_info)

        output_Lyc_info(outputs.Lyc_file, SSD.zout, V);

    //================================================================================
    // write spectral distortion
    //================================================================================
    if(output_spec && !(RP.output_count%output_step_spec))
    {
        output_solution(RP.output_count, path, exten, SI, V);
        output_solution_with_analytics(RP.output_count, path, exten, SI, V);
    }

    //================================================================================
    // 21cm cm distortion at 1.4 GHz
    //================================================================================

   if(outputs.save_spectrum_21cm)
       
       spectrum_21cm_z(outputs.spectrum_21cm_file, SI, V);
    
    //================================================================================
    // output cosmic string info
    //================================================================================
    if(outputs.save_CS_etc)

        output_CS_info(outputs.CS_file, SI, RP, V, RP.output_headers);

    return;
}

//==================================================================================================
//==================================================================================================
//
// Below are non-standard function with lots of commented outputs for figure.
//
//==================================================================================================
//==================================================================================================

//==================================================================================================
//
// some redshift dependent functions of interest
//
//==================================================================================================
void output_fz_functions(ofstream &file, double zs, double ze, Cosmos &cosm, vars_PDE_def &DEF)
{
    int np=1000;
    vector<double> zarr(np);
    init_xarr(ze, zs, &zarr[0], np, 1, 0);

    cout << "\n Computing some redshift dependent functions. I" << endl;

    // Header to be fixed
    file << "########################################################################" << endl;
    file << "# columns are: z, H(z), DH/H, |DH/H|, rho_g, Drho/rho, |Drho/rho|, T_z, Teff/Tz-1, |Teff/Tz-1|, Te/Tz-1, |Te/Tz-1|, N1s/NH, NHeI/NH, NHeII/NH, NHeIII/NH, Xe, X1s, XHeI1s, XHeII1s, XeSaha_corr, Xe_total, omega_plasma_eV, x_plasma, m_gamma_eV, x_gamma" << endl;
    file << "########################################################################" << endl;

    for(int k=0; k<np; k++)
    {
        double NH=cosm.NH(zarr[k]);
        double Te_Rec=cosm.Te(zarr[k]), Tz=cosm.TCMB(zarr[k]);
        double DH_H=compute_DHz_Hz(DEF, 0.0, zarr[k]);
        double Dr_r=compute_Drho_rho(DEF, 0.0, zarr[k]);
        double Teff=Tz*pow(1.0-Dr_r, 0.25);

        file << zarr[k]
             << " " << cosm.H(zarr[k]) << " " << DH_H << " " << fabs(DH_H)
             << " " << cosm.rho_g_g_cm3(zarr[k]) << " " << Dr_r << " " << fabs(Dr_r)
             << " " << Tz << " " << Teff/Tz-1.0 << " " << fabs(Teff/Tz-1.0)
             << " " << Te_Rec/Tz-1.0 << " " << fabs(Te_Rec/Tz-1.0)
             << " " << cosm.N1s(zarr[k])/NH << " " << cosm.NHeI(zarr[k])/NH
             << " " << cosm.NHeII(zarr[k])/NH << " " << cosm.NHeIII(zarr[k])/NH
             << " " << cosm.Xe(zarr[k]) << " " << cosm.X1s(zarr[k])
             << " " << cosm.XHeI1s(zarr[k]) << " " << cosm.XHeII1s(zarr[k])
             << " " << cosm.XeSaha_corr(zarr[k]) << " " << cosm.Xe(zarr[k]) + cosm.XeSaha_corr(zarr[k])
             << " " << cosm.omega_Plasma_eV(zarr[k]) << " " << cosm.x_Plasma(zarr[k])
             << " " << cosm.m_gamma_eV(zarr[k]) << " " << cosm.x_gamma(zarr[k])
             << endl;
    }

    zarr.clear();

    cout << " Done. " << endl << endl;

    return;
}

//==================================================================================================
//
// xcritical frequencies
//
//==================================================================================================
void output_xc_functions(ofstream &file, double zs, double ze, Cosmos &cosm)
{
    int np=100;
    vector<double> zarr(np);
    init_xarr(ze, zs, &zarr[0], np, 1, 0);

    cout << "\n Computing some redshift dependent functions. II " << endl;

    for(int k=0; k<np; k++)
    {
        double xc=compute_xc(cosm.TCMB(zarr[k]), cosm.Np(zarr[k]), cosm.NHeII(zarr[k]), cosm.NHeIII(zarr[k]));
        double xcstar=compute_xc(cosm.TCMB(zarr[k]), cosm.Np(zarr[k]), cosm.NHeII(zarr[k]), cosm.NHeIII(zarr[k]), 0.5);
        double xc_dc=8.599e-3*sqrt(zarr[k]/2.0e+6);
        //double xc_br=1.182e-3*pow(zarr[k]/2.0e+6, -0.692);
        double xc_br=1.231e-3*pow(zarr[k]/2.0e+6, -0.672);
        double xc_dc_rel=8.599e-3*sqrt(zarr[k]/2.0e+6)/sqrt(1.0+14.16*const_kb_mec2*cosm.TCMB(zarr[k])-xc_dc/2.0);
        double xctot=sqrt(xc_dc_rel*xc_dc_rel+xc_br*xc_br);

        file << zarr[k]
             << " " << xc << " " << xcstar << " " << xc_dc << " " << xc_br << " " << xc_dc_rel << " " << xctot
             << " " << fabs(compute_dlnxc_nr_dy(zarr[k], cosm))/xc/2.0
             << " " << fabs(compute_dlnxc_dy(zarr[k], cosm))/xc/2.0
             << " " << fabs(compute_dlnxc_dy(zarr[k], cosm))/2.0
             << " " << -0.7769*xc << " " << compute_dlnxc_dy(zarr[k], cosm)/2.0
             << endl;

        cout << zarr[k] << endl;
    }

    zarr.clear();

    cout << " Done. " << endl << endl;

    return;
}

//==================================================================================================
//
// emission integral
//
//==================================================================================================
void output_Imu_integral(ofstream &file, double zs, double ze, Cosmos &cosm)
{
    int np=50;
    vector<double> zarr(np);
    init_xarr(ze, zs, &zarr[0], np, 1, 0);

    cout << "\n Computing some redshift dependent functions. III " << endl;

    for(int k=0; k<np; k++)
    {
        double z=zarr[k];

        double DImu_O0_no=DImu_integral_O0_no_norm(z, cosm);
        double DImu_O0=DImu_integral_O0(z, cosm);
        double DImu_O1=DImu_integral_O1(z, cosm);
        double DImu_O1_log_only=DImu_integral_O1_log_only(z, cosm);

        file << z
             << " " << DImu_O0_no*100.0 << " " << DImu_O0*100.0
             << " " << DImu_O1_log_only*100.0 << " " << DImu_O1*100.0
             << endl;
    }

    zarr.clear();

    cout << " Done. " << endl << endl;

    return;
}

//==================================================================================================
//
// visibility function
//
//==================================================================================================
void output_tau_mu_functions(ofstream &file, double zs, double ze, Cosmos &cosm)
{
    int np=100;
    vector<double> zarr(np);
    init_xarr(ze, zs, &zarr[0], np, 1, 0);

    cout << "\n Computing some redshift dependent functions. IV " << endl;

    double zmudc=Get_zmu_DC(cosm);

    for(int k=0; k<np; k++)
    {
        double xc=compute_xc(cosm.TCMB(zarr[k]), cosm.Np(zarr[k]), cosm.NHeII(zarr[k]), cosm.NHeIII(zarr[k]));
        double tauDC=pow(zarr[k]/zmudc, 2.5);
        double tauDC_num=tau_mu_Int_DC(zarr[k], cosm, 1.0);

        double DtauDC=Dtau_mu_Int_DC(zarr[k], cosm, 1.0);
        double tau_O0=tau_mu_Int_O0(zarr[k], cosm, 1.0);
        double tau_O1_log_only=tau_mu_Int_O1_log_only(zarr[k], cosm, 1.0);
        double tau_O1=tau_mu_Int_O1(zarr[k], cosm, 1.0);
        double tau_Khatri=tau_mu_Int_Khatri(zarr[k], cosm, 1.0);

        file << zarr[k] << " " << xc
        //<< " " << Int_Energy_mu0(xc) << " " << -1.1106 + 0.494*xc
        //<< " " << Int_Energy_mu1_log(xc) << " " << -(1.212 - 1.111*log(xc))
        //<< " " << Int_Energy_mu1_Dmu(xc) << " " << -(1.212 - 1.111*log(xc))
        //<< " " << Int_Energy_mu1_Dem(zarr[k], cosm)/3.0 << " " << -(1.212 - 1.111*log(xc))
        //
        << " " << tauDC << " " << tauDC_num
        << " " << DtauDC
        << " " << tau_O0
        << " " << tau_O1_log_only
        << " " << tau_O1
        << " " << tau_Khatri
        //
        << " " << (exp(-DtauDC)-1.0)*100.0
        << " " << (exp(-(DtauDC+tau_O0))-1.0)*100.0
        << " " << (exp(-(DtauDC+tau_O1_log_only))-1.0)*100.0
        << " " << (exp(-(DtauDC+tau_O1))-1.0)*100.0
        << " " << (exp(-(DtauDC+tau_Khatri))-1.0)*100.0
        //
        << " " << exp(-tauDC)
        << " " << exp(-DtauDC-tauDC)
        << " " << exp(-(DtauDC+tau_O0+tauDC))
        << " " << exp(-(DtauDC+tau_O1_log_only+tauDC))
        << " " << exp(-(DtauDC+tau_O1+tauDC))
        << " " << exp(-(DtauDC+tau_Khatri+tauDC))
        << endl;
    }

    zarr.clear();

    cout << " Done. " << endl << endl;

    return;
}

//==================================================================================================
void output_Normalization_constant(ofstream &file, double zs, double ze, Cosmos &cosm)
{
    int np=500;
    vector<double> zarr(np);
    init_xarr(ze, zs, &zarr[0], np, 1, 0);

    cout << "\n Computing some redshift dependent functions. V " << endl;

    for(int k=0; k<np; k++)
    {
        double xc=compute_xc(cosm.TCMB(zarr[k]), cosm.Np(zarr[k]), cosm.NHeII(zarr[k]), cosm.NHeIII(zarr[k]));
        double z=zarr[k];

        file << z << " " << xc
             << " " << A_standard(z, cosm) << " " << A_standard_approx(z, cosm)
             << " " << A_standard_plus_log(z, cosm) << " " << A_standard_plus_log_approx(z, cosm)
             << " " << A_all(z, cosm) << " " << A_all_approx(z, cosm)
             << endl;
    }

    zarr.clear();

    cout << " Done. " << endl << endl;

    return;
}

//==================================================================================================
//
// xcritical frequencies
//
//==================================================================================================
void output_Regimes_z(ofstream &file, double xs, double xe, Cosmos &cosm)
{
    int np=4000;
    vector<double> xarr(np);
    init_xarr(xs, xe, &xarr[0], np, 1, 0);

    cout << "\n Computing some redshift dependent functions. VI* " << endl;

    for(int k=0; k<np; k++)
    {
        double zabs=cosm.compute_z_abs(xarr[k], 1.0);
        file << zabs << " " << xarr[k] << " " << " " << xarr[k]*cosm.Get_T_CMB0_eV() << endl;

        cout << xarr[k] << endl;
    }

    xarr.clear();

    cout << " Done. " << endl << endl;

    return;
}

void output_Regimes(ofstream &file, double zs, double ze, Cosmos &cosm)
{
    int np=4000;
    vector<double> zarr(np);
    init_xarr(ze, zs, &zarr[0], np, 1, 0);

    cout << "\n Computing some redshift dependent functions. VI " << endl;

    //double xabs=10.0;
    double Ekin0=1.0e+8;

    //cout << cosm.compute_loss_Compton_Coll_ion(1.0e+3) << endl;
    //exit(0);

    for(int k=np-1; k>=0; k--)
    //for(int k=0; k<np; k++)
    {
/*
        double xc=compute_xc(cosm.TCMB(zarr[k]), cosm.Np(zarr[k]), cosm.NHeII(zarr[k]), cosm.NHeIII(zarr[k]));
        double xabs=cosm.compute_x_abs(zarr[k]);
        double xpair=2.0/cosm.ThetaCMB(zarr[k]);
        double xrecoil=1.0/cosm.y_gamma(0.0, zarr[k]);
        double xDoppler= 2.0*sqrt(log(2.0)*cosm.y_gamma(0.0, zarr[k]))/cosm.y_gamma(0.0, zarr[k]);

        file << zarr[k] << " " << xc << " "
             << max(xrecoil, 4.0) << " " << 4.0+xrecoil << " " << xpair << " "
             << xDoppler << " "
             << max(xDoppler, xrecoil) << " " << (4.0-xDoppler > 1.0 ? 4.0-xDoppler : 2.0-xDoppler) << " "
             << xabs << " " << min(xc, xabs) << " "
             << 3.6016 << " "
             << endl;
*/
        //xabs=cosm.compute_x_abs(zarr[k], xabs/3.0, xabs*3.0, 1.0);
        //xabs=cosm.compute_x_abs(zarr[k], max(10.0, xabs/3.0), min(xabs*3.0, 1.0e+9), 1.0);
/*        xabs=cosm.compute_x_abs(zarr[k], max(10.0, xabs/3.0), min(xabs*3.0, 1.0e+9), 1.0);
        file << zarr[k] << " " << xabs << " " << " " << xabs*cosm.Get_T_CMB0_eV()
             << cosm.tau_ff(1.0e-6, zarr[k]) << " "
             << cosm.tau_ff(1.0e-5, zarr[k]) << " "
             << cosm.tau_Lyc(10.0, zarr[k]) << " "
             << cosm.tau_Lyc(100.0, zarr[k]) << " "
             << cosm.Xe(zarr[k]) << " "
             << 1.0e-6/cosm.Get_T_CMB0_eV()/(1.0+zarr[k]) << " "
             << 1.0e-3/cosm.Get_T_CMB0_eV()/(1.0+zarr[k]) << " "
             << 1.0e+0/cosm.Get_T_CMB0_eV()/(1.0+zarr[k]) << " "
             << 1.0e+3/cosm.Get_T_CMB0_eV()/(1.0+zarr[k]) << " "
             << 10.2/cosm.Get_T_CMB0_eV()/(1.0+zarr[k]) << " "
             << 13.6/cosm.Get_T_CMB0_eV()/(1.0+zarr[k]) << endl;
*/
        double Emin=(Ekin0==1.0e+8 ? 14.0   : max(Ekin0/10.0, 60.0));
        double Emax=(Ekin0==1.0e+8 ? 1.0e+8 : min(Ekin0*10.0, 1.0e+8));

        Emin=1.0; Emax=1.0e+9;

        Ekin0=cosm.compute_loss_Compton_Coll_ion(zarr[k], Emin, Emax);
        double Eg=cosm.compute_photon_energy_non_thermal(zarr[k], Ekin0/2.0, Ekin0*2.0);

        file << zarr[k] << " "
             << Ekin0/1.0e+3 << " "
             << Ekin0/cosm.Get_T_CMB0_eV()/(1.0+zarr[k]) << " "
             << cosm.Get_T_CMB0_eV()*(1.0+zarr[k])/1.0e+3 << " "
             << Eg/1.0e+3 << endl;

        cout << zarr[k] << endl;
    }

    zarr.clear();

    cout << " Done. " << endl << endl;

    return;
}

//==================================================================================================
//
// redshifts
//
//==================================================================================================
void output_Regimes_redshifts(ofstream &file, double xl, double xu, Cosmos &cosm)
{
    int np=10;
    vector<double> xarr(np);
    init_xarr(xl, xu, &xarr[0], np, 1, 0);

    cout << "\n Computing some frequency dependent functions. VII " << endl;

    double za=cosm.compute_z_for_given_y(1.0e-4);
    double z0=cosm.compute_z_for_given_y(1.0e-3);
    double z1=cosm.compute_z_for_given_y(1.0e-2);
    double z2=cosm.compute_z_for_given_y(1.0e-1);
    double z3=cosm.compute_z_for_given_y(1.0);
    double zVa=2.0e+6;  // J_bb~ 33%
    double zV0=2.7e+6;  // J_bb~ 10%
    double zV1=3.56e+6; // J_bb~  1%
    double zV2=4.2e+6;  // J_bb~0.1%

    for(int k=0; k<np; k++)
    {
        file << xarr[k] << " "
             << za << " " << z0 << " " << z1 << " " << z2 << " " << z3 << " "
             << zVa << " " << zV0 << " " << zV1 << " " << zV2 << " "
             << 5.0e+5 << " " << 7.3e+5 << " " << 1.0e+6
             << endl;

        cout << xarr[k] << endl;
    }

    xarr.clear();

    cout << " Done. " << endl << endl;

    return;
}

void output_tau_ff_redshifts(ofstream &file, double ze, double zs, Cosmos &cosm)
{
    int np=200;
    vector<double> zarr(np);
    init_xarr(ze, zs, &zarr[0], np, 1, 0);

    cout << "\n Computing some redshift dependent functions. VIII " << endl;

    for(int k=0; k<np; k++)
    {
        double xheat=cosm.compute_x_abs(zarr[k], -log(0.01));
        double tauff=cosm.tau_ff(0.1, zarr[k]);
        double x_hl=cosm.compute_x_h_low(zarr[k]);
        double y_g=cosm.y_gamma(0.0, zarr[k]);
        double xDoppler_recoil=(exp(4.0*y_g)-1.0)/y_g;
        double x_hh=cosm.compute_x_h_high(zarr[k]);


        file << zarr[k] << " " << tauff << " " << tauff*pow(0.1, 2)/log(2.25/0.1) << " "
             << xheat << " "
             << cosm.tau_ff(1e-4, zarr[k]) << " " << cosm.tau_ff(1e-3, zarr[k]) << " "
             << cosm.tau_ff(1e-2, zarr[k]) << " " << cosm.tau_ff(1e-1, zarr[k]) << " "
             << cosm.tau_ff(1e-0, zarr[k]) << " " << x_hl << " " << xDoppler_recoil << " "
             << x_hh << " " << 57857.0/(1.0+zarr[k]) << " "
             << endl;

        cout << zarr[k] << endl;
    }

    zarr.clear();

    cout << " Done. " << endl << endl;

    return;
}

//==================================================================================================
//
// redshifts
//
//==================================================================================================
void output_Greens_approximations(ofstream &file, double xl, double xu, Cosmos &cosm)
{
    int np=1000;
    vector<double> xarr(np);
    init_xarr(xl, xu, &xarr[0], np, 1, 0);

    cout << "\n Computing some frequency dependent functions. IX " << endl;

    double z=3.0e+4, T0=2.726;
    double yg=cosm.y_gamma(0.0, z);
    for(int k=0; k<np; k++)
    {
        double x=xarr[k], nuGHz=x/(const_h_kb/T0)/1.0e+9;

        file << x << " " << nuGHz << " "
             << Greens_low_z(z, 0.001, x, yg, cosm.tau_ff(0.001, z)) << " "
             << Greens_low_z(z, 0.01, x, yg, cosm.tau_ff(0.01, z)) << " "
             << Greens_low_z(z, 0.1, x, yg, cosm.tau_ff(0.1, z)) << " "
             << Greens_low_z(z, 1.0, x, yg, cosm.tau_ff(1.0, z)) << " "
             << Greens_low_z(z, 1.5, x, yg, cosm.tau_ff(1.5, z)) << " "
             //
             << Greens_low_z_high_freq(z, 1.0e-3, x, yg, cosm.tau_ff(1.0e-3, z)) << " "
             << Greens_low_z_high_freq(z, 1.0e-2, x, yg, cosm.tau_ff(1.0e-2, z)) << " "
             << Greens_low_z_high_freq(z, 1.0e-1, x, yg, cosm.tau_ff(1.0e-1, z)) << " "
             << Greens_low_z_high_freq(z, 1.0, x, yg, cosm.tau_ff(1.0, z)) << " "
             << Greens_low_z_high_freq(z, 1.5, x, yg, cosm.tau_ff(1.5, z)) << " "
             << Greens_low_z_high_freq(z, 3.6, x, yg) << " "
             << Greens_low_z_high_freq(z, 4.0, x, yg) << " "
             << Greens_low_z_high_freq(z, 5.0, x, yg) << " "
             << Greens_low_z_high_freq(z, 10.0, x, yg) << " "
             << Greens_low_z_high_freq(z, 15.0, x, yg) << " "
             << Greens_low_z_high_freq(z, 20.0, x, yg) << " "
             << endl;

        cout << x << endl;
    }

    xarr.clear();

    cout << " Done. " << endl << endl;

    return;
}

void output_Greens_approximations_x0_z(ofstream &file, double xl, double xu, double x0, Cosmos &cosm)
{
    int np=1000;
    vector<double> xarr(np);
    init_xarr(xl, xu, &xarr[0], np, 1, 0);

    cout << "\n Computing some frequency dependent functions. X " << endl;

    double T0=2.726;

    int nz=6;
    double za[6]={5e+3, 1e+4, 2e+4, 3e+4, 4e+4, 5e+4};

    for(int k=0; k<np; k++)
    {
        double x=xarr[k], nuGHz=x/(const_h_kb/T0)/1.0e+9;

        file << x << " " << nuGHz << " ";

        for(int l=0; l<nz; l++)
        {
            double yg=cosm.y_gamma(0.0, za[l]);

             file << Greens_low_z_high_freq(za[l], x0, x, yg)*270.0 << " ";
        }

        file << endl;

        cout << x << endl;
    }

    xarr.clear();

    cout << " Done. " << endl << endl;

    return;
}

//==================================================================================================
//
// redshifts
//
//==================================================================================================
//double ztd_func(double nB){ return 1065.0*pow(2.0/(nB+5.0), 1.0/17.0); }

double klamtd_func(double nB){ return 0.12/const_Mpc*exp(-pow(2.0/(nB+5.0), -0.3)); }
double ktd_func(double B0, double nB)
{ return 390.0/const_Mpc*sqrt(2.0/(nB+5.0))/B0*exp(-pow(2.0/(nB+5.0), -0.3)); }

//==================================================================================================
//double ztd_func(double nB){ return 1068.0-1.0; }
//double ztd_func(double nB){ return 1040.0-1.0; }
double ztd_func(double nB){ return 820.0-1.0; }

double dQ_turb_early(double z, double Bdiff, double nB, Cosmos &cosm)
{
    double zdiff=9.0e+6*pow(Bdiff, -2.0);
    double m=2.0*(nB+3.0)/(nB+5.0);
    double B2=Bdiff*Bdiff*pow(z/zdiff, m);
    double rg=9.5e-8*B2; // == rhoB/rhog

    return m*rg; // == rho^-4 dQb/dln z
}

double dQ_fs(double z, double B0, double nB, Cosmos &cosm)
{
    double ztd=ztd_func(nB);
    double klam_td=cosm.k_lambda(ztd);
    double klam=cosm.k_lambda(z);
    double m=2.0*(nB+3.0)/(nB+5.0);
    double B2=B0*B0*pow(klam/klam_td, m);
    double rg=9.5e-8*B2; // == rhoB/rhog
    double NesigTa=cosm.dtau_deta(z), H=cosm.H(z);

    return m/2.0*rg*klam*klam*const_cl*(1.0+z)/NesigTa/H; // == rho^-4 dQb/dln z
}

double dQ_turb(double z, double B0, double nB, Cosmos &cosm)
{
    double ztd=ztd_func(nB);
    double m=2.0*(nB+3.0)/(nB+5.0);
    double B2=B0*B0;
    double rg=9.5e-8*B2; // == rhoB/rhog

    double NesigTc=cosm.dtau_deta(ztd)*(1.0+ztd)*const_cl;
    double tautd=cosm.R_bg(ztd)*cosm.H(ztd)/(NesigTc);

    //cout << ztd << " " << nB << " " << tautd << " " << rg/pow(1.0+log( (1.0+ztd)/(1.0+z) )/m/tautd, m+1)/tautd << " " << log( (1.0+ztd)/(1.0+z) )/m/tautd << endl;

    return rg/pow(1.0+log( (1.0+ztd)/(1.0+z) )/m/tautd, m+1)/tautd; // == rho^-4 dQb/dln z

    //return m*rg/pow(1.0+log( (1.0+ztd)/(1.0+z) )/m/tautd, m+1)/tautd; // == rho^-4 dQb/dln z

    //return rg/pow(1.0+log( (1.0+ztd)/(1.0+z) )/m, m+1); // == rho^-4 dQb/dln z

    //return m*rg/pow(1.0+log( (1.0+ztd)/(1.0+z) ), m+1); // == rho^-4 dQb/dln z
}

double dQ_turb_estimate(double z, double B0, double nB, Cosmos &cosm)
{
    double ztd=ztd_func(nB);

    double klam_td=cosm.k_lambda(ztd);
    double klam=cosm.k_lambda(z);
    double m=2.0*(nB+3.0)/(nB+5.0);
    double B2=B0*B0*pow(klam/klam_td, m);
    double rg=9.5e-8*B2; // == rhoB/rhog

    double NesigTc=cosm.dtau_deta(ztd)*(1.0+ztd)*const_cl;
    double teddy_d=cosm.R_bg(ztd)/(NesigTc);
    double teddy=teddy_d * pow(B2/(B0*B0), -1.0/m) * pow( (1.0+ztd)/(1.0+z) , 1.5);
    double tau=teddy*cosm.H(z);

    return rg/tau;      // == rho^-4 dQb/dln z
}

double dQ_dlnz_mag(double z, double B0, double nB, Cosmos &cosm)
{
    //return dQ_turb_estimate(z, B0, nB, cosm);
    return dQ_fs(z, B0, nB, cosm);

    double ztd=ztd_func(nB);

    double Bdiff=pow(838.0, (nB+3.0)/(3.0*nB+11.0))*pow(B0, (nB+5.0)/(3.0*nB+11.0));
    double zfs=7.3e+4*pow(Bdiff, -4.0/3.0);
    double zdiff=9.0e+6*pow(Bdiff, -2.0);

    double dz=50.0;
    if(ztd-dz < z && ztd+dz > z)
    {
        double s1=(1.0+tanh((z-ztd)/10.0))/2.0;
        return dQ_turb(min(z, ztd), B0, nB, cosm)*(1.0-s1)+dQ_fs(z, B0, nB, cosm)*s1;
    }
    else if(z<ztd-dz) return dQ_turb(z, B0, nB, cosm);
    else if(z<zfs) return dQ_fs(z, B0, nB, cosm);
    else if(z>zfs && z<zdiff) return 0.0;

    return dQ_turb_early(z, Bdiff, nB, cosm);
}

double rho_B_rho_g(double z, double B0, double nB, Cosmos &cosm)
{
    double ztd=ztd_func(nB);

    double Bdiff=pow(888.0, (nB+3.0)/(3.0*nB+11.0))*pow(B0, (nB+5.0)/(3.0*nB+11.0));
    double zfs=7.3e+4*pow(Bdiff, -4.0/3.0);
    double zdiff=9.0e+6*pow(Bdiff, -2.0);
    double r0=9.5e-8*B0*B0;

    double m=2.0*(nB+3.0)/(nB+5.0);

    if(z<ztd)
    {
        double NesigTc=cosm.dtau_deta(ztd)*(1.0+ztd)*const_cl;
        double tautd=cosm.R_bg(ztd)*cosm.H(ztd)/(NesigTc);

        return r0/pow(1.0+1.0/m/tautd*log((1.0+ztd)/(1.0+z)), m);
        //return r0/pow(1.0+1.0/tautd*log((1.0+ztd)/(1.0+z)), m);
        //return r0/pow(1.0+log((1.0+ztd)/(1.0+z)), m);
    }
    else if(z<zfs)
    {
        double klam_td=cosm.k_lambda(ztd);
        double klam=cosm.k_lambda(z);
        return r0*pow(klam/klam_td, m);
    }
    else if(z<zdiff)
    {
        double klam_td=cosm.k_lambda(ztd);
        double klam=cosm.k_lambda(zfs);

        //cout << nB << " " << klam / klam_td << endl;
        //wait_f_r();
        return r0*pow(klam/klam_td, m);

        return r0*pow(Bdiff/B0, 2);
    }

    return r0*pow(Bdiff/B0, 2)*pow((1.0+z)/(1.0+zdiff), m);
}

void output_kD_redshifts(ofstream &file, double ze, double zs, Cosmos &cosm)
{
    int np=400;
    vector<double> zarr(np);
    init_xarr(ze, zs, &zarr[0], np, 1, 0);

    cout << "\n Computing some redshift dependent functions. XI " << endl;

    for(int k=0; k<np; k++)
    {
        double kD=cosm.k_D(zarr[k]);
        double klam=cosm.k_lambda(zarr[k]);
        double NesigTa=cosm.dtau_deta(zarr[k]);

        file << zarr[k] << " " << kD*const_Mpc << " " << klam*const_Mpc
                        << " " << const_Mpc*NesigTa/(sqrt(1.5*cosm.R_bg(zarr[k])))
                        << " " << const_Mpc*NesigTa/(sqrt(cosm.R_bg(zarr[k])))  // /sqrt(cosm.R_bg(zarr[k])/(1.0+cosm.R_bg(zarr[k])))
                        << " " << const_Mpc*NesigTa;

        //file << " " << dQ_dlnz_mag(zarr[k], 1.0, -2.9, cosm) << " ";
        //file << " " << dQ_dlnz_mag(zarr[k], 1.0, -2.5, cosm) << " ";
        //file << " " << dQ_dlnz_mag(zarr[k], 1.0, -2.0, cosm) << " ";
        //file << " " << dQ_dlnz_mag(zarr[k], 1.0, -1.0, cosm) << " ";
        //file << " " << dQ_dlnz_mag(zarr[k], 1.0,  0.0, cosm) << " ";
        //file << " " << dQ_dlnz_mag(zarr[k], 1.0,  1.0, cosm) << " ";
        //file << " " << dQ_fs      (zarr[k], 1.0, -2.99, cosm) << " ";
        //file << " " << dQ_dlnz_mag(zarr[k], 1.0, -2.99, cosm) << " ";

        file << " " << dQ_dlnz_mag(zarr[k], 1.0, -2.9, cosm)/dQ_dlnz_mag(1.0e+3, 1.0, -2.9, cosm) << " ";
        file << " " << dQ_dlnz_mag(zarr[k], 1.0, -2.5, cosm)/dQ_dlnz_mag(1.0e+3, 1.0, -2.5, cosm) << " ";
        file << " " << dQ_dlnz_mag(zarr[k], 1.0, -2.0, cosm)/dQ_dlnz_mag(1.0e+3, 1.0, -2.0, cosm) << " ";
        file << " " << dQ_dlnz_mag(zarr[k], 1.0, -1.0, cosm)/dQ_dlnz_mag(1.0e+3, 1.0, -1.0, cosm) << " ";
        file << " " << dQ_dlnz_mag(zarr[k], 1.0,  0.0, cosm)/dQ_dlnz_mag(1.0e+3, 1.0,  0.0, cosm) << " ";

        file << endl;

        cout << zarr[k] << endl;
    }

    zarr.clear();

    cout << " Done. " << endl << endl;

    return;
}

void output_rB_redshifts(ofstream &file, double ze, double zs, Cosmos &cosm)
{
    int np=400;
    vector<double> zarr(np);
    init_xarr(ze, zs, &zarr[0], np, 1, 0);

    cout << "\n Computing some redshift dependent functions. XII " << endl;

    for(int k=0; k<np; k++)
    {
        file << zarr[k] << " " << cosm.k_D(zarr[k])*const_Mpc << " " << cosm.k_lambda(zarr[k])*const_Mpc
             << " " << rho_B_rho_g(zarr[k], 1.0, -2.9, cosm)
             << " " << rho_B_rho_g(zarr[k], 1.0, -2.5, cosm)
             << " " << rho_B_rho_g(zarr[k], 1.0, -2.0, cosm)
             << " " << rho_B_rho_g(zarr[k], 1.0, -1.0, cosm);

        file << endl;

        cout << zarr[k] << endl;
    }

    zarr.clear();

    cout << " Done. " << endl << endl;

    return;
}

//==================================================================================================
void output_special_functions(Cosmos &cosm, string &path, string &addname)
{
    //==============================================================================================
    // outputs/names/etc
    //==============================================================================================
    string fname, exten=addname;
    ofstream xc_file;
/*
    vector<double> Gammarr(1000);
    init_xarr(1.0e-26, 1.0e-6, &Gammarr[0], 1000, 1, 0);
    ofstream ofile("./plot.dat");
    ofile.precision(16);
    double t0=cos.t(0.0);
    for(int k=0; k<1000; k++)
    {
        double z=cos.t_to_z(1.0/Gammarr[k]);
        ofile << Gammarr[k] << " " << 1.0+z << " "
        << cos.Drho_rho_dec_int(Gammarr[k]) << " "
        << cos.Drho_rho_dec_int(Gammarr[k])/(t0*Gammarr[k]/2.0)<< " "
        << cos.Drho_rho_dec_int(Gammarr[k])*2.0*sqrt(t0*Gammarr[k]/sqrt(cos.Get_O_rel()))
        << endl;
    }

    ofile.close();
    exit(1);
*/

/*    //==============================================================================================
    // output Greens approximations
    //==============================================================================================
    fname=path+"Greens_approx_x0_0.1.V"+exten;
    xc_file.open(fname.c_str());
    xc_file.precision(16);
    cout << fname << endl;
    //output_Greens_approximations_x0_z(xc_file, 1e-4, 3.0e+1, 1.0, cosm);
    output_Greens_approximations_x0_z(xc_file, 1e-4, 3.0e+1, 0.1, cosm);
    //output_Greens_approximations_x0_z(xc_file, 1e-4, 3.0e+1, 15.0, cosm);
    //output_Greens_approximations_x0_z(xc_file, 1e-4, 3.0e+1, 5.0, cosm);
    xc_file.close();
    exit(0);

    //==============================================================================================
    // output Greens approximations
    //==============================================================================================
    fname=path+"Greens_approx_z3.0e+4.V"+exten;
    xc_file.open(fname.c_str());
    xc_file.precision(16);
    cout << fname << endl;
    output_Greens_approximations(xc_file, 1e-4, 3.0e+1, cosm);
    xc_file.close();
    exit(0);
*/
    //==============================================================================================
    // output Regimes
    //==============================================================================================
/*    fname=path+"Regimes_z.all"+exten;
    xc_file.open(fname.c_str());
    xc_file.precision(16);
    cout << fname << endl;
    output_Regimes_redshifts(xc_file, 1e-6, 1.0e+5, cosm);
    xc_file.close();
    exit(0);
*/
    //==============================================================================================
    // output Regimes
    //==============================================================================================
/*    fname=path+"tau_KN"+exten;
    xc_file.open(fname.c_str());
    xc_file.precision(16);
    cout << fname << endl;
    output_Regimes_z(xc_file, 1.0e-8, 1.0e+10, cosm);
    xc_file.close();
    exit(0);
*/
    //fname=path+"tau_ff.full_scatt_II"+exten;
    fname=path+"tau_lyc"+exten;
    //fname=path+"dQB_dlnz_new_klam.dat"+exten;
    //fname=path+"dQB_dlnz_test_ztd.dat"+exten;
    xc_file.open(fname.c_str());
    xc_file.precision(16);
    cout << fname << endl;
    output_Regimes(xc_file, 1e+7, 1.0e-3, cosm);
    //output_Regimes(xc_file, 1e+7, 3.0e+5, cosm);
    //output_tau_ff_redshifts(xc_file, 10.0, 1.0e+3, cosm);
    //output_kD_redshifts(xc_file, 100.0, 1.0e+4, cosm);
    //output_rB_redshifts(xc_file, 400.0, 5.0e+6, cosm);
    xc_file.close();
    exit(0);

    //==============================================================================================
    // output critical frequency
    //==============================================================================================
    fname=path+"xc.all"+exten;
    xc_file.open(fname.c_str());
    xc_file.precision(16);
    cout << fname << endl;
    output_xc_functions(xc_file, 5e+7, 5e+4, cosm);
    xc_file.close();
    exit(0);

    //==============================================================================================
    // output Imu-integral
    //==============================================================================================
    fname=path+"Imu.nr"+exten;
    xc_file.open(fname.c_str());
    xc_file.precision(16);
    cout << fname << endl;
    output_Imu_integral(xc_file, 5e+7, 5e+4, cosm);
    xc_file.close();

    //    cout << cosm.Get_O_r() << " " << cosm.Get_H0() << endl;

    //==============================================================================================
    // output visibility
    //==============================================================================================
    fname=path+"Vis.nr_no_match.DC_IV"+exten;
    //fname=path+"Vis.nr_match.w_dxc_term"+exten;
    //fname=path+"Vis.nr_match.DK"+exten;
    //fname=path+"Vis.nr_match.DK.w_dxc_term"+exten;
    xc_file.open(fname.c_str());
    xc_file.precision(16);
    cout << fname << endl;
    output_tau_mu_functions(xc_file, 1e+7, 5e+4, cosm);
    xc_file.close();
    exit(0);

    //==============================================================================================
    // output Imu-integral
    //==============================================================================================
    fname=path+"A_norm"+exten;
    xc_file.open(fname.c_str());
    xc_file.precision(16);
    cout << fname << endl;
    output_Normalization_constant(xc_file, 5e+7, 5e+4, cosm);
    xc_file.close();
    exit(0);


    return;
}

//==================================================================================================
// critical
//==================================================================================================
void output_t_stim(string path, initial_def_PDE_vars &inpI, Cosmos &cosm)
{
    string fname=path+"./t_stim.dat";
    ofstream ofile(fname.c_str());
    ofile.precision(8);

    vector<double> xarr;
    init_xarr(1.0e-8, 1000.0, xarr, 500, 1, 0);

    for(int i=0; i<(int)xarr.size(); i++)
    {
        double x=xarr[i];

        ofile << x << " " << 1.0/cosm.t(0.0)
                   << " " << 1.0/inpI.PIpars.t_dec_stim(0.0, cosm)
                   << " " << cosm.H(0)*x/7.0 << endl;
    }

    //cout << cosm.H(0) << endl;

    ofile.close();

    return;
}

//==================================================================================================
//==================================================================================================
