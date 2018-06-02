//==================================================================================================
//
// Solve the thermalization problem for energy release from acoustic modes
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: Jan 2012
// last modification: Jan 2012
//
//==================================================================================================


//==================================================================================================
//
// to compute solution for spectrum
//
//==================================================================================================
void fcn_jac_PDE_CKS(int *neq, double *z, double *y, double *f, int col)
{
    for(int k=0; k<*neq-1; k++) Sol_ptr->yarr[k]=y[k];
    
    PDE_CODE_def_CKS(*neq, *z, Sol_ptr->xarr, Sol_ptr->yarr, y[Sol_ptr->xarr.size()], *PDE_ptr, f, col);
    
    return;
}


//==================================================================================================
//
// call solver to get solutions at different redshifts
//
//==================================================================================================
void Solve_Thermalization_Problem_CKS(const inputs_Solve_PDE &inp_SPDE, Cosmos &cosm,
                                      string source_file)
{
    string path=inp_SPDE.path;
    string addname=inp_SPDE.addname;
    double zs=inp_SPDE.zs, ze=inp_SPDE.ze;
    double nS=inp_SPDE.def_PDE_vars.nS;
    double n_run=inp_SPDE.def_PDE_vars.nrun;
    double Axi=inp_SPDE.def_PDE_vars.A0;
    
    // copy input data to structures in defPDE
    inputs_def_PDE startup;
    startup.initial=inp_SPDE.def_PDE_vars;

    //==============================================================================================
    // general variables
    //==============================================================================================
    int em_mode=0; // mode< 0: emission off; mode==0: DC+BR; mode==1: DC; mode==2: BR;    
    
    //==============================================================================================
    int output_count=0;
    double dz_z=1.0e-2, Drho_rho=1.0e+300;
    int n_sub=5;
    
    bool solve_g_energetics=1;

    //==============================================================================================
    // control of output
    //==============================================================================================
    File_outputs outputs;
    if(inp_SPDE.write_outputs==0) outputs.save_final_spec=0;
    if(inp_SPDE.write_outputs>=1) outputs.save_final_spec=1;
    if(inp_SPDE.write_outputs>=2) outputs.save_temp_sol=1;
    if(inp_SPDE.write_outputs> 2) outputs.save_rest=1;
    
    //==============================================================================================
    // output for Grace
    //==============================================================================================
    bool output_spec=inp_SPDE.Grace_file_save;  // output spectrum to file (folder ./temp/Sol/)
    int output_step_spec=1;                     // defines steps between outputs to limit file number
    
#ifdef GRACE_DEFINED
    bool output_GRACE=inp_SPDE.Grace_video;         // to show movie or not
    bool write_JPEG_GRACE=inp_SPDE.Grace_JPEG_save; // write files to disk (in ./temp/JPEG/)
    int GR_output_step=1;                           // how many steps are shown in movie
#endif

    //==============================================================================================
    // extension for filename
    //==============================================================================================
    string exten=".CRS_damping";
    
    exten+=addname;
    string temp_path="";
    
    //==============================================================================================
    // filenames for source functions
    //==============================================================================================
    string path_f=THERMALIZEPATH;

/*    vector<string> sources(6);
    sources[0]=path_f+"/Modules/Dissipation_Sources/Sac.dat";
    sources[1]=path_f+"/Modules/Dissipation_Sources/SH.dat";
    sources[2]=path_f+"/Modules/Dissipation_Sources/SE.dat";
    sources[3]=path_f+"/Modules/Dissipation_Sources/SYSZ.dat";
    sources[4]=path_f+"/Modules/Dissipation_Sources/Sea.dat";
    sources[5]=path_f+"/Modules/Dissipation_Sources/out1.dat";
    load_source_functions(Axi, sources);
*/    
    //==============================================================================================
    // load source terms according to CKS2012
    //==============================================================================================
//    load_source_functions_all(Axi, path_f+"/Modules/Dissipation_Sources/Sources.nS_0.96.nrun_0.dat");
//    load_source_functions_all(Axi, path_f+"/Modules/Dissipation_Sources/Sources.nS_0.96.nrun_m0.0336.dat");
//    load_source_functions_all(Axi, path_f+"/Modules/Dissipation_Sources/Sources.nS_0.96.nrun_m0.0265.dat");
//    load_source_functions_all(Axi, path_f+"/Modules/Dissipation_Sources/Sources.nS_1.027.nrun_m0.034.dat");
//    load_source_functions_all(Axi, path_f+"/Modules/Dissipation_Sources/Sources.nS_1.027.nrun_m0.01.dat");
//    load_source_functions_all(Axi, path_f+"/Modules/Dissipation_Sources/Sources.nS_1.1.nrun_m0.0513.dat");

    load_source_functions_all(Axi, source_file);

    //==============================================================================================
    // Setup memory and initial grid, as well as the PDE solver
    //==============================================================================================
    Solution_PDE_Data Sol_D;
    PDE_Stepper_Data PDE_D;
    
    ODE_solver_Solution Sz;
    ODE_solver_accuracies tols;
    ODE_Solver_data ODE_Solver_info_PDE;
    
    init_PDE_memory_and_grid(Sol_D, inp_SPDE.xmin, inp_SPDE.xmax, inp_SPDE.npts);
    init_PDE_Solver(Sol_D.xarr, 1, PDE_D, Sz, tols);
    
    Sol_ptr=&Sol_D;
    PDE_ptr=&PDE_D;
    
    //==============================================================================================
    // Solve for total energetics
    //==============================================================================================
    if(solve_g_energetics)
    {
        initialze_PDE_def_vars(zs, ze, Sol_D.xarr, Sol_D.yarr, cosm, startup, Drho_rho, 1, 0);
        
        Drho_rho=Solve_global_energetics(zs, ze, cosm, exten, temp_path, outputs.save_rest);
    }

    //==============================================================================================
    // Setup initial variables for PDE setup routine; here also the initial spectrum is computed.
    // The initial spectrum depends on the chosen runmode.
    //==============================================================================================
    initialze_PDE_def_vars_CKS(em_mode, Sol_D.xarr, Sol_D.yarr, cosm, zs, ze, nS, n_run, Drho_rho);
    
    //==============================================================================================
    // Setup ODE solver
    //==============================================================================================
    Sz.z=zs;
    for(int i=0; i<(int)Sol_D.yarr.size(); i++) Sz.y[i]=Sol_D.yarr[i];
    Sz.y[Sz.y.size()-1]=define_PDE::Get_Drhoe();
    
    ODE_Solver_set_up_solution_and_memory(Sz, tols, ODE_Solver_info_PDE, fcn_jac_PDE_CKS, 0);
    
    //==============================================================================================
	// prepare grace output
    //==============================================================================================
#ifdef GRACE_DEFINED
	if(output_GRACE) prepare_Grace(write_JPEG_GRACE);
#endif
    
    //==============================================================================================
    // open files for main outputs
    //==============================================================================================
    ofstream Dn_file, rho_file, rho_z_file, f_z_file;
    
    open_files_SPDE(path, exten, Dn_file, rho_file, rho_z_file, f_z_file, outputs);
    
    //==============================================================================================
    // output simple redshift dependent functions
    //==============================================================================================
    if(outputs.save_rest) output_fz_functions(f_z_file, zs, ze, cosm);

    //==============================================================================================
	// the main run
    //==============================================================================================
    cout << " Entering PDE run. " << endl;

    double zin=zs, zout, dz;
    double T0=cosm.TCMB(0);
    do
    {
        //================================================================================
        // set step-size
        //================================================================================
        dz=-dz_z*zin;
        zout=max(ze, zin+dz);
        //
        double Dzm=fabs(dz)/n_sub;   // maximal and minimal set; 
        double Dzl=fabs(dz)/n_sub;   // usually enough to just use dz

//        if(zout>zin*0.9) Dzm=Dzl=Dzl/20.0;
        
        //================================================================================
        // do time-step
        //================================================================================
        ODE_Solver_Solve_history_PDE_ODE_OAE(zin, zout, Dzl, Dzm, Sz, 
                                             ODE_Solver_info_PDE, 1, 0);
        
        //================================================================================
        // approximate update for ye-parameter
        //================================================================================
        update_ye(zout, dz);
        
        //================================================================================
        double Tz=cosm.TCMB(zout);
        double Tg=Tz*define_PDE::Get_Tg_fac(), Te=(1.0+Sz.y.back())*Tg;
        double y_lower=Sz.y[0];
        double y_upper=Sz.y[Sz.y.size()-2];
        double ye=define_PDE::Get_ye();
        double Dye=define_PDE::Get_Dye();
        double yg=define_PDE::Get_yg();
        
        //================================================================================
        if(show_messages>=3) 
            cout << " " << zs << " --> " << zout << " # " << output_count 
                 << " " << y_lower << " " << y_upper 
                 << " " << Sz.y.back() << " " << Te << endl;

        //================================================================================
        // write results (for all output times)
        //================================================================================
        if(outputs.save_temp_sol)
        {
            double Tg_eff=define_PDE::Get_Tg_eff_rho();
            
            rho_file << zout 
                     << " " << Te 
                     << " " << Te/Tg-1.0 << " " << fabs(Te/Tg-1.0) 
                     << " " << Tg_eff 
                     << " " << Tg_eff/Tg-1.0 << " " << fabs(Tg_eff/Tg-1.0) 
                     << endl;

            rho_z_file << zout 
                       << " " << Te 
                       << " " << Te/Tz-1.0 << " " << fabs(Te/Tz-1.0)
                       << " " << Tg_eff 
                       << " " << Tg_eff/Tz-1.0 << " " << fabs(Tg_eff/Tz-1.0)
                       << " " << ye << " " << Dye 
                       << endl;
        }
        
        //================================================================================
        // write spectral distortion
        //================================================================================
        if(output_spec && !(output_count%output_step_spec))
            
            output_solution(output_count, temp_path, exten, zout, yg, T0, Te, Tg, Sol_D.xarr, Sz.y);

        //================================================================================
        // output to grace (JPEG)
        //================================================================================
#ifdef GRACE_DEFINED
        if (!(output_count%GR_output_step) && output_GRACE && GraceIsOpen())
            
            output_Grace(zout, write_JPEG_GRACE,
                         Sol_D.xarr, Sz.y,
                         Sol_D.xarr, Sz.y, Sz.y,
                         exten, output_count, 6, temp_path);
#endif
        
        output_count++;
        
        if(show_messages>=2) cout << endl;

        zin=zout;
    }
    while(zout>ze);

    //==============================================================================================
	// do last output
    //==============================================================================================
    double Tg=cosm.TCMB(zout)*define_PDE::Get_Tg_fac(), Te=(1.0+Sz.y.back())*Tg;
    
    if(outputs.save_final_spec)
        output_solution(Dn_file, zout, define_PDE::Get_yg(), T0, Te, Tg, Sol_D.xarr, Sz.y);

    wait_f_r();
    
    //==============================================================================================
	// Flush the output buffer and close Grace 
    //==============================================================================================
#ifdef GRACE_DEFINED
	if(output_GRACE && GraceIsOpen()) GraceClose();
#endif
    
    close_files_SPDE(Dn_file, rho_file, rho_z_file, f_z_file, outputs);

    //==============================================================================================
	// reset global pointers
    //==============================================================================================
    Sol_ptr=NULL;
    PDE_ptr=NULL;

    return;
}

//==================================================================================================
//==================================================================================================
