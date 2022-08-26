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
void fcn_jac_PDE_CKS(int *neq, double *z, double *y, double *f, int col, void *p)
{
    ODE_PDE_info &d=*(ODE_PDE_info *)p;

    for(int k=0; k<*neq-1; k++) d.Sol_D->yarr[k]=y[k];
    
    PDE_CODE_def_CKS(*neq, *z,
                     d.Sol_D->xarr, d.Sol_D->yarr,
                     y[d.Sol_D->xarr.size()], *d.V, *d.PDE_D, f, col);
    
    return;
}


//==================================================================================================
//
// call solver to get solutions at different redshifts
//
//==================================================================================================
void Solve_Thermalization_Problem_CKS(const inputs_Solve_PDE &inp_SPDE,
                                      Cosmos &cosm,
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
    Solver_Run_parameters RP=inp_SPDE.RP;

    //==============================================================================================
    // general variables
    //==============================================================================================
    int em_mode=0; // mode< 0: emission off; mode==0: DC+BR; mode==1: DC; mode==2: BR;    
    
    //==============================================================================================
    int output_count=0;
    double dz_z=1.0e-2, Drho_rho=startup.initial.Drho_rho;
    int n_sub=5;
    
    //==============================================================================================
    // control of output
    //==============================================================================================
    File_outputs outputs;
    if(inp_SPDE.write_outputs==0) outputs.save_final_spec=0;
    if(inp_SPDE.write_outputs>=1) outputs.save_final_spec=1;
    if(inp_SPDE.write_outputs>=2) outputs.save_temp_sol=1;
    if(inp_SPDE.write_outputs>=3) outputs.save_Xi_Drho_sol=1;
    if(inp_SPDE.write_outputs> 3) outputs.save_rest=1;

    //----------------------------------------------------------------------------------------------
    // extension for filename
    //----------------------------------------------------------------------------------------------
    string exten=".CRS_damping";
    
    exten+=addname;

    outputs.path=path; outputs.exten=exten;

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
    //----------------------------------------------------------------------------------------------
    // load source terms according to CKS2012
    //----------------------------------------------------------------------------------------------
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
    Solution_Data Sol_D;
    PDE_Stepper_Data PDE_D;
    vars_PDE_def RTVars;

    ODE_solver_Solution Sz;
    ODE_solver_accuracies tols;
    ODE_Solver_data ODE_Solver_info_PDE;
    
    init_PDE_memory_and_grid(Sol_D, inp_SPDE, RP.show_messages);
    init_PDE_Solver(Sol_D.x, 1, cosm, zs, PDE_D, Sz, tols);

    ODE_PDE_info All_Solver_data;
    All_Solver_data.Sol_D=&Sol_D;
    All_Solver_data.PDE_D=&PDE_D;
    All_Solver_data.V=&RTVars;

    //==============================================================================================
    // Solve for total energetics
    //==============================================================================================
    if(RP.solve_g_energetics)
        Drho_rho=Solve_global_energetics(zs, ze, cosm, startup, outputs.save_rest,
                                         path, exten, 0, RP.show_messages);

    //==============================================================================================
    // Setup initial variables for PDE setup routine; here also the initial spectrum is computed.
    // The initial spectrum depends on the chosen runmode.
    //==============================================================================================
    initialze_PDE_def_vars_CKS(RTVars, em_mode, Sol_D.x, Sol_D.Dnx, cosm, zs, ze, nS, n_run, Drho_rho);
    initialze_PDE_Integral_weights(RTVars, Sol_D.x, PDE_D.LG.Int_li);

    //==============================================================================================
    // to access all initial data set for PDE problem (defined in define_PDE.h)
    //==============================================================================================
    inputs_def_PDE settings=RTVars.inputs;

    //==============================================================================================
    // Setup ODE solver
    //==============================================================================================
    int nx=Sol_D.nx;
    
    Sz.z=zs;
    for(int i=0; i<nx; i++) Sz.y[i]=Sol_D.Dnx[i];
    Sz.y[nx]=RTVars.Get_Drhoe();

    ODE_Solver_info_PDE.p=&All_Solver_data;
    ODE_Solver_set_up_solution_and_memory(Sz, tols, ODE_Solver_info_PDE, fcn_jac_PDE_CKS, 0);
    
    //==============================================================================================
	// prepare grace output
    //==============================================================================================
#ifdef GRACE_DEFINED
	if(output_GRACE) prepare_Grace(write_JPEG_GRACE, settings, 1.0e-4, Sol_D.x.back(), "DIx");
#endif
    
    //==============================================================================================
    // open files for main outputs
    //==============================================================================================
    ofstream Dn_file, rho_file, rho_z_file, f_z_file;
    
    outputs.open_files();
    
    //==============================================================================================
    // output simple redshift dependent functions
    //==============================================================================================
    if(outputs.save_rest) output_fz_functions(f_z_file, zs, ze, cosm, RTVars);

    //==============================================================================================
	// the main run
    //==============================================================================================
    cout << " Entering PDE run. " << endl;

    //==============================================================================================
    // store information relevant to outputs
    //==============================================================================================
    General_Solution_info SI(cosm.TCMB(0));
    SI.update(zs, RTVars);

    double zin=zs, zout, dz;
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
        RTVars.update_ye(zout, dz);
        SI.update(zs, RTVars);

        double y_lower=Sz.y[0];
        double y_upper=Sz.y[nx-1];

        //================================================================================
        if(RP.show_messages>=3)
            cout << " " << zs << " --> " << zout << " # " << output_count 
                 << " " << y_lower << " " << y_upper 
                 << " " << Sz.y[nx] << " " << SI.Te << endl;

        //================================================================================
        // write results (for all output times)
        //================================================================================
        if(outputs.save_temp_sol)
        {
            output_temperature_solution(outputs.Te_file, SI, RTVars);
            output_ye_solution(outputs.ye_file, SI);
        }
        
        if(outputs.save_Xi_Drho_sol)
        {
            output_rho_solution(outputs.rho_file, zout, RTVars);
            output_Xi_solution(outputs.Xi_file, zout, RTVars);
        }
        
        //================================================================================
        // write spectral distortion
        //================================================================================
        if(output_spec && !(output_count%output_step_spec))
            
            output_solution(output_count, path, exten, SI, RTVars, Sol_D.x, Sz.y);

        //================================================================================
        // output to grace (JPEG)
        //================================================================================
#ifdef GRACE_DEFINED
        if (!(output_count%GR_output_step) && output_GRACE && GraceIsOpen())
            
            output_Grace(zout, write_JPEG_GRACE, RTVars,
                         Sol_D.x, Sz.y, Sz.y,
                         Sol_D.x, Sz.y, Sz.y,
                         output_count, 6, path, exten);
#endif
        
        output_count++;
        
        if(RP.show_messages>=2) cout << endl;

        zin=zout;
    }
    while(zout>ze);

    //==============================================================================================
	// do last output
    //==============================================================================================
    SI.update(zout, RTVars);
    
    if(outputs.save_final_spec)
        output_solution(Dn_file, "", SI, RTVars, Sol_D.x, Sz.y);

    wait_f_r();
    
    //==============================================================================================
	// Flush the output buffer and close Grace 
    //==============================================================================================
#ifdef GRACE_DEFINED
	if(output_GRACE && GraceIsOpen()) GraceClose();
#endif
    
    outputs.close_files();

    return;
}

//==================================================================================================
//==================================================================================================
