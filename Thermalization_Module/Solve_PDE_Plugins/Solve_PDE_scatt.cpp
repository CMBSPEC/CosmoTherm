//==================================================================================================
//
// Solve simple electron photon scattering problems
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2015
// last modification   : June 2015
//
//==================================================================================================

//==================================================================================================
//
// to compute solution for spectrum
//
//==================================================================================================
void fcn_jac_PDE_scatt(int *neq, double *z, double *y, double *f, int col)
{
    for(int k=0; k<*neq-1; k++) SPDE_ptr->yarr[k]=y[k];
    
    PDE_CODE_def(*neq, *z, SPDE_ptr->xarr, SPDE_ptr->yarr, y[*neq-1], *PDE_ptr, f, col);
    //PDE_CODE_def_no_Drho(*neq, *z, SPDE_ptr->xarr, SPDE_ptr->yarr, y[*neq-1], *PDE_ptr, f, col);
    
    return;
}

//==================================================================================================
//
// call solver to get solutions at different redshifts
//
//==================================================================================================
void Solve_scattering_Problem(double xmin, double xmax,
                              double zs, double ze,
                              double x0, double DN_N,
                              int npts, Cosmos &cosm,
                              string &path, string &addname,
                              vector<double> &results)
{
    //==============================================================================================
    // general variables
    //==============================================================================================
    int em_mode=0; // mode< 0: emission off; mode==0: DC+BR; mode==1: DC; mode==2: BR;    
    
    //==============================================================================================
    int output_count=0;
    double dz_z=3.0e-3, Drho_rho=1.0e+300;
    
    bool output_spec=0;
    int output_step_spec=20;
    bool do_temperature_shift=0;
    
    //==============================================================================================
	// output for Grace
    //==============================================================================================
#ifdef GRACE_DEFINED
	bool out_put_GRACE=0;
    bool write_to_disk_GRACE=0;
	int GR_output_step=1;
#endif
    
    //==============================================================================================
    // extension for filename
    //==============================================================================================
    string exten="";
    exten+=".PDE_scatt";
    exten+=addname;
    string temp_path="";
    
    //==============================================================================================
    // Setup memory and initial grid, as well as the PDE solver
    //==============================================================================================
    Solution_PDE_Data SPDE_D;
    PDE_Stepper_Data PDE_D;
    
    ODE_solver_Solution Sz;
    ODE_solver_accuracies tols;
    ODE_Solver_data ODE_Solver_info_PDE;
    
    init_PDE_memory_and_grid_phot_inj(SPDE_D, xmin, z_h, xmax, npts);
    init_PDE_Solver(SPDE_D.xarr, 1, PDE_D, Sz, tols);
    
    SPDE_ptr=&SPDE_D;
    PDE_ptr=&PDE_D;
    
    //==============================================================================================
    // Setup initial variables for PDE setup routine; here also the initial spectrum is computed
    //==============================================================================================
    initialze_PDE_def_vars(em_mode, SPDE_D.xarr, SPDE_D.yarr, cosm, 
                           zs, ze, Te_mode, f_ann, z_h, Drho_rho, mem, 0, 1);
  
    //==============================================================================================
    // Setup ODE solver
    //==============================================================================================
    Sz.z=zs;
    for(int i=0; i<(int)SPDE_D.yarr.size(); i++) Sz.y[i]=SPDE_D.yarr[i];
    Sz.y[Sz.y.size()-1]=def_PDE_thermalization_Get_Drhoe();
    
    ODE_Solver_set_up_solution_and_memory(Sz, tols, ODE_Solver_info_PDE, fcn_jac_PDE_scatt, 0);
    
    //==============================================================================================
	// prepare grace output
    //==============================================================================================
#ifdef GRACE_DEFINED
	if(out_put_GRACE) prepare_Grace(write_to_disk_GRACE);	
#endif
    
    //==============================================================================================
    // outputs/names/etc
    //==============================================================================================
    string fname;

    //==============================================================================================
    // find index with x~10 and compute mu at x~10
    //==============================================================================================
    double Tz0=cosm.TCMB(zs);
    double Tg0=Tz0*def_PDE_thermalization_Get_Tg_fac(), Te0=(1.0+Sz.y.back())*Tg0;
    //
    int index_x10=SPDE_D.yarr.size()-1;
    do index_x10--;
    while(SPDE_D.xarr[index_x10]*Tg0/Te0>=10.0);
    //
    double mu_x10=compute_mu(SPDE_D.xarr[index_x10], Sz.y[index_x10], Tg0, Te0);
    // use estimated value of mu0 instead of == 0
    if(Te_mode==3 || Te_mode==7){ mu_x10=1.401*Drho_rho; cout << " estimated mu== " << mu_x10 << endl; }

    //==============================================================================================
    // find index with x~5 and compute G(x) [used as criterion to shift temperature]
    //==============================================================================================
    int index_x5=SPDE_D.yarr.size()-1;
    do index_x5--;
    while(SPDE_D.xarr[index_x5]*Tg0/Te0>=5.0);
    double Gv5=SPDE_D.xarr[index_x5]*exp(-SPDE_D.xarr[index_x5])/pow(1.0-exp(-SPDE_D.xarr[index_x5]), 2);

    //==============================================================================================
    // output initial condition
    //==============================================================================================
    if(output_spec) output_solution(output_count++, temp_path, exten, zs, 0, Tg0, Te0, SPDE_D.xarr, Sz.y,
                                    inp_SPDE.write_output);

    //================================================================================
    // output to grace (JPEG)
    //================================================================================
#ifdef GRACE_DEFINED
    if (!(output_count%GR_output_step) && out_put_GRACE && GraceIsOpen())
    
    output_Grace(zs, write_to_disk_GRACE, SPDE_D.xarr, Sz.y, exten, output_count, Te_mode, temp_path);
#endif

    //==============================================================================================
	// save initial temperatures and temperature difference
    //==============================================================================================
    double Tgin0  =def_PDE_thermalization_Get_Tg()/(1.0+zs);
    double Tglast0=def_PDE_thermalization_Get_Tg()/(1.0+zs);
    double DTgin0=(def_PDE_thermalization_Get_Tg()-def_PDE_thermalization_Get_Tz())/(1.0+zs);
    
    cout << " Entering PDE run. " << endl;

    //==============================================================================================
	// the main run
    //==============================================================================================
    int message_injection=0, last_reset=0, count_10=0;
    double zin=zs, zout=zs, dz, dzh=Get_def_PDE_Data().dzh;
    double dz_z_curr=dz_z, dsig_zh=fabs(dzh/z_h), Dz_fac=1.0;
    double eps_thresh=0.1, z_old=zs;
    do
    {
        dz_z_curr=max(0.1*def_PDE_thermalization_Get_yg(), 1.0e-3)/def_PDE_thermalization_Get_dyg_dlnz();

        dz_z_curr=max(min(dz_z_curr*Dz_fac, 0.05), 1.0e-6);

        //================================================================================
        // set step-size
        //================================================================================
        dz=-dz_z_curr*zin;
        zout=max(ze, zin+dz);
        
        double Dzm=fabs(dz)/4.0;      // maximal and minimal set;
        double Dzl=fabs(dz)/80.0;     // usually enough to just use dz

        if(show_messages>=2)
            cout << scientific << " zout= " << zout << " dz_z_curr = " << dz_z_curr << " dz_z = " << dz_z
                 << " Dzm = " << Dzm << " Dzl = " << Dzl << " dsig_zh= " << dsig_zh << endl;
        
        if(show_messages>=1)
            cout << scientific << " DN/N= " << def_PDE_thermalization_Get_DG21_G21()
                 << " Drho/rho= " << def_PDE_thermalization_Get_DG31_G31()
                 << " Tg= " << def_PDE_thermalization_Get_Tg() << endl;
        
        //================================================================================
        // do time-step
        //================================================================================
        ODE_Solver_Solve_history_PDE_ODE_OAE(zin, zout, Dzl, Dzm, Sz,
                                             ODE_Solver_info_PDE, 1, 0);
        
        //================================================================================
        // approximate update for ye-parameter & Gi integrals
        //================================================================================
        update_ye(zout, dz);
        update_DGi_Integrals(SPDE_D.xarr, SPDE_D.yarr, PDE_D.LG.Int_li);
        
        //================================================================================
        double Tz=cosm.TCMB(zout);
        double Tg=def_PDE_thermalization_Get_Tg(), Te=(1.0+Sz.y.back())*Tg;
        double y_lower=Sz.y[0];
        double y_upper=Sz.y[Sz.y.size()-2];
        double ye=def_PDE_thermalization_Get_ye();
        double Dye=def_PDE_thermalization_Get_Dye();
        double yg=def_PDE_thermalization_Get_yg();
        
        //================================================================================
        if(show_messages>=3) 
            cout << " " << zs << " --> " << zout << " # " << output_count 
                 << " " << y_lower << " " << y_upper 
                 << " " << Sz.y.back() << " " << Te
                 << scientific
                 << "\n Teff = " << def_PDE_thermalization_Get_Tg_eff_rho()
                 << " TeffN = " << def_PDE_thermalization_Get_Tg_eff_N()
                 << " Tgin0 = " << Tgin0
                 << " Tz0  = " << Tz/(1.0+zout)
                 << "\n DTgin0 = " << DTgin0 << " DTgcurr0 = " << DTgcurr0
                 << endl;

        cout << "\n ====================================================="
             << "===================================================== \n" << endl;
        
        cout << " DG21_G21= " << def_PDE_thermalization_Get_DG21_G21()
             << " DG31_G31= " << def_PDE_thermalization_Get_DG31_G31()
             << " x0= " << def_PDE_thermalization_Get_x0() << endl;
        cout << " DT_Tg_shift= " << def_PDE_thermalization_Get_DT_Tg_shift_tot()
             << " DTg_Tz_in= " << def_PDE_thermalization_Get_DTg_Tz_i()
             << " DTg_N_Tz_in= " << def_PDE_thermalization_Get_DTg_N_Tz_i()
             << " DN_N_i= " << def_PDE_thermalization_Get_DN_N_i() << endl;
        
        cout << "\n ====================================================="
             << "===================================================== " << endl;
        
        //wait_f_r();
        
        //================================================================================
        // write spectral distortion
        //================================================================================
        if(output_spec && !(output_count%output_step_spec))
        {
            output_solution(output_count, temp_path, exten, zout, yg, Tg, Te, SPDE_D.xarr, Sz.y,
                            inp_SPDE.write_output);
            output_solution_with_analytics(output_count, temp_path, exten, zout, Tg, Te, SPDE_D.xarr, Sz.y, cosm,
                                           inp_SPDE.write_output);
        }

        //================================================================================
        // output to grace (JPEG)
        //================================================================================
#ifdef GRACE_DEFINED
        if (!(output_count%GR_output_step) && out_put_GRACE && GraceIsOpen()) 
            
            output_Grace(zout, write_to_disk_GRACE, SPDE_D.xarr, Sz.y, 
                         exten, output_count, Te_mode, temp_path);
#endif
        
        output_count++;
        
        if(show_messages>=2) cout << endl;

        zin=zout;
    }
    while(zout>ze);

    //==============================================================================================
	// do last output
    //==============================================================================================
    double Tg=def_PDE_thermalization_Get_Tg(), Te=(1.0+Sz.y.back())*Tg;

    ofstream Dn_file;
    fname=path+"Dn"+exten;
    Dn_file.open(fname.c_str());
    Dn_file.precision(16);
    
    output_solution(Dn_file, zout, def_PDE_thermalization_Get_yg(), Tg, Te, SPDE_D.xarr, Sz.y,
                    inp_SPDE.write_output);

    //==============================================================================================
    // pass back some info
    //==============================================================================================
    double Jfunc=compute_mu(SPDE_D.xarr[index_x10], Sz.y[index_x10], Tg, Te)/mu_x10;
    results.push_back(Jfunc);

    //==============================================================================================
    if(Te_mode==7) output_Greens(path, exten, zs, z_h, zout,
                                 Tg, Te, cosm.TCMB(zout),
                                 def_PDE_thermalization_Get_Tg_eff_rho(),
                                 def_PDE_thermalization_Get_Tg_eff_N(),
                                 // distortion visibility function
                                 //def_PDE_thermalization_Get_DG31_G31()/Drho_rho,
                                 def_PDE_thermalization_Get_Drho_rho_d()/Drho_rho,
                                 SPDE_D.xarr, Sz.y,
                                 inp_SPDE.write_output);

    //==============================================================================================
    if(Te_mode==9)
    {
        double x0=z_h;
        output_Greens_nu(path, exten, zs, x0, zout,
                         Tg, Te, cosm.TCMB(zout),
                         def_PDE_thermalization_Get_Tg_eff_rho(),
                         def_PDE_thermalization_Get_Tg_eff_N(),
                         // distortion visibility function
                         //def_PDE_thermalization_Get_DG31_G31()/Drho_rho,
                         def_PDE_thermalization_Get_Drho_rho_d()/Drho_rho,
                         Drho_rho,
                         SPDE_D.xarr, Sz.y,
                         inp_SPDE.write_output);
        
        double DN_N_shift=3.0*def_PDE_thermalization_Get_DT_Tg_shift_tot();
        double DN_N_f    =3.0*def_PDE_thermalization_Get_DT_Tg_shift_tot()
                             +def_PDE_thermalization_Get_DG21_G21();
        
        double Drho_rho_shift=4.0*def_PDE_thermalization_Get_DT_Tg_shift_tot();
        double Drho_rho_f    =4.0*def_PDE_thermalization_Get_DT_Tg_shift_tot()
                                 +def_PDE_thermalization_Get_DG31_G31();
        
        cout << "\n ====================================================="
             << "===================================================== \n" << endl;

        cout << " DN_N_shift= " << DN_N_shift << " DN_N_f " << DN_N_f
             << " J_N= " << DN_N_f/def_PDE_thermalization_Get_DN_N_i() << endl;
        cout << " Drho_rho_shift= " << Drho_rho_shift << " Drho_rho_f " << Drho_rho_f
             << " J_rho_tot= " << Drho_rho_f/Drho_rho
             << " J_dist = " << def_PDE_thermalization_Get_Drho_rho_d()/def_PDE_thermalization_Get_Drho_rho_i() << endl;
        
        cout << " DG21_G21= " << def_PDE_thermalization_Get_DG21_G21()
             << " DG31_G31= " << def_PDE_thermalization_Get_DG31_G31() << endl;
        cout << " DT_Tg_shift= " << def_PDE_thermalization_Get_DT_Tg_shift_tot()
             << " DTg_Tz_in= " << def_PDE_thermalization_Get_DTg_Tz_i()
             << " DN_N_i= " << def_PDE_thermalization_Get_DN_N_i()
             << " Drho_rho_i= " << def_PDE_thermalization_Get_Drho_rho_i() << endl;

        cout << "\n ====================================================="
             << "===================================================== " << endl;
        
        results.push_back(DN_N_f/def_PDE_thermalization_Get_DN_N_i());
        results.push_back(Drho_rho_f/def_PDE_thermalization_Get_Drho_rho_i());
        results.push_back(def_PDE_thermalization_Get_Drho_rho_d()/def_PDE_thermalization_Get_Drho_rho_i());
        results.push_back((Drho_rho_f-(4.0/3.0)*DN_N_f)/def_PDE_thermalization_Get_Drho_rho_i());
    }
    
    //==============================================================================================
	// wait before shutting everything down
    //==============================================================================================
    //wait_f_r(zout);
    
    //==============================================================================================
	// Flush the output buffer and close Grace 
    //==============================================================================================
#ifdef GRACE_DEFINED
	if(out_put_GRACE && GraceIsOpen()) GraceClose();
#endif
    
    Dn_file.close();
    
    //==============================================================================================
	// reset global pointers
    //==============================================================================================
    SPDE_ptr=NULL;
    PDE_ptr=NULL;
    
    return;
}

//==================================================================================================
//
// Solve the thermalization problem for energy release from acoustic modes
//
//==================================================================================================
#include "./Solve_PDE.CKS.cpp"

//==================================================================================================
//==================================================================================================
