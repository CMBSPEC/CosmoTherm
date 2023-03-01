//==================================================================================================
//
// electron scattering term
//
//==================================================================================================
void add_electron_scattering_old(double z,
                                 const vars_PDE_def &V,
                                 PDE_Stepper_Data &PDE_D)
{
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<V.nx; k++)
    {
        double x=V.x[k], xi_T=V.phi*V.Fx.xi_x[k];
        double D_x=V.dtau_C_dz*V.Th_e*x*x;

        PDE_D.Ai[k]+= D_x;
        PDE_D.Bi[k]+= D_x * (4.0/x+xi_T);
        PDE_D.Ci[k]+= D_x * xi_T * (4.0/x+V.Fx.dlnxi_dx[k]);
        PDE_D.Di[k]+=-D_x * V.Dphi * V.Fx.chi_x[k] * (4.0/x-V.Fx.xi_x[k]);

        //-------------------------------------------------------------
        // linearized terms for Bi and Ci; others are unchanged
        //-------------------------------------------------------------
        //PDE_D.Bi[k]+= D_x * (4.0/x+V.Fx.xi_x[k]);
        //PDE_D.Ci[k]+= D_x * V.Fx.xi_x[k] * (4.0/x+V.Fx.dlnxi_dx[k]);
    }
    
    return;
}

//==================================================================================================
//
// Define PDE for thermalization problem
//
//==================================================================================================
void def_thermalization_matter_emission_old(double z,
                                            vars_PDE_def &DEF,
                                            vector<double> &Cem, vector<double> &Dem)
{
    const define_PDE_runflags &runflags=DEF.runflags;
    const initial_def_PDE_vars &iV=DEF.inputs.initial;

    //----------------------------------------------------------------------------------------------
    // reset everything, if requested
    //----------------------------------------------------------------------------------------------
    for(int k=0; k<DEF.nx; k++) Cem[k]=Dem[k]=0.0;

    //----------------------------------------------------------------------------------------------
    // standard DC and ff terms
    //----------------------------------------------------------------------------------------------
    if(runflags.emission) add_photon_emission(z, DEF, Cem, Dem);
    
    //----------------------------------------------------------------------------------------------
    // add effect of Ly-c absorption only
    //----------------------------------------------------------------------------------------------
    if(iV.include_Lyc_absorption) add_Lyc_absorption(z, DEF, Cem, Dem);
    
    //----------------------------------------------------------------------------------------------
    // add effect of atomic transitions purely using Ne NH c sig_at [1-n {exp(xe)-1} ] term
    //----------------------------------------------------------------------------------------------
    if(iV.include_Atomic_Source_term && runflags.Atomic_approx==1 && z < runflags.z_crit_atomic)
        add_photon_emission_atomic(z, DEF, Cem, Dem);

    //----------------------------------------------------------------------------------------------
    // set emission coefficients ==0 in buffer region
    //----------------------------------------------------------------------------------------------
    Cem[0]=Dem[0]=0.0;
    Cem.back()=Dem.back()=0.0;

    return;
}

//==================================================================================================
void def_thermalization_old(double z, vars_PDE_def &DEF)
{
    const initial_def_PDE_vars &iV=DEF.inputs.initial;
    PDE_Stepper_Data &PDE_D=DEF.PDE_D;
    
    //==============================================================================================
    // reset everything
    //==============================================================================================
    for(int k=0; k<DEF.nx; k++) PDE_D.Ai[k]=PDE_D.Bi[k]=PDE_D.Ci[k]=PDE_D.Di[k]=0.0;

    //==============================================================================================
    // electron scattering
    //==============================================================================================
    if(DEF.runflags.escattering) add_electron_scattering_old(z, DEF, PDE_D);

    //==============================================================================================
    // matter-photon emission processes [separate info used to compute heating integrals]
    //==============================================================================================
    def_thermalization_matter_emission_old(z, DEF, DEF.Cem, DEF.Dem);

    //----------------------------------------------------------------------------------------------
    // add matter-photon emission processes back
    //----------------------------------------------------------------------------------------------
    for(int k=0; k<DEF.nx; k++){ PDE_D.Ci[k]+=DEF.Cem[k]; PDE_D.Di[k]+=DEF.Dem[k]; }

    //==============================================================================================
    // add external photon injection for decaying particles (depends on lifetime and abundance)
    //==============================================================================================
    if(iV.include_photon_injection_decay) add_photon_injection_decaying_particle(z, DEF, PDE_D.Di);
    
    return;
}

//==================================================================================================
//
// Define PDE with CODE for thermalization problem
//
//==================================================================================================

//==================================================================================================
// normal temperature equation (rho_e)
//==================================================================================================
void def_drho_dz_old(double z,
                     vars_PDE_def &DEF,
                     const vector<double> &yi,
                     const vector<double> &Cem,
                     const vector<double> &Dem,
                     double &drho_dz)
{
    const define_PDE_runflags &runflags=DEF.runflags;
    const initial_def_PDE_vars &iV=DEF.inputs.initial;

    //==============================================================================================
    // heating because of energy injection
    //==============================================================================================
    double drho_dt=compute_heating_term(z, DEF, DEF.alpha_h, DEF.Th_g);

    //==============================================================================================
    // Hubble term
    //==============================================================================================
    if(iV.include_Hubble) drho_dt+=-DEF.Hz*DEF.rho;
    
    //==============================================================================================
    // Compton term
    //==============================================================================================
    double rho_g=compute_rho_g(DEF.Tg);

//    // old treatment with cancelation issues
//    double Drho_eq=0.0
//    if(runflags.include_distortion_Te_cooling)
//    {
//        double Teq;
//        compute_Te_eq_and_Integrals(DEF.x, yi, DEF.Int_wx3, DEF.Fx.xi_x,
//                                    DEF.Tg, DEF.G31, DEF.DG31, DEF.DG21,
//                                    DEF.I4, DEF.DI4, Teq, runflags.buf);
//
//        rho_g=compute_rho_g(DEF.Tg, DEF.G31);
//        Drho_eq=(0.25*DEF.DI4-DEF.DG31)/DEF.G31;
//    }
//
//    drho_dt+= 4.0*rho_g/DEF.alpha_h * DEF.dtau_C_dt * (Drho_eq-DEF.Drho);

//    // to demonstrate cancelation issues
//    double dum=0.0;
//    for(int i=1; i<(int)DEF.x.size(); i++)
//    {
//        //dum+=-DEF.Fx.Y[i]*(DEF.Dnx[i]-DEF.Drho*DEF.Fx.G[i]);
//        //dum+=DEF.Int_wx3[i]*(DEF.Fx.Y[i]*DEF.Dnx[i]-DEF.Drho*(4.0*DEF.Dnx[i]+DEF.Fx.G[i]));
//        dum+=DEF.Int_wx3[i]*(DEF.Fx.Y[i]*DEF.Dnx[i]-4.0*DEF.Drho*(DEF.Dnx[i]+DEF.Fx.n_plx[i]));
//    }
//
//    // cancelation issues visible here...
//    cout << dum << " " << DEF.DI4-4.0*DEF.DG31-4.0*DEF.Drho*DEF.G31
//         << " " << DEF.DI4 << " " << -4.0*DEF.DG31-4.0*DEF.Drho*DEF.G31 << endl;
//    wait_f_r();

    // reproduces new setup and fixes cancelation issues
    if(runflags.include_distortion_Te_cooling)
    {
        double Int=0.0;
        for(int i=runflags.buf; i<(int)DEF.x.size()-runflags.buf; i++)
        {
            //Int+=-DEF.Fx.Y[i]*(DEF.Dnx[i]-DEF.Drho*DEF.Fx.G[i]);
            Int+=DEF.Int_wx3[i]*(DEF.Fx.Y[i]*DEF.Dnx[i]-DEF.Drho*(4.0*DEF.Dnx[i]+DEF.Fx.G[i]));
            //Int+=DEF.Int_wx3[i]*(DEF.Fx.Y[i]*DEF.Dnx[i]-4.0*DEF.Drho*(DEF.Dnx[i]+DEF.Fx.n_plx[i]));
        }

        rho_g=compute_rho_g(DEF.Tg, Int);
    }

    drho_dt+= rho_g/DEF.alpha_h * DEF.dtau_C_dt;

    //==============================================================================================
    // return result after converting to redshift
    //==============================================================================================
    drho_dz= drho_dt * DEF.dt_dz;
    
    //==============================================================================================
    // photon emission cooling / heating
    //==============================================================================================
    if(runflags.include_H_DCBR)
    {
        // == int x^3 dn_dz dx
        double dDI_dz=compute_dDI_dz_emission(z, DEF, yi, Cem, Dem);

        //------------------------------------------------------------------------------------------
        // subtract terms from Lyc that are lost for ionization
        //------------------------------------------------------------------------------------------
        if(iV.include_Lyc_absorption && runflags.Lyc_cooling)
            dDI_dz+=compute_dI_dz_Lyc(DEF);
        
        //------------------------------------------------------------------------------------------
        // convert int x^3 dn_dt dx to drho/dz
        //------------------------------------------------------------------------------------------
        drho_dz+=DEF.convert_drhog_dz * dDI_dz;
    }

    //==============================================================================================
    // add reionization heating terms [no terms added if Recfast++ solution was not including them]
    //==============================================================================================
    double f_Te; //JDMOD: Added Te
    evaluate_reionization_Te_terms(z, DEF.Hz, DEF.Xe, DEF.XHI, DEF.XHeI, DEF.XHeII, DEF.Te, f_Te);
    drho_dz+=f_Te/DEF.Tg;

    return;
}

//==================================================================================================
// derivative of the temperature equation with respect to rho_e
//==================================================================================================
void def_d2rho_dzdrho_old(double z,
                          vars_PDE_def &DEF,
                          const vector<double> &yi,
                          const vector<double> &dCem_drho,
                          const vector<double> &dDem_drho,
                          double &d2rho_dzdrho)
{
    const define_PDE_runflags &runflags=DEF.runflags;
    const initial_def_PDE_vars &iV=DEF.inputs.initial;

    //==============================================================================================
    // Compton term
    //==============================================================================================
    double rho_g=compute_rho_g(DEF.Tg);
    
//    // old treatment with cancelation issues
//    if(runflags.include_distortion_Te_cooling)
//    {
//        double Teq;
//        compute_Te_eq_and_Integrals(DEF.x, yi, DEF.Int_wx3, DEF.Fx.xi_x,
//                                    DEF.Tg, DEF.G31, DEF.DG31, DEF.DG21,
//                                    DEF.I4, DEF.DI4, Teq, runflags.buf);
//
//        rho_g=compute_rho_g(DEF.Tg, DEF.G31);
//    }
//
//    double d2rho_dtdrho=-4.0*rho_g/DEF.alpha_h * DEF.dtau_C_dt;

    // reproduces new setup and fixes cancelation issues
    if(runflags.include_distortion_Te_cooling)
    {
        double Int=0.0;
        for(int i=runflags.buf; i<(int)DEF.x.size()-runflags.buf; i++)
        {
            //Int+=-DEF.Fx.Y[i]*(-DEF.Fx.G[i]);
            Int+=DEF.Int_wx3[i]*(-(4.0*DEF.Dnx[i]+DEF.Fx.G[i]));
            //Int+=DEF.Int_wx3[i]*(-4.0*(DEF.Dnx[i]+DEF.Fx.n_plx[i]));
        }

        rho_g=compute_rho_g(DEF.Tg, Int);
    }

    double d2rho_dtdrho= rho_g/DEF.alpha_h * DEF.dtau_C_dt;

    //==============================================================================================
    // Hubble term
    //==============================================================================================
    if(iV.include_Hubble) d2rho_dtdrho+=-DEF.Hz;
    
    //==============================================================================================
    // return result after converting to redshift
    //==============================================================================================
    d2rho_dzdrho= d2rho_dtdrho * DEF.dt_dz;

    //==============================================================================================
    // photon emission cooling / heating
    //==============================================================================================
    if(runflags.include_H_DCBR)
    {
        // == int x^3 dn_dzdrho dx
        double d2DI_dzdrho=compute_dDI_dz_emission(z, DEF, yi, dCem_drho, dDem_drho);
        
        //------------------------------------------------------------------------------------------
        // subtract terms from Lyc that are lost for ionization
        //------------------------------------------------------------------------------------------
        if(iV.include_Lyc_absorption && runflags.Lyc_cooling)
            d2DI_dzdrho+=compute_dI_dz_Lyc_Drho(DEF);
        
        //------------------------------------------------------------------------------------------
        // convert int x^3 dn_dt dx to d2rho/dzdrho
        //------------------------------------------------------------------------------------------
        d2rho_dzdrho+=DEF.convert_drhog_dz * d2DI_dzdrho;
    }

    return;
}

//==================================================================================================
void PDE_CODE_def_old(int neq, double z, vars_PDE_def &DEF, double *f, int col)
{
    const define_PDE_runflags &runflags=DEF.runflags;
    const initial_def_PDE_vars &iV=DEF.inputs.initial;
    PDE_Stepper_Data &PDE_D=DEF.PDE_D;

    int nx=DEF.nx;
    int ind_Te=nx, ind_Xi=nx+1;

    double Drho=DEF.Drho;
    double XHI=DEF.XHI, XHeI=DEF.XHeI, XHeII=DEF.XHeII;

    //==============================================================================================
    // update time-dependent variables
    //==============================================================================================
    if(DEF.rho_pre!=Drho || DEF.z_pre!=z ||
       DEF.XHI_pre!=XHI || DEF.XHeI_pre!=XHeI || DEF.XHeII_pre!=XHeII)
    {
        DEF.rho_pre=Drho;
        DEF.z_pre=z;
        DEF.XHI_pre=XHI;
        DEF.XHeI_pre=XHeI;
        DEF.XHeII_pre=XHeII;
        
        DEF.update_densities(z);
        DEF.update_temperatures(z);
        DEF.update_Gaunt_factors();
        
        def_thermalization_old(z, DEF);
    }
    
    //==============================================================================================
    // reset everything all the time just to be safe
    //==============================================================================================
    for(int i=0; i<neq; i++) f[i]=0.0;
    
    //==============================================================================================
    //
    // choose which type of boundary condition
    //
    //==============================================================================================
    int l_bound_D=0;    // 0: n=ne; 1: Flux condition, 2: derivative-extrapolation
    int u_bound_D=1;    // 0: n=ne; 1: Flux condition, 2: derivative-extrapolation
    
    //if(!iV.include_photon_injection_decay)
    u_bound_D=(z<1200.0 && runflags.derivative_extrapolation ? 2 : u_bound_D);
    //u_bound_D=(iV.x_dec/(1.0+z)<DEF.x.back() ? 1 : 3);
    if(iV.include_photon_injection_decay && DEF.x.back()>500.0) u_bound_D=3;
    double y_up=1.0e-300;
    // late time evolution of lower boundary
    if(z<1.0e+3) l_bound_D=2;
    
    //==============================================================================================
    // set boundary condition [they are always required and only affect f[0] and f[nx-1]
    //==============================================================================================
    if(l_bound_D==0) compute_boundary_condition_BB_Te(DEF, DEF.Dnx, 0, f, col);
    else if(l_bound_D==1) compute_boundary_condition_Flux(DEF, DEF.Dnx, 0, f, col);
    else if(l_bound_D==2) compute_boundary_condition_derivative_extrapol_low(DEF, DEF.Dnx, f, col);
    else if(l_bound_D==3) compute_boundary_condition_inner_y1(DEF, DEF.Dnx, f, col);
    else throw_error("PDE_CODE_def", "lower boundary condition invalid", -1);
    
    if(u_bound_D==0) compute_boundary_condition_BB_Te(DEF, DEF.Dnx, nx-1, f, col);
    else if(u_bound_D==1) compute_boundary_condition_Flux(DEF, DEF.Dnx, nx-1, f, col);
    else if(u_bound_D==2) compute_boundary_condition_derivative_extrapol_up(DEF, DEF.Dnx, f, col);
    else if(u_bound_D==3) compute_boundary_condition_value(DEF, DEF.Dnx, y_up, f, col);
    else throw_error("PDE_CODE_def", "upper boundary condition invalid", -1);
    
    //==============================================================================================
    //
    // f evaluation mode
    //
    //==============================================================================================
    if(col==-1)
    {
        //==========================================================================================
        // PDE
        //==========================================================================================
        compute_derivatives(DEF.Dnx, PDE_D, PDE_D.dyi, PDE_D.ddyi);
        
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
        for(int i=1; i<nx-1; i++)
        {
            f[i] =PDE_D.Ai[i]*PDE_D.ddyi[i];
            f[i]+=PDE_D.Bi[i]*PDE_D.dyi [i];
            f[i]+=PDE_D.Ci[i]*DEF.Dnx[i];
            f[i]+=PDE_D.Di[i];
        }
        
        //------------------------------------------------------------------------------------------
        // update Ly-c terms [needed heating and Xe evolution]
        //------------------------------------------------------------------------------------------
        if(iV.include_Lyc_absorption) update_all_Lyc_net_rates(DEF, DEF.Dnx);

        //==========================================================================================
        // ODE for Drho
        //==========================================================================================
        def_drho_dz_old(z, DEF, DEF.Dnx, DEF.Cem, DEF.Dem, f[ind_Te]);

        //==========================================================================================
        // follow ground-state populations
        //==========================================================================================
        if(iV.evolve_Xe) evaluate_all_Xi_parts(z, XHI, XHeI, XHeII, DEF, &f[ind_Te]);
    }
    //==============================================================================================
    //
    // jacobian evaluation mode
    //
    //==============================================================================================
    else if(col==0)
    {
        f[1]=PDE_D.Ai[1]*PDE_D.LG.d2li_d2x[1][0]
            +PDE_D.Bi[1]*PDE_D.LG.dli_dx  [1][0];
        
        f[2]=PDE_D.Ai[2]*PDE_D.LG.d2li_d2x[2][0]
            +PDE_D.Bi[2]*PDE_D.LG.dli_dx  [2][0];
    }
    //==============================================================================================
    else if(1<=col && col<=4)
    {
        f[1]=PDE_D.Ai[1]*PDE_D.LG.d2li_d2x[1][col]
            +PDE_D.Bi[1]*PDE_D.LG.dli_dx  [1][col];

        for(int k=2; k<=col+2; k++)
            f[k]=PDE_D.Ai[k]*PDE_D.LG.d2li_d2x[k][2-(k-col)]
                +PDE_D.Bi[k]*PDE_D.LG.dli_dx  [k][2-(k-col)];
        
        f[col]+=PDE_D.Ci[col];
    }
    //==============================================================================================
    else if(4<col && col<nx-5)
    {
        for(int k=col-2; k<=col+2; k++)
            f[k]=PDE_D.Ai[k]*PDE_D.LG.d2li_d2x[k][2-(k-col)]
                +PDE_D.Bi[k]*PDE_D.LG.dli_dx  [k][2-(k-col)];

        f[col]+=PDE_D.Ci[col];
    }
    //==============================================================================================
    else if(nx-5<=col && col<=nx-2)
    {
        f[nx-2]=PDE_D.Ai[nx-2]*PDE_D.LG.d2li_d2x[nx-2][3-((nx-2)-col)]
               +PDE_D.Bi[nx-2]*PDE_D.LG.dli_dx  [nx-2][3-((nx-2)-col)];
        
        for(int k=col-2; k<=nx-3; k++)
        {
            f[k]=PDE_D.Ai[k]*PDE_D.LG.d2li_d2x[k][2-(k-col)]
                +PDE_D.Bi[k]*PDE_D.LG.dli_dx  [k][2-(k-col)];
        }

        f[col]+=PDE_D.Ci[col];
    }
    //==============================================================================================
    else if(col==nx-1)
    {
        f[col-1]=PDE_D.Ai[col-1]*PDE_D.LG.d2li_d2x[col-1][4]
                +PDE_D.Bi[col-1]*PDE_D.LG.dli_dx  [col-1][4];
        f[col-2]=PDE_D.Ai[col-2]*PDE_D.LG.d2li_d2x[col-2][4]
                +PDE_D.Bi[col-2]*PDE_D.LG.dli_dx  [col-2][4];
    }
    //==============================================================================================
    // derivatives with respect to Drho
    //==============================================================================================
    else if(col==ind_Te)
    {
        // prepares terms for drho/dz/dDrho too but not evaluated here
        if(runflags.emission) compute_rho_derivative_emission(z, DEF, Drho, DEF.Dnx, &f[ind_Xi]);

#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
        for(int ind=1; ind<nx-1; ind++) // !! do not include boundary terms here !!
        {
            if(runflags.escattering)    // bug fixed, Feb 7th 2019, JC
            {
                double D_xg=DEF.Th_g*DEF.dtau_C_dz*pow(DEF.x[ind], 2);
                f[ind]+=D_xg               *PDE_D.ddyi[ind];
                f[ind]+=D_xg*4.0/DEF.x[ind]*PDE_D.dyi [ind];
                f[ind]+=D_xg*DEF.Fx.chi_x[ind]*(4.0/DEF.x[ind]-DEF.Fx.xi_x[ind]);
            }
            
            if(runflags.emission) f[ind]+=DEF.dCem_drho[ind]*DEF.Dnx[ind] + DEF.dDem_drho[ind];
        }

        //==========================================================================================
        // rhoe derivative itself
        //==========================================================================================
        def_d2rho_dzdrho_old(z, DEF, DEF.Dnx, DEF.dCem_drho, DEF.dDem_drho, f[ind_Te]);
        
        //==========================================================================================
        // do numerical derivative of Xi terms with respect to Drho
        //==========================================================================================
        if(iV.evolve_Xe)
            do_derivative_Recfast_part(z, DEF, 3, XHI, XHeI, XHeII, Drho, &f[ind_Te]);
    }
    //==============================================================================================
    // derivatives with respect to XHI, XHeI and XHeII
    //==============================================================================================
    else if(col==ind_Xi+0 || col==ind_Xi+1 || col==ind_Xi+2)
    {
        if(!iV.evolve_Xe) throw_error("PDE_CODE_def", "something is wrong", 1);

        int iX=col-ind_Xi;
        // Xe = 1-XHI + XHeII + 2*(fHe-XHeI-XHeII)
        double dXe_dXi=(iX==1 ? -2.0 : -1.0)/DEF.Xe;

        //==========================================================================================
        // coupling terms Dn & Te <--> Xi
        //==========================================================================================
        // TODO: needs to be checked again!
        compute_Xi_derivative_Dn_Te(z, DEF, iX, Drho, XHI, XHeI, XHeII, DEF.Dnx, &f[ind_Te]);

#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
        for(int ind=1; ind<nx-1; ind++) // !! do not include boundary terms here !!
        {
            if(runflags.escattering)
            {
                double x=DEF.x[ind], xi_T=DEF.phi*DEF.Fx.xi_x[ind];
                double D_x=dXe_dXi*DEF.dtau_C_dz*DEF.Th_e*x*x;

                f[ind]+= D_x                *PDE_D.ddyi[ind];
                f[ind]+= D_x * (4.0/x+xi_T) *PDE_D.dyi [ind];
                f[ind]+= D_x * xi_T * (4.0/x+DEF.Fx.dlnxi_dx[ind]) * DEF.Dnx[ind];
                f[ind]+=-D_x * DEF.Dphi * DEF.Fx.chi_x[ind] * (4.0/x-DEF.Fx.xi_x[ind]);
            }

            if(runflags.emission) f[ind]+=DEF.dCem_dXi[ind]*DEF.Dnx[ind]+DEF.dDem_dXi[ind];
        }

        //==========================================================================================
        // do numerical derivative of Xi terms with respect to Xj
        //==========================================================================================
        do_derivative_Recfast_part(z, DEF, iX, XHI, XHeI, XHeII, Drho, &f[ind_Te]);
    }

    //==============================================================================================
    // include effect of distortions into temperature equation
    //==============================================================================================
    if(1<=col && col<nx-1) // modified Dec 3rd, 2013
    {
        // did partial integration by hand assuming Dn/npl << 1
        if(runflags.include_distortion_Te_cooling)
            f[ind_Te]+= 4.0*DEF.rho-DEF.x[col]*DEF.Fx.xi_x[col];
        f[ind_Te]*=DEF.Th_g * DEF.dtau_C_dz;

        double Cemtot=0.0;
        
        if(runflags.include_H_DCBR)
        {
            Cemtot+=DEF.Cem[col];

            // virtual emission of Ly-c photons
            if(iV.include_Lyc_absorption && runflags.Lyc_cooling)
                Cemtot+=compute_dI_dzdyi_Lyc(DEF, col)/DEF.x[col];  // 1/x to allow w x3 to be used
        }

        f[ind_Te]+=Cemtot;
        f[ind_Te]*=DEF.convert_drhog_dz * DEF.Int_wx3[col];

        // coupling of populations to distortions part
        if(iV.evolve_Xe && runflags.include_Xi_Dn_coupling)
        {
            double fac=compute_N_g(DEF.Tg, 1.0)/DEF.NH * DEF.Int_wx2[col];
            f[ind_Te+1]+= DEF.Cx_HI1s  [col] * fac;
            f[ind_Te+2]+= DEF.Cx_HeI1s [col] * fac;
            f[ind_Te+3]+=(DEF.Cx_HeII1s[col]-DEF.Cx_HeI1s[col]) * fac;
        }
    }

    return;
}

//==================================================================================================
//==================================================================================================

//==================================================================================================
//
// source functions of distortions
//
//==================================================================================================
vector<int> def_spline_mem_indices;
bool source_functions_are_loaded=0;
double source_function_scaling;

//==============================================================================================
// load source terms according to CKS2012
//==============================================================================================
void load_source_functions(double Axi, vector<string> &sources)
{
    vector<int> idum;

    for(int k=0; k<(int)sources.size(); k++)
    {
        load_data_from_file_loglin(sources[k], 2, idum);
        def_spline_mem_indices.push_back(idum[0]);
    }    

    source_function_scaling=Axi;
    source_functions_are_loaded=1;
    
    cout << endl;
    
    return;
}

//==============================================================================================
void load_source_functions_all(double Axi, string sources)
{
    load_data_from_file_loglin(sources, 7, def_spline_mem_indices);
    
    source_function_scaling=Axi;
    source_functions_are_loaded=1;
    
    cout << endl;
    
    return;
}

double source_Sac(double z)
{ return calc_spline_JC(log(1.0/(1.0+z)), def_spline_mem_indices[0])/(1.0+z); }

double source_SH(double z)
{ return calc_spline_JC(log(1.0/(1.0+z)), def_spline_mem_indices[1])/(1.0+z); }

double source_SE(double z)
{ return calc_spline_JC(log(1.0/(1.0+z)), def_spline_mem_indices[2])/(1.0+z); }

double source_SYSZ(double z)
{ return calc_spline_JC(log(1.0/(1.0+z)), def_spline_mem_indices[3])/(1.0+z); }

double source_Sea(double z)
{ return calc_spline_JC(log(1.0/(1.0+z)), def_spline_mem_indices[4])/(1.0+z); }

double source_yg1(double z)
{ return calc_spline_JC(log(1.0/(1.0+z)), def_spline_mem_indices[5])/(1.0+z); }

//==================================================================================================
double source_Sac_heat(double z)
{
    double alpha_nu=source_function_scaling;
    return alpha_nu*source_Sac(z);
}

//==================================================================================================
//
// update all redshift dependent variables
//
//==================================================================================================
void update_sources(double z, vars_PDE_def &DEF)
{
    double alpha_nu=source_function_scaling;
    
    DEF.Sac=alpha_nu*source_Sac(z);
    DEF.SH=alpha_nu*source_SH(z);
    DEF.SE=alpha_nu*source_SE(z);
    DEF.SYSZ=alpha_nu*source_SYSZ(z);
    DEF.Sea=alpha_nu*source_Sea(z);
    DEF.yg1=alpha_nu*source_yg1(z);

    return;
}

double Hx_function(double x, double one_m_exp_mx)
{
    double z=x/one_m_exp_mx;
    double G=z*exp(-x)/one_m_exp_mx;

    return ( 8.0+x*(7.0+x) - 2.0*(7.0+x*(6.0+x))*z + 6.0*(2.0+x)*z*z - 4.0*z*z*z )*G;
}

//==================================================================================================
//
// set initial data and functions
//
//==================================================================================================
void initialze_PDE_def_vars_CKS(int mode, const vector<double> &xa, Cosmos &cosm, 
                                vars_PDE_def &DEF, bool show_mess)
{
     if(show_mess) cout << " initialze_PDE_def_vars_CKS:: entering setup." << endl; 

    int np=xa.size();
    
    //==============================================================================================
    // set pointer to Cosmos object
    //==============================================================================================
    DEF.cosm=&cosm;
    
    //==============================================================================================
    // set exp(-x) and n_lp(x) etc
    //==============================================================================================
    Frequency_functions_on_grid F(xa);
    DEF.Fx=F;
    
    DEF.Gx.resize(np);
    DEF.YSZx.resize(np);
    DEF.Hx.resize(np);
    DEF.Ex.resize(np); 

    //==============================================================================================
    // these are x-dependent functions that will remain the same for the whole computation
    //==============================================================================================
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)	
#endif	
    for(int i=0; i<np; i++)
    {
        DEF.Gx[i]=xa[i]*DEF.Fx.exp_mx[i]/DEF.Fx.one_m_exp_mx[i]/DEF.Fx.one_m_exp_mx[i];
        DEF.YSZx[i]=( xa[i]*(1.0+DEF.Fx.exp_mx[i])/DEF.Fx.one_m_exp_mx[i]-4.0 )*DEF.Gx[i];
        DEF.Hx[i]=Hx_function(xa[i], DEF.Fx.one_m_exp_mx[i]);
        DEF.Ex[i]=2.0*xa[i]*DEF.Gx[i]*(DEF.Gx[i]+DEF.YSZx[i]);
    }
    //==============================================================================================

    if(mode<0){ DEF.runflags.emission=0; }
    else if(mode>4)
    { 
        cerr << " initialze_PDE_def_vars_CKS::Sorry this emission mode does not exist." << endl; 
        exit(0);
    }
    
    return;
}

//==================================================================================================
void initialze_PDE_def_vars_CKS(vars_PDE_def &DEF,
                                int mode,
                                const vector<double> &xa, 
                                vector<double> &ya, 
                                Cosmos &cosm, double zs, double ze, 
                                double nS, double n_run, 
                                double Drho_rho, bool show_mess)
{
    initialze_PDE_def_vars_CKS(mode, xa, cosm, DEF, show_mess);
    
    //==============================================================================================
    // parameters for energy injection
    //==============================================================================================
    DEF.inputs.initial.nS=nS;
    DEF.inputs.initial.nrun=n_run;
    DEF.inputs_set=1;
    
    //==============================================================================================
    // compute the initial spectrum and temperature
    //==============================================================================================
    double Drho_rho_est=compute_Drho_rho(DEF, ze, zs);
    if(Drho_rho==0.0) Drho_rho=Drho_rho_est;
    double Tz=DEF.cosm->TCMB(zs), Teff=Tz*pow(1.0-Drho_rho, 0.25), Te;
    
    if(DEF.runflags.rescale_Tg) {
        DEF.Tg_Tz=Teff/Tz;
        Te=Teff;
    }
    else {
        DEF.Tg_Tz=1.0;
        Te=Tz;
    }
    
    for(int i=0; i<(int)xa.size(); i++) ya[i]=0.0;
    
    //==============================================================================================
    // update simple functions
    //==============================================================================================
    DEF.update_densities_cosm(zs);
    DEF.update_temperatures(zs, Te/Tz/DEF.Tg_Tz-1.0);
    //
    DEF.ye=DEF.Dye=DEF.yg=0.0;
    DEF.yg_temp = DEF.Th_g*DEF.dtau_C_dt/(1.0+zs)/DEF.Hz;
    DEF.ye_temp = DEF.rho*DEF.yg_temp;
    DEF.Dye_temp= DEF.Drho*DEF.yg_temp;
    
    //==============================================================================================
    if(show_mess)
    {
        
        cout << "\n initial Tg = " << DEF.Tg  << " Te= " << DEF.Te
             << " rho= " << DEF.rho << " Drho= " << DEF.Drho
             << " DT_eff/Tz= " << Teff/Tz-1.0 << endl << endl;
    
        wait_f_r();
    }
    
    return;
}

//==================================================================================================
//
// source terms
//
//==================================================================================================
void add_source_term_Sac(double z, const vars_PDE_def &V, 
                         const vector<double> &xi, vector<double> &Di)
{
    double kappa_scatt=-1.0;
    
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)	
#endif	
    for(int k=0; k<(int)xi.size(); k++) 
    {
        //==========================================================================================
        // scattering terms
        //==========================================================================================
        Di[k]+= kappa_scatt * V.Sac * V.YSZx[k];
    }       
    
    return;
}

//==================================================================================================
/* this function does not seem to make sense...
void add_source_all_terms(double z, const vars_PDE_def &V,
                          const vector<double> &xi, vector<double> &Di)
{
    double kappa_scatt=-1.0;
    double kappa_emission=-1.0;
    
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)	
#endif	
    for(int k=0; k<(int)xi.size(); k++) 
    {
        //==========================================================================================
        // scattering terms
        //==========================================================================================
        Di[k]+= kappa_scatt * ( V.Sac + V.Th_g*V.SYSZ) * V.YSZx[k];
        Di[k]+= kappa_scatt * (-V.Th_g*V.SH) * V.Hx[k];
        Di[k]+= kappa_scatt * (-V.Th_g*V.SE) * V.Ex[k];
        
        //==========================================================================================
        // source term from DC & BR emission (V.K_x[k] already up to date)
        //==========================================================================================
        double D_x=kappa_emission*V.K_x[k]*V.Fx.exp_mx[k]/pow(xi[k], 3);
        
        Di[k]+= D_x * V.Sea     * V.Gx[k]   * one_minus_exp_mx(-xi[k]);        
        Di[k]+= D_x * 0.5*V.yg1 * V.YSZx[k] * one_minus_exp_mx(-xi[k]);        
    }       
    
    cout << " SH= " << V.SH << " SE= " << V.SE 
         << " Sea= " << V.Sea << " 0.5 yg1= " << 0.5*V.yg1 
         << " Drho-term= " << V.dtau_C_dt/V.Hz/(1.0+z)*V.Drho
         << " Sac= " << V.Sac << " DThe-term= " << V.dtau_C_dt/V.Hz/(1.0+z)*V.Drho*V.Th_g << endl;
    
    return;
}
*/
//==================================================================================================
//
// Define PDE for thermalization problem
//
//==================================================================================================
void def_thermalization_CKS(vars_PDE_def &DEF,
                            double z, const vector<double> &xi,
                            vector<double> &Ai, vector<double> &Bi, 
                            vector<double> &Ci, vector<double> &Di)
{
    //==============================================================================================
    // reset everything
    //==============================================================================================
    for(int k=0; k<(int)xi.size(); k++) Ai[k]=Bi[k]=Ci[k]=Di[k]=0.0;

    //==============================================================================================
    // emission and absorption term only
    //==============================================================================================
    if(DEF.runflags.emission) add_photon_emission(z, DEF, Ci, Di);

    //==============================================================================================
    // electron scattering only
    //==============================================================================================
    if(DEF.runflags.escattering) add_electron_scattering_old(z, DEF, DEF.PDE_D);

    //==============================================================================================
    // source terms of distortions
    //==============================================================================================
    add_source_term_Sac(z, DEF, xi, Di);
    //add_source_all_terms(z, DEF, xi, Di);
    
    return;
}

//==================================================================================================
//
// Define PDE with CODE for thermalization problem of acoustic modes in the early Universe
//
//==================================================================================================
void PDE_CODE_def_CKS(int neq, double z, 
                      const vector<double> &xi, 
                      vector<double> &yi, 
                      double Drho,
                      vars_PDE_def &DEF,
                      double *f, int col)
{
    throw_error("PDE_CODE_def_CKS", "needs fixing...", 1);
    
    const define_PDE_runflags &runflags=DEF.runflags;
    PDE_Stepper_Data &PDE_D=DEF.PDE_D;

    //==============================================================================================
    // update time-dependent variables 
    //==============================================================================================
    if(DEF.rho_pre!=1.0+Drho || DEF.z_pre!=z)
    {
        DEF.rho_pre=1.0+Drho;
        DEF.z_pre=z;
        DEF.update_densities_cosm(z);
        DEF.update_temperatures(z, Drho);
        DEF.update_Gaunt_factors();
        update_sources(z, DEF);
        
        //==========================================================================================
        // variables needed to set up PDE part 
        //==========================================================================================
        def_thermalization_CKS(DEF, z, xi, PDE_D.Ai, PDE_D.Bi, PDE_D.Ci, PDE_D.Di);
    }
    
    //==============================================================================================
    // reset everything in jacobian mode 
    //==============================================================================================
    if(col!=-1)
    {
        for(int i=0; i<neq; i++) f[i]=0.0;
    }
    
    //==============================================================================================
    // choose with type of boundary condition 
    //==============================================================================================
    bool l_bound_D=0;
    bool u_bound_D=0;
    double fac_dphi_phi=0.0;
    
    //==============================================================================================
    // f evaluation mode
    //==============================================================================================
    if(col==-1)
    {
        //==========================================================================================
        // PDE 
        //==========================================================================================
        compute_derivatives(yi, PDE_D, PDE_D.dyi, PDE_D.ddyi);
        
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)	
#endif	
        for(int i=1; i<(int)xi.size()-1; i++) 
        {
            f[i] =PDE_D.Ai[i]*PDE_D.ddyi[i];
            f[i]+=PDE_D.Bi[i]*PDE_D.dyi [i];
            f[i]+=PDE_D.Ci[i]*yi[i];
            f[i]+=PDE_D.Di[i];
        } 
        
        //==========================================================================================
        // ODE for Drho 
        //==========================================================================================
        def_drho_dz_old(z, DEF, yi, PDE_D.Ci, PDE_D.Di, f[neq-1]);
        
        //==========================================================================================
        // boundary conditions
        //==========================================================================================
        double xlp=xi[0], exp_mx=DEF.Fx.exp_mx[0], exp_mxe=exp(-xlp*DEF.phi);
        double y_lower=exp_mxe*one_minus_exp_mx(-xlp*DEF.Dphi)
        /one_minus_exp_mx(xlp)/one_minus_exp_mx(xlp*DEF.phi);
        //
        xlp=xi[xi.size()-1]; exp_mx=DEF.Fx.exp_mx[xi.size()-1]; exp_mxe=exp(-xlp*DEF.phi);
        double y_upper=( exp_mxe-exp_mx )/(1.0-exp_mx)/(1.0-exp_mxe);
        
        //==========================================================================================
        // lower bound
        //==========================================================================================
        if(l_bound_D) f[0]=y_lower-yi[0];
        else
        {
            f[0]=yi[0]*DEF.phi;
            for(int m=0; m<5; m++) f[0]+=PDE_D.LG.dli_dx[0][m]/DEF.Fx.xi_x[0]*yi[m];
            f[0]+=-DEF.Dphi*DEF.Fx.dlnxi_dx[0]/2.0;
        }

        //==========================================================================================
        // upper bound
        //==========================================================================================
        int ku=xi.size()-1;
        if(u_bound_D) f[ku]=y_upper-yi[ku];
        else
        {
            DEF.drho_dy_u=-fac_dphi_phi*DEF.Hz*(1.0+z)/DEF.Th_e/DEF.dtau_C_dt*f[neq-1];
            
            f[ku]=yi[ku]*DEF.phi;
            for(int m=0; m<5; m++) f[ku]+=PDE_D.LG.dli_dx[ku][m]/DEF.Fx.xi_x[ku]*yi[ku-4+m];
            
            f[ku]+=-DEF.Dphi*DEF.Fx.dlnxi_dx[ku]/2.0;
            // use time-derivative of rho to close boundary condition
            f[ku]+=(DEF.Fx.n_plx[ku]+yi[ku])*DEF.phi*DEF.drho_dy_u/xi[ku]/DEF.Fx.xi_x[ku];
        }
    }
    
    //==============================================================================================
    // jacobian evaluation mode
    //==============================================================================================    
    else if(col==0)
    {
        if(l_bound_D) f[0]=-1.0;
        else f[0]=PDE_D.LG.dli_dx[0][0]/DEF.Fx.xi_x[0]+DEF.phi;
        
        f[1]=PDE_D.Ai[1]*PDE_D.LG.d2li_d2x[1][0]
            +PDE_D.Bi[1]*PDE_D.LG.dli_dx  [1][0];
        
        f[2]=PDE_D.Ai[2]*PDE_D.LG.d2li_d2x[2][0]
            +PDE_D.Bi[2]*PDE_D.LG.dli_dx  [2][0];
    }
    //==============================================================================================
    else if(1<=col && col<=4)
    {
        if(!l_bound_D) f[0]=PDE_D.LG.dli_dx[0][col]/DEF.Fx.xi_x[0];
        
        f[1]=PDE_D.Ai[1]*PDE_D.LG.d2li_d2x[1][col]
            +PDE_D.Bi[1]*PDE_D.LG.dli_dx  [1][col];
        
        for(int k=2; k<=col+2; k++)
            f[k]=PDE_D.Ai[k]*PDE_D.LG.d2li_d2x[k][2-(k-col)]
                +PDE_D.Bi[k]*PDE_D.LG.dli_dx  [k][2-(k-col)];
        
        f[col]+=PDE_D.Ci[col];
    }
    //==============================================================================================
    else if(4<col && col<neq-6)
    {
        for(int k=col-2; k<=col+2; k++)
            f[k]=PDE_D.Ai[k]*PDE_D.LG.d2li_d2x[k][2-(k-col)]
                +PDE_D.Bi[k]*PDE_D.LG.dli_dx  [k][2-(k-col)];
        
        f[col]+=PDE_D.Ci[col];
    }
    //==============================================================================================
    else if(neq-6<=col && col<=neq-3)
    {
        if(!u_bound_D) f[neq-2]=PDE_D.LG.dli_dx[neq-2][col-(neq-6)]/DEF.Fx.xi_x[neq-2];
        
        f[neq-3]=PDE_D.Ai[neq-3]*PDE_D.LG.d2li_d2x[neq-3][3-((neq-3)-col)]
                +PDE_D.Bi[neq-3]*PDE_D.LG.dli_dx  [neq-3][3-((neq-3)-col)];
        
        for(int k=col-2; k<=neq-4; k++)
        {
            f[k]=PDE_D.Ai[k]*PDE_D.LG.d2li_d2x[k][2-(k-col)]
                +PDE_D.Bi[k]*PDE_D.LG.dli_dx  [k][2-(k-col)];
        }
        
        f[col]+=PDE_D.Ci[col];
    }
    //==============================================================================================
    else if(col==neq-2)
    {
        if(u_bound_D) f[col]=-1.0;
        else f[col]=PDE_D.LG.dli_dx[col][4]/DEF.Fx.xi_x[col]
                    +DEF.phi*(1.0+DEF.drho_dy_u/xi[col]/DEF.Fx.xi_x[col]);
        
        f[col-1]=PDE_D.Ai[col-1]*PDE_D.LG.d2li_d2x[col-1][4]
                +PDE_D.Bi[col-1]*PDE_D.LG.dli_dx  [col-1][4];
        f[col-2]=PDE_D.Ai[col-2]*PDE_D.LG.d2li_d2x[col-2][4]
                +PDE_D.Bi[col-2]*PDE_D.LG.dli_dx  [col-2][4];
    }
    //==============================================================================================
    else if(col==neq-1)
    {
        double kap=DEF.dtau_C_dz;
        
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)	
#endif	
        for(int ind=1; ind<neq-2; ind++) // !! do not include boundary terms here !!
        {
            double x2=pow(xi[ind], 2);
            
            if(runflags.escattering)     // bug fixed, Feb 7th 2019, JC
            {
                double D_xg=DEF.Th_g*kap*x2;
                f[ind]+=D_xg            *PDE_D.ddyi[ind];
                f[ind]+=D_xg*4.0/xi[ind]*PDE_D.dyi [ind];
                f[ind]+=D_xg*DEF.Fx.chi_x[ind]*(4.0/xi[ind]-DEF.Fx.xi_x[ind]);
            }
            
            if(runflags.emission)
            {
                //==================================================================================
                // derivative of K_x_p_exp_xe
                //==================================================================================
//                double drho=DEF.rho*1.0e-8;
//                
//                double K_x_p=DEF.Gaunt(xi[ind], DEF.Tg, DEF.Te+drho*DEF.Tg,
//                                       DEF.Np, DEF.NHeII, DEF.NHeIII);
//                
//                double K_x_m=DEF.Gaunt(xi[ind], DEF.Tg, DEF.Te-drho*DEF.Tg,
//                                       DEF.Np, DEF.NHeII, DEF.NHeIII);
//                
//                if(K_x_p==0.0 || K_x_m==0.0) continue;
//                
//                //==================================================================================
//                // Source term
//                //==================================================================================
//                double nx=DEF.Fx.n_plx[ind]+yi[ind];
//                double dF=-one_minus_exp_mx(DEF.Dphi*xi[ind])*DEF.Fx.exp_mx[ind]/DEF.Fx.one_m_exp_mx[ind];
//                dF+=-yi[ind]*one_minus_exp_mx(DEF.phi*xi[ind]);
//                
//                //==================================================================================
//                // derivatives with respect to rho
//                //==================================================================================
//                double dK_x_drho=(K_x_p-K_x_m)/(2.0*drho);
//                double exp_mxe=pow(DEF.Fx.exp_mx[ind], DEF.phi);
//                //##################################################################################
//                //double dF_drho=dF*dK_x_drho+DEF.K_x[ind]*exp_mxe*DEF.phi*DEF.phi*xi[ind]*(1.0+nx);
//                //##################################################################################
//                double dF_drho=dF*dK_x_drho+exp_mxe*DEF.phi*DEF.phi*xi[ind]*(1.0+nx);;
//                dF_drho*=kap/(x2*xi[ind]);
//
//                f[ind]+=dF_drho;
            }
        }        
        
        //==========================================================================================
        // rhoe derivative itself
        //==========================================================================================
        throw_error("PDE_CODE_def_CKS", "unlikely to work", 2);
        def_d2rho_dzdrho_old(z, DEF, DEF.Dnx, DEF.dCem_drho, DEF.dDem_drho, f[neq-1]);
        
        //==========================================================================================
        // boundary terms
        //==========================================================================================
        double exp_mxe=pow(DEF.Fx.exp_mx[0], DEF.phi);
        
        if(l_bound_D) f[0]=xi[0]*exp_mxe*pow(DEF.phi/one_minus_exp_mx(xi[0]*DEF.phi), 2);
        else f[0]=DEF.phi*DEF.phi*(DEF.Fx.dlnxi_dx[0]/2.0-yi[0]);
        
        int ku=neq-2;
        exp_mxe=pow(DEF.Fx.exp_mx[ku], DEF.phi);
        if(u_bound_D) f[ku]=DEF.phi*DEF.phi*xi[ku]*exp_mxe/(1.0-exp_mxe)/(1.0-exp_mxe);
        else
        {
            double d2rho_dz_drho=f[neq-1]/DEF.Th_e/DEF.dtau_C_dz;
            double ff=(d2rho_dz_drho-DEF.phi*DEF.drho_dy_u)*DEF.phi;
            
            f[ku]=DEF.phi*DEF.phi*(DEF.Fx.dlnxi_dx[ku]/2.0-yi[ku]);
            // use time-derivative of rho to close boundary condition
            f[ku]+=fac_dphi_phi*(DEF.Fx.n_plx[ku]+yi[ku])*ff/xi[ku]/DEF.Fx.xi_x[ku];
        }
    }
    
    //==============================================================================================
    // include distortions into temperature equation
    //==============================================================================================    
    if(col>=1 && col<neq-1-1)
    {
        if(runflags.include_distortion_Te_cooling)
            f[neq-1]=4.0*DEF.rho-xi[col]*DEF.Fx.xi_x[col];
        f[neq-1]*=DEF.Th_g * DEF.dtau_C_dz;

        if(runflags.include_H_DCBR)
            //##################################################################################
            // JC: for sure no longer correct --> check
            //##################################################################################
            //f[neq-1]+=-DEF.K_x[col]*DEF.Fx.exp_mx[col]*one_minus_exp_mx(-DEF.phi*xi[col])/DEF.Th_g;
        
        f[neq-1]*=DEF.convert_drhog_dz * DEF.Int_wx3[col];
    }
    
    return;
}

//==================================================================================================
//==================================================================================================



