//==================================================================================================
void update_sigma_tot_etc_ODE(const vars_PDE_def &DEF,
                              const vector<vector<double> > &Msc,
                              Solver_data_setup &SD)
{
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(shared) schedule(dynamic)
#endif
    for(int i=0; i<SD.npx; i++)
    {
        SD.sigarr[i]=0.0;
        SD.Bv[i]=0.0;

        for(int j=0; j<SD.npx; j++)
        {
            if(Msc[i][j]!=0.0)
            {
                SD.sigarr[i]+= SD.Msc[i][j] * SD.fstim[i][j];
                SD.Bv[i]    += SD.Msc[i][j] * SD.B    [i][j];
            }
        }
    }
#ifdef OPENMP_ACTIVATED
#pragma omp barrier
#endif

    SD.wx3B=SD.wx3YG=0.0;
    for(int i=0; i<SD.npx; i++)
    {
        SD.wx3B +=DEF.Int_wx3[i]*SD.Bv[i];
        SD.wx3YG+=DEF.Int_wx3[i]*SD.Y[i]*SD.G[i];
    }

    return;
}

//==================================================================================================
void fcn_jac_electron_scattering_CSpack(double z,
                                        const vars_PDE_def &DEF,
                                        Solver_data_setup &SD,
                                        double *f, int col)
{
    int npx=SD.npx, ind_Te=npx, ind_Xi=npx+1;
    double The=DEF.Th_e, Thg=DEF.Th_g, dtau_dz=DEF.dtau_C_dz, dy_dz=Thg*dtau_dz;

    //===================================================================================
    // check if the scattering matrix needs updating
    //===================================================================================
    if(SD.kernel=="exact-Msc")
    {
        if(SD.Thg_old!=Thg)
        {
            SD.Thg_old=Thg;
            SD.Msc_The.Get_Msc(Thg, SD.Msc);
            update_sigma_tot_etc_ODE(DEF, SD.Msc, SD);
        }
    }
    else if(fabs(SD.Thg_old/Thg-1.0)>5.0e-4)
    {
        SD.Thg_old=Thg;
        //compute_scattering_matrix(SD.x, Thg, DEF.Int_w, SD.Msc, SD.kernel, SD.kernel_eps);
        //compute_scattering_matrix(SD.x, Thg, DEF.Int_w, 20, SD.Msc, SD.KR, SD.kernel_eps, 0);
        //compute_scattering_matrix_bin_averaged(SD.x, Thg, SD.Msc, SD.kernel, SD.kernel_eps, 0);
        compute_scattering_matrix_bin_averaged_II(SD.x, The, Thg, SD.Msc, SD.kernel, SD.kernel_eps, 0);

        update_sigma_tot_etc_ODE(DEF, SD.Msc, SD);
    }

    //===================================================================================
    // evaluate right hand side of ODE + OAE system
    //===================================================================================
    if(col<0) // return f(z, y)
    {
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(shared) schedule(dynamic)
#endif
        for(int i=0; i<npx; i++)
        {
            for(int j=0; j<npx; j++)
            {
                if(SD.Msc[i][j]!=0.0)
                {
                    double Delta=SD.expf[j][i]*SD.fstim[j][i]*DEF.Dnx[j]
                                              -SD.fstim[i][j]*DEF.Dnx[i]
                                              -SD.B    [i][j]*DEF.Drho;

                    f[i]+=SD.Msc[i][j]*Delta;
                }
            }

            // transform to computational variable
            f[i]*=dtau_dz;
            SD.fsc[i]=f[i]; // save Compton terms to evaluate dfe/dXi below
        }
#ifdef OPENMP_ACTIVATED
#pragma omp barrier
#endif

        // temperature equation [do in serial!]
        for(int i=0; i<npx; i++)
        {
            if(z>=SD.znonrel) f[ind_Te]+=DEF.Int_wx3[i]*f[i];
            // non-relativistic limit of temperature equation
            //else f[ind_Te]+=-dy_dz*DEF.Int_wx3[i]*SD.Y[i]*(DEF.Dnx[i]-DEF.Drho*SD.G[i]);
            else f[ind_Te]+=dy_dz*DEF.Int_wx3[i]*(DEF.Drho*(4.0*DEF.Dnx[i]+SD.G[i])-SD.Y[i]*DEF.Dnx[i]);
        }

        SD.fe=f[ind_Te]; // save Compton term to evaluate dfe/dXi below
    }
    //===================================================================================
    // evaluate derivatives with respect to y_col
    // i==row and j==col
    //===================================================================================
    else if(0<=col && col<npx)
    {
        for(int row=0; row<npx; row++)
        {
            // P(nu' --> nu) is used here so switch cols and rows
            if(SD.Msc[row][col]!=0.0) // this avoids nans
                f[row]=SD.Msc[row][col] * SD.expf[col][row] * SD.fstim[col][row];

            else f[row]=0.0;

            // add elements to diagonal
            if(row==col) f[col]+=-SD.sigarr[col];

            // transform to computational variable
            f[row]*=dtau_dz;

            // temperature equation part
            if(z>=SD.znonrel) f[ind_Te]+=DEF.Int_wx3[row]*f[row];
        }

        // non-relativistic limit of temperature equation
        //if(z<SD.znonrel) f[ind_Te]=-dy_dz*DEF.Int_wx3[col]*SD.Y[col];
        if(z<SD.znonrel) f[ind_Te]=dy_dz*DEF.Int_wx3[col]*(4.0*DEF.rho-DEF.x[col]*DEF.Fx.xi_x[col]);
    }
    else if(col==ind_Te) // index of DTe/Tz equation
    {
        double Int=0.0;
        for(int row=0; row<npx; row++)
        {
            f[row]=-dtau_dz*SD.Bv[row];
            if(z<SD.znonrel) Int+=DEF.Int_wx3[row]*(4.0*DEF.Dnx[row]+SD.G[row]);
        }

        // temperature equation part
        if(z>=SD.znonrel) f[ind_Te]=-dtau_dz*SD.wx3B;
        // non-relativistic limit of temperature equation
        //else f[ind_Te]=dy_dz*SD.wx3YG;
        else f[ind_Te]=dy_dz*Int;
    }
    else if(col==ind_Xi+0 || col==ind_Xi+1 || col==ind_Xi+2)
    {
        if(!DEF.inputs.initial.evolve_Xe)
            throw_error("fcn_jac_electron_scattering_CSpack", "something is wrong", 1);

        int iX=col-ind_Xi;
        // Xe = 1-XHI + XHeII + 2*(fHe-XHeI-XHeII)
        double dXe_dXi=(iX==1 ? -2.0 : -1.0)/DEF.Xe;

        for(int row=0; row<npx; row++) f[row]+= SD.fsc[row]*dXe_dXi;
        f[ind_Te]+=SD.fe*dXe_dXi;
    }

    f[ind_Te]*=DEF.convert_drhog_dz;

    return;
}

//==================================================================================================
void def_thermalization_CSpack(double z, vars_PDE_def &DEF)
{
    const initial_def_PDE_vars &iV=DEF.inputs.initial;

    //==============================================================================================
    // matter-photon emission processes [separate info used to compute heating integrals]
    //==============================================================================================
    def_thermalization_matter_emission(z, DEF, DEF.Cem, DEF.Dem);

    //==============================================================================================
    // add external photon injection for decaying particles (depends on lifetime and abundance)
    //==============================================================================================
    if(iV.include_photon_injection_decay) add_photon_injection_decaying_particle(z, DEF, DEF.Dem);
}

//==================================================================================================
void PDE_CSpack_def(int neq, double z,
                    vars_PDE_def &DEF,
                    Solver_data_setup &SD,
                    double *f, int col)
{
    const define_PDE_runflags &runflags=DEF.runflags;
    const initial_def_PDE_vars &iV=DEF.inputs.initial;

    int nx=DEF.nx;
    int ind_Te=nx, ind_Xi=nx+1;

    double Drho=DEF.Drho;
    double XHI=DEF.XHI, XHeI=DEF.XHeI, XHeII=DEF.XHeII;

    //==============================================================================================
    // switch off DC emission at very late times
    //==============================================================================================
    if(z<2.0e+3 && (iV.emission_mode==0 || iV.emission_mode==2)) DEF.Gaunt=Gaunt_fac_BR;
    if(z<2.0e+3 &&  iV.emission_mode==4) DEF.Gaunt=Gaunt_fac_BR_brpack;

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

        def_thermalization_CSpack(z, DEF);
        //def_thermalization(z, DEF);
    }

    //==============================================================================================
    // reset everything all the time just to be safe
    //==============================================================================================
    for(int i=0; i<neq; i++) f[i]=0.0;

    //==============================================================================================
    // add all electron scattering terms first
    //==============================================================================================
    fcn_jac_electron_scattering_CSpack(z, DEF, SD, f, col);
    //fcn_jac_electron_scattering_PDE(z, DEF, SD, f, col);

    //==============================================================================================
    //
    // f evaluation mode
    //
    //==============================================================================================
    if(col==-1)
    {
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
        for(int i=1; i<nx-1; i++)
        {
            f[i]+=DEF.Cem[i]*DEF.Dnx[i];
            f[i]+=DEF.Dem[i];
        }

        //------------------------------------------------------------------------------------------
        // update Ly-c terms [needed heating and Xe evolution]
        //------------------------------------------------------------------------------------------
        if(iV.include_Lyc_absorption) update_all_Lyc_net_rates(DEF, DEF.Dnx);

        //==========================================================================================
        // ODE for Drho
        //==========================================================================================
        def_drho_dz(z, DEF, DEF.Dnx, DEF.Cem, DEF.Dem, f[ind_Te]);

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
    else if(1<=col && col<nx-1)
    {
        // scattering terms are set inside electron scattering setup
        // add emission terms still
        f[col]+=DEF.Cem[col];
    }
    //==============================================================================================
    // derivatives with respect to Drho
    //==============================================================================================
    else if(col==ind_Te)
    {
        if(runflags.emission)
        {
            // prepares terms for drho/dz/dDrho too but not evaluated here
            compute_rho_derivative_emission(z, DEF, Drho, DEF.Dnx, &f[ind_Xi]);

#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
            for(int ind=1; ind<nx-1; ind++) // !! do not include boundary terms here !!
                f[ind]+=DEF.dCem_drho[ind]*DEF.Dnx[ind] + DEF.dDem_drho[ind];
        }

        //==========================================================================================
        // rhoe derivative itself
        //==========================================================================================
        def_d2rho_dzdrho(z, DEF, DEF.Dnx, DEF.dCem_drho, DEF.dDem_drho, f[ind_Te]);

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
        if(!iV.evolve_Xe) throw_error("PDE_CSpack_def", "something is wrong", 1);

        int iX=col-ind_Xi;

        //==========================================================================================
        // coupling terms Dn & Te <--> Xi
        //==========================================================================================
        compute_Xi_derivative_Dn_Te(z, DEF, iX, Drho, XHI, XHeI, XHeII, DEF.Dnx, &f[ind_Te]);

        if(runflags.emission)
        {
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
            for(int ind=1; ind<nx-1; ind++) // !! do not include boundary terms here !!
                f[ind]+=DEF.dCem_dXi[ind]*DEF.Dnx[ind]+DEF.dDem_dXi[ind];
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
        double Cemtot=0.0;
        
        if(runflags.include_H_DCBR)
        {
            Cemtot+=DEF.Cem[col];

            // virtual emission of Ly-c photons
            if(iV.include_Lyc_absorption && runflags.Lyc_cooling)
                Cemtot+=compute_dI_dzdyi_Lyc(DEF, col)/DEF.x[col];  // 1/x to allow w x3 to be used
        }

        // important not to overwrite the temperature equation
        f[ind_Te]+=Cemtot * DEF.Int_wx3[col] * DEF.convert_drhog_dz;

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
