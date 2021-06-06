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
void fcn_jac_electron_scattering_CSpack(double zin,
                                        const vars_PDE_def &DEF,
                                        Solver_data_setup &SD,
                                        double *f, int col)
{
    int npx=SD.npx;
    double Thz=DEF.Th_g, dtau_dz=DEF.dtau_C_dz;

    //===================================================================================
    // check if the scattering matrix needs updating
    //===================================================================================
    if(SD.kernel=="exact-Msc")
    {
        if(SD.Thz_old!=Thz)
        {
            SD.Thz_old=Thz;
            SD.Msc_The.Get_Msc(Thz, SD.Msc);
            update_sigma_tot_etc_ODE(DEF, SD.Msc, SD);
        }
    }
    else if(fabs(SD.Thz_old/Thz-1.0)>5.0e-4)
    {
        SD.Thz_old=Thz;
        //compute_scattering_matrix(SD.x, Thz, DEF.Int_w, SD.Msc, SD.kernel, SD.kernel_eps);
        //compute_scattering_matrix(SD.x, Thz, DEF.Int_w, 20, SD.Msc, SD.KR, SD.kernel_eps, 0);
        //compute_scattering_matrix_bin_averaged(SD.x, Thz, SD.Msc, SD.kernel, SD.kernel_eps, 0);
        compute_scattering_matrix_bin_averaged_II(SD.x, Thz, SD.Msc, SD.kernel, SD.kernel_eps, 0);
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
        }
#ifdef OPENMP_ACTIVATED
#pragma omp barrier
#endif

        // temperature equation
        for(int i=0; i<npx; i++) f[npx]+=DEF.Int_wx3[i]*f[i];

        // non-relativistic limit
        //for(int i=0; i<npx; i++)
        //    f[npx]+=-Thz*dtau_dz*DEF.Int_wx3[i]*SD.Y[i]*(DEF.Dnx[i]-DEF.Drho*SD.G[i]);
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
            f[npx]+=DEF.Int_wx3[row]*f[row];
        }

        // non-relativistic limit
        //f[npx]=-Thz*dtau_dz*DEF.Int_wx3[col]*SD.Y[col];
    }
    else if(col == npx) // index of DTe/Tz equation
    {
        for(int row=0; row<npx; row++) f[row]=-dtau_dz*SD.Bv[row];

        // temperature equation part
        f[npx]=-dtau_dz*SD.wx3B;

        // non-relativistic limit
        //f[npx]= Thz*dtau_dz*SD.wx3YG;
    }

    f[npx]*=DEF.convert_drhog_dz;

    return;
}

//==================================================================================================
void fcn_jac_electron_scattering_CSpack_full(double zin,
                                             const vars_PDE_def &DEF,
                                             Solver_data_setup &SD,
                                             double *f, int col)
{
    int npx=SD.npx;
    double Thz=DEF.Th_e, dtau_dz=DEF.dtau_C_dz;

    //===================================================================================
    // check if the scattering matrix needs updating
    //===================================================================================
    if(SD.kernel=="exact-Msc")
    {
        if(SD.Thz_old!=Thz)
        {
            SD.Thz_old=Thz;
            SD.Msc_The.Get_Msc(Thz, SD.Msc);
            update_sigma_tot_etc_ODE(DEF, SD.Msc, SD);
        }
    }
    else if(fabs(SD.Thz_old/Thz-1.0)>5.0e-4)
    {
        SD.Thz_old=Thz;
        //compute_scattering_matrix(SD.x, Thz, DEF.Int_w, SD.Msc, SD.kernel, SD.kernel_eps);
        //compute_scattering_matrix(SD.x, Thz, DEF.Int_w, 20, SD.Msc, SD.KR, SD.kernel_eps, 0);
        //compute_scattering_matrix_bin_averaged(SD.x, Thz, SD.Msc, SD.kernel, SD.kernel_eps, 0);
        compute_scattering_matrix_bin_averaged_II(SD.x, Thz, SD.Msc, SD.kernel, SD.kernel_eps, 0);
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
        }
#ifdef OPENMP_ACTIVATED
#pragma omp barrier
#endif

        // temperature equation
        for(int i=0; i<npx; i++) f[npx]+=DEF.Int_wx3[i]*f[i];

        // non-relativistic limit
        //for(int i=0; i<npx; i++)
        //    f[npx]+=-Thz*dtau_dz*DEF.Int_wx3[i]*SD.Y[i]*(DEF.Dnx[i]-DEF.Drho*SD.G[i]);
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
            f[npx]+=DEF.Int_wx3[row]*f[row];
        }

        // non-relativistic limit
        //f[npx]=-Thz*dtau_dz*DEF.Int_wx3[col]*SD.Y[col];
    }
    else if(col == npx) // index of DTe/Tz equation
    {
        for(int row=0; row<npx; row++) f[row]=-dtau_dz*SD.Bv[row];

        // temperature equation part
        f[npx]=-dtau_dz*SD.wx3B;

        // non-relativistic limit
        //f[npx]= Thz*dtau_dz*SD.wx3YG;
    }

    f[npx]*=DEF.convert_drhog_dz;

    return;
}

//==================================================================================================
void def_thermalization_CSpack(double z, vars_PDE_def &DEF)
{
    const initial_def_PDE_vars &iV=DEF.inputs.initial;
    PDE_Stepper_Data &PDE_D=DEF.PDE_D;

    //==============================================================================================
    // reset everything
    //==============================================================================================
    for(int k=0; k<DEF.nx; k++) PDE_D.Ai[k]=PDE_D.Bi[k]=PDE_D.Ci[k]=PDE_D.Di[k]=0.0;

    //==============================================================================================
    // matter-photon emission processes [separate info used to compute heating integrals]
    //==============================================================================================
    def_thermalization_matter_emission(z, DEF, DEF.Cem, DEF.Dem);

    //----------------------------------------------------------------------------------------------
    // add matter-photon emission processes back
    //----------------------------------------------------------------------------------------------
    for(int k=0; k<DEF.nx; k++){ PDE_D.Ci[k]+=DEF.Cem[k]; PDE_D.Di[k]+=DEF.Dem[k]; }

    //==============================================================================================
    // add external photon injection for decaying particles (depends on lifetime and abundance)
    //==============================================================================================
    if(iV.include_photon_injection_decay) add_photon_injection_decaying_particle(z, DEF, PDE_D.Di);
}

//==================================================================================================
// normal temperature equation (rho_e)
//==================================================================================================
void def_drho_dz_CSpack(double z,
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
    // return result after converting to redshift
    //==============================================================================================
    drho_dz+= drho_dt * DEF.dt_dz;

    //==============================================================================================
    // photon emission cooling / heating
    //==============================================================================================
    if(runflags.include_H_DCBR)
    {
        // == int x^3 dn_dz dx
        double dDI_dz=compute_dDI_dz_emission(z, DEF.x, yi, DEF.Int_wx3, Cem, Dem);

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
    double f_Te;
    evaluate_reionization_Te_terms(z, DEF.Hz, DEF.Xe, DEF.XHI, DEF.XHeI, DEF.XHeII, f_Te);
    drho_dz+=f_Te/DEF.Tg;

    return;
}

//==================================================================================================
// derivative of the temperature equation with respect to rho_e
//==================================================================================================
void def_d2rho_dzdrho_CSpack(double z,
                             vars_PDE_def &DEF,
                             const vector<double> &yi,
                             const vector<double> &dCem_drho,
                             const vector<double> &dDem_drho,
                             double &d2rho_dzdrho)
{
    const define_PDE_runflags &runflags=DEF.runflags;
    const initial_def_PDE_vars &iV=DEF.inputs.initial;
    double d2rho_dtdrho=0.0;

    //==============================================================================================
    // Hubble term
    //==============================================================================================
    if(iV.include_Hubble) d2rho_dtdrho+=-DEF.Hz;

    //==============================================================================================
    // return result after converting to redshift
    //==============================================================================================
    d2rho_dzdrho+= d2rho_dtdrho * DEF.dt_dz;

    //==============================================================================================
    // photon emission cooling / heating
    //==============================================================================================
    if(runflags.include_H_DCBR)
    {
        // == int x^3 dn_dzdrho dx
        double d2DI_dzdrho=compute_dDI_dz_emission(z, DEF.x, yi, DEF.Int_wx3, dCem_drho, dDem_drho);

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
void PDE_CSpack_def(int neq, double z,
                    vars_PDE_def &DEF,
                    Solver_data_setup &SD,
                    double *f, int col)
{
    const define_PDE_runflags &runflags=DEF.runflags;
    const initial_def_PDE_vars &iV=DEF.inputs.initial;
    PDE_Stepper_Data &PDE_D=DEF.PDE_D;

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
    }

    //==============================================================================================
    // reset everything all the time just to be safe
    //==============================================================================================
    for(int i=0; i<neq; i++) f[i]=0.0;

    //==============================================================================================
    // add all electron scattering terms
    //==============================================================================================
    fcn_jac_electron_scattering_CSpack(z, DEF, SD, f, col);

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
        for(int i=0; i<nx; i++)
        {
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
        def_drho_dz_CSpack(z, DEF, DEF.Dnx, DEF.Cem, DEF.Dem, f[ind_Te]);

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
    else if(0<=col && col<nx)
    {
        // scattering terms are set inside fcn_jac_electron_scattering_CSpack(...)
        // add emission terms still
        f[col]+=PDE_D.Ci[col];
    }
    //==============================================================================================
    // derivatives with respect to Drho
    //==============================================================================================
    else if(col==ind_Te)
    {
        // prepares terms for drho/dz/dDrho too but not evaluated here
        if(runflags.emission)
        {
            compute_rho_derivative_emission(z, DEF, Drho, DEF.Dnx, &f[ind_Xi]);

#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
            for(int ind=0; ind<nx; ind++) // !! do not include boundary terms here !!
                f[ind]+=DEF.dCem_drho[ind]*DEF.Dnx[ind] + DEF.dDem_drho[ind];
        }

        //==========================================================================================
        // rhoe derivative itself
        //==========================================================================================
        def_d2rho_dzdrho_CSpack(z, DEF, DEF.Dnx, DEF.dCem_drho, DEF.dDem_drho, f[ind_Te]);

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
        // Xe = 1-XHI + XHeII + 2*(fHe-XHeI-XHeII)
        double dXe_dXi=(iX==1 ? -2.0 : -1.0)/DEF.Xe; // TODO: this will need taking care of

        //==========================================================================================
        // coupling terms Dn & Te <--> Xi
        //==========================================================================================
        compute_Xi_derivative_Dn_Te(z, DEF, iX, Drho, XHI, XHeI, XHeII, DEF.Dnx, &f[ind_Te]);

        if(runflags.emission)
        {
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
            for(int ind=0; ind<nx; ind++) // !! do not include boundary terms here !!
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
    if(col>=0 && col<nx)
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
