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
    double The=DEF.Th_e, Thg=DEF.Th_g, dtau_dz=DEF.dtau_C_dz, dyg_dz=Thg*dtau_dz;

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
            //else f[ind_Te]+=-dyg_dz*DEF.Int_wx3[i]*SD.Y[i]*(DEF.Dnx[i]-DEF.Drho*SD.G[i]);
            else f[ind_Te]+=dyg_dz*DEF.Int_wx3[i]*(DEF.Drho*(4.0*DEF.Dnx[i]+SD.G[i])-SD.Y[i]*DEF.Dnx[i]);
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
        //if(z<SD.znonrel) f[ind_Te]=-dyg_dz*DEF.Int_wx3[col]*SD.Y[col];
        if(z<SD.znonrel) f[ind_Te]=dyg_dz*DEF.Int_wx3[col]*(4.0*DEF.rho-DEF.x[col]*DEF.Fx.xi_x[col]);
    }
    else if(col==ind_Te) // index of DTe/Tz equation
    {
        double Int=0.0;
        for(int row=0; row<npx; row++)
        {
            f[row]=SD.fsc[row]/The-dtau_dz*SD.Bv[row]; // Mij ~ The --> dMij/dDrho ~ Mij/The

            if(z<SD.znonrel) Int+=DEF.Int_wx3[row]*(4.0*DEF.Dnx[row]+SD.G[row]);
        }

        // temperature equation part
        if(z>=SD.znonrel) f[ind_Te]=SD.fe/The-dtau_dz*SD.wx3B;
        // non-relativistic limit of temperature equation
        //else f[ind_Te]=dyg_dz*SD.wx3YG;
        else f[ind_Te]=dyg_dz*Int;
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
    //==============================================================================================
    // matter-photon emission processes [separate info used to compute heating integrals]
    //==============================================================================================
    def_thermalization_matter_emission(z, DEF, DEF.Cem, DEF.Dem);
}

//==================================================================================================
//==================================================================================================
