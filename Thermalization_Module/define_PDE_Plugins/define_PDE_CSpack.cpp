// Author: Jens Chluba

//==================================================================================================
// threshold for updating scattering matrix
//==================================================================================================
double CSpack_Thg_thresh=5.0e-4;

//--------------------------------------------------------------------------------------------------
// Keep exact-Msc in SD.kernel for CosmoTherm's temperature interpolation.
// In this mode CSpack evaluates the exact photon kernel at each temperature.
//--------------------------------------------------------------------------------------------------
static void compute_CSpack_matrix(double The, double Thg, Solver_data_setup &SD)
{
    const string kernel = SD.kernel=="exact-Msc" ? "exact" : SD.kernel;
    compute_scattering_matrix_bin_averaged_II(SD.x, The, Thg, SD.Msc, SD.KR, kernel, SD.kernel_eps, 0);
}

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
        if(SD.Th_old!=Thg)
        {
            SD.Th_old=Thg;
            SD.Msc_The.Get_Msc(Thg, SD.Msc);
            update_sigma_tot_etc_ODE(DEF, SD.Msc, SD);
        }
    }
    else if(fabs(SD.Th_old/Thg-1.0)>CSpack_Thg_thresh)
    {
        SD.Th_old=Thg;
        //compute_scattering_matrix(SD.x, Thg, DEF.Int_w, SD.Msc, SD.kernel, SD.kernel_eps);
        //compute_scattering_matrix(SD.x, Thg, DEF.Int_w, 20, SD.Msc, SD.KR, SD.kernel_eps, 0);
        //compute_scattering_matrix_bin_averaged(SD.x, Thg, SD.Msc, SD.kernel, SD.kernel_eps, 0);
        compute_CSpack_matrix(The, Thg, SD);
        //compute_scattering_matrix_bin_averaged_II(SD.x, The, Thg, SD.Msc, SD.KR, "SS_C", SD.kernel_eps, 0);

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
            f[row]=SD.fsc[row]*Thg/The-dtau_dz*SD.Bv[row]; // Mij ~ The --> dMij/dDrho ~ Mij*Thg/The

            if(z<SD.znonrel) Int+=DEF.Int_wx3[row]*(4.0*DEF.Dnx[row]+SD.G[row]);
        }

        // temperature equation part
        if(z>=SD.znonrel) f[ind_Te]=SD.fe*Thg/The-dtau_dz*SD.wx3B;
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
//
// derivatives with respect to Drho
//
//==================================================================================================
void fcn_jac_electron_scattering_CSpack_full(double z,
                                             vars_PDE_def &DEF,
                                             Solver_data_setup &SD,
                                             double *f, int col);

void df_dDrho_CSpack_num(double z,
                         vars_PDE_def &DEF,
                         Solver_data_setup &SD,
                         double *f)
{
    int npx=SD.npx, ind_Te=npx;

    vector<double> fm(DEF.neq, 0.0), fp(DEF.neq, 0.0);
//    vector<double> fm2(DEF.neq, 0.0), fp2(DEF.neq, 0.0);

    double Drho0=DEF.Drho;
    double dDrho=Drho0*1.0e-6+1.0e-8;

    // make sure the kernel is actually updated
    double CSpack_Thg_thresh_save=CSpack_Thg_thresh;
    CSpack_Thg_thresh=1.0e-10;

    // evaluate f_-
    DEF.Drho=Drho0-dDrho;
    DEF.update_temperatures(z);
    fcn_jac_electron_scattering_CSpack_full(z, DEF, SD, &fm[0], -1);

    // evaluate f_+
    DEF.Drho=Drho0+dDrho;
    DEF.update_temperatures(z);
    fcn_jac_electron_scattering_CSpack_full(z, DEF, SD, &fp[0], -1);

//    // evaluate f_2-
//    DEF.Drho=Drho0-2.0*dDrho;
//    DEF.update_temperatures(z);
//    fcn_jac_electron_scattering_CSpack_full(z, DEF, SD, &fm2[0], -1);
//
//    // evaluate f_2+
//    DEF.Drho=Drho0+2.0*dDrho;
//    DEF.update_temperatures(z);
//    fcn_jac_electron_scattering_CSpack_full(z, DEF, SD, &fp2[0], -1);

    // restore state
    DEF.Drho=Drho0;
    DEF.update_temperatures(z);

    for(int k=0; k<DEF.neq; k++) f[k]=(fp[k]-fm[k])/(2.0*dDrho);
//    for(int k=0; k<DEF.neq; k++) f[k]=(8.0*(fp[k]-fm[k])+fm2[k]-fp2[k])/(12.0*dDrho);
    f[ind_Te]/=DEF.convert_drhog_dz;

    // exactly restore state
    fcn_jac_electron_scattering_CSpack_full(z, DEF, SD, &fp[0], -1);
    CSpack_Thg_thresh=CSpack_Thg_thresh_save;

    return;
}

//==================================================================================================
void df_dDrho_CSpack_approx(double z,
                            vars_PDE_def &DEF,
                            Solver_data_setup &SD,
                            double *f)
{
    int npx=SD.npx, ind_Te=npx;
    double The=DEF.Th_e, Thg=DEF.Th_g, dtau_dz=DEF.dtau_C_dz, dyg_dz=Thg*dtau_dz;

    // add explicit temperature terms
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(shared) schedule(dynamic)
#endif
    for(int i=0; i<npx; i++)
    {
        for(int j=0; j<npx; j++)
        {
            if(SD.Msc[i][j]!=0.0)
            {
                double Dx=DEF.x[j]-DEF.x[i];
                double expDxDphim1=-exp(-Dx*DEF.Drho/DEF.rho)*Dx/DEF.rho/DEF.rho;

                double dF2dDrho=expDxDphim1*(SD.fstim[i][j]*SD.G[i]/DEF.x[i]
                                            +SD.expf [j][i]*( DEF.Dnx[j]
                                                             + SD.npl[i]*DEF.Dnx[j]
                                                             + SD.npl[j]*DEF.Dnx[i]
                                                             +DEF.Dnx[i]*DEF.Dnx[j] )
                                                 );

                // main scaling Mij~The
                f[i]+=(The/SD.Th_old)*SD.Msc[i][j]*dF2dDrho;
            }
        }

        // transform to computational variable
        f[i]*=dtau_dz;
        f[i]+=SD.fsc[i]*Thg/The; // part of derivative terms using Mij~The
    }
#ifdef OPENMP_ACTIVATED
#pragma omp barrier
#endif
    // temperature equation [do in serial!]
    for(int i=0; i<npx; i++)
    {
        if(z>=SD.znonrel) f[ind_Te]+=DEF.Int_wx3[i]*f[i];
        // non-relativistic limit of temperature equation
        else f[ind_Te]+=dyg_dz*DEF.Int_wx3[i]*(4.0*DEF.Dnx[i]+SD.G[i]);
    }

    return;
}

//==================================================================================================
//
// interpolation of matrix
//
//==================================================================================================
struct Msc_interpolation
{
    int logdens_T, logdens_R, npol, ncomputed;
    double dlnT, dlnR;

    vector<double> Ta, Ra, ya;
    vector<double> lTa, lRa;
    vector<vector<vector<double> > > MintT;
    vector<vector<vector<vector<double> > > > Msc_data;

    Msc_interpolation()
    {
        logdens_T=20;
        logdens_R=20;
        npol=4;
        ncomputed=0;

        // create grid
        init_xarr_dens(1.0e-15, 1.0e+1, Ta, logdens_T, 0);
        init_xarr_dens(1.0e-6 , 1.0e+4, Ra, logdens_R, 0);

        lTa=Ta; lRa=Ra;
        for(int l=0; l<(int)lTa.size(); l++) lTa[l]=log10(lTa[l]);
        for(int l=0; l<(int)lRa.size(); l++) lRa[l]=log10(lRa[l]);

        dlnT=lTa[1]-lTa[0];
        dlnR=lRa[1]-lRa[0];

        // create empty matrix arrays
        MintT.resize(npol); ya.resize(npol);
        vector<vector<vector<double> > > dumM(Ra.size());
        Msc_data.resize(Ta.size(), dumM);
    }

    // log grid assumed
    unsigned int get_start_index(double lx, vector<double> lxa, double dlnx)
    {
        double DD=lx-lxa[0];
        unsigned int nx=lxa.size(), ix=floor(DD/dlnx);

        if(ix>1) ix--;
        if(ix>nx-npol) ix=nx-npol;

        return ix;
    }

    unsigned int get_start_index_T(double lT)
    { return get_start_index(lT, lTa, dlnT); }

    unsigned int get_start_index_R(double lR)
    { return get_start_index(lR, lRa, dlnR); }

    double do_interpol(double lgx, const double *lgxa, const double *ya)
    {
        if(ya[0]*ya[1]*ya[2]*ya[3]==0.0) return 0.0;

        //===========================================================================
        // output with 4 point interpolation
        //===========================================================================
        double D[4], a[4], DD3=pow(lgxa[1]-lgxa[0], 3), r=0.0;

        for(int m=0; m<4; m++) D[m]=lgx-lgxa[m];

        a[0]= D[1]*D[2]*D[3]/(-6.0*DD3);
        a[1]= D[0]*D[2]*D[3]/( 2.0*DD3);
        a[2]= D[0]*D[1]*D[3]/(-2.0*DD3);
        a[3]= D[0]*D[1]*D[2]/( 6.0*DD3);

        for(int m=0; m<4; m++)
        {
            r+=a[m]*ya[m];
            if(std::isinf(ya[m]) || std::isnan(ya[m]))
            {
                cout << "bad!" << ya[m] << " " << pow(10.0, lgx) << endl;
                wait_f_r();
            }
        }

        return r;
    }

    void compute_Msc_interpol(double Thg, double The, Solver_data_setup &SD)
    {
        double lTg=log10(Thg), lrho=log10(The/Thg);
        int iT=get_start_index_T(lTg);
        int iR=get_start_index_R(lrho);
        bool update_matrix_done=0;

        // interpolate along rho direction first
        for(int s=0; s<npol; s++)
        {
            int T_index=iT+s;
            double T=Ta[T_index];

            // check if matrix entry exists and create as needed
            for(int p=0; p<npol; p++)
            {
                int R_index=iR+p;

                if(Msc_data[T_index][R_index].size()==0)
                {
                    double R=Ra[R_index];

                    compute_CSpack_matrix(T*R, T, SD);

                    Msc_data[T_index][R_index]=SD.Msc;

                    if(!update_matrix_done)
                        cout << " compute_Msc_interpol :: updating matrices at Th_e= " << T*R
                             << " and Th_g= " << T
                             << ". Number of evaluations so far: " << ncomputed << endl;
                    
                    ncomputed++;
                    update_matrix_done=1;
                }
            }

            // interpolate across rho element by element
            int nM=Msc_data[iT][iR].size();

            // create memory for interpolation [not repeated]
            if(MintT[s].size()==0) MintT[s]=Msc_data[iT][iR];

            for(int row=0; row<nM; row++)
                for(int col=0; col<nM; col++)
                {
                    for(int p=0; p<npol; p++)
                    {
                        int R_index=iR+p;

                        ya[p]=Msc_data[T_index][R_index][row][col];
                    }

                    MintT[s][row][col]=do_interpol(lrho, &lRa[iR], &ya[0]);
                }
        }

        // interpolate across Thg element by element
        int nM=MintT[0].size();

        for(int row=0; row<nM; row++)
            for(int col=0; col<nM; col++)
            {
                for(int s=0; s<npol; s++) ya[s]=MintT[s][row][col];

                SD.Msc[row][col]=do_interpol(lTg, &lTa[iT], &ya[0]);
            }

        return;
    }

    void test_matrix_moments(double Thg, double The, double xv, Solver_data_setup &SD);
};

Msc_interpolation Msc_Int;

//==================================================================================================
void Msc_interpolation::test_matrix_moments(double Thg, double The, double xv, Solver_data_setup &SD)
{
    compute_CSpack_matrix(The, Thg, SD);

    long unsigned int js=0;
    int np=SD.x.size();
    locate_JC(&SD.x[0], np, xv, &js);

    // compute moments numerically and from the matrix
    vector<double> Mexact(3, 0.0), MexactII(3, 0.0), M_Msc(3, 0.0), M_K(3, 0.0);
    double omega0=SD.x[js]*Thg;

    for(int m=0; m<3; m++)
    {
        Mexact  [m]=moment_2D_Int_therm_all_II(omega0, m, The, "exact");
        //Mexact  [m]=moment_2D_Int_therm_all(omega0, m, The, "exact");
        MexactII[m]=moment_Int_therm(omega0, m, The);

        M_Msc[m]=0.0;
        for(int i=0; i<np; i++) M_Msc[m]+=pow(SD.x[i]/SD.x[js]-1.0, m)*SD.Msc[js][i];

//        // direct kernel sum
//        double omin=max(SD.x[0]    *Thg, SD.KR[js].Get_omega_min());
//        double omax=max(SD.x.back()*Thg, SD.KR[js].Get_omega_max());
//        double om0=SD.KR[js].Get_omega0();
//        double no=200;
//        vector<double> om;
//        init_xarr(omin, omax, om, no, 1, 0);
//
//        M_K[m]=pow(om[0]/om0-1.0, m)*SD.KR[js].Kernel(om[0])*(om[1]-om[0]);
//        for(int i=1; i<no-1; i++) M_K[m]+=pow(om[i]/om0-1.0, m)*SD.KR[js].Kernel(om[i])*(om[i+1]-om[i-1])/2.0;
//        M_K[m]+=pow(om.back()/om0-1.0, m)*SD.KR[js].Kernel(om.back())*(om.back()-om[no-2]);

        // direct kernel sum using given grid
        M_K[m]=pow(SD.x[0]/SD.x[js]-1.0, m)*SD.KR[js].Kernel(SD.x[0]*Thg)*(SD.x[1]-SD.x[0]);
        for(int i=1; i<np-1; i++)
            M_K[m]+=pow(SD.x[i]/SD.x[js]-1.0, m)*SD.KR[js].Kernel(SD.x[i]*Thg)*(SD.x[i+1]-SD.x[i-1])/2.0;
        M_K[m]+=pow(SD.x.back()/SD.x[js]-1.0, m)*SD.KR[js].Kernel(SD.x.back()*Thg)*(SD.x.back()-SD.x[np-2]);
        M_K[m]*=Thg;
    }

    cout << "omega0 = " << omega0 << " (m=0) " << Mexact[0] << " " << MexactII[0]
          << " " << M_Msc[0] << " " << M_K[0] << endl;
    cout << "omega0 = " << omega0 << " (m=1) " << Mexact[1] << " " << MexactII[1]
         << " " << M_Msc[1] << " " << M_K[1] << endl;
    cout << "omega0 = " << omega0 << " (m=2) " << Mexact[2] << " " << MexactII[2]
         << " " << M_Msc[2] << " " << M_K[2] << endl;
    cout << endl;

    return;
}

//==================================================================================================
void output_Msc(const Solver_data_setup &SD)
{
    ofstream ofile("./matrix_sc_0.01.dat");
    ofile.precision(16);
    for(int i=0; i<(int)SD.Msc.size(); i++)
    {
        for(int j=0; j<(int)SD.Msc.size(); j++)
        {
            //ofile << (SD.Msc[i][j]!=0.0 ? log(fabs(SD.Msc[i][j])) : 0.0) << " ";
            ofile << SD.Msc[i][j] << " ";
        }

        ofile << endl;
    }
    ofile.close();
    exit(1);
}

//==================================================================================================
//
// non-linear versions of the setup
//
//==================================================================================================
void fcn_jac_electron_scattering_CSpack_full(double z,
                                             vars_PDE_def &DEF,
                                             Solver_data_setup &SD,
                                             double *f, int col)
{
    int npx=SD.npx, ind_Te=npx, ind_Xi=npx+1;
    double The=DEF.Th_e, Thg=DEF.Th_g, dtau_dz=DEF.dtau_C_dz, dyg_dz=Thg*dtau_dz;

//    Msc_Int.test_matrix_moments(0.001, 0.02, 10.0, SD);
//    Msc_Int.test_matrix_moments(0.001, 0.02, 100.0, SD);
//    Msc_Int.test_matrix_moments(0.001, 0.02, 200.0, SD);
//    exit(0);

//    Thg=The=0.01;

    //===================================================================================
    // check if the scattering matrix needs updating
    //===================================================================================
    if(SD.kernel=="exact-Msc")
    {
        if(SD.Th_old!=The || SD.Thg_old!=Thg)
        {
            SD.Th_old=The; SD.Thg_old=Thg;
            //SD.Msc_The.Get_Msc(Thg, SD.Msc);
            Msc_Int.compute_Msc_interpol(Thg, The, SD);
            //cout << Msc_Int.ncomputed << endl;
        }
    }
    else if(fabs(SD.Th_old/The-1.0)>CSpack_Thg_thresh)
    {
        SD.Th_old=The;
        //compute_scattering_matrix(SD.x, Thg, DEF.Int_w, SD.Msc, SD.kernel, SD.kernel_eps);
        //compute_scattering_matrix(SD.x, Thg, DEF.Int_w, 20, SD.Msc, SD.KR, SD.kernel_eps, 0);
        //compute_scattering_matrix_bin_averaged(SD.x, Thg, SD.Msc, SD.kernel, SD.kernel_eps, 0);
        compute_CSpack_matrix(The, Thg, SD);
    }

//    output_Msc(SD);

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
                    double F1=SD.expf[j][i]*(SD.fstim[j][i]+DEF.Dnx[i])*DEF.Dnx[j]
                                           -(SD.fstim[i][j]+DEF.Dnx[j])*DEF.Dnx[i];

                    double expDxDphim1=-one_minus_exp_mx((DEF.x[j]-DEF.x[i])*DEF.Drho/DEF.rho);

                    double F2=expDxDphim1*(SD.fstim[i][j]*SD.G[i]/DEF.x[i]
                                          +SD.expf [j][i]*( DEF.Dnx[j]
                                                           + SD.npl[i]*DEF.Dnx[j]
                                                           + SD.npl[j]*DEF.Dnx[i]
                                                           +DEF.Dnx[i]*DEF.Dnx[j] )
                                               );

                    f[i]+=SD.Msc[i][j]*(F1+F2);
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
            else
            {
                double dum=DEF.Drho*(4.0*DEF.Dnx[i]+SD.G[i])-SD.Y[i]*DEF.Dnx[i];
                // add non-linear term
                dum+=-DEF.x[i]*DEF.Dnx[i]*DEF.Dnx[i];
                // add to temperature equation integral
                f[ind_Te]+=dyg_dz*DEF.Int_wx3[i]*dum;
            }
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
            if(SD.Msc[row][col]!=0.0)
            {
                double F1=SD.expf[col][row]*SD.fstim[col][row]-DEF.Dnx[row]*one_minus_exp_mx(DEF.x[row]-DEF.x[col]);
                double expDxDphim1=-one_minus_exp_mx((DEF.x[col]-DEF.x[row])*DEF.Drho/DEF.rho);
                double F2=expDxDphim1*SD.expf[col][row]*(1.0+SD.npl[row]+DEF.Dnx[row]);

                f[row]=SD.Msc[row][col]*(F1+F2);
            }

            else f[row]=0.0;

            // add elements to diagonal
            if(row==col)
            {
                double dum=0.0;
                for(int k=0; k<npx; k++)
                {
                    if(SD.Msc[row][k]!=0.0)
                    {
                        double F1=-(SD.fstim[row][k]+DEF.Dnx[k]*one_minus_exp_mx(DEF.x[row]-DEF.x[k]));
                        double expDxDphim1=-one_minus_exp_mx((DEF.x[k]-DEF.x[row])*DEF.Drho/DEF.rho);
                        double F2=expDxDphim1*SD.expf[k][row]*(SD.npl[k]+DEF.Dnx[k]);

                        dum+=SD.Msc[row][k]*(F1+F2);
                    }
                }

                f[row]+=dum;
            }

            // transform to computational variable
            f[row]*=dtau_dz;

            // temperature equation part
            if(z>=SD.znonrel) f[ind_Te]+=DEF.Int_wx3[row]*f[row];
        }

        // non-relativistic limit of temperature equation
        if(z<SD.znonrel)
        {
            // did partial integration by hand assuming Dn/npl << 1
            double d2Dn_dzdDni=4.0*DEF.rho-DEF.x[col]*DEF.Fx.xi_x[col];
            // non-linear term to temperature equation from Dn^2 [JC]
            d2Dn_dzdDni+=-2.0*DEF.x[col]*DEF.Dnx[col];
            // add back to temperature equation
            f[ind_Te]= dyg_dz * DEF.Int_wx3[col] * d2Dn_dzdDni;
        }
    }
    else if(col==ind_Te) // index of DTe/Tz equation
    {
        //df_dDrho_CSpack_approx(z, DEF, SD, f); // approximate analytic derivative --> 8338.654u 271.598s 389.9%
        df_dDrho_CSpack_num(z, DEF, SD, f);    // do numerical derivative --> 7151.477u 227.957s 1104.8%
    }
    else if(DEF.inputs.initial.evolve_Xe && (col==ind_Xi+0 || col==ind_Xi+1 || col==ind_Xi+2))
    {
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

    return;
}

//==================================================================================================
//==================================================================================================
