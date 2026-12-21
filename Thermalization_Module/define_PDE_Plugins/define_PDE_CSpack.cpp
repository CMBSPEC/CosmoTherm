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

    // The scattering source is additive. Restore the unperturbed rates for the
    // population columns without carrying over the positive temperature probe.
    fill(fp.begin(), fp.end(), 0.0);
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
    static constexpr int npol=4;
    int ncomputed=0;
    double dlnT, dlnR, kernel_eps=0.0;
    vector<double> x, Ta, Ra, lTa, lRa;

    // CSpack already truncates the wings. Keep the original values, including any
    // internal zeros and small negative interpolation weights, between the two ends.
    struct Row
    {
        int first=0;
        vector<double> value;

        int end() const { return first+(int)value.size(); }

        void store(const vector<double> &row)
        {
            int last=row.size();
            first=0;
            while(first<last && row[first]==0.0) first++;
            while(first<last && row[last-1]==0.0) last--;
            value.assign(row.begin()+first, row.begin()+last);
            for(double v : value)
                if(!isfinite(v)) throw domain_error("Non-finite CSpack matrix entry.");
        }
    };

    typedef vector<Row> Matrix;
    vector<vector<Matrix> > Msc_data;

    Msc_interpolation()
    {
        init_xarr_dens(1.0e-15, 1.0e+1, Ta, 20, 0);
        init_xarr_dens(1.0e-6 , 1.0e+4, Ra, 20, 0);

        lTa=Ta; lRa=Ra;
        for(double &T : lTa) T=log10(T);
        for(double &R : lRa) R=log10(R);
        dlnT=lTa[1]-lTa[0];
        dlnR=lRa[1]-lRa[0];
    }

    //==============================================================================================
    // Four-point interpolation on a uniform log grid. The weights are common to all frequencies.
    //==============================================================================================
    int get_start_index(double lx, const vector<double> &lxa, double dlnx) const
    {
        int ix=floor((lx-lxa[0])/dlnx);
        if(ix>1) ix--;
        return clamp(ix, 0, (int)lxa.size()-npol);
    }

    struct Weights
    {
        double a[npol];

        Weights(double lgx, const double *lgxa)
        {
            double D[npol], DD3=pow(lgxa[1]-lgxa[0], 3);
            for(int m=0; m<npol; m++) D[m]=lgx-lgxa[m];

            a[0]= D[1]*D[2]*D[3]/(-6.0*DD3);
            a[1]= D[0]*D[2]*D[3]/( 2.0*DD3);
            a[2]= D[0]*D[1]*D[3]/(-2.0*DD3);
            a[3]= D[0]*D[1]*D[2]/( 6.0*DD3);
        }

        double operator()(const double *y) const
        {
            // Keep the original test, including underflow in the very far wings.
            if(y[0]*y[1]*y[2]*y[3]==0.0) return 0.0;
            double r=0.0;
            for(int m=0; m<npol; m++) r+=a[m]*y[m];
            return r;
        }
    };

    //==============================================================================================
    // Set up the 4 x 4 temperature stencil. Repeated solves can share it on the same grid.
    //==============================================================================================
    void prepare_stencil(int iT, int iR, Solver_data_setup &SD)
    {
        if(x!=SD.x || kernel_eps!=SD.kernel_eps)
        {
            x=SD.x;
            kernel_eps=SD.kernel_eps;
            Msc_data.assign(Ta.size(), vector<Matrix>(Ra.size()));
            ncomputed=0;
        }

        bool updated=false;
        for(int s=iT; s<iT+npol; s++)
            for(int p=iR; p<iR+npol; p++)
            {
                Matrix &M=Msc_data[s][p];
                if(!M.empty()) continue;

                if(!updated)
                    cout << " compute_Msc_interpol :: updating matrices at Th_e= " << Ta[s]*Ra[p]
                         << " and Th_g= " << Ta[s] << ". Number of evaluations so far: " << ncomputed << endl;

                compute_CSpack_matrix(Ta[s]*Ra[p], Ta[s], SD);
                Matrix rows(SD.npx);
                for(int i=0; i<SD.npx; i++) rows[i].store(SD.Msc[i]);
                M.swap(rows);
                ncomputed++;
                updated=true;
            }

        if(!updated && SD.Msc_iT==iT && SD.Msc_iR==iR) return;
        SD.Msc_iT=iT;
        SD.Msc_iR=iR;

        //------------------------------------------------------------------------------------------
        // A zero at any of the 16 nodes gives zero after both interpolations. Intersect the row
        // ranges and build the corresponding column ranges for the Jacobian, including its diagonal.
        //------------------------------------------------------------------------------------------
        for(int j=0; j<SD.npx; j++) SD.Msc_cols[j]={j,j+1};
        for(int i=0; i<SD.npx; i++)
        {
            int first=0, last=SD.npx;
            for(int s=iT; s<iT+npol; s++)
                for(int p=iR; p<iR+npol; p++)
                {
                    const Row &row=Msc_data[s][p][i];
                    first=max(first,row.first);
                    last=min(last,row.end());
                }

            // Clear the previous wings and any values left by matrix construction.
            fill(SD.Msc[i].begin(), SD.Msc[i].end(), 0.0);
            SD.Msc_rows[i]={first,max(first,last)};
            for(int j=first; j<last; j++)
            {
                SD.Msc_cols[j].first=min(SD.Msc_cols[j].first,i);
                SD.Msc_cols[j].second=max(SD.Msc_cols[j].second,i+1);
            }
        }
    }

    //==============================================================================================
    // Interpolate first in Te/Tg and then in Tg. Only four intermediate values per entry are needed.
    //==============================================================================================
    void compute_Msc_interpol(double Thg, double The, Solver_data_setup &SD)
    {
        const double lTg=log10(Thg), lrho=log10(The/Thg);
        const int iT=get_start_index(lTg, lTa, dlnT);
        const int iR=get_start_index(lrho, lRa, dlnR);
        prepare_stencil(iT, iR, SD);

        const Weights wR(lrho, &lRa[iR]), wT(lTg, &lTa[iT]);
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for schedule(static)
#endif
        for(int i=0; i<SD.npx; i++)
        {
            const auto [first,last]=SD.Msc_rows[i];
            if(first>=last) continue;

            const double *values[npol][npol];
            for(int s=0; s<npol; s++)
                for(int p=0; p<npol; p++)
                {
                    const Row &row=Msc_data[iT+s][iR+p][i];
                    values[s][p]=&row.value[first-row.first];
                }

            for(int j=first; j<last; j++)
            {
                double T[npol];
                for(int s=0; s<npol; s++)
                {
                    double R[npol];
                    for(int p=0; p<npol; p++) R[p]=values[s][p][j-first];
                    T[s]=wR(R);
                }
                SD.Msc[i][j]=wT(T);
            }
        }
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
            const auto [first,last]=SD.Msc_rows[i];
            for(int j=first; j<last; j++)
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

        // The full kernel supplies the energy exchange instead of the Kompaneets integral.
        if(z>=SD.znonrel)
        {
            const bool use_TC=DEF.inputs.initial.DCpack_uses_TC();
            double dTC=0.0;
            for(int i=0; i<npx; i++)
            {
                f[ind_Te]+=DEF.Int_wx3[i]*f[i];
                if(use_TC) dTC+=DEF.Int_wx3[i]*SD.Y[i]*DEF.Dnx[i];
            }
            DEF.Theta_C_spectrum=dTC/I4_Int_pl;
        }
        else add_Compton_heating(DEF, f[ind_Te], dyg_dz, &SD);

        SD.fe=f[ind_Te]; // save Compton term to evaluate dfe/dXi below
    }
    //===================================================================================
    // evaluate derivatives with respect to y_col
    // i==row and j==col
    //===================================================================================
    else if(0<=col && col<npx)
    {
        // PDE_CODE_def has cleared the column, including both wings.
        const auto [first,last]=SD.Msc_cols[col];
        for(int row=first; row<last; row++)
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
                const auto [lo,hi]=SD.Msc_rows[row];
                for(int k=lo; k<hi; k++)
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
    if(col==-1) DEF.drhodz_CS=f[ind_Te]; // same heating rate as in the electron equation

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
