//==================================================================================================
void add_emission_e_scat_linearized_no_Drho(double z, vars_PDE_def &V,
                                            const vector<double> &xi,
                                            vector<double> &Ai, vector<double> &Bi,
                                            vector<double> &Ci, vector<double> &Di)
{
    double kappa_emission=V.dtau_C_dz;
    double kappa_electron_sc=kappa_emission*V.Th_z;
    
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<(int)xi.size(); k++)
    {
        double x=xi[k];
        double K_x=V.Gaunt(x, V.Tg, V.Tg, V.Np, V.NHeII, V.NHeIII);
        double D_x=kappa_emission*K_x/pow(x, 3);
        Ci[k]= D_x * (-V.Fx.one_m_exp_mx[k]);
        
        D_x=kappa_electron_sc*x*x;
        Ai[k] = D_x;
        Bi[k] = D_x * (4.0/x+V.Fx.xi_x[k]);
        Ci[k]+= D_x * V.Fx.xi_x[k] * (4.0/x+V.Fx.dlnxi_dx[k]);
    }
    
    return;
}

//==================================================================================================
//
// Define PDE for thermalization problem
//
//==================================================================================================
void def_thermalization_no_Drho(double z, const vector<double> &xi,
                                vector<double> &Ai, vector<double> &Bi,
                                vector<double> &Ci, vector<double> &Di)
{
    vars_PDE_def &DEF=Get_def_PDE();

    //==============================================================================================
    // both on emission and absorption and electron scattering
    //==============================================================================================
    if(DEF.runflags.emission && DEF.runflags.escattering)
        add_emission_e_scat_linearized_no_Drho(z, DEF, xi, Ai, Bi, Ci, Di);

    return;
}

//==================================================================================================
//
// Define PDE with CODE for thermalization problem
//
//==================================================================================================
void PDE_CODE_def_no_Drho(int neq, double z,
                          const vector<double> &xi,
                          vector<double> &yi,
                          double Drho,
                          PDE_Stepper_Data &PDE_D,
                          double *f, int col)
{
    vars_PDE_def &DEF=Get_def_PDE();
    
    //==============================================================================================
    // update time-dependent variables 
    //==============================================================================================
    if(DEF.rho_pre!=1.0+Drho || DEF.z_pre!=z)
    {
        DEF.rho_pre=1.0+Drho;
        DEF.z_pre=z;
        
        update_densities(z, DEF);
        update_temperatures(z, DEF, Drho);
        
        //==========================================================================================
        // variables needed to set up PDE part 
        //==========================================================================================
        def_thermalization_no_Drho(z, xi, PDE_D.Ai, PDE_D.Bi, PDE_D.Ci, PDE_D.Di);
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
        //def_drho_dz_f(z, xi, yi, DEF, PDE_D, f[neq-1]);
        f[neq-1]=0.0;
        
        //==========================================================================================
        // boundary conditions (blackbody at Te)
        //==========================================================================================
        double y_lower=0.0, y_upper=0.0;

        //==========================================================================================
        // lower bound
        //==========================================================================================
        if(l_bound_D) f[0]=y_lower-yi[0];
        else 
        {
            f[0]=yi[0];
            for(int m=0; m<5; m++) f[0]+=PDE_D.LG.dli_dx[0][m]/DEF.Fx.xi_x[0]*yi[m];
        }
        
        //==========================================================================================
        // upper bound
        //==========================================================================================
        int ku=xi.size()-1;
        if(u_bound_D) f[ku]=y_upper-yi[ku];
        else 
        {
            f[ku]=yi[ku];
            for(int m=0; m<5; m++) f[ku]+=PDE_D.LG.dli_dx[ku][m]/DEF.Fx.xi_x[ku]*yi[ku-4+m];
        }
    }

    //==============================================================================================
    // jacobian evaluation mode
    //==============================================================================================    
    else if(col==0)
    {
        if(l_bound_D) f[0]=-1.0;
        else f[0]=PDE_D.LG.dli_dx[0][0]/DEF.Fx.xi_x[0]+1.0;
        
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
        else f[col]=PDE_D.LG.dli_dx[col][4]/DEF.Fx.xi_x[col]+1.0;
        
        f[col-1]=PDE_D.Ai[col-1]*PDE_D.LG.d2li_d2x[col-1][4]
                +PDE_D.Bi[col-1]*PDE_D.LG.dli_dx  [col-1][4];
        f[col-2]=PDE_D.Ai[col-2]*PDE_D.LG.d2li_d2x[col-2][4]
                +PDE_D.Bi[col-2]*PDE_D.LG.dli_dx  [col-2][4];
    }
    //==============================================================================================
    else if(col==neq-1)
    {
        //==========================================================================================
        // rhoe derivative itself
        //==========================================================================================
        //def_d2rho_dz_drho(z, xi,  yi, DEF, PDE_D, f[neq-1]);
        f[neq-1]=0.0;
        
        //==========================================================================================
        // boundary terms
        //==========================================================================================
        f[0]=0.0;
        f[neq-2]=0.0;
    }
    
    //==============================================================================================
    // include effect of distortions into temperature equation
    //==============================================================================================    
/*    if(DEF.include_distortion && col>=2 && col<neq-2) // modified Dec 3rd, 2013
    {
        f[neq-1]=4.0*DEF.rho-xi[col]*DEF.Fx.xi_x[col];
        f[neq-1]*=DEF.Th_g * DEF.dtau_C_dz;

        f[neq-1]=pow(xi[col], 4)*(DEF.Fx.xi_x[col]-4.0/xi[col]*DEF.rho);
        
        if(DEF.include_H_DCBR)
        //##################################################################################
        // JC: for sure no longer correct --> check
        //##################################################################################
            f[neq-1]+=-DEF.K_x[col]*one_minus_exp_mx(-DEF.phi*xi[col])/DEF.Th_g;
        
        f[neq-1]*=DEF.convert_drhog_dz * DEF.Int_wx3[col];
    }
*/
    return;
}
//==================================================================================================
//==================================================================================================



