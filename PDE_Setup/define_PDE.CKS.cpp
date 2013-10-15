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

double Hx_function(double x, double one_m_exp_mx_val)
{
    double z=x/one_m_exp_mx_val;
    double G=z*exp(-x)/one_m_exp_mx_val;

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
    DEF.C=&cosm;
    
    //==============================================================================================
    // set exp(-x) and n_lp(x)
    //==============================================================================================
    DEF.exp_mx  .resize(np);
    DEF.n_plx   .resize(np);
    DEF.chi_x   .resize(np);
    DEF.xi_x    .resize(np);
    DEF.dlnxi_dx.resize(np);
    DEF.K_x     .resize(np, 0.0);
    DEF.one_m_exp_mx.resize(np);
    //
    DEF.Gx.resize(np);
    DEF.YSZx.resize(np);
    DEF.Hx.resize(np);
    DEF.Ex.resize(np); 

    //==============================================================================================
    // these are x-dependent functions that will remain the same for the whole computation
    //==============================================================================================
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
    for(int i=0; i<np; i++)
    {
        DEF.exp_mx  [i]=exp(-xa[i]);
        DEF.one_m_exp_mx[i]=one_minus_exp_mx(xa[i]);
        //
        DEF.n_plx   [i]= DEF.exp_mx[i]/DEF.one_m_exp_mx[i];
        DEF.chi_x   [i]=-DEF.n_plx [i]/DEF.one_m_exp_mx[i];
        DEF.xi_x    [i]=(1.0+DEF.exp_mx[i])/DEF.one_m_exp_mx[i];
        DEF.dlnxi_dx[i]=-2.0*DEF.exp_mx[i] /one_minus_exp_mx(2.0*xa[i]);
        //
        DEF.Gx[i]=xa[i]*DEF.exp_mx[i]/DEF.one_m_exp_mx[i]/DEF.one_m_exp_mx[i];
        DEF.YSZx[i]=( xa[i]*(1.0+DEF.exp_mx[i])/DEF.one_m_exp_mx[i]-4.0 )*DEF.Gx[i];
        DEF.Hx[i]=Hx_function(xa[i], DEF.one_m_exp_mx[i]);
        DEF.Ex[i]=2.0*xa[i]*DEF.Gx[i]*(DEF.Gx[i]+DEF.YSZx[i]);
    }
    //==============================================================================================

    if(mode<0){ def_run.emission=0; }
    else if(mode==0){ DEF.Gaunt=Gaunt_fac_DC_BR; }
    else if(mode==1){ DEF.Gaunt=Gaunt_fac_DC; }
    else if(mode==2){ DEF.Gaunt=Gaunt_fac_BR; }
    else
    { 
        cerr << " initialze_PDE_def_vars_CKS::Sorry this emission mode does not exist." << endl; 
        exit(0);
    }
    
    return;
}

//==================================================================================================
void initialze_PDE_def_vars_CKS(int mode, 
                                const vector<double> &xa, 
                                vector<double> &ya, 
                                Cosmos &cosm, double zs, double ze, 
                                double nS, double n_run, 
                                double Drho_rho, bool show_mess)
{
    vars_PDE_def *DEF=&def_PDE_thermalization_Vars;

    initialze_PDE_def_vars_CKS(mode, xa, cosm, *DEF, show_mess);   
    
    //==============================================================================================
    // parameters for energy injection
    //==============================================================================================
    DEF->zs=zs;
    DEF->ze=ze;    
    DEF->nS=nS;
    DEF->nrun=n_run;    
    
    //==============================================================================================
    // compute the initial spectrum and temperature
    //==============================================================================================
    double Drho_rho_est=compute_Drho_rho(ze, zs);
    if(Drho_rho==1.0e+300) Drho_rho=Drho_rho_est;
    double Tz=DEF->C->TCMB(zs), Teff=Tz*pow(1.0-Drho_rho, 0.25), Te;
    
    if(rescale_Tg)
    {
        DEF->Tg_fac=Teff/Tz;
        Te=Teff;
    }
    else 
    {
        DEF->Tg_fac=1.0;
        Te=Tz;
    }
    
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
    for(int i=0; i<(int)xa.size(); i++) ya[i]=0.0;
    
    //==============================================================================================
    // update simple functions
    //==============================================================================================
    update_densities(zs, *DEF);        
    update_temperatures(zs, *DEF, Te/Tz/DEF->Tg_fac-1.0);        
    //
    DEF->ye=DEF->Dye=DEF->yg=0.0;
    DEF->yg_temp = DEF->Th_g*DEF->tau_C/(1.0+zs)/DEF->Hz;
    DEF->ye_temp = DEF->rho*DEF->yg_temp;
    DEF->Dye_temp= DEF->Drho*DEF->yg_temp;
    //
    DEF->rho_old=DEF->rho;
    
    //==============================================================================================
    if(show_mess)
    {
        
        cout << "\n initial Tg = " << DEF->Tg  << " Te= " << DEF->Te 
             << " rho= " << DEF->rho << " Drho= " << DEF->Drho
             << " DT_eff/Tz= " << Teff/Tz-1.0 << endl << endl;
    
        wait_f_r();
    }
    
    //==============================================================================================
    // other settings
    //==============================================================================================
    DEF->include_distortion=include_distortion;
    DEF->include_H_DCBR=include_H_DCBR;
    DEF->include_dH_DCBR=include_dH_DCBR;
    
    DEF->rho_pre=-1.0e+300;
    DEF->z_pre=-1.0;
    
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
    
#ifdef OPENMP_ACTIVATED    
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
void add_source_all_terms(double z, const vars_PDE_def &V, 
                          const vector<double> &xi, vector<double> &Di)
{
    double kappa_scatt=-1.0;
    double kappa_emission=-1.0;
    
#ifdef OPENMP_ACTIVATED    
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
        double D_x=kappa_emission*V.K_x[k]/pow(xi[k], 3);
        
        Di[k]+= D_x * V.Sea     * V.Gx[k]   * one_minus_exp_mx(-xi[k]);        
        Di[k]+= D_x * 0.5*V.yg1 * V.YSZx[k] * one_minus_exp_mx(-xi[k]);        
    }       
    
    cout << " SH= " << V.SH << " SE= " << V.SE 
         << " Sea= " << V.Sea << " 0.5 yg1= " << 0.5*V.yg1 
         << " Drho-term= " << V.tau_C/V.Hz/(1.0+z)*V.Drho 
         << " Sac= " << V.Sac << " DThe-term= " << V.tau_C/V.Hz/(1.0+z)*V.Drho*V.Th_g << endl;
    
    return;
}

//==================================================================================================
//
// Define PDE for thermalization problem
//
//==================================================================================================
void def_thermalization_CKS(double z, const vector<double> &xi, 
                            vector<double> &Ai, vector<double> &Bi, 
                            vector<double> &Ci, vector<double> &Di)
{
    //==============================================================================================
    // emission and absorption term only
    //==============================================================================================
    if(def_run.emission && !def_run.escattering) 
        add_photon_emission(z, def_PDE_thermalization_Vars, xi, Ai, Bi, Ci, Di);
    
    //==============================================================================================
    // electron scattering only
    //==============================================================================================
    if(!def_run.emission && def_run.escattering) 
        add_electron_scattering(z, def_PDE_thermalization_Vars, xi, Ai, Bi, Ci, Di);
    
    //==============================================================================================
    // both on emission and absorption and electron scattering
    //==============================================================================================
    if(def_run.emission && def_run.escattering) 
        add_emission_e_scat(z, def_PDE_thermalization_Vars, xi, Ai, Bi, Ci, Di);

    //==============================================================================================
    // source terms of distortions
    //==============================================================================================
    add_source_term_Sac(z, def_PDE_thermalization_Vars, xi, Di);
    //add_source_all_terms(z, def_PDE_thermalization_Vars, xi, Di);
    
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
                      PDE_Stepper_Data &PDE_D,
                      double *f, int col)
{
    vars_PDE_def *DEF=&def_PDE_thermalization_Vars;
    
    //==============================================================================================
    // update time-dependent variables 
    //==============================================================================================
    if(DEF->rho_pre!=1.0+Drho || DEF->z_pre!=z)
    {
        DEF->rho_pre=1.0+Drho;
        DEF->z_pre=z;
        //
        update_densities(z, *DEF);
        update_temperatures(z, *DEF, Drho);
        update_sources(z, *DEF);
        
        //==========================================================================================
        // variables needed to set up PDE part 
        //==========================================================================================
        def_thermalization_CKS(z, xi, PDE_D.Ai, PDE_D.Bi, PDE_D.Ci, PDE_D.Di);
    }
    
    //==============================================================================================
    // reset everything in jacobian mode 
    //==============================================================================================
    if(col!=-1){
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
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
        compute_derivatives(yi, PDE_D.Ai, PDE_D.Bi, PDE_D, PDE_D.dyi, PDE_D.ddyi);
        
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
        for(int i=1; i<(int)xi.size()-1; i++) 
        {
            f[i] =PDE_D.ddyi[i];
            f[i]+=PDE_D.dyi [i];
            f[i]+=PDE_D.Ci  [i]*yi[i];
            f[i]+=PDE_D.Di  [i];
        } 
        
        //==========================================================================================
        // ODE for Drho 
        //==========================================================================================
        def_drho_dz_f(z, xi, yi, *DEF, PDE_D, f[neq-1]);
        
        //==========================================================================================
        // boundary conditions
        //==========================================================================================
        double xlp=xi[0], exp_mx=DEF->exp_mx[0], exp_mxe=exp(-xlp*DEF->phi);
        double y_lower=exp_mxe*one_minus_exp_mx(-xlp*DEF->Dphi)
        /one_minus_exp_mx(xlp)/one_minus_exp_mx(xlp*DEF->phi);
        //
        xlp=xi[xi.size()-1]; exp_mx=DEF->exp_mx[xi.size()-1]; exp_mxe=exp(-xlp*DEF->phi);
        double y_upper=( exp_mxe-exp_mx )/(1.0-exp_mx)/(1.0-exp_mxe);
        
        //==========================================================================================
        // lower bound
        //==========================================================================================
        if(l_bound_D) f[0]=y_lower-yi[0];
            else 
            {
                f[0]=yi[0]*DEF->phi;
                for(int m=0; m<5; m++) f[0]+=PDE_D.LG.dli_dx[0][m]/DEF->xi_x[0]*yi[m];
                    f[0]+=-DEF->Dphi*DEF->dlnxi_dx[0]/2.0;
                    }
        
        //==========================================================================================
        // upper bound
        //==========================================================================================
        int ku=xi.size()-1;
        if(u_bound_D) f[ku]=y_upper-yi[ku];
            else 
            {
                DEF->drho_dy_u=-fac_dphi_phi*DEF->Hz*(1.0+z)/DEF->Th_e/DEF->tau_C*f[neq-1];
                
                f[ku]=yi[ku]*DEF->phi;
                for(int m=0; m<5; m++) f[ku]+=PDE_D.LG.dli_dx[ku][m]/DEF->xi_x[ku]*yi[ku-4+m];
                    
                    f[ku]+=-DEF->Dphi*DEF->dlnxi_dx[ku]/2.0;
                    // use time-derivative of rho to close boundary condition
                    f[ku]+=(DEF->n_plx[ku]+yi[ku])*DEF->phi*DEF->drho_dy_u/xi[ku]/DEF->xi_x[ku];
                    }
    }
    
    //==============================================================================================
    // jacobian evaluation mode
    //==============================================================================================    
    else if(col==0)
    {
        if(l_bound_D) f[0]=-1.0;
            else f[0]=PDE_D.LG.dli_dx[0][0]/DEF->xi_x[0]+DEF->phi;
                
                f[1]=PDE_D.Ai[1]*PDE_D.LG.d2li_d2x[1][0]
                +PDE_D.Bi[1]*PDE_D.LG.dli_dx  [1][0];
                
                f[2]=PDE_D.Ai[2]*PDE_D.LG.d2li_d2x[2][0]
                +PDE_D.Bi[2]*PDE_D.LG.dli_dx  [2][0];
                }
    //==============================================================================================
    else if(1<=col && col<=4)
    {
        if(!l_bound_D) f[0]=PDE_D.LG.dli_dx[0][col]/DEF->xi_x[0];  
            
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
        if(!u_bound_D) f[neq-2]=PDE_D.LG.dli_dx[neq-2][col-(neq-6)]/DEF->xi_x[neq-2];
            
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
            else f[col]=PDE_D.LG.dli_dx[col][4]/DEF->xi_x[col]
                +DEF->phi*(1.0+DEF->drho_dy_u/xi[col]/DEF->xi_x[col]);
                
                f[col-1]=PDE_D.Ai[col-1]*PDE_D.LG.d2li_d2x[col-1][4]
                +PDE_D.Bi[col-1]*PDE_D.LG.dli_dx  [col-1][4];
                f[col-2]=PDE_D.Ai[col-2]*PDE_D.LG.d2li_d2x[col-2][4]
                +PDE_D.Bi[col-2]*PDE_D.LG.dli_dx  [col-2][4];
    }
    //==============================================================================================
    else if(col==neq-1)
    {
        double kap=-DEF->tau_C/(1.0+z)/DEF->Hz;
        
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
        for(int ind=1; ind<neq-2; ind++) // !! do not include boundary terms here !!
        {
            double x2=pow(xi[ind], 2);
            
            if(def_run.escattering)
            {
                f[ind]+=PDE_D.ddyi[ind];
                f[ind]+=4.0/xi[ind]*PDE_D.dyi[ind];
                f[ind]+=DEF->chi_x[ind]*(4.0/xi[ind]-DEF->xi_x[ind]);
                f[ind]*=DEF->Th_g*kap*x2;    
            }
            
            if(def_run.emission)
            {
                //==================================================================================
                // Source term
                //==================================================================================
                double nx=DEF->n_plx[ind]+yi[ind];
                double exp_xe=pow(DEF->exp_mx[ind], -DEF->phi);
                double dF=one_minus_exp_mx(-DEF->Dphi*xi[ind])/DEF->one_m_exp_mx[ind];
                dF+=-yi[ind]*exp_xe*one_minus_exp_mx(DEF->phi*xi[ind]);
                
                //==================================================================================
                // derivative of K_x_p_exp_xe
                //==================================================================================
                double drho=DEF->rho*1.0e-8;
                double exp_mx_phi=pow(DEF->exp_mx[ind], DEF->Tg/(DEF->Te+drho*DEF->Tg));
                //
                double K_x_p=DEF->Gaunt(xi[ind], DEF->exp_mx[ind], exp_mx_phi, 
                                        DEF->Tg, DEF->Te+drho*DEF->Tg, 
                                        DEF->Np, DEF->NHeII, DEF->NHeIII);
                
                exp_mx_phi=pow(DEF->exp_mx[ind], DEF->Tg/(DEF->Te-drho*DEF->Tg));
                //
                double K_x_m=DEF->Gaunt(xi[ind], DEF->exp_mx[ind], exp_mx_phi, 
                                        DEF->Tg, DEF->Te-drho*DEF->Tg, 
                                        DEF->Np, DEF->NHeII, DEF->NHeIII);
                
                double dK_x_drho=(K_x_p-K_x_m)/(2.0*drho);
                
                double dF_drho=dF*dK_x_drho+nx*DEF->K_x[ind]*DEF->phi*DEF->phi*xi[ind]*exp_xe;
                
                dF_drho*=kap/(x2*xi[ind]);
                
                f[ind]+=dF_drho;
            }  
        }        
        
        //==========================================================================================
        // rhoe derivative itself
        //==========================================================================================
        def_d2rho_dz_drho(z, xi,  yi, *DEF, PDE_D, f[neq-1]);
        
        //==========================================================================================
        // boundary terms
        //==========================================================================================
        double exp_mxe=pow(DEF->exp_mx[0], DEF->phi);
        
        if(l_bound_D) f[0]=xi[0]*exp_mxe*pow(DEF->phi/one_minus_exp_mx(xi[0]*DEF->phi), 2);
            else f[0]=DEF->phi*DEF->phi*(DEF->dlnxi_dx[0]/2.0-yi[0]);
                
                int ku=neq-2;
                exp_mxe=pow(DEF->exp_mx[ku], DEF->phi);
                if(u_bound_D) f[ku]=DEF->phi*DEF->phi*xi[ku]*exp_mxe/(1.0-exp_mxe)/(1.0-exp_mxe); 
                    else
                    { 
                        double d2rho_dz_drho=-DEF->Hz*(1.0+z)/DEF->Th_e/DEF->tau_C*f[neq-1];
                        double ff=(d2rho_dz_drho-DEF->phi*DEF->drho_dy_u)*DEF->phi;
                        
                        f[ku]=DEF->phi*DEF->phi*(DEF->dlnxi_dx[ku]/2.0-yi[ku]);
                        // use time-derivative of rho to close boundary condition
                        f[ku]+=fac_dphi_phi*(DEF->n_plx[ku]+yi[ku])*ff/xi[ku]/DEF->xi_x[ku];
                    }
    }
    
    //==============================================================================================
    // include distortions into temperature equation
    //==============================================================================================    
    if(DEF->include_distortion && col!=neq-1 && col!=-1 && col!=0 && col!=neq-2)
    {
        f[neq-1]=pow(xi[col], 4)*(DEF->xi_x[col]-4.0/xi[col]*DEF->rho);
        
        if(DEF->include_H_DCBR)
            f[neq-1]+=-DEF->K_x[col]*one_minus_exp_mx(-DEF->phi*xi[col])/DEF->Th_g;
            
            f[neq-1]*=DEF->kappa_g_h*PDE_D.LG.Int_li[col];
    }
    
    return;
}

void PDE_CODE_def_CKS_I(int neq, double z, 
                        const vector<double> &xi, 
                        vector<double> &yi, 
                        PDE_Stepper_Data &PDE_D,
                        double *f, int col)
{
    vars_PDE_def *DEF=&def_PDE_thermalization_Vars;
    int nPDE=xi.size();
    double Drho=0.0;
    
    //==============================================================================================
    // update time-dependent variables 
    //==============================================================================================
    if(DEF->rho_pre!=1.0+Drho || DEF->z_pre!=z)
    {
        DEF->rho_pre=1.0+Drho;
        DEF->z_pre=z;
        //
        update_densities(z, *DEF);
        update_temperatures(z, *DEF, Drho);
        update_sources(z, *DEF);
        
        //==========================================================================================
        // variables needed to set up PDE part 
        //==========================================================================================
        def_thermalization_CKS(z, xi, PDE_D.Ai, PDE_D.Bi, PDE_D.Ci, PDE_D.Di);
    }
    
    //==============================================================================================
    // reset everything in jacobian mode 
    //==============================================================================================
    if(col!=-1){
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
        for(int i=0; i<neq; i++) f[i]=0.0;
    }
    
    //==============================================================================================
    // f evaluation mode
    //==============================================================================================
    if(col==-1)
    {
        //==========================================================================================
        // PDE 
        //==========================================================================================
        compute_derivatives(yi, PDE_D.Ai, PDE_D.Bi, PDE_D, PDE_D.dyi, PDE_D.ddyi);
        
#ifdef OPENMP_ACTIVATED    
#pragma omp parallel for default(shared)	
#endif	
        for(int i=1; i<nPDE-1; i++) 
        {
            f[i] =PDE_D.ddyi[i];
            f[i]+=PDE_D.dyi [i];
            f[i]+=PDE_D.Ci  [i]*yi[i];
            f[i]+=PDE_D.Di  [i];
        } 
        
        //==========================================================================================
        // ODE for Drho 
        //==========================================================================================
//        f[neq-2]=0.0;
//        f[neq-1]=yi[neq-1]-1.0;

        f[nPDE]=1.0e-30;
        
        //==========================================================================================
        // boundary conditions
        //==========================================================================================
        double xlp=xi[0], exp_mx=DEF->exp_mx[0], exp_mxe=exp(-xlp*DEF->phi);
        double y_lower=exp_mxe*one_minus_exp_mx(-xlp*DEF->Dphi)
                              /one_minus_exp_mx(xlp)/one_minus_exp_mx(xlp*DEF->phi);
        //
        xlp=xi[xi.size()-1]; exp_mx=DEF->exp_mx[xi.size()-1]; exp_mxe=exp(-xlp*DEF->phi);
        double y_upper=( exp_mxe-exp_mx )/(1.0-exp_mx)/(1.0-exp_mxe);
        
        //==========================================================================================
        // lower bound
        //==========================================================================================
        f[0]=y_lower-yi[0];
        
        //==========================================================================================
        // upper bound
        //==========================================================================================
        int ku=xi.size()-1;
        f[ku]=y_upper-yi[ku];
    }

    //==============================================================================================
    // jacobian evaluation mode
    //==============================================================================================    
    else if(col==0)
    {
        f[0]=-1.0;
        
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
    else if(4<col && col<nPDE-5)
    {
        for(int k=col-2; k<=col+2; k++)
            f[k]=PDE_D.Ai[k]*PDE_D.LG.d2li_d2x[k][2-(k-col)]
                +PDE_D.Bi[k]*PDE_D.LG.dli_dx  [k][2-(k-col)];

        f[col]+=PDE_D.Ci[col];
    }
    //==============================================================================================
    else if(nPDE-5<=col && col<=nPDE-2)
    {
        f[nPDE-2]=PDE_D.Ai[nPDE-2]*PDE_D.LG.d2li_d2x[nPDE-2][3-((nPDE-2)-col)]
                 +PDE_D.Bi[nPDE-2]*PDE_D.LG.dli_dx  [nPDE-2][3-((nPDE-2)-col)];
        
        for(int k=col-2; k<=nPDE-3; k++)
        {
            f[k]=PDE_D.Ai[k]*PDE_D.LG.d2li_d2x[k][2-(k-col)]
                +PDE_D.Bi[k]*PDE_D.LG.dli_dx  [k][2-(k-col)];
        }

        f[col]+=PDE_D.Ci[col];
    }
    //==============================================================================================
    else if(col==nPDE-1)
    {
        f[col]=-1.0;
        
        f[col-1]=PDE_D.Ai[col-1]*PDE_D.LG.d2li_d2x[col-1][4]
                +PDE_D.Bi[col-1]*PDE_D.LG.dli_dx  [col-1][4];
        f[col-2]=PDE_D.Ai[col-2]*PDE_D.LG.d2li_d2x[col-2][4]
                +PDE_D.Bi[col-2]*PDE_D.LG.dli_dx  [col-2][4];
    }
    //==============================================================================================
    else if(col==nPDE)
    {
        f[col]=0.0;
    }
    //==============================================================================================
//    else if(col==neq-1)
//    {
//        f[col]=1.0;
//    }
        
    return;
}

//==================================================================================================
//==================================================================================================



