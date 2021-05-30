//==================================================================================================
//
// initialization of frequency grid, memory and PDE variables
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2011
// last modification: June 2011
//
//==================================================================================================

//==================================================================================================
//
// various grids
//
//==================================================================================================
void init_PDE_xarr_log(vector<double> &xarr, double xmin, double xmax, int npts)
{
    xarr.resize(npts, 0.0);
    
    init_xarr(xmin, xmax, &xarr[0], npts, 1, 0);
    
    return;
}

//==================================================================================================
void init_PDE_xarr_log_linear(vector<double> &xarr, double xmin, double xmax, int npts)
{
    xarr.resize(npts, 0.0);
    int npts_up=4*npts/6;
    double x_log_lin=1.0;
    
    cout << " init_PDE_xarr_log_linear:: will use n_log= " << npts-npts_up
         << " grid-points for x= " << xmin << " to " << x_log_lin
         << ".\n The remaining n= " << npts_up
         << " points will be used for x= "<< x_log_lin << " to " << xmax
         << " ( dx = " << (xmax-x_log_lin)/npts_up << " ) " << endl;
    
    init_xarr(xmin, x_log_lin, &xarr[0], npts-npts_up, 1, 0);
    init_xarr(x_log_lin, xmax, &xarr[npts-npts_up-1], npts_up+1, 0, 0);
    
    return;
}

//==================================================================================================
void init_PDE_xarr_log_linear_linear(vector<double> &xarr, double xmin, double xmax, int npts)
{
    xarr.resize(npts, 0.0);
    int npts_low=npts/4;
    int npts_up=npts/4;
    double x_log_lin=0.1;
    double x_lin_lin=15.0;
    
    cout << " init_PDE_xarr_log_linear_linear:: will use n_log= " << npts_low
         << " grid-points for x= " << xmin << " to " << x_log_lin
         << "\n and n= " << npts-npts_low-npts_up
         << " points will be used for x= "<< x_log_lin << " to " << x_lin_lin
         << " in linear scale ( dx = " << (x_lin_lin-x_log_lin)/npts_up << " ) "
         << ".\n The remaining n= " << npts_up
         << " points will be used for x= "<< x_lin_lin << " to " << xmax
         << " ( dx = " << (xmax-x_lin_lin)/npts_up << " ) " << endl;
    
    init_xarr(xmin, x_log_lin, &xarr[0], npts_low, 1, 0);
    init_xarr(x_log_lin, x_lin_lin, &xarr[npts_low-1], npts-npts_low-npts_up, 0, 0);
    init_xarr(x_lin_lin, xmax, &xarr[npts-npts_up-2], npts_up+2, 0, 0);
    
    return;
}

//==================================================================================================
void init_PDE_xarr_log_linear_log(vector<double> &xarr, double xmin, double xmax,
                                  int npts, int HFdens, double x_lin_log=15.0)
{
    int npts_low=npts/4;
    int npts_up=npts/4;
    double x_log_lin=0.1;
    // add points above x=xhigh
    int npHF=(int)(log(xmax/x_lin_log)*HFdens);
    int nptot=npts-npts_up+npHF;
    
    xarr.resize(nptot, 0.0);

    cout << " init_PDE_xarr_log_linear_log:: will use n_log= " << npts_low
         << " grid-points for x= " << xmin << " to " << x_log_lin
         << "\n and n= " << npts-npts_low-npts_up
         << " points will be used for x= "<< x_log_lin << " to " << x_lin_log
         << " in linear scale ( dx = " << (x_lin_log-x_log_lin)/npts_up << " ) "
         << ".\n Additional n= " << npHF
         << " points will be used for x= "<< x_lin_log << " to " << xmax << endl;
    
     // log - linear grid just like it would be in standard case
    init_xarr(xmin, x_log_lin, &xarr[0], npts_low, 1, 0);
    init_xarr(x_log_lin, x_lin_log, &xarr[npts_low-1], npts-npts_low-npts_up, 0, 0);
    // additional points above x_lin_log using log with density
    init_xarr(x_lin_log, xmax, &xarr[npts-npts_up-2], npHF+2, 1, 0);
    
    return;
}

//==================================================================================================
void init_PDE_xarr_log_linear_dens(vector<double> &xarr, double xmin, double xmax, int npts)
{
    xarr.resize(npts, 0.0);
    
    int log_den=300;
    double x_log_lin=10.0;
    int n_log=(log(x_log_lin)-log(xmin))*log_den/log(10.0);
    
    cout << " init_PDE_xarr_log_linear_dens:: will use n_log= " << n_log
         << " grid-points for x= " << xmin << " to " << x_log_lin
         << ".\n The remaining n= " << npts-n_log
         << " points will be used for x= "<< x_log_lin << " to " << xmax << endl;
    
    init_xarr(xmin, x_log_lin, &xarr[0], n_log, 1, 0);
    init_xarr(x_log_lin, xmax, &xarr[n_log-1], npts-n_log+1, 0, 0);
    
    return;
}

//==================================================================================================
void init_PDE_xarr_log_linear_linear_log(vector<double> &xarr, double xmin, double xmax,
                                         int npts, int HFdens)
{
    double xhigh = 150.0; // >15.0
    // standard setup at x<=xhigh
    //init_PDE_xarr_log_linear_linear(xarr, xmin, xhigh, npts);
    init_PDE_xarr_log_linear_log(xarr, xmin, xhigh, npts, 300*max(1.0, sqrt(npts/2000)), 15.0);
    npts=xarr.size();

    // add points above x=xhigh
    int npHF=(int)(log(xmax/xhigh)*HFdens);
    
    if(npHF>0) cout << " adding " << npHF << " points above x=150"
                    << " (dx/x = " << log(xmax/xhigh)/npHF << ")" << endl;
    
    for(int k=0; k<npHF; k++) xarr.push_back(0.0);

    init_xarr(xhigh, xmax, &xarr[npts-1], npHF+1, 1, 0);
    
    return;
}

//==================================================================================================
//
// grid and memory initialization
//
//==================================================================================================
void init_PDE_memory_and_grid_log(vars_PDE_def &V, const inputs_Solve_PDE &inp)
{
    int npts=inp.npts;
    double xmin=inp.xmin, xmax=inp.xmax;
    vector<double> xa(npts);

    init_PDE_xarr_log(xa, xmin, xmax, npts);

    //==============================================================
    // allocate solution memory
    //==============================================================
    V.init(xa);

    return;
}

void init_PDE_memory_and_grid(vars_PDE_def &V, const inputs_Solve_PDE &inp)
{    
    int npts=inp.npts, HFdens=inp.def_PDE_vars.HFdens;
    double xmin=inp.xmin, xmax=inp.xmax;
    vector<double> xa(npts);

    //==============================================================
    // prepare grid
    //==============================================================
    if(xmax>150.0 && inp.def_PDE_vars.include_photon_injection_decay)
        init_PDE_xarr_log_linear_linear_log(xa, xmin, xmax, npts, HFdens);
    else
    {
        //wait_f_r("here");
        //init_PDE_xarr_log(xa, xmin, xmax, npts);
        //init_PDE_xarr_log_linear_dens(xa, xmin, xmax, npts);
        //init_PDE_xarr_log_linear(xa, xmin, xmax, npts);
        //init_PDE_xarr_log_linear_linear(xa, xmin, xmax, npts);
        init_PDE_xarr_log_linear_log(xa, xmin, xmax, npts, 300, 15.0);
    }
    
    //==============================================================
    // allocate solution memory
    //==============================================================
    V.init(xa);

    return;
}

//==================================================================================================
void init_PDE_memory_and_grid_phot_inj(vars_PDE_def &V, const inputs_Solve_PDE &inp)
{
    int npts=inp.npts;
    double xmin=inp.xmin, xmax=inp.xmax, x0=inp.def_PDE_vars.xinj;
    vector<double> xa(npts);

    //==============================================================
    // prepare grid without line
    //==============================================================
    int n_line=500; // TODO: this setup is buggy
    init_PDE_xarr_log_linear_linear(xa, xmin, xmax, npts-n_line);
    //init_PDE_xarr_log(xa, xmin, xmax, npts-n_line);
    //init_PDE_xarr_log_linear(xa, xmin, xmax, npts-n_line);
    //init_PDE_xarr_log(xa, xmin, xmax, npts);

    //==============================================================
    // add grid points around line
    //==============================================================
    vector<double> xline(n_line);
    init_xarr(max(xmin, x0/2.0), min(xmax, x0*2.0), &xline[0], n_line, 0, 0);

    vector<double>::iterator it = xa.begin();
    for(int k=0, j=0; k<npts-1; k++)
    {
        if(xa[k]==xline[j])
            xa.insert(it+k+1, xline[j++]*(1.0+1.0e-14));
        
        if(xa[k]<xline[j] && xa[k+1]>xline[j])
            xa.insert(it+k+1, xline[j++]);

        it = xa.begin();
    }
    
    //==============================================================
    // allocate solution memory
    //==============================================================
    V.init(xa);

    return;
}

//==================================================================================================
//
// functions to setup PDE-Solver
//
//==================================================================================================
double eps_fac_abs=1.0e-10;
double abs_DI_Jy_sr=1.0e-5;

double rel_tol=5.0e-4, abs_tol_min=1.0e-15;

//==================================================================================================
void update_errors_Lyc(Cosmos &cosm, double z, int nx, ODE_solver_accuracies &tols)
{
    tols.abs[nx+1]=max(rel_tol*cosm.X1s(z)/10.0, 1.0e-10);
    tols.abs[nx+2]=max(rel_tol*cosm.XHeI1s(z)/10.0, 1.0e-10);
    tols.abs[nx+3]=max(rel_tol*cosm.XHeII1s(z)/10.0, 1.0e-14); // late time needs ~1.0e-14

    return;
}

//==================================================================================================
void init_ODE_Solver(double z,
                     const vars_PDE_def &V,
                     ODE_solver_Solution &Sz,
                     ODE_solver_accuracies &tols)
{
    int nx =V.nx;
    int neq=V.nx+V.nODE;
    
    Sz.allocate_memory(neq);
    tols.allocate_memory(neq);

    //==============================================================================================
    // set initial solution
    //==============================================================================================
    Sz.z=z;
    for(int i=0; i<nx; i++) Sz.y[i]=V.Dnx[i]; // initialize spectrum
    Sz.y[nx]=V.Drho;                          // initialize electron temperature

    if(V.nODE>1){                             // initialize extra equations (if activated)
        Sz.y[nx+1]=V.XHI;
        Sz.y[nx+2]=V.XHeI;
        Sz.y[nx+3]=V.XHeII;
    }

    //==============================================================================================
    // error settings
    //==============================================================================================
    for(int i=0; i<nx; i++)
    {
        double x=V.x[i];
        tols.rel[i]=rel_tol;

        // absolute errors
        if(x<40.0) tols.abs[i]=max(eps_fac_abs*nbb_func(x), Sz.y[i]*tols.rel[i]/10.0);
        else tols.abs[i]=abs_DI_Jy_sr/(270.0e+6*pow(x, 3));

        // set minimal absolute error
        tols.abs[i]=max(tols.abs[i], abs_tol_min);
    }

    // Te and other ODEs
    for(int i=nx; i<neq; i++) tols.rel[i]=rel_tol/2.0;

    tols.abs[nx]=1.0e-12;
    if(V.nODE>1) update_errors_Lyc(*V.cosm, z, nx, tols);

    return;
}

//==================================================================================================
void initialize_all(double Drho_rho, int hmode,
                    const inputs_def_PDE &startup,
                    const inputs_Solve_PDE &inp,
                    Cosmos &cosm,
                    ODE_PDE_info &ASD,
                    ODE_solver_Solution &Sz,
                    ODE_solver_accuracies &tols,
                    ODE_Solver_data &ODE_Solver_info)
{
    double zs=inp.zs, ze=inp.ze;
    void (*fcn)(int *neq, double *z, double *y, double *f, int col, void *p)=NULL;

    ASD.V.nODE=1+(startup.initial.evolve_Xe ? 3 : 0); // add three equations [HI, HeI and HeII]

    if(ASD.mode=="PDE")
    {
        fcn=fcn_jac_PDE;

        if(hmode!=9) init_PDE_memory_and_grid(ASD.V, inp);
        else init_PDE_memory_and_grid_phot_inj(ASD.V, inp);
    }
    else if(ASD.mode=="exact" || ASD.mode=="exact-Msc" || ASD.mode=="SS_C")
    {
        fcn=fcn_jac_CSpack;

        init_PDE_memory_and_grid_log(ASD.V, inp);

        // overwrite integral weights
        Integral_weights(ASD.V.x, ASD.V.Int_w);
//        //Integral_weights_logx(ASD.V.x, ASD.V.Int_w);
        initialze_PDE_Integral_weights(ASD.V, ASD.V.x, ASD.V.Int_w);

        ASD.SD.init(ASD.V.x, ASD.mode, "CSpack");
        ASD.SD.prepare_Msc(cosm.ThetaCMB(ze), cosm.ThetaCMB(zs), ASD.V.Int_w);

        // no need to consider buffer area
        ASD.V.runflags.indbuf_low=ASD.V.runflags.indbuf_high=0;
    }
    else throw_error("initialize_all", "no valid mode chosen", 3);

    //==============================================================================================
    // Setup initial variables for PDE setup routines + set the initial spectrum.
    // The initial spectrum depends on the chosen runmode (pass on through ASD.V).
    //==============================================================================================
    ASD.V.init(zs, ze, cosm, startup, Drho_rho, 0, 1);
    ASD.V.initialize_x_vars(1);
    ASD.V.initialize_distortion();

    //==============================================================================================
    // Setup local ODE solver
    //==============================================================================================
    init_ODE_Solver(zs, ASD.V, Sz, tols);

    ODE_Solver_info.p=&ASD;
    ODE_Solver_info.LA_solver="Gaussian";
    //ODE_Solver_info.LA_solver="BICG";
    //ODE_Solver_info.LA_solver="Gaussian-GSL";
    //ODE_Solver_info.check_Jacobian(zs, 1.0e-4);
    //RP.num_jac_PDE=0;

    if(ASD.mode=="PDE") ASD.V.neq=ASD.V.nx+ASD.V.nODE;
    else if(ASD.mode=="exact" || ASD.mode=="SS_C")
    { ASD.V.nODE+=ASD.V.nx; ASD.V.neq=ASD.V.nODE; }

    ODE_Solver_set_up_solution_and_memory(Sz, tols, ODE_Solver_info, fcn, inp.RP.num_jac_PDE);

    return;
}
//==================================================================================================
void update_errors_Lyc_all(const vector<double> &xa,
                           const vector<double> &ya,
                           double z, double Tg, Cosmos &cosm,
                           ODE_solver_accuracies &tols,
                           ODE_Solver_data &ODE_Solver_info)
{
    int nx=xa.size();
    update_errors_Lyc(cosm, z, nx, tols);

    using namespace add_Lyc_absorption_functions;
    double xHI  =nu_ion_Lyc_HI()*const_h/const_kB/Tg;
    double xHeI =nu_ion_Lyc_HeI()*const_h/const_kB/Tg;
    double xHeII=nu_ion_Lyc_HeII()*const_h/const_kB/Tg;
    double down_factor=2.0, up_factor=10.0;
    double precision_fac=5.0;

    for(int i=0; i<(int)xa.size(); i++)
    {
        // absolute error around injection region
        if(xa[i]>xHI/down_factor && xa[i]<xHI*up_factor)
        {
            tols.abs[i]=fabs(ya[i])*tols.rel[i]/precision_fac;
        }

        // absolute error around injection region
        else if(xa[i]>xHeI/down_factor && xa[i]<xHeI*up_factor)
        {
            tols.abs[i]=fabs(ya[i])*tols.rel[i]/precision_fac;
        }

        // absolute error around injection region
        else if(xa[i]>xHeII/down_factor && xa[i]<xHeII*up_factor)
        {
            tols.abs[i]=fabs(ya[i])*tols.rel[i]/precision_fac;
        }

        // set minimal absolute error
        else tols.abs[i]=max(tols.abs[i], abs_tol_min);
        
        // set absolutely minimal absolute error for sanity
        tols.abs[i]=max(tols.abs[i], 1.0e-40);
    }

    ODE_Solver_set_errors(tols, ODE_Solver_info);

    return;
}

//==================================================================================================
void update_errors_photon_inject(const vector<double> &xa,
                                 const vector<double> &ya,
                                 double z, double xinj,
                                 ODE_solver_accuracies &tols,
                                 ODE_Solver_data &ODE_Solver_info)
{
    double xav=xinj/(1.0+z), Syinj=0.0;
    double up_down_factor=5.0;
    
    for(int i=0; i<(int)xa.size(); i++)
    {
        tols.rel[i]=rel_tol;

        // absolute errors starting point
        if(xa[i]<40.0) tols.abs[i]=max(eps_fac_abs*nbb_func(xa[i]), ya[i]*tols.rel[i]/10.0);
        else tols.abs[i]=abs_DI_Jy_sr/(270.0e+6*pow(xa[i], 3));
        
        // absolute error around injection region
        if(xa[i]>xav/up_down_factor && xa[i]<xav*up_down_factor)
        {
            Syinj=fabs(ya[i])*pow(xa[i], 3);
            tols.abs[i]=Syinj/pow(xa[i], 3)*tols.rel[i]/10.0;
        }
        // absolute error above injection region
        else if(xa[i]>=xav*up_down_factor && Syinj!=0.0)
            tols.abs[i]=Syinj/pow(xa[i], 3)*tols.rel[i]/10.0;

        // set minimal absolute error
        tols.abs[i]=max(tols.abs[i], abs_tol_min);
    }

    ODE_Solver_set_errors(tols, ODE_Solver_info);

    return;
}

//==================================================================================================
//
// load energy injection history given by dQ/dz/rho_g; The file is assume to have two columns (z, X)
//
//==================================================================================================
int load_energy_injection_history(string filename)
{
    ifstream ifile;
    ifile.open(filename.c_str());
    if(!ifile) throw_error("load_energy_injection_history", "file " + filename + " was not found");
    
    double dum;
    vector<double> z, X;
    
    while(ifile)
    {
        ifile >> dum;
        z.push_back(dum);
        ifile >> dum;
        X.push_back(dum);
    }
    
    ifile.close();
    
    int nxi=z.size()-2;
    cout << " Loaded dQ/dz at " << nxi << " points\n" << endl;
    
    return calc_spline_coeffies_JC(nxi, &z[0], &X[0], "dQ/dz/rho_g");
}

//==================================================================================================
//==================================================================================================
