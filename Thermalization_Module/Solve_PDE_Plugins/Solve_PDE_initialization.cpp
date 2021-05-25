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
void init_PDE_memory_and_grid(Solution_Data &Sol, const inputs_Solve_PDE &inp)
{    
    int npts=inp.npts, HFdens=inp.def_PDE_vars.HFdens;
    double xmin=inp.xmin, xmax=inp.xmax;

    //==============================================================
    // prepare grid
    //==============================================================
    if(xmax>150.0 && inp.def_PDE_vars.include_photon_injection_decay)
        init_PDE_xarr_log_linear_linear_log(Sol.xarr, xmin, xmax, npts, HFdens);
    else
    {
        //wait_f_r("here");
        //init_PDE_xarr_log(Sol.xarr, xmin, xmax, npts);
        //init_PDE_xarr_log_linear_dens(Sol.xarr, xmin, xmax, npts);
        //init_PDE_xarr_log_linear(Sol.xarr, xmin, xmax, npts);
        //init_PDE_xarr_log_linear_linear(Sol.xarr, xmin, xmax, npts);
        init_PDE_xarr_log_linear_log(Sol.xarr, xmin, xmax, npts, 300, 15.0);
    }
    
    //==============================================================
    // allocate memory
    //==============================================================
    Sol.nx=(int)Sol.xarr.size();
    Sol.yarr.resize(Sol.nx, 1.0e-300);

    // find index with x~10 and x~5
    Sol.find_frequency_indices_i10_i5();

    return;
}

//==================================================================================================
void init_PDE_memory_and_grid_phot_inj(Solution_Data &Sol, const inputs_Solve_PDE &inp)
{
    int npts=inp.npts;
    double xmin=inp.xmin, xmax=inp.xmax, x0=inp.def_PDE_vars.xinj;
    
    //==============================================================
    // prepare grid without line
    //==============================================================
    int n_line=500; // TODO: this setup is buggy
    init_PDE_xarr_log_linear_linear(Sol.xarr, xmin, xmax, npts-n_line);
    //init_PDE_xarr_log(Sol.xarr, xmin, xmax, npts-n_line);
    //init_PDE_xarr_log_linear(Sol.xarr, xmin, xmax, npts-n_line);
    //init_PDE_xarr_log(Sol.xarr, xmin, xmax, npts);

    //==============================================================
    // add grid points around line
    //==============================================================
    vector<double> xline(n_line);
    init_xarr(max(xmin, x0/2.0), min(xmax, x0*2.0), &xline[0], n_line, 0, 0);

    vector<double>::iterator it = Sol.xarr.begin();
    for(int k=0, j=0; k<npts-1; k++)
    {
        if(Sol.xarr[k]==xline[j])
            Sol.xarr.insert(it+k+1, xline[j++]*(1.0+1.0e-14));
        
        if(Sol.xarr[k]<xline[j] && Sol.xarr[k+1]>xline[j])
            Sol.xarr.insert(it+k+1, xline[j++]);

        it = Sol.xarr.begin();
    }
    
    //==============================================================
    // allocate memory
    //==============================================================
    Sol.nx=(int)Sol.xarr.size();
    Sol.yarr.resize(Sol.nx, 1.0e-300);

    // find index with x~10 and x~5
    Sol.find_frequency_indices_i10_i5();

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
void init_ODE_Solver(int nODE, double z,
                     ODE_PDE_info &ASD,
                     ODE_solver_Solution &Sz,
                     ODE_solver_accuracies &tols)
{
    int nx =ASD.Sol_D.nx;
    int neq=nx+nODE;
    
    Sz.allocate_memory(neq);
    tols.allocate_memory(neq);

    //==============================================================================================
    // set initial solution
    //==============================================================================================
    Sz.z=z;
    for(int i=0; i<nx; i++) Sz.y[i]=ASD.Sol_D.yarr[i]; // initialize spectrum
    Sz.y[nx]=ASD.V.Get_Drhoe();                        // initialize electron temperature

    if(nODE>1){                                        // initialize extra equations (if activated)
        Sz.y[nx+1]=ASD.V.cosm->X1s(z);
        Sz.y[nx+2]=ASD.V.cosm->XHeI1s(z);
        Sz.y[nx+3]=ASD.V.cosm->XHeII1s(z);
    }

    //==============================================================================================
    // error settings
    //==============================================================================================
    for(int i=0; i<nx; i++)
    {
        double x=ASD.Sol_D.xarr[i];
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
    if(nODE>1) update_errors_Lyc(*ASD.V.cosm, z, nx, tols);

    return;
}

//==================================================================================================
void update_errors_Lyc_all(const vector<double> &xa,
                           double Tg, Cosmos &cosm, double z,
                           const ODE_solver_Solution &Sz,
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
            tols.abs[i]=fabs(Sz.y[i])*tols.rel[i]/precision_fac;
        }

        // absolute error around injection region
        else if(xa[i]>xHeI/down_factor && xa[i]<xHeI*up_factor)
        {
            tols.abs[i]=fabs(Sz.y[i])*tols.rel[i]/precision_fac;
        }

        // absolute error around injection region
        else if(xa[i]>xHeII/down_factor && xa[i]<xHeII*up_factor)
        {
            tols.abs[i]=fabs(Sz.y[i])*tols.rel[i]/precision_fac;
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
void update_errors_photon_inject(const vector<double> &xarr, double xinj,
                                 const ODE_solver_Solution &Sz,
                                 ODE_solver_accuracies &tols,
                                 ODE_Solver_data &ODE_Solver_info)
{
    double xav=xinj/(1.0+Sz.z), Syinj=0.0;
    double up_down_factor=5.0;
    
    for(int i=0; i<(int)xarr.size(); i++)
    {
        tols.rel[i]=rel_tol;

        // absolute errors starting point
        if(xarr[i]<40.0) tols.abs[i]=max(eps_fac_abs*nbb_func(xarr[i]), Sz.y[i]*tols.rel[i]/10.0);
        else tols.abs[i]=abs_DI_Jy_sr/(270.0e+6*pow(xarr[i], 3));
        
        // absolute error around injection region
        if(xarr[i]>xav/up_down_factor && xarr[i]<xav*up_down_factor)
        {
            Syinj=fabs(Sz.y[i])*pow(xarr[i], 3);
            tols.abs[i]=Syinj/pow(xarr[i], 3)*tols.rel[i]/10.0;
        }
        // absolute error above injection region
        else if(xarr[i]>=xav*up_down_factor && Syinj!=0.0)
            tols.abs[i]=Syinj/pow(xarr[i], 3)*tols.rel[i]/10.0;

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
