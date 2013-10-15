//==================================================================================================
//
// initialize the grid for computation
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2011
// last modification: June 2011
//
//==================================================================================================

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
//==================================================================================================
