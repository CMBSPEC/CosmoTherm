//==================================================================================================================================
// routines to account for corrections to electron scattering coming from the Doppler Kernel
//==================================================================================================================================
double dmax_kernel=sqrt(-log(1.0e-12));

//==================================================================================================================================
//
// pointer to chosen kernel
//
//==================================================================================================================================
//double (*P_Kernel)(double nu, double nup, double Th_e)=PK_Kernel;
//double (*P_Kernel)(double nu, double nup, double Th_e)=P0_Kernel;
//double (*P_Kernel)(double nu, double nup, double Th_e)=P0_Kernel_AliHaimoud;
double (*P_Kernel)(double nu, double nup, double Th_e)=P_Compton;

//==================================================================================================================================
//
// compute kernel integral over dx for given ix in xarr; Here polynomial interpolation is used for the integrals
//
//==================================================================================================================================
int Kernel_polint_npol=6; // number of points used in interpolation

struct Parameters_for_Kernel_integral
{
    int np, istart;
    vector<double> xarr;
    vector<double> yarr;
    double x2nu, nuc, xc, Tm, Th_e, Dnxc;
};

//==================================================================================================================================
// integrand
//==================================================================================================================================
double dKernel_func_polint(double x, void *p)
{ 
    Parameters_for_Kernel_integral *V=((Parameters_for_Kernel_integral *) p);   
    
    if(x<= V->xarr[0] || x>= V->xarr[V->np-1] ) return 0.0;
    
    double Dnx, dummy;
    polint_JC(&V->xarr[0], &V->yarr[0], V->np, x, V->istart, Kernel_polint_npol, &Dnx, &dummy);
    
    double nup=V->x2nu*x;
    double npl_xc=nbb_func(V->xc), npl_x=nbb_func(x);
    double Dxe=Kernel_deltaxe(V->nuc, nup, V->Tm);
    double P=P_Kernel(V->nuc, nup, V->Th_e);
    P-=PK_Kernel(V->nuc, nup, V->Th_e);
    
    double D0=exp(Dxe)*Dnx - V->Dnxc;                    // distortion terms
    //double D1=(exp(Dxe-x+V->xc)-1.0)*npl_xc*(1.0+npl_x); // pure blackbody terms
    //double D2=(exp(Dxe)-1.0)*(npl_xc*Dnx+npl_x*V->Dnxc); // induced terms (linear order)
    double D1=-one_minus_exp_mx(-Dxe+x-V->xc)*npl_xc*(1.0+npl_x); // pure blackbody terms
    double D2=-one_minus_exp_mx(-Dxe)*(npl_xc*Dnx+npl_x*V->Dnxc); // induced terms (linear order)
    
    return P*(D0 + D1 + D2);
}

//==================================================================================================================================
// flip region nup<nu0 to region nup>=nu0
//==================================================================================================================================
double dKernel_func_polint_sym(double dx, void *p)
{ 
    Parameters_for_Kernel_integral *V=((Parameters_for_Kernel_integral *) p);    
    return dKernel_func_polint(V->xc+dx, p)+dKernel_func_polint(V->xc-dx, p);
}

//==================================================================================================================================
double compute_kernel_Integral_polint(int ix,
                                      const vars_PDE_def &V,
                                      const vector<double> &xi, 
                                      const vector<double> &yi)
{
    int np=xi.size(), ndx=2.0*dmax_kernel, iK=ix; // ~ 20.0
    if(iK==1) iK++;
    if(iK==np-2) iK--;
    
    Parameters_for_Kernel_integral Vars;
    Vars.x2nu=V.Tg/const_h_kb;
    Vars.istart=0;
    Vars.xc  =xi[ix];
    Vars.nuc =xi[ix]*Vars.x2nu; Vars.Dnxc=yi[ix];
    Vars.Tm=V.Te; Vars.Th_e=V.Th_e;
    Vars.xarr=xi; Vars.yarr=yi; Vars.np=np;
    void *params=&Vars;
    
    double epsrel=1.0e-6, epsabs=1.0e-60*V.Th_e;
    double dx=sqrt(V.Th_e);                        // typical Dnu/nu for line broadening
    double dx1=min(xi[np-1]-xi[ix], xi[ix]-xi[0]);
    double dxa=min(dx1, xi[ix]*dx*ndx);
    double r=Integrate_using_Patterson_adaptive(0.0, dxa, epsrel, epsabs, dKernel_func_polint_sym, params);
    r+=Integrate_using_Patterson_adaptive(dxa, xi[ix]*dx*ndx, epsrel, epsabs, dKernel_func_polint_sym, params);

    return r*Vars.x2nu/V.Th_e;                     // confirmed normalization of kernel == 1 with this transformation
}

//==================================================================================================================================
//
// routines to account for corrections to electron scattering using Kernel
//
//==================================================================================================================================
void electron_kernel_corr_func(double z,
                               const vars_PDE_def &V,
                               const vector<double> &xi, const vector<double> &yi,
                               double xKmin, double xKmax,
                               vector<double> &corr_v)
{
    double kappa_electron_sc=-V.tau_C/V.Hz/(1.0+z)*V.Th_e;
    
    corr_v[0]=corr_v[xi.size()-1]=0.0;
    for(int k=1; k<(int)xi.size()-1; k++)
        if(xi[k]>xKmin && xi[k]<xKmax)
            corr_v[k]=kappa_electron_sc*compute_kernel_Integral_polint(k, V, xi, yi);
    
    return;
}

//==================================================================================================================================
//==================================================================================================================================
