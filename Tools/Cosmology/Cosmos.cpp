//========================================================================================
// Author: Jens Chluba (May 2003), CITA, University of Toronto
// All rights reserved.
//
// The dated notes below are a hand-picked highlight list, not a full history, and they
// stop in 2020. For the complete and up-to-date record of who changed what and when,
// use `git log Tools/Cosmology/Cosmos.cpp`.
//========================================================================================
// 03.03.2020: setup with Recfast++ v2.2 added. Functionality more limited though [JC]
// 19.05.2018: updated Recfast++ part with better parameter control [JC]
// 09.02.2018: initialization parameters now passed on as structure [JC]
// 10.01.2018: added DTe-function for high redshifts
// 04.12.2017: restructured Saha solution parts
// 16.05.2017: added sigT(z) to explicitly account for variations of fundamental constants
// 06.05.2017: added several useful cosmology functions [JC & Luke Hart]
// 22.07.2015: fixed Saha populations for helium (not used before...)
// 20.10.2014: added y-parameter of photon and electron temperature
// 18.06.2012: added possibility to set Hubble factor using external function pointer
// 08.06.2012: added possibility to load Hubble factor from some external table
// 15.10.2011: added simple routines needed to describe acoustic damping of modes
// 28.05.2008: set fac_mHemH in physical_consts.h to account for helium mass not being 4*mH (Wong et al 2008); only recombination-relevant variables changed

#include <iostream>
#include <iomanip>
#include <string>
#include <fstream>
#include <cmath>
#include <stdlib.h>

#include "Cosmos.h"
#include "Recfast++.h"
#include "Atom.h"
#include "cosmology.Recfast.h"
#include "physical_consts.h"
#include "routines.h"
#include "Integration_routines.h"
#include "Photoionization_cross_section.h"

using namespace std;

//========================================================================================
// pointer for GSL integrals (avoid type-casting)
//----------------------------------------------------------------------------------------
// Comment [JC]: this is treadsafe if the cosmology object is created in serial or
// the function 'int recombination_history(...)' is only used in serial mode.
// Sadly, because of the GSL lib dependence the cosmology object is not threadsafe overall
//========================================================================================
Cosmos *GSL_cosmosptr=NULL;

//========================================================================================
// level of communication
//========================================================================================
const int Cosmos_mess_flag=0;

//========================================================================================
// photo-ionization cross-sections
//========================================================================================
//Photoionization_Lyc LycHI(0);
Photoionization_cross_section_SH LycHI(1, 0, 1, 1.0);
Photoionization_cross_section_SH LycHeII(1, 0, 2, const_malpha_mp);

//========================================================================================
//
// Class Hubble
//
//========================================================================================

//========================================================================================
// Konstructors and Destructors
//
// A Hubble can hold an H(z) in one of two ways, tracked by two flags:
//   loaded  -> true once an H(z) has been supplied (either way below)
//   pointer -> true if that H(z) is a function pointer; false if it is a stored table
// There are three constructors, one per way of starting off:
//========================================================================================

// (1) empty: nothing supplied yet. Cosmos uses its own standard formula until one of the
//     init() calls below is made.
Hubble :: Hubble(){ loaded=pointer=0; mem_index_Hz=-10; ext_Hptr=NULL; }

// (2) from a table of (z, Hz) values: init() builds a spline through them (see below)
Hubble :: Hubble(const vector<double> &z, const vector<double> &Hz)
{
    loaded=pointer=0; mem_index_Hz=-10; ext_Hptr=NULL;
    init(z, Hz);
}

// (3) from a function pointer: H(z) is computed by calling the user's function directly
Hubble :: Hubble(double (*Hptr)(const double *))
{
    loaded=pointer=1; mem_index_Hz=-10; ext_Hptr=Hptr;
}

// free the spline (if we built one) when the object goes away
Hubble :: ~Hubble(){ if(loaded) clear(); }

//========================================================================================
// Store a table of (z, Hz) as a spline in log-log space, so H(z) can be read back later
// by interpolation. The input table may be ordered either way in z, so both cases are
// handled; zmin/zmax record the range the table covers (used by check_limits below).
//========================================================================================
void Hubble :: init(const double *z, const double *Hz, const int nz)
{
    vector<double> lz(nz), lHz(nz);

    // check ordering
    if(z[0]<z[1])
    {
        if(z[0]==0) lz[0]=log(1.0e-10);
        else lz[0]=log(z[0]);

        zmin=exp(lz[0]);
        zmax=z[nz-1];

        for(int k=1; k<nz; k++)
        {
            lz[k]=log(z[k]);
            lHz[k]=log(Hz[k]);
        }
    }
    else
    {
        if(z[nz-1]==0) lz[0]=log(1.0e-10);
        else lz[0]=log(z[nz-1]);

        zmin=exp(lz[0]);
        zmax=z[0];

        for(int k=1; k<nz; k++)
        {
            lz[k]=log(z[nz-1-k]);
            lHz[k]=log(Hz[nz-1-k]);
        }
    }

    if(mem_index_Hz==-10)
        mem_index_Hz=calc_spline_coeffies_JC(nz, &lz[0], &lHz[0], "Hubble:: Hz");

    else update_spline_coeffies_JC(mem_index_Hz, nz, &lz[0], &lHz[0], "Hubble:: Hz");

    loaded=1;
    lz.clear();
    lHz.clear();

    return;
}

void Hubble :: init(const vector<double> &z, const vector<double> &Hz)
{
    int nz=z.size();

    init(&z[0], &Hz[0], nz);

    return;
}

void Hubble :: init(double (*Hptr)(const double *))
{
    loaded=pointer=1; ext_Hptr=Hptr;
    return;
}

//========================================================================================
void Hubble :: clear()
{
    if(mem_index_Hz!=-10) free_spline_JC(mem_index_Hz);
    loaded=pointer=0;
    mem_index_Hz=-10;
    ext_Hptr=NULL;

    return;
}

// Can this Hubble give a usable H(z) at this redshift?
//  - function pointer: always yes (it works at any z)
//  - stored table:     only inside the z-range the table actually covers
//  - nothing supplied: no
// Cosmos::H() calls this first and only uses H() below when it returns true, so the
// standard formula is used whenever we cannot (or should not) use the supplied H(z).
bool Hubble :: check_limits(double z)
{
    if(pointer) return 1;
    else if(loaded==1 && z>zmin && z<zmax) return 1;

    return 0;
}

//========================================================================================
double Hubble :: H(double z)
{
    if(pointer) return ext_Hptr(&z);
    else if(loaded) return exp(calc_spline_JC(log(z), mem_index_Hz, " Hubble:: H(z)"));

    cerr << " Hubble:: Hubble was not initialized " << endl;

    return 0;
}
//========================================================================================



//========================================================================================
//
// Class Cosmos
//
//========================================================================================

//========================================================================================
// Konstructors and Destructors
//========================================================================================
void Cosmos :: init(const Cosmos_parameters &pars)
{
    h100=pars.h100; T_CMB0=pars.T0; Y_p=pars.Yp; Nnu=pars.Nnu;

    O_m=pars.Omega_m; O_b=pars.Omega_b; O_L=pars.Omega_L, O_k=pars.Omega_k;
    Fb=pars.Fb; sigma_b=pars.sigma_b;
    Saha_recombination=pars.Saha_recombination;

    //====================================================================================
    // compute Omega_L assuming Omega_tot=1.0 if requested
    //====================================================================================
    if(O_L<=0.0) O_L=1.0-O_m-O_k-calc_Orel(T_CMB0, Nnu, h100);

    set_initials(Nnu);

    //====================================================================================
    // for Xe-spline interpolations...
    //====================================================================================
    calc_dependent_consts();

    splines_are_charged=0;

    //RF_hPlanck  =6.62606876E-34;      // Planck's constant [Js]
    //RF_kBoltz   =1.3806503E-23;       // Boltzman's constant [J/K]
    //RF_mElect   =9.10938188E-31;      // Electron mass [kg]
    RF_hPlanck  =const_h*1.0e-7;      // Planck's constant [Js]
    RF_kBoltz   =const_kB_J;          // Boltzman's constant [J/K]
    RF_mElect   =const_me_gr*1.0e-3;  // Electron mass [kg]

    //====================================================================================
    // to set default model for varying consts [JC]
    //====================================================================================
    reset_sigT_function();

    // Recfast++ cosmology
    CosmoRF.Yp=Y_p; CosmoRF.T0=T_CMB0; CosmoRF.h100=h100; CosmoRF.Neff=Nnu;
    CosmoRF.Omega_m=O_m; CosmoRF.Omega_b=O_b; CosmoRF.Omega_k=O_k; CosmoRF.Omega_L=O_L;
    CosmoRF.Fb=Fb; CosmoRF.sigma_b=sigma_b;

    // Recfast++ recombination settings
    RecRF=pars.Rec;
    // overwrite a few settings
    RecRF.verbosity=Cosmos_mess_flag;
    RecRF.npts=n_Xe; RecRF.zstart=zsRe; RecRF.zend=0.0;

    return;
}

void Cosmos :: init_Hubble(const vector<double> &z, const vector<double> &Hz)
{
    loaded_Hz.init(z, Hz);

    return;
}

void Cosmos :: init_Hubble(const double *z, const double *Hz, const int nz)
{
    loaded_Hz.init(z, Hz, nz);

    return;
}

void Cosmos :: init_Hubble(double (* Hptr)(const double *))
{
    loaded_Hz.init(Hptr);

    return;
}

//========================================================================================
Cosmos :: Cosmos(){ splines_are_charged=0; reset_sigT_function(); }
Cosmos :: Cosmos(const Cosmos_parameters &pars)
{
    splines_are_charged=0;
    init(pars);
}

Cosmos :: ~Cosmos()
{
    clear_splines();
    clear_Hubble();
}

//========================================================================================
// private functions
//========================================================================================
void Cosmos :: set_initials(double Nnuval)
{
    g_rel=1.0+Nnuval*(7.0/8.0)*pow(4.0/11.0, 4.0/3.0);

    // parameters for recombination history
    n_Xe=6000;
    zsRe=2.5e+4;

    return;
}

void Cosmos :: init_splines()
{
    calc_coeff_X_spline(n_Xe, zsRe, 0.0);
    splines_are_charged=1;

    return;
}

void Cosmos :: calc_dependent_consts()                      // dependent constants
{
    h2=h100*h100; H0=100.0*h100*(1.0e+3*1.0e+2)/const_Mpc;  // H = h *100 * km/s/Mpc
                                                            //   = h *100 * 10^5  cm/s/Mpc
    // T in units of 2.7K , Theta = kB T_CMB0 / (me c^2)
    T27=T_CMB0/2.7; Theta_CMB0=TtoTheta(T_CMB0); Theta27=T27;

    //critical density
    rho_c=3.0*pow(H0, 2)/(8.0*PI*const_G);                  //  1.87882e-29 h2    g cm^-3

    //photon energy density
    rho_g=PI*PI/15.0*const_kB*T_CMB0                        //  4.47378e-34 T27^4 g cm^-3
          *pow(const_kB*T_CMB0/(const_hbar*const_cl), 3)/pow(const_cl, 2);

    //in unit of electron mass
    rho_g_gr=rho_g/const_me_gr; // me cm^-3

    // Omega photons and relativistic contributions
    O_g=rho_g/rho_c; O_gh2=O_g*h2;
    O_rel=O_g*g_rel; O_relh2=O_rel*h2;
    // matter contributions
    O_mh2=O_m*h2; O_bh2=O_b*h2;
    z_eq=O_mh2/O_relh2 -1.0;                     //  4.199628e+4/g_rel*pow(T27,-4)*O_mh2;
    // total and curvature
    O_T=O_m+O_L+O_k+O_rel;
    O_Th2=O_T*h2; O_Lh2=O_L*h2;
    O_kh2=O_k*h2;

    //====================================================================================
    // 28.05.2008
    // we changed the definition of Nb to Nb=rho_b/mH, where mH is the neutral HI mass
    //====================================================================================
    Nb0=O_b*rho_c/const_mH_gr;                   //  1.123xxe-5 cm^-3

    // save time of equality
    t_eq=this->t(z_eq);
    
    return;
}

//========================================================================================
double Hfunction(double z)
{
    // failsafe [added 15.03.2021, JC]
    if(GSL_cosmosptr==NULL) throw_error("Hfunction", "Hubble pointer not set", 1);

    return GSL_cosmosptr->H(z);
}

int Cosmos :: recombination_history(int nzpts, double zstart, double zend,
                                    RFSolution &RFSol)
{
    RecPars Rec=RecRF;
    Rec.npts=nzpts; Rec.zstart=zstart; Rec.zend=zend;

    if(Cosmos_mess_flag>=2)
    {
        cout << "\n Cosmos :: recombination_history: " << endl;
        cout << " running recombination_history with the following parameters: " << endl;

        cout << " zs: " << Rec.zstart << "\t ze: " << Rec.zend
             << "\t nzpts: " << nzpts << endl;
        cout << " Y_p: " << Y_p << "\t TCMB: " << T_CMB0 << endl;
        cout << " Omega_m: " << O_m << "\t Omega_b: " << O_b
             << "\n Omega_L: " << O_L << "\t Omega_k: " << O_k << endl;
        cout << " Omega_gamma h2: " << O_gh2 << "\t Omega_rel h2: " << O_relh2
             << " Nnu= " << Nnu << endl;
        cout << " Hubble constant in units of 100 km s-1 Mpc-1: " << h100 << endl;
        cout << " Fudge factor for H recombination: " << Rec.F << endl;
        cout << " DM-annihilation " << Rec.f_ann << endl;
        cout << " Chluba & Thomas correction function: " << Rec.include_CF << endl;
        cout << " Fb = " << CosmoRF.Fb << " sigma_b = " << CosmoRF.sigma_b << endl;
    }

    // call with hubble function of cosmology object!
    GSL_cosmosptr=this;
    Recfastpp_Cosmology::set_H_pointer(Hfunction);

    if(Saha_recombination) Xe_frac_Saha(CosmoRF, Rec, RFSol);
    else Xe_frac(CosmoRF, Rec, RFSol);

    Recfastpp_Cosmology::reset_H_pointer();
    GSL_cosmosptr=NULL;

    return 0;
}

//========================================================================================
// Baryon density and Hydrogen density
//========================================================================================
double Cosmos :: Nb(double z){ return Nb0*pow(1.0+z,3)*Fb; }
double Cosmos :: NH(double z){ return (1.0-Y_p)*Nb(z); }

//========================================================================================
int Cosmos :: set_spline(int &memindex, int M,
                         const vector<double> &zGSL,
                         const vector<double> &YGSL,
                         string tag, bool preserve_shape)
{
    tag="Cosmos :: calc_coeff_X_spline: " + tag;

    if(!splines_are_charged)
        memindex=calc_spline_coeffies_JC(M, &zGSL[0], &YGSL[0], tag, preserve_shape);
    else
        update_spline_coeffies_JC(memindex, M, &zGSL[0], &YGSL[0], tag, preserve_shape);

    return 0;
}

//========================================================================================
int Cosmos :: calc_coeff_X_spline(int M, double zstart, double zend)
{
    RFSolution RFSol;
    vector<double> zGSL(M), YGSL(M);

    if(Cosmos_mess_flag>=1)
        cout << "\n Cosmos::calc_coeff_X_spline:"
             << "\n calculating coeffients for X spline interpolation..." << endl;

    //====================================================================================
    // here arrays are filled with values
    //====================================================================================
    recombination_history(M, zstart, zend, RFSol);

    //====================================================================================
    // resort zarray and Xe array so that ordering is zarray[0]<zarray[1]< ...
    //====================================================================================
    for(int j=0, i=M-1; i>=0; i--, j++)
    {
        zGSL[j]=RFSol.za[i];
        YGSL[j]=log(RFSol.Xe[i]);
    }

    set_spline(memindex_Xe, M, zGSL, YGSL, "Xe");

    //====================================================================================
    // dXe
    //====================================================================================
    for(int j=0, i=M-1; i>=0; i--, j++) YGSL[j]=RFSol.dXe[i];

    set_spline(memindex_dXe, M, zGSL, YGSL, "dXe");

    //====================================================================================
    // XH1s
    //====================================================================================
    for(int j=0, i=M-1; i>=0; i--, j++) YGSL[j]=log(RFSol.XHI[i]);

    // Complete reionization drops neutral fractions abruptly to the 1e-30
    // floor. A natural cubic spline of their logarithms can overshoot above
    // unity nearby, producing negative electron densities in the PDE solver.
    // Preserve the table's local bounds instead of clipping evaluated values.
    const bool complete_reionization = RecRF.reion_model==3;
    set_spline(memindex_XHI, M, zGSL, YGSL, "XHI", complete_reionization);

    //====================================================================================
    // dXH1s
    //====================================================================================
    for(int j=0, i=M-1; i>=0; i--, j++) YGSL[j]=RFSol.dXHI[i];

    set_spline(memindex_dXHI, M, zGSL, YGSL, "dXHI");

    //====================================================================================
    // rho=Te/Tg
    //====================================================================================
    for(int j=0, i=M-1; i>=0; i--, j++) YGSL[j]=RFSol.TM[i]/TCMB(RFSol.za[i]);
    set_spline(memindex_rho, M, zGSL, YGSL, "rho");

    //====================================================================================
    // XHeI
    //====================================================================================
    for(int j=0, i=M-1; i>=0; i--, j++) YGSL[j]=log(RFSol.XHeI[i]);

    set_spline(memindex_XHeI, M, zGSL, YGSL, "XHeI", complete_reionization);

    //====================================================================================
    // XHeII
    //====================================================================================
    for(int j=0, i=M-1; i>=0; i--, j++) YGSL[j]=log(max(RFSol.XHeII[i], 1.0e-40));

    set_spline(memindex_XHeII, M, zGSL, YGSL, "XHeII");

    //====================================================================================
    // clean up
    //====================================================================================
    zGSL.clear(); YGSL.clear();

    splines_are_charged=1;

    return 0;
}

//========================================================================================
// local spline-functions
//========================================================================================
void Cosmos :: check_splines()
{
    if(splines_are_charged) return;
    else throw_error("Cosmos::check_splines", "recombination splines are not set.", 1);
}

void Cosmos :: clear_splines()
{
    if(splines_are_charged) return;

    free_spline_JC(memindex_Xe); free_spline_JC(memindex_dXe);
    free_spline_JC(memindex_XHI); free_spline_JC(memindex_dXHI);
    free_spline_JC(memindex_XHeI); free_spline_JC(memindex_XHeII);
    free_spline_JC(memindex_rho);
}

double Cosmos :: calc_spline(double z, int memindex)
{
    check_splines();
    return calc_spline_JC(z, memindex, " Cosmos::calc_spline ");
}
double Cosmos :: calc_spline_log(double z, int memindex)
{
    check_splines();
    return exp(calc_spline_JC(z, memindex, " Cosmos::calc_spline_log "));
}

//========================================================================================
// public functions
//========================================================================================
void Cosmos :: display_cosmology()
{
    cout << "\n*----------------------------------------------"
         << "--------------------------------------------*" << endl;
    cout << "* Cosmos :: These are the most important cosmological"
         << " parameters used in this computation: *" << endl;
    cout << "*------------------------------------------------"
         << "------------------------------------------*\n" << endl;

    cout << " Y_p: " << Y_p << "\t\t fHe: " << fHe() << "\t\t TCMB: " << T_CMB0 << endl;
    cout << " Omega_m   : " << O_m   << "\t Omega_b   : " << O_b
         << "\t Omega_L   : " << O_L   << "\t Omega_k   : " << O_k << endl;
    cout << " Omega_m h2: " << O_mh2 << "\t Omega_b h2: " << O_bh2
         << "\t Omega_L h2: " << O_Lh2 << "\t Omega_k h2: " << O_kh2 << endl;
    cout << " Omega_gamma   : " << O_g << "\t Omega_rel   : " << O_rel << endl;
    cout << " Omega_gamma h2: " << O_gh2 << "\t Omega_rel h2: " << O_relh2
         << "\t Nnu= " << Nnu << endl;
    cout << " Hubble constant in units of 100 km s^-1 Mpc^-1: " << h100
         << " 1Mpc= " << const_Mpc << " cm " << endl;
    cout << " radiation-matter equality redshift z_eq: " << z_eq << endl;
    cout << " Fb = " << Fb << " sigma_b = " << sigma_b << endl;
    if(Saha_recombination) cout << " Will use Saha recombination history " << endl;

    //CosmoRF.show();
    //RecRF.show();
    
    cout << "\n*----------------------------------------------"
         << "--------------------------------------------*" << endl;
    cout << "*------------------------------------------------"
         << "------------------------------------------*\n" << endl;

    return;
}

//========================================================================================
void Cosmos :: dump_cosmology(string filename)
{
    ofstream f;
    f.open(filename.c_str());
    f.precision(8);

    f << " Y_p: " << Y_p << "\t fHe: " << fHe() << "\t TCMB: " << T_CMB0 << endl;
    f << " Omega_m   : " << O_m   << "\t Omega_b   : " << O_b
      << "\t Omega_L   : " << O_L   << "\t Omega_k   : " << O_k << endl;
    f << " Omega_m h2: " << O_mh2 << "\t Omega_b h2: " << O_bh2
      << "\t Omega_L h2: " << O_Lh2 << "\t Omega_k h2: " << O_kh2 << endl;
    f << " Omega_gamma h2: " << O_gh2 << "\t Omega_rel h2: " << O_relh2
      << "\t Nnu= " << Nnu << endl;
    f << " Hubble constant in units of 100 km s^-1 Mpc^-1: " << h100
      << " 1Mpc= " << const_Mpc << " cm " << endl;
    f << " radiation-matter equality redshift z_eq: " << z_eq << endl;

    f.close();

    return;
}

//========================================================================================
// Hubble-function
//========================================================================================
double Cosmos :: H(double z)
{
    if(loaded_Hz.check_limits(z)) return loaded_Hz.H(z);

    //====================================================================================
    // This is equivalent with Seager 2000 ApJSS 128
    // return H0*sqrt(O_L+zp1*zp1*(O_k+zp1*O_m*(1.0+zp1/(1.0+z_eq))));
    // (Seager 2000 ApJSS 128)
    //====================================================================================
    double zp1=1.0+z;
    return H0*sqrt(O_L+zp1*zp1*(O_k+zp1*(O_m+O_rel*zp1)));
}

//========================================================================================
// cosmological time
//========================================================================================
double dtdz_GSL(double logz, void *p)
{
    Cosmos *c =(Cosmos *) p;
    double zz=exp(logz);
    return -zz*c->dt_dz(zz-1.0);
}

double Cosmos :: t(double z)
{
    double epsInt=1.0e-12, epsabs=0.0, a=log(1.0+z), b=log(1.0+1.0e+15), r=0.0;
    void *p=this;

    r=Integrate_gk_GSL(6, a, b, epsInt, epsabs, dtdz_GSL, p);

    return r;
}

//========================================================================================
// conversion of time to z
//========================================================================================
struct Search_Data_time_to_z{ double val; Cosmos *c; };

double func_compute_time2z(double *l1z, void *p)
{
    Search_Data_time_to_z *d=((Search_Data_time_to_z *)p);
    double z1=exp(*l1z);
    return d->c->t(z1-1.0)/d->val-1.0;
}

double Cosmos :: t_to_z(double t)
{
    if(t>=Cosmos::t(0.0)) return 0.0;

    Search_Data_time_to_z d={t, this};
    double lz1=log(1.0), lz2=log(1.0+1.0e+15), lzacc=1.0e-8;
    void *p=&d;

    return exp(find_root_brent(func_compute_time2z, p, lz1, lz2, lzacc, "t_to_z"))-1.0;
}

//========================================================================================
// Spitzer formula
//========================================================================================
double Cosmos :: t_ep(double z)
{
    return t_eg(z)*sqrt(PI/2.0)*const_mp/(20.0*const_me)*(1.0-Y_p/2.0)
                  /(1.0-Y_p)*pow(TCMB(z)*(1.0+const_me/const_mp), 1.5);
}

//========================================================================================
// integrals over Hubble; Integral^zh_z (1+z)^pow |dt_dz| dz
//========================================================================================
struct Integral_Info{ Cosmos *c; double var; };

double dE_GSL(double logz, void *p)
{
    Integral_Info *d =(Integral_Info *) p;
    double z1=exp(logz);
    return -z1*pow(z1, d->var)*d->c->dt_dz(z1-1.0);
}

double Cosmos :: E_Int(double zh, double z, double pow)
{
    Integral_Info V; V.c=this; V.var=pow;
    double epsInt=1.0e-12, epsabs=0.0, a=log(z+1.0), b=log(zh+1.0);
    void *p=&V;

    return Integrate_gk_GSL(6, a, b, epsInt, epsabs, dE_GSL, p);
}

//========================================================================================
// Saha equations and solutions [restructured Dec 2017, JC]
// main assumption: only ground-state is signifantly populated
//========================================================================================
double Cosmos :: SahaBoltz_HeIII(double T, double fE, double fm)
{
    // HeII ionization energy in [J] --> nu = 1.315817072 10^16 Hz
    //double RF_EionHeII =8.7186944e-18;
    double RF_EionHeII =4.0*const_EH_inf_ergs*1.0e-7/(1.0+const_me_malp);

    double c1 = 2.0*PI*RF_mElect*fm/(1.0+const_me_malp)*RF_kBoltz*T/(RF_hPlanck*RF_hPlanck);
    double NHm3=NH(Ttoz(T))*1.0e+6;
    double g = pow(c1, 1.5)*exp(-RF_EionHeII*fE/(RF_kBoltz*T))/NHm3, d=1.0+fHe()-g;
    double Xe= 0.5*(d + sqrt(d*d + 4.0*g*(1.0+2.0*fHe())));

    return Xe;
}

double Cosmos :: SahaBoltz_HeII(double T, double fE, double fm)
{
    double RF_EionHeI  =3.93933e-18;         // HeI ionization energy in [J]

    double c1 = 2.0*PI*RF_mElect*fm/(1.0+const_me_malp)*RF_kBoltz*T/(RF_hPlanck*RF_hPlanck);
    double NHm3=NH(Ttoz(T))*1.0e+6;
    double g = 4.0*pow(c1, 1.5)*exp(-RF_EionHeI*fE/(RF_kBoltz*T))/NHm3, d=1.0-g;
    double Xe= 0.5*(d + sqrt(d*d + 4.0*g*(1.0+fHe())));

    return Xe;
}

//========================================================================================
// these solutions just assume that Xe is given
//========================================================================================
double Cosmos :: SahaBoltz_HeII1s(double T, double fE, double fm)
{
    double RF_EionHeI  =3.93933e-18;         // HeI ionization energy in [J]
    double RF_EionHeII =4.0*const_EH_inf_ergs*1.0e-7/(1.0+const_me_malp);

    double c1 = 2.0*PI*RF_mElect*fm/(1.0+const_me_malp)*RF_kBoltz*T/(RF_hPlanck*RF_hPlanck);
    double NHm3=NH(Ttoz(T))*1.0e+6;
    double gHeI  = 4.0*pow(c1, 1.5)*exp(-RF_EionHeI *fE/(RF_kBoltz*T))/NHm3;
    double gHeII =     pow(c1, 1.5)*exp(-RF_EionHeII*fE/(RF_kBoltz*T))/NHm3;
    double Xe=Xe_Seager(Ttoz(T));
    double XHeI1s=fHe()*gHeI*Xe/(gHeI*(Xe+gHeII)+Xe*Xe);

    return XHeI1s;
}

double Cosmos :: SahaBoltz_HeI1s(double T, double fE, double fm)
{
    double RF_EionHeI  =3.93933e-18;         // HeI ionization energy in [J]
    double RF_EionHeII =4.0*const_EH_inf_ergs*1.0e-7/(1.0+const_me_malp);

    double c1 = 2.0*PI*RF_mElect*fm/(1.0+const_me_malp)*RF_kBoltz*T/(RF_hPlanck*RF_hPlanck);
    double NHm3=NH(Ttoz(T))*1.0e+6;
    double gHeI  = 4.0*pow(c1, 1.5)*exp(-RF_EionHeI *fE/(RF_kBoltz*T))/NHm3;
    double gHeII =     pow(c1, 1.5)*exp(-RF_EionHeII*fE/(RF_kBoltz*T))/NHm3;
    double Xe=Xe_Seager(Ttoz(T));
    double XHeI1s=fHe()*Xe*Xe/(gHeI*(Xe+gHeII)+Xe*Xe);

    return XHeI1s;
}

double Cosmos :: SahaBoltz_HI1s(double T, double fE, double fm)
{
    // HI ionization energy in [J]
    //double RF_EionHI   =2.17869e-18;
    double RF_EionHI   =const_EH_inf_ergs*1.0e-7/(1.0+const_me_mp);

    double c1 = 2.0*PI*RF_mElect*fm/(1.0+const_me_mp)*RF_kBoltz*T/(RF_hPlanck*RF_hPlanck);
    double NHm3=NH(Ttoz(T))*1.0e+6;
    double g = pow(c1, 1.5)*exp(-RF_EionHI*fE/(RF_kBoltz*T))/NHm3;
    double Xe=Xe_Seager(Ttoz(T));
    double X1s=Xe/(Xe+g);

    return X1s;
}

//========================================================================================
// correction to Saha problem:
// full equation: Xe == gH/(gH+Xe) + fHe*gHeI*(2.0*gHeII+Xe)/(gHeI*(gHeII+Xe)+Xe*Xe)
// zeroth order solution is given by Seager solution. Then correction is obtained here
//========================================================================================
double Cosmos :: XeSaha_corr(double z, double fE, double fm)
{
    if(z<3000.0) return 0.0;

    double T=TCMB(z);
    double RF_EionHI   =const_EH_inf_ergs*1.0e-7/(1.0+const_me_mp);
    double RF_EionHeI  =3.93933e-18;         // HeI ionization energy in [J]
    double RF_EionHeII =4.0*const_EH_inf_ergs*1.0e-7/(1.0+const_me_malp);

    double c1 = 2.0*PI*RF_mElect*fm*RF_kBoltz*T/(RF_hPlanck*RF_hPlanck);
    double NHm3=NH(z)*1.0e+6;

    double gHI   =     pow(c1/(1.0+const_me_mp  ), 1.5)*exp(-RF_EionHI  *fE/(RF_kBoltz*T))/NHm3;
    double gHeI  = 4.0*pow(c1/(1.0+const_me_malp), 1.5)*exp(-RF_EionHeI *fE/(RF_kBoltz*T))/NHm3;
    double gHeII =     pow(c1/(1.0+const_me_malp), 1.5)*exp(-RF_EionHeII*fE/(RF_kBoltz*T))/NHm3;

    double Xe=Xe_Seager(z);  // this is Xe^(0)

    // compute correction terms
    double h1=gHI/(gHI+Xe);
    double h2=fHe()*gHeI*(2.0*gHeII+Xe)/(gHeI*(gHeII+Xe)+Xe*Xe);
    double D1=Xe-h1-h2;

    double g1=h1/(gHI+Xe);
    double g2=fHe()*gHeI*(gHeI*gHeII+(4.0*gHeII+Xe)*Xe)/pow(gHeI*(gHeII+Xe)+Xe*Xe, 2);

    return D1*(1.0-(g1+g2)*(1.0-(g1+g2)));
}

//========================================================================================
double Cosmos :: XHeII1s(double z)
{
    if(z>=3500.0) return SahaBoltz_HeII1s(TCMB(z));
    return calc_spline_log(z, memindex_XHeII);
}

double Cosmos :: XHeI1s(double z)
{
    if(z>=3500.0) return SahaBoltz_HeI1s(TCMB(z));
    return calc_spline_log(z, memindex_XHeI);
}

double Cosmos :: X1s(double z)
{
    if(z>=3500.0) return SahaBoltz_HI1s(TCMB(z));
    return calc_spline_log(z, memindex_XHI);
}

//========================================================================================
// helium nuclei (assumption: only ground-state is significantly populated)
//========================================================================================
double Cosmos :: NHeIII(double z)
// BUG fixed 15.03.2021: real density was (badly) misestimated [JC]
//{ return max(fHe()-XHeI1s(z)-XHeII1s(z)*NH(z), 1.0e-20*NH(z)); }
{ return max(fHe()-XHeI1s(z)-XHeII1s(z), 1.0e-20)*NH(z); }

double Cosmos :: NHeII(double z){ return XHeII1s(z)*NH(z); }
double Cosmos :: NHeI(double z){ return XHeI1s(z)*NH(z); }

//========================================================================================
// compute Recfast++ system with a given initial solution at low z
//========================================================================================
int Cosmos :: recombine_using_Recfast_system(int nzpts, double zi, double ze,
                                             double fDM, RFSolution &RFSol)
{
    RecPars Rec=RecRF;
    Rec.npts=nzpts; Rec.zstart=zi; Rec.zend=ze;
    Rec.f_ann=fDM;
    Rec.include_CF=0;

    if(Cosmos_mess_flag>=2)
    {
        cout << "\n Cosmos :: recombination_history: " << endl;
        cout << " running recombination_history with the following parameters: " << endl;

        cout << " zs: " << Rec.zstart << "\t ze: " << Rec.zend
             << "\t nzpts: " << nzpts << endl;
        cout << " Y_p: " << Y_p << "\t TCMB: " << T_CMB0 << endl;
        cout << " Omega_m: " << O_m << "\t Omega_b: " << O_b
             << "\n Omega_L: " << O_L << "\t Omega_k: " << O_k << endl;
        cout << " Omega_gamma h2: " << O_gh2 << "\t Omega_rel h2: " << O_relh2
             << " Nnu= " << Nnu << endl;
        cout << " Hubble constant in units of 100 km s-1 Mpc-1: " << h100 << endl;
        cout << " Fudge factor for H recombination: " << Rec.F << endl;
        cout << " DM-annihilation " << Rec.f_ann << endl;

        cout << "\n and initial values "
             << RFSol.XHI[0] << " " << RFSol.XHII[0] << " "
             << RFSol.XHeI[0] << " " << RFSol.XHeII[0] << " " << RFSol.XHeIII[0] << " "
             << RFSol.Xe[0] << " " << RFSol.TM[0] << endl << endl;
    }

    // call with hubble function of cosmology object!
    GSL_cosmosptr=this;
    Recfastpp_Cosmology::set_H_pointer(Hfunction);

    Xe_frac_rescaled(CosmoRF, Rec, RFSol);

    Recfastpp_Cosmology::reset_H_pointer();
    GSL_cosmosptr=NULL;

    return 0;
}

//====================================================================================
// functions to compute energy release caused by acoustic damping (added 15.10.2011)
//====================================================================================
double dr_s_GSL(double logz, void *p)
{
    Cosmos *c =(Cosmos *) p;
    double z1=exp(logz), z=z1-1.0;
    return z1*const_cl/c->H(z)*c->c_s(z);
}

double Cosmos :: r_s(double z) // 'sound horizon'
{
    double epsInt=1.0e-7, epsabs=0.0, a=log(z+1.0), b=log(1.0e+16);
    void *p=this;

    return Integrate_using_Patterson_adaptive(a, b, epsInt, epsabs, dr_s_GSL, p);
}

//====================================================================================
double dk_D_GSL(double logz, Cosmos *c, double eff_fact_pol)
{
    double z1=exp(logz), z=z1-1.0;
    double R=c->R_bg(z);
    double tau_d=c->dtau_deta(z);
    return z1*const_cl/c->H(z)/(6.0*(1.0+R))*(R*R/(1.0+R)+eff_fact_pol)/tau_d;
}


double dk_D_GSL(double logz, void *p)
{
    // 8.0/9.0 without polarization effects
    return dk_D_GSL(logz, (Cosmos *) p, 16.0/15.0);
}

double Cosmos :: k_D(double z) // 'damping wavenumber'
{
    double epsInt=1.0e-7, epsabs=0.0, a=log(z+1.0), b=log(1.0e+16), r=0.0;
    void *p=this;

    r=Integrate_using_Patterson_adaptive(a, b, epsInt, epsabs, dk_D_GSL, p);

    return sqrt(1.0/r);
}

double dk_D_nopol_GSL(double logz, void *p)
{
    // no polarization effects
    return dk_D_GSL(logz, (Cosmos *) p, 8.0/9.0);
}

double Cosmos :: k_D_nopol(double z) // 'damping wavenumber'
{
    double epsInt=1.0e-7, epsabs=0.0, a=log(z+1.0), b=log(1.0e+16), r=0.0;
    void *p=this;

    r=Integrate_using_Patterson_adaptive(a, b, epsInt, epsabs, dk_D_nopol_GSL, p);

    return sqrt(1.0/r);
}

//====================================================================================
double dk_lambda_GSL(double logz, void *p)
{
    Cosmos *c =(Cosmos *) p;
    double z1=exp(logz), z=z1-1.0;
    double tau_d=c->dtau_deta(z);
    //double R=c->R_bg(z);
    //if(z>3000) return z1*const_cl/c->H(z)/tau_d*R/(1.0+R); // == int dt / Ne sigT a^2 x R/(1+R)
    return z1*const_cl/c->H(z)/tau_d;           // == int dt / Ne sigT a^2
}

double Cosmos :: k_lambda(double z) // 'damping wavenumber' for magnetic stuff
{
    double epsInt=1.0e-7, epsabs=0.0, a=log(z+1.0), b=log(1.0e+16), r=0.0;
    void *p=this;

    r=Integrate_using_Patterson_adaptive(a, b, epsInt, epsabs, dk_lambda_GSL, p);

    return sqrt(1.0/r);
}

//====================================================================================
double Cosmos :: dkm2_D_deta(double z) // eta-derivative of 1/kD^2
{
    double R=R_bg(z);
    double tau_d=dtau_deta(z);
    double eff_fact_pol=16.0/15.0; // 8.0/9.0 without polarization effects

    return 1.0/(6.0*(1.0+R))*(R*R/(1.0+R)+eff_fact_pol)/tau_d;
}

double Cosmos :: dkm2_D_dz(double z) // z-derivative of 1/kD^2
{
    double R=R_bg(z);
    double tau_d=dtau_deta(z);
    double eff_fact_pol=16.0/15.0; // 8.0/9.0 without polarization effects

    return const_cl/H(z)/(6.0*(1.0+R))*(R*R/(1.0+R)+eff_fact_pol)/tau_d;
}

//====================================================================================
// 'sound speed' of baryons
//====================================================================================
double Cosmos :: dTe_dz(double z)
{
    double dz=z*1.0e-6;
    return ( Te(z+dz)-Te(z-dz) )/(2.0*dz);
}

double Cosmos :: c_sb(double z)
{
    double Xev=Xe_Seager(z);   // Xe_b --> Xe_Seager, JC Dec 2017
    double mu_mol=const_mp_gr/(1.0-Y_p)/(1.0+fHe()+Xev);
    double Tb=Te(z);
    double cs2=const_kB*Tb/(const_cl*const_cl)/mu_mol;

    cs2*=1.0+z/Tb/3.0*dTe_dz(z);  // Ma & Bertschinger 1995
//    cs2*=1.0;                     // Lewis 2007 (10.1103/PhysRevD.76.063001), with Delta_Tg ~ 0
//    cs2*=5.0/3.0;
//    cout << " Cosmos :: c_sb " << 1.0+z/Tb/3.0*dTe_dz(z) << " " << z/Tb/3.0*dTe_dz(z) << endl;

    return sqrt(cs2);
}

double Cosmos :: k_eq()
{
    // k_eq=(2 Om H0^2 a0/aeq)^0.5
    double a0_aeq=Get_O_m()/Get_O_r()-1.0;

    return sqrt(2.0*Get_O_m()*a0_aeq)*Get_H0()/const_cl;
}

//========================================================================================
// y-parameters
//========================================================================================
double dy_gamma_GSL(double logz, void *p)
{
    Cosmos *c =(Cosmos *) p;
    double z1=exp(logz), z=z1-1.0;
    double dtau_dt=1.0/c->t_eg(z);
    double Thg=c->ThetaCMB(z);
    return -z1*Thg*dtau_dt*c->dt_dz(z);
}

double Cosmos :: y_gamma(double zlow, double zup)
{
    double epsInt=1.0e-5, epsabs=0.0, a=log(zlow+1.0), b=log(zup+1.0);
    void *p=this;

    return Integrate_gk_GSL(6, a, b, epsInt, epsabs, dy_gamma_GSL, p);
}

double dy_elect_GSL(double logz, void *p)
{
    Cosmos *c =(Cosmos *) p;
    double z1=exp(logz), z=z1-1.0;
    double dtau_dt=1.0/c->t_eg(z);
    double The=c->ThetaCMB(z)*c->Te_Tg(z);
    return -z1*The*dtau_dt*c->dt_dz(z);
}

double Cosmos :: y_elect(double zlow, double zup)
{
    double epsInt=1.0e-5, epsabs=0.0, a=log(zlow+1.0), b=log(zup+1.0);
    void *p=this;

    return Integrate_gk_GSL(6, a, b, epsInt, epsabs, dy_elect_GSL, p);
}

//========================================================================================
// y-parameter has certain value
//========================================================================================
struct Search_Data{ double z, x, val; Cosmos *c; };

double func_compute_y(double *lz, void *p)
{
    Search_Data *d=((Search_Data *)p);
    double z=exp(*lz);
    double G=d->c->y_gamma(0.0, z)/d->val;

    return G-1.0;
}

double Cosmos :: compute_z_for_given_y(double y_val)
{
    Search_Data d={0, 0, y_val, this};
    void *p=&d;
    double lz1=log(1.0), lz2=log(1.0e+6), lzacc=1.0e-8;
    return exp(find_root_brent(func_compute_y, p, lz1, lz2, lzacc,
                               "compute_z_for_given_y"));
}

//========================================================================================
// free-free optical depth
//========================================================================================
double dtau_ff_GSL(double logz, void *p)
{
    Integral_Info *d =(Integral_Info *) p;
    double z=exp(logz)-1.0;
    double x=d->var;

    double Thg=d->c->ThetaCMB(z);
    double Np=d->c->Np(z), NHeII=d->c->NHeII(z), NHeIII=d->c->NHeIII(z);
    double gff=( x<0.37 ? sqrt(3.0)/PI*log(2.25/x) : 1.0);
    double KBR=const_alpha/TWOPI*pow(const_lambdac, 3)/sqrt(3.0*TWOPI)/pow(Thg, 3.5)*gff*(Np+NHeII+4.0*NHeIII);
    double dtau_dt=1.0/d->c->t_eg(z);

    return -(1.0+z)*dtau_dt*d->c->dt_dz(z)*KBR*(1.0-exp(-x))/pow(x, 3);
}

double dtau_ff_GSL_e(double logz, void *p)
{
    Integral_Info *d =(Integral_Info *) p;
    double z=exp(logz)-1.0;
    double x=d->var;

    double Thg=d->c->ThetaCMB(z);
    double The=Thg*d->c->Te_Tg(z);
    double Np=d->c->Np(z), NHeII=d->c->NHeII(z), NHeIII=d->c->NHeIII(z);
    //double yg=d->c->y_gamma(z, glob_ygzs);
    //double xe=x*Thg/The*exp(yg);
    double xe=x*Thg/The;

    //if(z<=10.0){ Np=Ne=d->c->NH(z); The=d->c->ThetaCMB(3600.0); }

    //double gff=( xe<0.37 ? sqrt(3.0)/PI*log( 2.25/xe ) : 1.0);                    // Hu1995
    double gff=1.0+log(1.0+exp(sqrt(3.0)/PI*( log(2.25/xe)+0.5*log(The) )+1.425));  // Draine 2011
    //double gff2=1.0+log(1.0+exp(sqrt(3.0)/PI*( log(1.125/xe)+0.5*log(The) )+1.425));// Draine 2011
    //double gffN=(Np+NHeII)*gff+4.0*NHeIII*gff2;

    double KBR=const_alpha/TWOPI*pow(const_lambdac, 3)/sqrt(3.0*TWOPI)/pow(The, 3.5)*gff*(Np+NHeII+4.0*NHeIII);
    //double KBR=const_alpha/TWOPI*pow(const_lambdac, 3)/sqrt(3.0*TWOPI)/pow(The, 3.5)*gffN;
    double dtau_dt=1.0/d->c->t_eg(z);

    //return -(1.0+z)*dtau_dt*d->c->dt_dz(z)*KBR/pow(xe, 2);
    return -(1.0+z)*dtau_dt*d->c->dt_dz(z)*KBR*(1.0-exp(-xe))/pow(xe, 3);
}

double Cosmos :: tau_ff(double x, double z)
{
    Integral_Info V; V.c=this; V.var=x;
    double epsInt=1.0e-4, epsabs=0.0, a=log(1.0), b=log(z+1.0);
    void *p=&V;

    return Integrate_gk_GSL(6, a, b, epsInt, epsabs, dtau_ff_GSL_e, p);
}

//========================================================================================
// Ly-c absorption
//========================================================================================
struct Data_for_Integral
{
    double z, nu_z;
    double (*sigma)(double nu);
    double (*nu_ion)();
    double (*Ni)(double z, Cosmos &cosm);
    Cosmos *cosm;
};

//========================================================================================
double N1sHI_Lyc(double z, Cosmos &cosm)
{ return cosm.N1s(z); }

double N1sHeI_Lyc(double z, Cosmos &cosm)
{ return cosm.NHeI1s(z); }

double N1sHeII_Lyc(double z, Cosmos &cosm)
{ return cosm.NHeII1s(z); }

//========================================================================================
double sigma_Lyc_HI(double nu){ return LycHI.sig_phot_ion(nu); }
double nu_ion_Lyc_HI(){ return LycHI.Get_nu_ionization(); }

double sigma_Lyc_HeI(double nu){ return LycHI.sig_phot_ion(nu*13.6/24.6); }
double nu_ion_Lyc_HeI(){ return 24.6/13.6*LycHI.Get_nu_ionization(); }

double sigma_Lyc_HeII(double nu){ return LycHeII.sig_phot_ion(nu); }
double nu_ion_Lyc_HeII(){ return LycHeII.Get_nu_ionization(); }

//========================================================================================
double Integrand_tau_Lyc(double lgzt, void *p)
{
    Data_for_Integral *V=((Data_for_Integral *) p);

    double zt=exp(lgzt)-1.0;
    // at zt = z --> nu_zt == nu_z; at zt>z --> nu_zt > nu_z
    double nu_zt = V->nu_z*(1.0+zt)/(1.0+V->z);
    double fac_z=V->Ni(zt, *V->cosm)/V->cosm->H(zt)/(1.0+zt);
    double sigma_nl=V->sigma(nu_zt);

    return (1.0+zt)*const_cl*sigma_nl*fac_z;
}

//========================================================================================
double tau_Lyc_func(double x, double z, double zs, Cosmos &cosm,
                    double (*sigma)(double nu), double (*nu_ion)(),
                    double (*Ni)(double z, Cosmos &cosm))
{
    // x   == hnu/kTg @ current redshift z
    // nu_z== x*kTg/h is real frequency this corresponds to at that redshift
    Data_for_Integral IData;
    IData.sigma=sigma; IData.nu_ion=nu_ion; IData.Ni=Ni;
    IData.z=z; IData.nu_z=x*cosm.TCMB(z)/const_h_kb; IData.cosm=&cosm;
    void *p=&IData;
    double epsrel=1.0e-6, epsabs=1.0e-100;

    // when is nu_c == nu_z * (1+zc)/(1+z) --> z_c = nu_c/nu_z*(1+z)-1
    //              == redshift at which current photon dropped below nuc
    double zmin=max(z, nu_ion()/IData.nu_z*(1.0+IData.z)-1.0);
    double a=log(1.0+zmin), b=log(1.0+zs);
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, Integrand_tau_Lyc, p);
}

//========================================================================================
// between z and zs>z
//========================================================================================
double Cosmos :: tau_Lyc(double x, double z, double zs)
{
    double tau_HI=tau_Lyc_func(x, z, zs, *this, sigma_Lyc_HI, nu_ion_Lyc_HI, N1sHI_Lyc);
    double tau_HeI=tau_Lyc_func(x, z, zs, *this, sigma_Lyc_HeI, nu_ion_Lyc_HeI, N1sHeI_Lyc);
    double tau_HeII=tau_Lyc_func(x, z, zs, *this, sigma_Lyc_HeII, nu_ion_Lyc_HeII, N1sHeII_Lyc);

    //return tau_HI;
    //return tau_HeI;
    //return tau_HeII;
    //return tau_HI+tau_HeII;
    return tau_HI+tau_HeI+tau_HeII;
}

//========================================================================================
// between from z until z=0
//========================================================================================
double Cosmos :: tau_Lyc(double x, double z)
{ return tau_Lyc(x, 0, z); }

//========================================================================================
// Total KN cross-section
//========================================================================================
struct Data_for_Integral_KN
{
    double xi;
    Cosmos *cosm;
};

double sigma_KN_sigT(double Omega)
{
    double w=Omega;
    if(Omega<0.001) return 1.0-2.0*w+26.0*w*w/5.0-133.0*w*w*w/10.0+1144.0*w*w*w*w/35.0;

    return (-3.0*((-2.0*w*(2.0 + w*(1.0 + w)*(8.0 + w)))/pow(1.0 + 2.0*w, 2) +
                (2.0 - (-2.0 + w)*w)*log(1.0 + 2.0*w)))/(8.0*pow(w,3));
}

double dtauKN_dz_GSL(double logz, void *p)
{
    Data_for_Integral_KN *D =(Data_for_Integral_KN *) p;
    double z1=exp(logz), z=z1-1.0;
    double Omega=D->xi*D->cosm->ThetaCMB(z);

    //return -z1*D->cosm->dtau_C_dz(z)*sigma_KN_sigT(Omega)*1.0/(1.0-exp(-D->xi));
    return -z1*D->cosm->dtau_C_dz(z)*sigma_KN_sigT(Omega);
}

double dtauKN_all_dz_GSL(double logz, void *p)
{
    Data_for_Integral_KN *D =(Data_for_Integral_KN *) p;
    double z1=exp(logz), z=z1-1.0;
    double Omega=D->xi*D->cosm->ThetaCMB(z), Eg_keV=Omega*const_me;
    double Ne=D->cosm->Ne(z), Neff=Ne;
    if(Eg_keV>2.6) Neff+=D->cosm->N1s(z);
    if(Eg_keV>3.5) Neff+=2.0*D->cosm->NHeI1s(z);
    if(Eg_keV>5.3) Neff+=D->cosm->NHeII1s(z);

    return -z1*D->cosm->dtau_C_dz(z) * Neff/Ne * sigma_KN_sigT(Omega);
}

// energy loss per scattering in eV
double DE_per_scat_KN(double Omega)
{
    double w=Omega;
    if(Omega<0.001) return -w+21.0*w*w/5.0-147.0*w*w*w/10.0+1616.0*w*w*w*w/35.0;

    return ((2.0*w*(-9.0+w*(-51.0+w*(-93.0+w*(-51.0+10.0*w)))))/pow(1.0+2.0*w, 3)
            -3.0*(-3.0+w)*(1.0+w)*log(1.0+2.0*w))*const_me*1.0e+3/(8.0*pow(w, 2));
}

double Cosmos :: tau_KN(double x, double z)
{
    Data_for_Integral_KN D;
    D.cosm=this;
    D.xi=x;

    double epsInt=1.0e-5, epsabs=0.0, i=log(1.0), f=log(1.0+z);
    return Integrate_using_Patterson_adaptive(i, f, epsInt, epsabs, dtauKN_dz_GSL, &D);
}

double Cosmos :: tau_KN_all(double x, double z)
{
    Data_for_Integral_KN D;
    D.cosm=this;
    D.xi=x;

    double epsInt=1.0e-5, epsabs=0.0, i=log(1.0), f=log(1.0+z);
    return Integrate_using_Patterson_adaptive(i, f, epsInt, epsabs, dtauKN_all_dz_GSL, &D);
}

//========================================================================================
// absorption frequency for chosen process
//========================================================================================
double func_compute_x_abs(double *lxabs, void *p)
{
    Search_Data *d=((Search_Data *)p);
    double x=exp(*lxabs);

    // free-free
    //double G=d->c->tau_ff(x, d->z); //+1.2e-21*pow(1.0+d->val, 3)*exp(-2.0*x)/x/x;
    // Ly-c
    double G=d->c->tau_Lyc(x, d->z);

    //double sr2yg=sqrt(2.0*d->c->y_gamma(0.0, d->val));
    //double F=Dawson_Int(sr2yg);
    //double G=0*d->c->tau_ff(x, d->val)+1.9e-6*(sr2yg-F)/x/x;

    return G/d->val-1.0;
}

double Cosmos :: compute_x_abs(double z, double xmin, double xmax, double tauval)
{
    if(xmin>=xmax) return compute_x_abs(z, tauval);

    Search_Data d={z, 0, tauval, this};
    void *p=&d;
    double lx1=log(xmin), lx2=log(xmax), lxacc=1.0e-4;

    return exp(find_root_brent(func_compute_x_abs, p, lx1, lx2, lxacc,
                               "compute_x_abs"));
}

double Cosmos :: compute_x_abs(double z, double tauval)
{
    return compute_x_abs(z, 1.0e-10, 1.0e+6, tauval);
}

//========================================================================================
// absorption redshift for chosen process
//========================================================================================
double func_compute_z_abs(double *lzabs, void *p)
{
    Search_Data *d=((Search_Data *)p);
    double z1=exp(*lzabs), z=z1-1.0;

    // Compton scattering
    //double G=d->c->tau_KN(d->x, z);
    double G=d->c->tau_KN_all(d->x, z);

    return G/d->val-1.0;
}

double Cosmos :: compute_z_abs(double x, double zmin, double zmax, double tauval)
{
    if(zmin>=zmax) return compute_z_abs(x, tauval);

    Search_Data d={0, x, tauval, this};
    void *p=&d;
    double lz1=log(1.0+zmin), lz2=log(1.0+zmax), lzacc=1.0e-4;

    return exp(find_root_brent(func_compute_z_abs, p, lz1, lz2, lzacc, "compute_z_abs"))-1.0;
}

double Cosmos :: compute_z_abs(double x, double tauval)
{
    return compute_z_abs(x, 0, 1.0e+14, tauval);
}

//========================================================================================
// absorption + 2y
//========================================================================================
double func_compute_x_h_low(double *lxabs, void *p)
{
    Search_Data *d=((Search_Data *)p);
    double x=exp(*lxabs);
    //double G=d->c->tau_ff(x, d->z)+1.2e-21*pow(1.0+d->z, 3)*exp(-2.0*x)/x/x;
    double Gt=d->c->tau_ff(x, d->z);
    double Gy=d->c->y_gamma(0.0, d->z);

    return 2.0*Gy/Gt-1.0;
}

double Cosmos :: compute_x_h_low(double z)
{
    Search_Data d={z, 0, 0, this};
    void *p=&d;
    double lx1=log(1.0e-10), lx2=log(1.0), lxacc=1.0e-8;

    return exp(find_root_brent(func_compute_x_h_low, p, lx1, lx2, lxacc,
                               "compute_x_h_low"));
}

//========================================================================================
// heating at high frequencies
//========================================================================================
double func_compute_x_h_high(double *lxi, void *p)
{
    Search_Data *d=((Search_Data *)p);
    double x=exp(*lxi);
    double y=d->c->y_gamma(0.0, d->z);
    double alpha=(3.0-2.0/(1.0+x))/sqrt(1.0+x*y);
    double beta=1.0/(1.0+x*x*y/(1.0+x*y));
    //    double alpha=(3.0-2.0*exp(-x))/sqrt(1.0+x*y);
    //    double beta=1.0/(1.0+x*y*( 1.0-exp(-x) ));

    return exp(y*(alpha+beta))/(1.0+x*y)-1.0;
}

double Cosmos :: compute_x_h_high(double z)
{
    Search_Data d={z, 0, 0, this};
    void *p=&d;
    double lx1=log(1.0e-10), lx2=log(100.0), lxacc=1.0e-8;

    return exp(find_root_brent(func_compute_x_h_high, p, lx1, lx2, lxacc,
                               "compute_x_h_high"));
}

//========================================================================================
// Thomson visibility function (LH 2017)
//========================================================================================
// to allow Thomson cross section to vary
double Cosmos :: sigT(double z){ return const_sigT_0*pow(ascale/mscale, 2)*pow((1.0+z)/1100.0, pval);}

void Cosmos :: reset_sigT_function(){ ascale=mscale=1.0; pval=0.0; return; } // --> sigT(z)=sigT_0=const
void Cosmos :: set_sigT_function(double aS, double mS, double p){ ascale=aS; mscale=mS; pval=p; return; }

double dtau_dz_GSL(double logz,void *p)
{
    Cosmos *c =(Cosmos *) p;
    double z1=exp(logz);
    return -z1*c->dtau_C_dz(z1-1.0);
}

double Cosmos :: tau_C(double z)
{
    double epsInt=1.0e-5, epsabs=0.0, i=log(1.0), f=log(1.0+z);
    void *p=this;

    return Integrate_gk_GSL(6, i, f, epsInt, epsabs, dtau_dz_GSL, p);
}

double dysc_dz_GSL(double logz,void *p)
{
    Cosmos *c =(Cosmos *) p;
    double z1=exp(logz);
    return -z1*c->dtau_C_dz(z1-1.0)*c->ThetaCMB(z1);
}

double Cosmos :: y_sc(double z)
{
    double epsInt=1.0e-5, epsabs=0.0, i=log(1.0), f=log(1.0+z);
    void *p=this;

    return Integrate_gk_GSL(6, i, f, epsInt, epsabs, dysc_dz_GSL, p);
}

double Cosmos::g_visi(double z)
{
    // g(z) = dtau/dz * exp(-tau(z))
    return -dtau_C_dz(z)*exp(-tau_C(z));
}

//====================================================================================
// visibility with small scale electron variations
//====================================================================================
double Cosmos::Gamma_b(double z){ return dtau_C_dz(z); }

double Cosmos::Detac_rs(double zr, double Detac_kpc)
{ return Detac_kpc/r_s_kpc(zr); }

void Cosmos::Set_Detac_sigmae2(double zr, double Detac_kpc, double sigmae)
{
    Lambda_c_pars.zr       =zr;
    Lambda_c_pars.Detac_kpc=Detac_kpc;
    Lambda_c_pars.sigmae   =sigmae;
    
    return;
}

double Cosmos::Lambda_c(double zr, double Detac_kpc, double sigmae)
{ return Detac_rs(zr, Detac_kpc)*pow(sigmae, 2); }

double Cosmos::Lambda_c(double z, double zr, double Detac_kpc, double sigmae)
{
    double Lambda_hat=1.0;
    return Lambda_c(zr, Detac_kpc, sigmae)*Lambda_hat;
}

double Cosmos::zeta_e(double z, double zr, double Detac_kpc, double sigmae)
{
    double Gammab=Gamma_b(z)/deta_dz(z); // dtau_deta = dtau_dz/deta_z
    double Lambdac=Lambda_c(z, zr, Detac_kpc, sigmae);
    double zetae=Gammab*r_s(z)/2.0 * Lambdac;

    return zetae;
}

double Cosmos::Gamma_b_zeta_e(double z, double zr, double Detac_kpc, double sigmae)
{ return Gamma_b(z)*zeta_e(z, zr, Detac_kpc, sigmae); }

//------------------------------------------------------------------------------------
double Cosmos::dtau_e_dz(double z, double zr, double Detac_kpc, double sigmae)
{
    double Gammab=Gamma_b(z);
    double zetae=zeta_e(z, zr, Detac_kpc, sigmae);
    
    return Gammab*(1.0-zetae);
}

//------------------------------------------------------------------------------------
double dtau_e_dlnz_GSL(double logz, void *p)
{
    Cosmos *c =(Cosmos *) p;
    double z1=exp(logz), z=z1-1.0;
    double Gammab=c->Gamma_b(z);
    double zetae=c->zeta_e(z, c->Lambda_c_pars.zr, c->Lambda_c_pars.Detac_kpc, c->Lambda_c_pars.sigmae);
    
    return -z1*Gammab*(1.0-zetae);
}

double Cosmos::tau_e(double z, double zr, double Detac_kpc, double sigmae)
{
    Set_Detac_sigmae2(zr, Detac_kpc, sigmae);
    double epsInt=1.0e-5, epsabs=0.0, i=log(1.0), f=log(1.0+z);
    return Integrate_gk_GSL(6, i, f, epsInt, epsabs, dtau_e_dlnz_GSL, this);
}

double Cosmos::g_visi_e(double z, double zr, double Detac_kpc, double sigmae)
{
    // g(z) = dtau/dz * exp(-tau(z))
    Set_Detac_sigmae2(zr, Detac_kpc, sigmae);
    double Gammae=dtau_e_dlnz_GSL(log(1.0+z), this)/(1.0+z);
    double taue=tau_e(z, zr, Detac_kpc, sigmae);

    return Gammae*exp(-taue);
}

//====================================================================================
// important integrals for photon injection
//====================================================================================
struct Gamma_int_Data{ double Gamma; Cosmos *c; };

double dDrho_rho_dec_int_GSL(double log1z, void *p)
{
    Gamma_int_Data *d =(Gamma_int_Data *) p;
    double z=exp(log1z)-1.0;
    double tz=d->c->t(z);
    double fac=d->Gamma*exp(-d->Gamma*tz-pow((1.0+z)/1.98e+6, 2.5));
    return -fac*d->c->dt_dz(z);
}

double Cosmos::Drho_rho_dec_int(double Gamma_dec, double zs, double ze)
{
    Gamma_int_Data d={Gamma_dec, this};
    double z_end=max(ze, t_to_z(10.0/Gamma_dec));
    double epsInt=1.0e-12, epsabs=0.0, a=log(1.0+z_end), b=log(1.0+1.0e+15), r=0.0;
    void *p=&d;

    r=Integrate_gk_GSL(6, a, b, epsInt, epsabs, dDrho_rho_dec_int_GSL, p);

    return r;
}

double Cosmos::Drho_rho_dec_int(double Gamma_dec, double ze)
{
    return Drho_rho_dec_int(Gamma_dec, 1.0e+15, ze);
}

//====================================================================================
double dDrho_rho_dec_tot_int_GSL(double log1z, void *p)
{
    Gamma_int_Data *d =(Gamma_int_Data *) p;
    double z=exp(log1z)-1.0;
    double tz=d->c->t(z);
    double fac=d->Gamma*exp(-d->Gamma*tz);
    return -fac*d->c->dt_dz(z);
}

double Cosmos::Drho_rho_dec_tot_int(double Gamma_dec, double zs, double ze)
{
    Gamma_int_Data d={Gamma_dec, this};
    double z_end=max(ze, t_to_z(10.0/Gamma_dec));
    double epsInt=1.0e-12, epsabs=0.0, a=log(1.0+z_end), b=log(1.0+zs), r=0.0;
    void *p=&d;

    r=Integrate_gk_GSL(6, a, b, epsInt, epsabs, dDrho_rho_dec_tot_int_GSL, p);

    return r;
}

double Cosmos::Drho_rho_dec_tot_int(double Gamma_dec, double ze)
{
    return Drho_rho_dec_tot_int(Gamma_dec, 1.0e+15, ze);
}

//========================================================================================
// energy loss rate for electrons by Compton scattering in eV s^-1
//========================================================================================
double dE_dt_Compton(double Ekin_eV, double z, Cosmos &cosm)
{
    double mec2_eV=const_me*1.0e+3;
    double gamma=1.0+Ekin_eV/mec2_eV;
    double eta=sqrt(gamma*gamma-1.0);

    return 4.0/3.0*const_cl*const_sigT*eta*eta*mec2_eV*cosm.rho_g_1_cm3(z);
}

//========================================================================================
// energy loss rate for electrons by e-e scattering in eV s^-1
//========================================================================================
double dE_dt_ee(double Ekin_eV, double z, Cosmos &cosm)
{
    double mec2_eV=const_me*1.0e+3;
    return 2.24*1.0e-13*1.0e+6*cosm.Ne(z)/sqrt(Ekin_eV/mec2_eV);
}

//========================================================================================
// energy loss rate for electrons by collisional ionization of hydrogen in eV s^-1
//========================================================================================
double sig_ci(double EkineV, double IH, double A, double B, double C, double D)
{
    double u=EkineV/IH;
    return 1.0e-14/(u*IH*IH) * ( (A + B*(1.0 - 1.0/u))*(1.0 - 1.0/u)
                                    + C*log(u) + D*log(u)/u );
}

double dE_dt_coll_ion_HI(double Ekin_eV, double z, Cosmos &cosm)
{
    if(Ekin_eV<13.6) return 0.0;

    double mec2_eV=const_me*1.0e+3;
    double gamma=1.0+Ekin_eV/mec2_eV;
    double eta=sqrt(gamma*gamma-1.0);
    double beta=eta/gamma;

    double sig=sig_ci(Ekin_eV, 13.6, 22.8, -12.0, 1.9, -22.6);

    return const_cl*sig*beta*cosm.N1s(z)*(Ekin_eV-13.6);
}

double dE_dt_coll_ion_HeI(double Ekin_eV, double z, Cosmos &cosm)
{
    if(Ekin_eV<24.6) return 0.0;

    double mec2_eV=const_me*1.0e+3;
    double gamma=1.0+Ekin_eV/mec2_eV;
    double eta=sqrt(gamma*gamma-1.0);
    double beta=eta/gamma;

    double sig=sig_ci(Ekin_eV, 24.6, 17.8, -11.0, 7.0, -23.2);

    return const_cl*sig*beta*cosm.NHeI1s(z)*(Ekin_eV-24.6);
}

double dE_dt_coll_ion_HeII(double Ekin_eV, double z, Cosmos &cosm)
{
    if(Ekin_eV<54.4) return 0.0;

    double mec2_eV=const_me*1.0e+3;
    double gamma=1.0+Ekin_eV/mec2_eV;
    double eta=sqrt(gamma*gamma-1.0);
    double beta=eta/gamma;

    double sig=sig_ci(Ekin_eV, 54.4, 14.4, -5.6, 1.9, -13.3);

    return const_cl*sig*beta*cosm.NHeII1s(z)*(Ekin_eV-54.4);
}

//========================================================================================
double func_compute_loss_Compton_Coll_ion(double *lE, void *p)
{
    Search_Data *d=((Search_Data *)p);
    double Ekin=exp(*lE);
    //double dE_CS=dE_dt_Compton(Ekin, d->z, *d->c);
    double dE_ic=dE_dt_coll_ion_HI(Ekin, d->z, *d->c)
                +dE_dt_coll_ion_HeI(Ekin, d->z, *d->c)
                +dE_dt_coll_ion_HeII(Ekin, d->z, *d->c);

    double dE_ee=dE_dt_ee(Ekin, d->z, *d->c);

    //return dE_CS-(dE_ic+dE_ee);
    return dE_ic-dE_ee;
}

double Cosmos :: compute_loss_Compton_Coll_ion(double z, double Emin, double Emax)
{
    Search_Data d={z, 0, 0, this};
    void *p=&d;
    double lE1=log(Emin), lE2=log(Emax), lEacc=1.0e-5;

    return exp(find_root_brent(func_compute_loss_Compton_Coll_ion, p, lE1, lE2, lEacc,
                               "compute_loss_Compton_Coll_ion"));
}

//========================================================================================
double func_compute_photon_energy_non_thermal(double *lEg, void *p)
{
    Search_Data *d=((Search_Data *)p);
    double Omega=exp(*lEg)/(const_me*1.0e+3);

    return d->val + DE_per_scat_KN(Omega);
}

double Cosmos :: compute_photon_energy_non_thermal(double z, double Emin, double Emax)
{
    double Ekin=compute_loss_Compton_Coll_ion(z, Emin, Emax);

    Search_Data d={z, 0, Ekin, this};
    void *p=&d;
    double lE1=log(Ekin), lE2=log(2.0e+9), lEacc=1.0e-5;

    return exp(find_root_brent(func_compute_photon_energy_non_thermal, p, lE1, lE2, lEacc,
                               "compute_photon_energy_non_thermal"));
}

//====================================================================================
// Output function for ease of plotting
//====================================================================================
void Cosmos :: output_json(string name)
{
    ofstream ofile;
    string fname = name + ".json";

    ofile.open(fname.c_str());
    if(!ofile) throw_error("Aniso_sing_controller::create_output_json", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    vector<double> zvec(5000);
    init_xarr(1.0e2, 1.0e15, &zvec[0], zvec.size(), 1, 0);

    ofile << "{";
    // z vals
    ofile << "\n\"z_vals\": [";
    for (size_t i=0; i<zvec.size(); i++)
    {
        if (i!=0)
            ofile << ", ";
        ofile << zvec[i];
    }
    ofile << "],";
    // kD
    ofile << "\n\"kD_vals\": [";
    for (size_t i=0; i<zvec.size(); i++)
    {
        if (i!=0)
            ofile << ", ";
        ofile << k_D(zvec[i])*const_Mpc;
    }
    ofile << "],";
    // eta
    ofile << "\n\"eta_vals\": [";
    for (size_t i=0; i<zvec.size(); i++)
    {
        if (i!=0)
            ofile << ", ";
        ofile << eta(zvec[i])/const_Mpc;
    }
    ofile << "],";
    // H
    ofile << "\n\"H_vals\": [";
    for (size_t i=0; i<zvec.size(); i++)
    {
        if (i!=0)
            ofile << ", ";
        ofile << H(zvec[i])*const_Mpc/const_cl;
    }
    ofile << "],";
    // tau
    ofile << "\n\"tau_vals\": [";
    for (size_t i=0; i<zvec.size(); i++)
    {
        if (i!=0)
            ofile << ", ";
        ofile << tau_C(zvec[i]);
    }
    ofile << "],";
    // taudot
    ofile << "\n\"taudot_vals\": [";
    for (size_t i=0; i<zvec.size(); i++)
    {
        if (i!=0)
            ofile << ", ";
        ofile << dtau_C_dz(zvec[i]);
    }
    ofile << "],";
    // Xe
    ofile << "\n\"Xe_vals\": [";
    for (size_t i=0; i<zvec.size(); i++)
    {
        if (i!=0)
            ofile << ", ";
        ofile << Xe(zvec[i]);
    }
    ofile << "],";
    // r_s
    ofile << "\n\"rs_vals\": [";
    for (size_t i=0; i<zvec.size(); i++)
    {
        if (i!=0)
            ofile << ", ";
        ofile << r_s(zvec[i])/const_Mpc;
    }
    ofile << "]";

    ofile << "\n}";

    ofile.close();
}

//========================================================================================
//
// plasma frequency and effective photon mass
//
//========================================================================================
Gas_of_Atoms cosmos_HI (20, 1, 1.0, 1, 0, -2);

double kappa_HI_func(double E_m)
{
    double kappa_H=0.0;
    for(int n=2; n<=cosmos_HI.Get_nShells(); n++)
    {
        double fij=3.0*cosmos_HI.Level(n, 1).Get_f21(1, 0);
        double nuij=cosmos_HI.Level(n, 1).Get_nu21(1, 0);
        double Aij=cosmos_HI.Level(n, 1).Get_A21(1, 0);
        
        double E_eV=nuij*const_h_mec2*const_me*1.0e+3;
        double E_gamma=Aij*const_h_mec2*const_me*1.0e+3;
        
        kappa_H+=fij*(pow(E_eV, 2)-pow(E_m, 2))
                    /(pow(pow(E_eV, 2)-pow(E_m, 2), 2) + pow(E_m*E_gamma, 2));
    }
    
    return kappa_H;
}

double Cosmos :: omega_Plasma_eV(double z)
{ return 3.712e-11*sqrt(Ne(z)); } // sqrt( 4 * PI * alpha_em * Ne / me ) in eV
//{ return 7.3e-17*const_me*1.0e+3*sqrt(Ne(z)); }
//BC: alternative form:
//{ return sqrt(Ne(z)*7.676e-15*4.0*const_alpha*PI/(const_me*1.0e+3)); }

double Cosmos :: x_Plasma(double z){ return omega_Plasma_eV(z)/Get_T_CMB_eV(z); }

double Cosmos :: x_gamma(double z){ return m_gamma_eV(z)/Get_T_CMB_eV(z); }

//========================================================================================
double Cosmos :: m_gamma_eV(double z) // evaluates at the plasma frequency
{ return m_gamma_eV(z, omega_Plasma_eV(z)); }

double Cosmos :: m2_gamma_eV(double z, double omega_phot_eV)
{
    // Neglects He, from 1911.07885 eq B9. For this, need NH, Ne in cm^-3
    //double mg2=1.4e-21*(Ne(z)-7.7e-3*pow(omega_phot_eV, 2)*N1s(z)); // BC: fixed bug: NH --> N1s

    // more complete expression
    double kappa_HI  =4.95e-3;
    //double kappa_HI  =kappa_HI_func(omega_phot_eV);
    double kappa_HeI =2.1e-3;
    double kappa_HeII=3.1e-4;
    double kappa_tot=kappa_HI*N1s(z)+kappa_HeI*NHeI1s(z)+kappa_HeII*NHeII1s(z);
    double omega2_c=Ne(z)/kappa_tot; // critical frequency

    return 1.3779e-21*Ne(z)*(1.0-pow(omega_phot_eV, 2)/omega2_c);
}

double Cosmos :: m_gamma_eV(double z, double omega_phot_eV)
{
    double mg2=m2_gamma_eV(z, omega_phot_eV);
    
    //if(mg2<0.0) throw_error("Cosmos :: m_gamma_eV", "mg^2 < 0", 5);
    return (mg2>0.0 ? sqrt(mg2) : -1.0);
}

//========================================================================================
double Cosmos :: x_gamma_crit_H(double z)
{
    // above this frequency one has no conversion
    return sqrt( Ne(z)/(4.95e-3*N1s(z)) ) / Get_T_CMB_eV(z);
}

double Cosmos :: x_gamma_crit(double z)
{
    // above this frequency one has no conversion
    return sqrt( Ne(z)/((4.95e-3*N1s(z)+2.1e-3*NHeI1s(z)+3.1e-4*NHeII1s(z))) ) / Get_T_CMB_eV(z);
}

//========================================================================================
// general xcrit with resonance structure
//========================================================================================
struct Search_Data_x_gamma_crit{ double T_eV, N1s, NHeI1s, NHeII1s, Ne; };

double func_x_gamma_crit_res_H(double *lx, void *p)
{
    Search_Data_x_gamma_crit d=(*(Search_Data_x_gamma_crit *)p);
    double omega_phot_eV=exp(*lx)*d.T_eV;
    
    double kappa_HI  =kappa_HI_func(min(omega_phot_eV, 10.0));
    //double kappa_HI  =kappa_HI_func(omega_phot_eV);
    double kappa_HeI =2.1e-3;
    double kappa_HeII=3.1e-4;

    return 1.0-(kappa_HI*d.N1s+kappa_HeI*d.NHeI1s+kappa_HeII*d.NHeII1s)*pow(omega_phot_eV, 2)/d.Ne;
}

double Cosmos :: x_gamma_crit_res(double z, string selection)
{
    // above this frequency one has no conversion
    Search_Data_x_gamma_crit d={ Get_T_CMB_eV(z), N1s(z), NHeI1s(z), NHeII1s(z), Ne(z) };
    
    double lx1=log(1.0e-6), lx2=log(2.0e+8), lxacc=1.0e-5;

    double (*func)(double *lx, void *p)=func_x_gamma_crit_res_H;
    
    if(func(&lx1, &d)*func(&lx2, &d)>0) return exp(lx2);
    
    return exp(find_root_brent(func, &d, lx1, lx2, lxacc, "x_gamma_crit_res"));
}

//========================================================================================
// Derivatives of the plasma mass useful for resonant conversions
//========================================================================================
// Logarithmic derivative of squared effective photon mass: d(ln m_gamma^2)/dz
// Uses plasma frequency defined in the class as photon energy by default
//----------------------------------------------------------------------------------------
double Cosmos :: dln_m_gamma_eV_2_dz(double z)
{
    return dln_m_gamma_eV_2_dz(z, omega_Plasma_eV(z)); 
}

//----------------------------------------------------------------------------------------
// Logarithmic derivative of squared effective photon mass: d(ln m_gamma^2)/dz
// For given photon energy omega_phot_eV [eV] - useful for frequency-dependent conversions
//----------------------------------------------------------------------------------------
double Cosmos :: dln_m_gamma_eV_2_dz(double z, double omega_phot_eV)
{
    double delta_z = 1.0e-6;
    double dz=z*delta_z;  // Small redshift step for numerical derivative
    return 2.0/m_gamma_eV(z, omega_phot_eV) * (m_gamma_eV(z+dz, omega_phot_eV)-m_gamma_eV(z-dz, omega_phot_eV))/(2.0*delta_z);
}

//----------------------------------------------------------------------------------------
// Derivative of squared effective photon mass: d(m_gamma^2)/dz [eV^2]
// Uses plasma frequency defined in the class as photon energy by default
//----------------------------------------------------------------------------------------
double Cosmos :: dm2_gamma_eV_dz(double z)
{ 
    return dm2_gamma_eV_dz(z, omega_Plasma_eV(z)); 
}

//----------------------------------------------------------------------------------------
// Derivative of squared effective photon mass: d(m_gamma^2)/dz [eV^2]
// For given photon energy omega_phot_eV [eV] - useful for frequency-dependent conversions
//----------------------------------------------------------------------------------------
double Cosmos :: dm2_gamma_eV_dz(double z, double omega_phot_eV)
{
    double delta_z = 1.0e-7;
    double dz=z*delta_z;  // Smaller step for better accuracy of squared mass derivative
    return (m2_gamma_eV(z+dz, omega_phot_eV)-m2_gamma_eV(z-dz, omega_phot_eV))/(2.0*delta_z);
}

//========================================================================================
// Computing the full evolution of gamma_con^0 and its derivative
//========================================================================================
double Cosmos :: xi_e(double z)
{
    double delta_z=1.0e-4; // Small redshift step for numerical derivative
    double dz=(1.0+z)*delta_z;   
    double dlnXe_dlnz=log( Xe(z+dz)/Xe(z-dz) )/ (2.0*delta_z);
    
    return 1.0 + dlnXe_dlnz/3.0;
}

double Cosmos :: lambda_0(double z)
{
    //return 6.0/(1.0+z) * xi_e(z);
    return 3.0 * xi_e(z); // redefined version [May 2026 JC]
}

double Cosmos :: gamma_con_0(double z, double eps, double md)
{
    double H_eV = H(z)*const_hbar_GeV*1.0e+9; // converts into eV
    double T_eV = Get_T_CMB_eV(z);            // CMB temperature at conversion redshift in eV
    
    //return PI*eps*eps*md*md/(6.0*T_eV*H_eV*xi_e(z));
    return PI*eps*eps*md*md/(3.0*T_eV*H_eV*xi_e(z)); // redefined version [May 2026 JC]
}

double Cosmos :: dlngamma_con_0_dlnz(double z, bool include_Xe_terms, bool include_H_terms, bool include_T_terms)
{
    double delta_z=1.0e-2; // Small redshift step for numerical derivative but not too small...
    double dz=(1.0+z)*delta_z;   
    double dlnH_dlnz=0.0;
    double dlnT_dlnz=0.0;
    double d2lnXe_dlnz2=0.0;
    
    if(include_Xe_terms)
    {
        // 3 point stencil for second order derivative
        // d2lnXe_dlnz2=( log(Xe(z+dz)) - 2.0*log(Xe(z)) + log(Xe(z-dz)) )/(delta_z*delta_z);
        // 5 point stencil second order derivative
        d2lnXe_dlnz2=( - log(Xe(z+2.0*dz)) + 16.0*log(Xe(z+dz)) - 30.0*log(Xe(z))
                       - log(Xe(z-2.0*dz)) + 16.0*log(Xe(z-dz)) )/(12.0*delta_z*delta_z);
    }
    if(include_H_terms) dlnH_dlnz=log( H(z+dz)/H(z-dz) )/(2.0*delta_z);
    if(include_T_terms) dlnT_dlnz=log( TCMB(z+dz)/TCMB(z-dz) )/(2.0*delta_z);

    return -dlnT_dlnz-dlnH_dlnz-d2lnXe_dlnz2/(3.0*xi_e(z));
}

//========================================================================================
// Finding z_con given a dark photon mass
//========================================================================================
struct Search_Dark_Phot_Conv_z{ double m2_dp; double val; Cosmos *c; };

double func_m_X_to_zcon(double *lz, void *p)
{
    Search_Dark_Phot_Conv_z *d=((Search_Dark_Phot_Conv_z *)p);
    double z=exp(*lz);
    return d->c->m2_gamma_eV(z, d->val)/d->m2_dp-1.0;
}

vector<double> Cosmos :: m_X_to_zcon(double m_X, double omega_phot_eV)
{
    Search_Dark_Phot_Conv_z d={m_X*m_X, 0.0, this};
    double lz1=log(1.0e-2), lz2=log(1.0e+15), lzacc=1.0e-8;
    double zcon_low;
    double zsing=1.0e+4;
    
    // at lower mass one can have conversions only at high frequencies
    if(m_X>=1.0e-12)
        zcon_low=exp(find_root_brent(func_m_X_to_zcon, &d, lz1, lz2, lzacc, "m_X_to_zcon"));
    else zcon_low=zsing/2.0;
    
    // this domain only has simple solutions when no resonances are present...
    if(omega_phot_eV==0.0 || zcon_low>zsing) return {zcon_low};
    
    vector<double> zcons;
    double zmin=1.0e+0, dz_z=1.0e-2, z1=zmin, z2, r;
    d.val=omega_phot_eV;
    
    do
    {
        z2=min(zsing, z1*(1.0+dz_z));
        lz1=log(z1); lz2=log(z2);
        
        if(func_m_X_to_zcon(&lz1, &d)*func_m_X_to_zcon(&lz2, &d)<0.0)
        {
            r=exp(find_root_brent(func_m_X_to_zcon, &d, lz1, lz2, lzacc, "m_X_to_zcon"));
            zcons.push_back(r);
        }
        
        z1=z2;
    }
    while (z1<zsing);
    
    // if no solution found at low frequencies even, alert calling program
    if(zcons.size()==0) zcons.push_back(-1.0);
    
    return zcons;
}

//========================================================================================
double Cosmos :: m_X_to_zcon(double m_X)
{
    vector<double> sol=m_X_to_zcon(m_X, 0.0);
    
    return sol[0];
}

//========================================================================================
double func_m_X_to_zcon_x(double *lz, void *p)
{
    Search_Dark_Phot_Conv_z *d=((Search_Dark_Phot_Conv_z *)p);
    double z=exp(*lz), T_eV=d->c->Get_T_CMB_eV(z);
    return d->c->m2_gamma_eV(z, d->val*T_eV)/d->m2_dp-1.0;
}

vector<double> Cosmos :: m_X_to_zcon_x(double m_X, double x)
{
    Search_Dark_Phot_Conv_z d={m_X*m_X, 0.0, this};
    double lz1=log(1.0e-2), lz2=log(1.0e+15), lzacc=1.0e-8;
    double zcon_low;
    double zsing=1.0e+4;
    
    // at lower mass one can have conversions only at high frequencies
    if(m_X>=1.0e-12)
        zcon_low=exp(find_root_brent(func_m_X_to_zcon_x, &d, lz1, lz2, lzacc, "m_X_to_zcon_x"));
    else zcon_low=zsing/2.0;
    
    // this domain only has simple solutions when no resonances are present...
    if(zcon_low>zsing) return {zcon_low};
    
    vector<double> zcons;
    double zmin=1.0e+0, dz_z=1.0e-2, z1=zmin, z2, r;
    d.val=x;
    
    do
    {
        z2=min(zsing, z1*(1.0+dz_z));
        lz1=log(z1); lz2=log(z2);
        
        if(func_m_X_to_zcon_x(&lz1, &d)*func_m_X_to_zcon_x(&lz2, &d)<0.0)
        {
            r=exp(find_root_brent(func_m_X_to_zcon_x, &d, lz1, lz2, lzacc, "m_X_to_zcon_x"));
            zcons.push_back(r);
        }
        
        z1=z2;
    }
    while (z1<zsing);
    
    // if no solution found at low frequencies even, alert calling program
    if(zcons.size()==0) zcons.push_back(-1.0);

    return zcons;
}
