//====================================================================================================================
//
// Purpose: Setup Atomic source term part
//
//====================================================================================================================
//
// Author: Jens Chluba
// first implementation: Nov 2017
// last modification   : Apr 2018
///
//====================================================================================================================
#include <iostream>
#include <string>
#include <fstream>
#include <cmath>
#include <vector>

#include "Definitions.h"
#include "physical_consts.h"
#include "routines.h"
#include "Cosmos.h"
#include "Atom.h"
#include "Gaunt_factors.h"
#include "Spectral_functions.h"
#include "define_PDE_Atomic_Source_term.h"
#include "Atomic_Source_term.h"
#include "PDE_solver.h"

using namespace std;

//====================================================================================================================
// Gobal variables
//====================================================================================================================
bool Atoms_are_initialized=0;
bool Lyn_esc=1, Lyc_esc=1;
bool add_e_scat=1;
bool add_ff_eff=1;

Gas_of_Atoms HIA, HeIIA;

// workspace for LA routine
Sparse_Matrix MatHI;
Sparse_Matrix MatHeII;

//====================================================================================================================
struct Interpolation_data
{
    vector<double> xea;
    vector<double> logxea;
    vector<double> dn_n;
    vector<double> dn_dt_HI;
    vector<double> dn_dt_HeII;
    vector<double> biHI;
    vector<double> biHeII;
    
    double xemin, xemax;
    int nxe, istart;
    all_z_dep_vars D;
};

Interpolation_data It_Data;

double Dn_n_function(double xe)
{
    if(xe<It_Data.xemin || xe>It_Data.xemax) return 0.0;
    
    int npol=2;
    double y, dy;
    polint_JC(&It_Data.logxea[0], &It_Data.dn_n[0], It_Data.nxe, log(xe), It_Data.istart, npol, &y, &dy);
    
    return y;
}

Evolve_Atomic_line_spectrum_Solver_Info *glob_D=NULL;

//====================================================================================================================
//
// output to file
//
//====================================================================================================================
void output_spectral_data_tests(Interpolation_data &ID)
{
    string filename = "./outputs/spectral_data.dat";
    
    ofstream ofile(filename.c_str());
    ofile.precision(6);
    ofile << "# nu| E [eV] | dnnu_dt | dnnu_ff_dt | Dn/n at z =" << ID.D.z << endl;
    
    vector<double> dn_dt_ff(ID.nxe, 0.0);
    vector<double> dn_dt_dc(ID.nxe, 0.0);
    
    // BR and DC contributions
    compute_source_term_ff(ID.D, Dn_n_function, ID.xea, dn_dt_ff);
    compute_source_term_dc(ID.D, Dn_n_function, ID.xea, dn_dt_dc);
    
    for(int k=0; k<(int)ID.xea.size(); k++)
    {
        double Dn_n=Dn_n_function(ID.xea[k]), x2=ID.xea[k]*ID.xea[k];
        
        ofile << scientific << ID.xea[k] << " ";
        // dn/dt where overall coefficient is Ne Nc c sigT
        ofile << scientific << x2*(ID.D.Np/ID.D.NH*ID.dn_dt_HI[k] + ID.D.NHeIII/ID.D.NH*ID.dn_dt_HeII[k]) << " ";
        ofile << scientific << x2*(dn_dt_ff[k] + dn_dt_dc[k]) << " " << Dn_n << endl;
    }
    
    ofile.close();
    
    //wait_f_r();
    
    return;
}

//====================================================================================================================
void setup_Atoms(int nShells, bool &Atoms_on)
{
    HIA.init(nShells, 1, 1.0, 0, 1, 0);
    HeIIA.init(nShells, 2, const_malpha_mp, 0, 1, 0);
    
    It_Data.biHI.resize(HIA.Get_total_number_of_Levels());
    It_Data.biHeII.resize(HeIIA.Get_total_number_of_Levels());
    
    Set_l_changing_cols(); Set_n_changing_cols(); Set_i_changing_cols();
    unSet_do_Nnu();
    Set_Norm_per_Dnu();
    Atoms_on=1;
    
    ofstream ofile("./beta_1s_T.dat");
    vector<double> zarr(1000);
    init_xarr(100.0, 30000.0, &zarr[0], 1000, 1, 0);
    
    double TCMB=2.725;
    double xc0=const_h_kb*HIA.Level(0).Get_nu_ion();
    double norm=8.0*PI/const_cl/const_cl*pow(HIA.Level(0).Get_nu_ion(), 3)*HIA.Level(0).sig_phot_ion_nuc();
    
    cout << norm << " " << xc0 << " " << const_cl*HIA.Level(0).sig_phot_ion_nuc()*1.0e-6 << endl;
    
    for(int k=0; k<(int)zarr.size(); k++)
    {
        double T=TCMB*(1.0+zarr[k]);
        double xc=xc0/T;
        ofile << T << " " << HIA.Level(0).R_nl_c(T) << " " << norm*exp(-xc)/xc << endl;
    }
    ofile.close();
    exit(0);
    
    return;
}

//====================================================================================================================
void setup_interpolation_mem(const vector<double> &xarr)
{
    It_Data.xea=xarr; It_Data.logxea=xarr; It_Data.dn_n=xarr;
    It_Data.nxe=xarr.size();
    It_Data.dn_dt_HI.resize(It_Data.nxe); It_Data.dn_dt_HeII.resize(It_Data.nxe);
    It_Data.istart=0;

    return;
}

//====================================================================================================================
void compute_source_terms_atomic(double z, Cosmos &cosm, int nShells,
                                 const vector<double> &xarr,    // frequency array from CosmoTherm
                                 const vector<double> &Dnarr,   // input distortion from CosmoTherm
                                 double Tg, double Te,
                                 bool do_bb, bool do_fb,
                                 const vector<double> &xat_arr, // frequency array for atomic transition distortion
                                 vector<double> &dnx_dz,        // atomic emission
                                 double &b1s_HI, double &b1s_HeII,
                                 bool do_output)
{
    //================================================================================================================
    // Atomic species
    //================================================================================================================
    if(!Atoms_are_initialized) setup_Atoms(nShells, Atoms_are_initialized);
    
    //================================================================================================================
    // set up interpolation functions
    //================================================================================================================
    if(It_Data.xea.size()==0) setup_interpolation_mem(xarr);
    
    //----------------------------------------------------------------------------------------------------------------
    // convert solution
    //----------------------------------------------------------------------------------------------------------------
    for(int k=0; k<(int)xarr.size(); k++)
    {
        double x=xarr[k], xe=xarr[k]*Tg/Te;
        double Dnbb_nbb=-one_m_expmx(x-xe)/one_m_expmx(x), expmxe=exp(-xe);
        It_Data.xea[k]=xe; It_Data.logxea[k]=log(xe);
        // do not include change in frequency grid. Avoids spikiness of emission terms ???
        //It_Data.xea[k]=x; It_Data.logxea[k]=log(x);
        // conversion to Dn/npl for npl(Te)
        It_Data.dn_n[k]=(Dnarr[k]*one_m_expmx(xe)+Dnbb_nbb*expmxe)/expmxe; // == (Dn+npl-nple)/nple
    }
    
    It_Data.xemin=It_Data.xea[0];
    It_Data.xemax=It_Data.xea.back();

    //================================================================================================================
    // redshift dependent info
    //================================================================================================================
    // Tg == Te since B_nu(Te) is used as reference after the transformation above
    all_z_dep_vars P=It_Data.D;
    P.z=z; P.Tg=Te; P.TCMB=cosm.TCMB(z); P.Te=Te;
    P.NH=cosm.NH(z); P.Ne=cosm.Ne(z); P.Np=cosm.Np(z);
    P.NHeII=cosm.NHeII(z); P.NHeIII=cosm.NHeIII(z);
    P.Hz=cosm.H(z);

    //================================================================================================================
    // compute the source term
    //================================================================================================================
    for(int k=0; k<It_Data.nxe-1; k++) It_Data.dn_dt_HI[k]=It_Data.dn_dt_HeII[k]=0.0;

    // HI contribution
    P.N1s_eq=P.Ne*P.Np*fi_eq(1, 0, P.Te, HIA);
    P.N1s=(z<3350 ? cosm.N1s(z) : P.N1s_eq);
    //compute_source_terms_atomic(Lyn_esc, Lyc_esc, P, HIA, It_Data.xea, It_Data.biHI,
    compute_source_terms_atomic(Lyn_esc, Lyc_esc, P, HIA, xat_arr, It_Data.biHI,
                                MatHI, Dn_n_function, do_bb, do_fb, It_Data.dn_dt_HI);
    //compute_source_term_Lyc_eq(P, HIA, It_Data.xea, Dn_n_function, It_Data.dn_dt_HI);
    
    // HeII contribution
    if(Get_inputs_PDE_Data().include_HeII)
    {
        P.N1s_eq=P.Ne*P.NHeIII*fi_eq(1, 0, P.Te, HeIIA);
        P.N1s=P.N1s_eq; // no real HeII sol used at this point
        //compute_source_terms_atomic(Lyn_esc, Lyc_esc, P, HeIIA, It_Data.xea, It_Data.biHeII,
        compute_source_terms_atomic(Lyn_esc, Lyc_esc, P, HeIIA, xat_arr, It_Data.biHeII,
                                    MatHeII, Dn_n_function, do_bb, do_fb, It_Data.dn_dt_HeII);
        //compute_source_term_Lyc_eq(P, HeIIA, It_Data.xea, Dn_n_function, It_Data.dn_dt_HeII);
    }

    b1s_HI  =It_Data.biHI  [0];
    b1s_HeII=It_Data.biHeII[0];


    //================================================================================================================
    // output to file
    //================================================================================================================
    if(do_output) output_spectral_data_tests(It_Data);
    
    //================================================================================================================
    // convert source term
    //================================================================================================================
    // routine returns everything in units Ne Nc c sigT
    // Also need dn_dt --> dn_dz giving --> -a/H with a=1/(1+z)
    // Then finally, make sure that <dnx_dt>_bin/Dnu is returned (--> Set_Norm_per_Dnu())
    //----------------------------------------------------------------------------------------------------------------
    double fac=-P.Ne*const_cl*const_sigT/cosm.H(z)/(1.0+z);
    
    for(int k=0; k<(int)xat_arr.size(); k++)
        dnx_dz[k]=fac*(P.Np*It_Data.dn_dt_HI[k]+P.NHeIII*It_Data.dn_dt_HeII[k]);

    dnx_dz.back()=0.0;
    
    return;
}

//====================================================================================================================
//
// output cross section to file
//
//====================================================================================================================
void output_cross_section_data_tests(double z, const vector<double> &xarr, vector<double> &sigma)
{
    string filename = "./outputs/cross_section_data.dat";
    
    ofstream ofile(filename.c_str());
    ofile.precision(6);
    ofile << "# nu| E [eV] | <sigma_at> at z =" << z << endl;
    
    for(int k=0; k<(int)xarr.size(); k++)
    {
        ofile << scientific << xarr[k] << " ";
        // sigma/sigT = (Np/NH sig_HI + NHeII/NH sig_HeII)/sigT
        ofile << scientific << sigma[k] << " ";
        ofile << endl;
    }
    
    ofile.close();
    
    //wait_f_r();
    
    return;
}

//====================================================================================================================
void compute_sigma_atomic(double z, Cosmos &cosm, int nShells,
                          const vector<double> &xarr,
                          double Tg, double Te,
                          bool do_bb, bool do_fb,
                          vector<double> &sigma,
                          bool do_output)
{
    //================================================================================================================
    // Atomic species
    //================================================================================================================
    if(!Atoms_are_initialized) setup_Atoms(nShells, Atoms_are_initialized);

    //================================================================================================================
    // set up interpolation functions
    //================================================================================================================
    if(It_Data.xea.size()==0) setup_interpolation_mem(xarr);

    //================================================================================================================
    // redshift dependent info
    //================================================================================================================
    It_Data.D.NH=cosm.NH(z); It_Data.D.Ne=cosm.Ne(z); It_Data.D.Np=cosm.Np(z);
    It_Data.D.NHeII=cosm.NHeII(z); It_Data.D.NHeIII=cosm.NHeIII(z);
    
    //================================================================================================================
    // compute the source term
    //================================================================================================================
    for(int k=0; k<(int)xarr.size()-1; k++) It_Data.dn_dt_HI[k]=It_Data.dn_dt_HeII[k]=0.0;
    
    // HI contribution
    compute_cross_sections_atomic(Tg, Te, HIA, xarr, do_bb, do_fb, It_Data.dn_dt_HI);
    // HeII contribution
    if(Get_inputs_PDE_Data().include_HeII)
        compute_cross_sections_atomic(Tg, Te, HeIIA, xarr, do_bb, do_fb, It_Data.dn_dt_HeII);
    
    //================================================================================================================
    // convert source term
    //================================================================================================================
    // routine returns everything in units <sigma>_bin/sigT, so one has a factor of 1/Dnu
    //----------------------------------------------------------------------------------------------------------------
    for(int k=0; k<(int)xarr.size()-1; k++)
    {
        sigma[k]=(It_Data.D.Np*It_Data.dn_dt_HI[k]+It_Data.D.NHeIII*It_Data.dn_dt_HeII[k]);
        sigma[k]/=It_Data.D.NH;
    }
    sigma.back()=0.0;
    
    //================================================================================================================
    // output to file
    //================================================================================================================
    if(do_output) output_cross_section_data_tests(z, xarr, sigma);
    
    return;
}

//====================================================================================================================
void compute_sigmaLyc_atomic(double z, Cosmos &cosm, int nShells,
                             const vector<double> &xarr,
                             double Tg, double Te,
                             vector<double> &sigma,
                             bool do_output)
{
    //================================================================================================================
    // Atomic species
    //================================================================================================================
    if(!Atoms_are_initialized) setup_Atoms(nShells, Atoms_are_initialized);

    //================================================================================================================
    // redshift dependent info
    //================================================================================================================
    It_Data.D.NH=cosm.NH(z); It_Data.D.Ne=cosm.Ne(z); It_Data.D.Np=cosm.Np(z);
    It_Data.D.NHeII=cosm.NHeII(z); It_Data.D.NHeIII=cosm.NHeIII(z);
    
    //================================================================================================================
    // return Ly-c cross section for given NHI1s and NHeIII1s
    //================================================================================================================
    for(int k=0; k<(int)xarr.size(); k++)
    {
        double nu=xarr[k]*Tg/const_h_kb;
        double XHI1s=cosm.X1s(z);
        sigma[k]=HIA.Level(0).sig_phot_ion(nu)*exp(-xarr[k]*Tg/Te)*XHI1s/(const_sigT*It_Data.D.Ne);
        // helium II
        //if(Get_inputs_PDE_Data().include_HeII)
        //{
        //    double XHeII1s=It_Data.D.NHeIII/It_Data.D.NH;
        //    sigma[k]+=HeIIA.Level(0).sig_phot_ion(nu)*exp(-xarr[k]*Tg/Te)*XHeII1s/(const_sigT*It_Data.D.Ne);
        //}
    }
    
    //================================================================================================================
    // output to file
    //================================================================================================================
    if(do_output) output_cross_section_data_tests(z, xarr, sigma);
    
    return;
}

//====================================================================================================================
void compute_Lyc_terms_atomic(double z, Cosmos &cosm, int nShells, int Z,
                              const vector<double> &xarr,
                              double Tg, double Te,
                              vector<double> &C, vector<double> &D,
                              bool do_output)
{
    if(glob_D==NULL) return;
    
    //================================================================================================================
    // Atomic species
    //================================================================================================================
    if(!Atoms_are_initialized) setup_Atoms(nShells, Atoms_are_initialized);
    
    //================================================================================================================
    // redshift dependent info
    //================================================================================================================
    It_Data.D.NH=cosm.NH(z); It_Data.D.Ne=cosm.Ne(z); It_Data.D.Np=cosm.Np(z);
    It_Data.D.NHeII=cosm.NHeII(z); It_Data.D.NHeIII=cosm.NHeIII(z);
    
    //================================================================================================================
    // return Ly-c cross section for given NHI1s and NHeIII1s
    //================================================================================================================
    double N1s=0.0, N1s_eq, DN1s=0.0;
    // hydrogen
    if(Z==1)
    {
        N1s_eq=It_Data.D.Ne*It_Data.D.Np*fi_eq(1, 0, Te, HIA);
        N1s=cosm.N1s(z);
        //N1s=(1.0+glob_D->b1s_HI)*N1s_eq;
        DN1s=N1s-N1s_eq;
    }
    // helium II
    else if(Z==2 && Get_inputs_PDE_Data().include_HeII)
    {
        N1s_eq=It_Data.D.Ne*It_Data.D.NHeIII*fi_eq(1, 0, Te, HeIIA);
        //N1s=It_Data.D.NHeII;
        N1s=(1.0+glob_D->b1s_HeII)*N1s_eq;
        DN1s=N1s-N1s_eq;
    }
    else { cerr << " chose Z<=2" << endl; exit(0); }
    
    cout << z << " " << DN1s << " " << N1s/N1s_eq << " " << glob_D->b1s_HI << endl;
    DN1s=0.0;

    for(int k=0; k<(int)xarr.size(); k++)
    {
        //if(xarr[k]>100.0) break;
        double nu=xarr[k]*Tg/const_h_kb;
        double npl=exp(-xarr[k])/one_minus_exp_mx(xarr[k]), exp_mxe=exp(-xarr[k]*Tg/Te);
        
        // hydrogen
        double sigma=0.0;
        if(Z==1) sigma=HIA.Level(0).sig_phot_ion(nu);
        // helium II
        else if(Z==2 && Get_inputs_PDE_Data().include_HeII) sigma=HeIIA.Level(0).sig_phot_ion(nu);
        
        // convert to dn/dz
        sigma*=-const_cl/cosm.H(z)/(1.0+z);
        
        //C[k]+=N1s_eq*sigma*(exp_mxe-1.0)-DN1s*sigma;                // kappa(nu, t) (n-npl)
        //D[k]+=N1s_eq*sigma*(exp_mxe*(1.0+npl)-npl)-DN1s*sigma*npl;  // source term
        //C[k]+=sigma*( N1s_eq*exp_mxe-N1s );                           // kappa(nu, t) (n-npl)
        //D[k]+=sigma*( N1s_eq*exp_mxe*(1.0+npl)-N1s*npl);              // source term
        C[k]+=sigma*N1s*    ( N1s_eq/N1s*exp_mxe-1.0 );                 // kappa(nu, t) (n-npl)
        D[k]+=sigma*N1s*npl*( N1s_eq/N1s*exp(xarr[k]*(1.0-Tg/Te))-1.0); // source term
    }
    
    //================================================================================================================
    // output to file
    //================================================================================================================
    if(do_output) output_cross_section_data_tests(z, xarr, D);
    
    return;
}

//====================================================================================================================
double compute_T_atomic(double z,
                        const vector<double> &xarr,
                        const vector<double> &yarr,
                        const vector<double> Int_li,
                        double phi, int nShells,
                        const vars_PDE_def &DEF)
{
    double r=0.0;

    vector<double> sigma(xarr.size());
    //compute_sigma_atomic(z, *(V.cosm), nShells, xi, DEF.Tg, DEF.Te, do_bb, do_fb, sigma, 1);
    compute_sigmaLyc_atomic(z, *(DEF.cosm), nShells, xarr, DEF.Tg, DEF.Te, sigma, 1);

    for(int k=5; k<(int)xarr.size()-5; k++)
    {
        double x=xarr[k];
        
        double dF=one_m_expmx((1.0-phi)*x)/ DEF.Fx.one_m_exp_mx[k];
        dF+=one_m_expmx(-phi*x)*yarr[k];
        
        double K_x=sigma[k]*DEF.NH*pow(x, 3);
        
        r+=K_x*dF*Int_li[k];
    }
    
    return r;
}

//====================================================================================================================
double compute_T_atomic_drho(double z,
                             const vector<double> &xarr,
                             const vector<double> &yarr,
                             const vector<double> Int_li,
                             int nShells,
                             const vars_PDE_def &DEF)
{
    double drho=DEF.Te/DEF.Tg*1.0e-8;
    double phi=DEF.Tg/(DEF.Te+drho*DEF.Tg);
    double dHatomic_drho=compute_T_atomic(z, xarr, yarr, Int_li, phi, nShells, DEF);
    
    phi=DEF.Tg/(DEF.Te-drho*DEF.Tg);
    dHatomic_drho-=compute_T_atomic(z, xarr, yarr, Int_li, phi, nShells, DEF);
    dHatomic_drho/=2.0*drho;
    
    return dHatomic_drho;
}

//====================================================================================================================
//
// Simple quasi-analytic solver to propagate solutions using Dn0 to compute Atomic source term
//
//====================================================================================================================

//====================================================================================================================
// approximate effect of electron scattering
//====================================================================================================================
double DI_sc_bin_approx_Intensity(double DIi, double xi, double dxi, double dum, double xl, double xu, double yg)
{
    //double alpha=1.0, beta=1.0;  // CS solution with simulated scattering
    //double alpha=3.0, beta=1.0;  // ZS solution
    double f=exp(-xi)*(1.0+xi*xi/2.0), alpha=(3.0-2.0*f)/sqrt(1.0+xi*yg), beta=1.0+xi*yg*(1.0-f);
    
    double a=-log(xi)-alpha*yg+log(1.0+xi*yg), gamma=yg/beta;
    
    double zl=(a-2.0*gamma+log(xl))/(2.0*sqrt(gamma));
    double El=erf_JC(zl);
    double zu=(a-2.0*gamma+log(xu))/(2.0*sqrt(gamma));
    double Eu=erf_JC(zu);
    
    return DIi * (exp(-a+gamma)/xi) * (Eu-El)/2.0 * dxi/(xu-xl);
}

//====================================================================================================================
// discretized in number
//====================================================================================================================
double DI_sc_bin_approx_Number(double DIi, double xi, double dxi, double xj, double xl, double xu, double yg)
{
    //double alpha=1.0, beta=1.0;  // CS solution with simulated scattering
    //double alpha=3.0, beta=1.0;  // ZS solution
    double f=exp(-xi)*(1.0+xi*xi/2.0), alpha=(3.0-2.0*f)/sqrt(1.0+xi*yg), beta=1.0+xi*yg*(1.0-f);
    
    double xif=xi*exp(alpha*yg)/(1.0+xi*yg), gamma=yg/beta;
    double zl=log(xif/xl)/(2.0*sqrt(gamma)), zu=log(xif/xu)/(2.0*sqrt(gamma));
    double El=erf_JC(zl), Eu=erf_JC(zu);
    
    return DIi * (xj/xi) * (El-Eu)/2.0 * dxi/(xu-xl);
}

//====================================================================================================================
void add_effect_of_electron_scattering(double DIi, int index, double yg,
                                       const vector<double> &xarr,
                                       int inumin, int inumax, vector<double> &SDarr)
{
    //SDarr[index]+=DIi; return;
    if(!add_e_scat){ SDarr[index]+=DIi; return; }
    
    double (*DI_esc)(double, double, double, double, double, double, double)=DI_sc_bin_approx_Intensity;
    //double (*DI_esc)(double, double, double, double, double, double, double)=DI_sc_bin_approx_Number;
    
    if(yg>=1.0e-7 && DIi!=0.0)
    {
        double eps=1.0e-5;
        double xi=xarr[index], xl, xu, dxi;
        
        // compute bin properties centered on grid-point
        if(index==0){ dxi=xarr[index+1]-xarr[index]; xl=xi-dxi/2.0; xu=(xarr[index+1]+xi)/2.0; }
        else if(index==inumax-1){ dxi=xarr[index]-xarr[index-1]; xl=(xi+xarr[index-1])/2.0; xu=xi+dxi/2.0; }
        else{ dxi=(xarr[index+1]-xarr[index-1])/2.0; xl=(xi+xarr[index-1])/2.0; xu=(xarr[index+1]+xi)/2.0; }
        
        double DIc=DI_esc(DIi, xi, dxi, xi, xl, xu, yg), DIj;
        SDarr[index]+=DIc;
        
        for(int j=index+1; j+1<inumax; j++)
        {
            xl=(xarr[j]+xarr[j-1])/2.0; xu=(xarr[j+1]+xarr[j])/2.0;
            DIj=DI_esc(DIi, xi, dxi, xarr[j], xl, xu, yg);
            SDarr[j]+=DIj;
            if(DIj/DIc<=eps) break;
        }
        
        for(int j=index-1; j-1>=inumin; j--)
        {
            xl=(xarr[j]+xarr[j-1])/2.0; xu=(xarr[j+1]+xarr[j])/2.0;
            DIj=DI_esc(DIi, xi, dxi, xarr[j], xl, xu, yg);
            SDarr[j]+=DIj;
            if(DIj/DIc<=eps) break;
        }
    }
    else SDarr[index]+=DIi;
    
    return;
}

//====================================================================================================================
void evolve_distortion_Dn(double ze, double zs, Cosmos &cosm, const vector<double> &xa, vector<double> &Dna)
{
    int nx=xa.size();
    double dy=cosm.y_gamma(ze, zs);
    double tauff_a=(add_ff_eff ? cosm.tau_ff(0.1, zs)-cosm.tau_ff(0.1, ze) : 0.0);
    vector<double> SDarr(nx, 0.0);
    
    // lower boundary handled explicitly
    double x=xa[0];
    // add free-free absorption
    double tauff=tauff_a*(x<=1.0 ? log(2.25/x)/(x*x)/(log(2.25/0.1)/0.01) : 0.0); // simple rescaling
    double DIi=(add_ff_eff ? Dna[0]*exp(-tauff) : Dna[0]) * pow(x, 3);
    // add electron scattering
    add_effect_of_electron_scattering(DIi, 0, dy, xa, 0, nx, SDarr);
    
    for(int f=1; f<nx; f++)
    {
        x=xa[f];
        // add free-free absorption
        tauff=tauff_a*(x<=1.0 ? log(2.25/x)/(x*x)/(log(2.25/0.1)/0.01) : 0.0); // simple rescaling
        DIi=(add_ff_eff ? Dna[f]*exp(-tauff) : Dna[f]) * pow(x, 3);
        // add electron scattering
        add_effect_of_electron_scattering(DIi, f, dy, xa, 0, nx, SDarr);
    }
    
    for(int f=0; f<nx; f++) Dna[f]=SDarr[f] / pow(xa[f], 3);
    
    return;
}

//====================================================================================================================
//
// Simple solvers to propagate solutions using Dn0 to compute Atomic source term
//
//====================================================================================================================
void Set_Solution(Solution_Info &S,
                  double z, double Te, double Tg,
                  const vector<double> &xa, const vector<double> &ya)
{
    S.z=z; S.Te=Te; S.Tg=Tg;
    S.nx=xa.size();
    S.xa=xa; S.ya=ya;
    
    return;
}

//====================================================================================================================
void interpolate_Solution(double z,
                          const Evolve_Atomic_line_spectrum_Solver_Info &D,
                          Solution_Info &Sol_interpol)
{
    double z0=D.Sol.z, z1=D.Solm1.z, z2=D.Solm2.z;
    if(z>z2 || z<z0)
    {
        cerr << " interpolate_Solution:: extrapolation not allowed! "
             << z2 << " " << z << " " << z0 << endl;
        exit(0);
    }

    Sol_interpol.z=z;
    
    // use three point polynomial interpolation
    double rho0=(z-z1)/(z0-z1) * (z-z2)/(z0-z2);
    double rho1=(z-z0)/(z1-z0) * (z-z2)/(z1-z2);
    double rho2=(z-z0)/(z2-z0) * (z-z1)/(z2-z1);

    Sol_interpol.Te=rho0*D.Sol.Te+rho1*D.Solm1.Te+rho2*D.Solm2.Te;
    Sol_interpol.Tg=rho0*D.Sol.Tg+rho1*D.Solm1.Tg+rho2*D.Solm2.Tg;
    
    for(int f=0; f<D.Sol.nx; f++)
        Sol_interpol.ya[f]=rho0*D.Sol.ya[f]+rho1*D.Solm1.ya[f]+rho2*D.Solm2.ya[f];
    
    return;
}

double interpolate_Solution_Dn1_to_Dn0(double x, Solution_Info &S1)
{
    if(x<S1.xa[0] || x>S1.xa.back()) return 0.0;
    
    int npol=2, j=0;
    double y, dy;
    polint_JC(&S1.xa[0], &S1.ya[0], S1.nx, x, j, npol, &y, &dy);
    
    return y;
}

//====================================================================================================================
void def_PDE_Dn1(double z, const vector<double> &xi,
                 vector<double> &Ai, vector<double> &Bi,
                 vector<double> &Ci, vector<double> &Di)
{
    //================================================================================================================
    // cosmology dependent parts
    //================================================================================================================
    double Ne=glob_D->cosm->Ne(z);
    double Tg=glob_D->Sol_interpol.Tg, Te0=glob_D->Sol_interpol.Te, Dphi1=glob_D->Dphi1;
    double Np=glob_D->cosm->Np(z), NHeII =glob_D->cosm->NHeII(z), NHeIII =glob_D->cosm->NHeII(z);
    double Hz=glob_D->cosm->H(z), Th_g=const_kb_mec2*Tg;
    double kappa_emission=-const_cl*const_sigT*Ne/Hz/(1.0+z);
    double kappa_electron_sc=kappa_emission*Th_g;
    
    //================================================================================================================
    // eval PDE terms
    //================================================================================================================
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<(int)xi.size(); k++)
    {
        Ai[k]=Bi[k]=Ci[k]=Di[k]=0.0;

        double x=xi[k], D_x;
        double exp_mx=exp(-x), one_m_exp_mx=one_minus_exp_mx(x);
        double chi_x   =-exp_mx/one_m_exp_mx/one_m_exp_mx;
        double xi_x    =(1.0+exp_mx)/one_m_exp_mx;
        double dlnxi_dx=-2.0*exp_mx /one_minus_exp_mx(2.0*x);
        
        // DC and BR emission
        if(add_ff_eff) {
            double K_x=Gaunt_fac_DC_BR(x, exp_mx, exp_mx*exp(Tg/Te0), Tg, Te0, Np, NHeII, NHeIII);
            D_x=kappa_emission*K_x/pow(x, 3);
            Ci[k]= D_x * (-one_m_exp_mx)/exp_mx;
            Di[k]= D_x * (-Dphi1*x) / one_m_exp_mx;
        }
        
        // electron scattering
        if(add_e_scat) {
            D_x=kappa_electron_sc*x*x;
            Ai[k] = D_x;
            Bi[k] = D_x * (4.0/x+xi_x);
            Ci[k]+= D_x * xi_x * (4.0/x+dlnxi_dx);
            Di[k]+=-D_x * Dphi1 * chi_x * (4.0/x-xi_x);  // y-distortion source from Te1
        }
        
        // atomic emission term
        Di[k]+=glob_D->dnx_dz[k]; // emission coefficient has to be updated outside
    }
    
    return;
}
    
//====================================================================================================================
double compute_Drho_eq1_atomic(double z, Cosmos &cosm,
                               const vector<double> &xa1,
                               const vector<double> &Dn1,
                               const vector<double> &dn_dz_arr,
                               double Tg, double Te0, double Dphi1,
                               const vector<double> Int_li)
{
    double Ne=cosm.Ne(z), NH=cosm.NH(z), NHe=cosm.NHe(z);
    double Th_g=const_kb_mec2*Tg;
    double Np=cosm.Np(z), NHeII=cosm.NHeII(z), NHeIII=cosm.NHeII(z);
    
    double Hz=cosm.H(z), dtau_C_dt=const_cl*const_sigT*Ne;
    double alpha_h=1.5*( Ne + NH + NHe);
    double rho_gamma=2.0*FOURPI*const_kb_mec2*pow(const_kb_mec2/const_lambdac, 3)*G31_Int_pl*pow(Tg, 4.0);
    double kappa_cool=4.0*rho_gamma*dtau_C_dt/(alpha_h*Hz);
    
    double r=0.0, dr_dphi1=0.0;
    for(int k=5; k<(int)xa1.size()-5; k++)
    {
        double x=xa1[k];
        double exp_mx=exp(-x), one_m_exp_mx=one_minus_exp_mx(x), npl=exp_mx/one_m_exp_mx;
        double dI4_4dG3_dx=pow(x, 3)*Dn1[k]*(x*(1.0+2.0*npl)-4.0);
        r+=dI4_4dG3_dx * Int_li[k];
        
        if(add_ff_eff) {
            double dHDC_BR_dx=0.0, dHDC_BR_dxdphi1=0.0;
            
            double K_x=Gaunt_fac_DC_BR(x, exp_mx, exp_mx*exp(Tg/Te0), Tg, Te0, Np, NHeII, NHeIII);
            dHDC_BR_dx+=K_x * (-Dn1[k]*one_m_exp_mx/exp_mx ) / Th_g;
            dHDC_BR_dxdphi1+=K_x * (- x/one_m_exp_mx ) / Th_g;

            r+= -dHDC_BR_dx * Int_li[k];                    // '-' because energy is taken from electrons
            dr_dphi1+=-dHDC_BR_dxdphi1 * Int_li[k];
        }
        
        //double dn1_dtauC=-dn_dz_arr[k]*Hz*(1.0+z)/dtau_C_dt;
        //r+= -pow(x, 3) * dn1_dtauC / Th_g * Int_li[k];  // '-' because energy is taken from electrons
    }
    r/=4.0*G31_Int_pl;
    dr_dphi1/=4.0*G31_Int_pl;
    
    return r/(1.0+dr_dphi1+1.0/kappa_cool);
}

//====================================================================================================================
int Evolve_Atomic_line_spectrum(double ze, double Te, double Tg,
                                const vector<double> &xarr,
                                const vector<double> &yarr,
                                Cosmos &cosm,
                                int nShells, bool do_bb, bool do_fb,
                                Evolve_Atomic_line_spectrum_Solver_Info &D,
                                vector<double> &x1a,
                                vector<double> &y1a, vector<double> &y1a_simp)
{
    //return 0;
    //================================================================================================================
    // only start computations when three solutions are available
    //================================================================================================================
    if(D.Solm2.xa.size()==0){ Set_Solution(D.Solm2, ze, Te, Tg, xarr, yarr); return 0; }
    if(D.Solm1.xa.size()==0)
    {
        Set_Solution(D.Solm1, ze, Te, Tg, xarr, yarr);
        
        //------------------------------------------------------------------------------------------------------------
        // setup local frequency arrays
        //------------------------------------------------------------------------------------------------------------
        D.Sol1.xa.resize(D.nx1); D.Sol1.ya.resize(D.nx1);
        init_xarr(D.xmin, D.xmax, &D.Sol1.xa[0], D.nx1, 1, 0);
        D.dlnx=log(D.Sol1.xa[1]/D.Sol1.xa[0]);
        for(int f=0; f<D.nx1; f++) D.Sol1.ya[f]=0.0;
        Set_Solution(D.Sol1, ze, Te, Tg, D.Sol1.xa, D.Sol1.ya);
        Set_Solution(D.Sol1_simp, ze, Te, Tg, D.Sol1.xa, D.Sol1.ya);

        //------------------------------------------------------------------------------------------------------------
        // init the other solutions too
        //------------------------------------------------------------------------------------------------------------
        D.dnx_dz=D.Sol1.ya;
        
        //------------------------------------------------------------------------------------------------------------
        // PDE solver data
        //------------------------------------------------------------------------------------------------------------
        init_PDE_Stepper_Data(D.PDE, D.nx1);
        //setup_Lagrange_interpolation_coefficients_O2(D.PDE, D.Sol1.xa);
        //setup_Lagrange_interpolation_coefficients_O2_Int(D.PDE, D.Sol1.xa);
        setup_Lagrange_interpolation_coefficients_O2_CODE(D.PDE, D.Sol1.xa);
        reset_PDE_solver_variables();
        D.cosm=&cosm;

        D.nShells=nShells; D.do_bb=do_bb; D.do_fb=do_fb;

        return 0;
    }
    
    if(D.Sol.xa.size()==0)
    {
        Set_Solution(D.Sol, ze, Te, Tg, xarr, yarr);
        Set_Solution(D.Sol_interpol, ze, Te, Tg, xarr, yarr);
    }
    else
    {
        D.Sol.z=ze; D.Sol.ya=yarr;
        D.Sol.Te=Te; D.Sol.Tg=Tg;
    }
    
    //================================================================================================================
    // will reach here only after three steps of CosmoTherm were taken
    //================================================================================================================
    double z=D.Sol1.z, dlnz=-D.dlnx/4;
    glob_D=&D;   // so that PDE definition works
    
    for(z+=z*dlnz; z>=ze; z+=z*dlnz)
    {
        Solution_Info Sol1_temp=D.Sol1;
        
        for(int it=0; it<1; it++)
        {
            if(z>700.0)
            {
                //======================================================================================
                // interpolate solutions to get Atomic source term
                //======================================================================================
                interpolate_Solution(z, D, D.Sol_interpol);
                
                //======================================================================================
                // add Dn1 to Dn0 to include back-reaction approximately... [DTe1 can be neglected...]
                //======================================================================================
                if(it>0)
                    for(int f=0; f<D.Sol.nx; f++)
                        if(D.Sol.xa[f]>=5.0)
                            D.Sol.ya[f]+=interpolate_Solution_Dn1_to_Dn0(D.Sol.xa[f], Sol1_temp);

                //======================================================================================
                // compute source term at z>=ze
                //======================================================================================
                compute_source_terms_atomic(z, cosm, nShells,
                                            D.Sol_interpol.xa, D.Sol_interpol.ya,
                                            D.Sol_interpol.Tg, D.Sol_interpol.Te,
                                            do_bb, do_fb, Sol1_temp.xa, D.dnx_dz,
                                            D.b1s_HI, D.b1s_HeII, 0);
            }
            else for(int f=0; f<Sol1_temp.nx; f++) D.dnx_dz[f]=0.0;
            
            //D.Dphi1=-compute_Drho_eq1_atomic(z, cosm, Sol1_temp.xa, Sol1_temp.ya, D.dnx_dz,
            //                                 D.Sol_interpol.Tg, D.Sol_interpol.Te, D.Dphi1,
            //                                 D.PDE.LG.Int_li);
            
            cout << " it= " << it
                 << " Dphi0= " << D.Sol_interpol.Tg/D.Sol_interpol.Te-1.0
                 << " Dphi1= " << D.Dphi1 << endl;
            
            //==========================================================================================
            // PDE solver to propagate
            //==========================================================================================
            double yi_low=1.0e-300, yi_up=1.0e-300;
            Sol1_temp=D.Sol1;
            Step_PDE_O2t(D.theta, Sol1_temp.z, z, Sol1_temp.xa, Sol1_temp.ya, yi_low, yi_up, D.PDE, def_PDE_Dn1);
        }
        
        //==============================================================================================
        // copy iterated solution
        //==============================================================================================
        D.Sol1=Sol1_temp;
        D.Sol1.z=D.Sol_interpol.z;
        D.Sol1.Te=D.Sol_interpol.Te;
        D.Sol1.Tg=D.Sol_interpol.Tg;

        //==============================================================================================
        // simple propagation using analytics
        //==============================================================================================
        for(int f=0; f<D.Sol1_simp.nx; f++) D.Sol1_simp.ya[f]+=D.dnx_dz[f]*z*dlnz;
        evolve_distortion_Dn(z, D.Sol1_simp.z, *(D.cosm), D.Sol1_simp.xa, D.Sol1_simp.ya);

        D.Sol1_simp.z=D.Sol_interpol.z;
        D.Sol1_simp.Te=D.Sol_interpol.Te;
        D.Sol1_simp.Tg=D.Sol_interpol.Tg;
    }
    
    //for(int k=0; k<(int)D.Sol1.xa.size(); k++) cout << D.Sol1.xa[k] << " " << D.Sol1.ya[k] << endl;
    //wait_f_r();
    
    //================================================================================================================
    // return computed info at final redshift (not necessarily z==ze)
    //================================================================================================================
    x1a=D.Sol1.xa;
    y1a=D.Sol1.ya;
    y1a_simp=D.Sol1_simp.ya;
    
    //================================================================================================================
    // add Dn1 to Dn0 to include back-reaction approximately... [DTe1 can be neglected...]
    //================================================================================================================
    //for(int f=0; f<D.Sol.nx; f++) D.Sol.ya[f]+=interpolate_Solution_Dn1_to_Dn0(D.Sol.xa[f], D.Sol1);
    
    // move solution info
    D.Solm2=D.Solm1;
    D.Solm1=D.Sol;
    
    return 0;
}

//====================================================================================================================
//====================================================================================================================



