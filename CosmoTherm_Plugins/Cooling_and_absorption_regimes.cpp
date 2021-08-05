//==================================================================================================
//
// Purpose: Compute critical energies for interactions of photons as electrons in the cosmic plasma
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2020
// last modification   : June 2020
//
//==================================================================================================

#include <iostream>
#include <string>
#include <fstream>
#include <cmath>
#include <vector>

#include "physical_consts.h"
#include "routines.h"
#include "Bremsstrahlung.h"
#include "Gaunt_factors.h"
#include "Photoionization_cross_section.h"
#include "Cosmos.h"
#include "Patterson.h"

using namespace std;

namespace Cool_absorption_regimes
{
//==================================================================================================
// to pass on information
//==================================================================================================
struct Integral_Info
{
    Cosmos *c;
    double xi;
};

//==================================================================================================
//
// free-free optical depth
//
//==================================================================================================
double dtau_ff(double logz, void *p)
{
    Integral_Info *d =(Integral_Info *) p;
    double z=exp(logz)-1.0;
    double x=d->xi;

    double Tg=d->c->TCMB(z);
    double Te=Tg*d->c->Te_Tg(z);
    double Np=d->c->Np(z), NHeII=d->c->NHeII(z), NHeIII=d->c->NHeIII(z);
    double xe=x*Tg/Te;
    //double KBR=Gaunt_fac_BR_brpack(x, Tg, max(Te, 1.0), Np, NHeII, NHeIII);
    double KBR=Gaunt_fac_BR(x, Tg, Te, Np, NHeII, NHeIII);

    double dtau_dt=1.0/d->c->t_eg(z);
    double dtdz=d->c->dt_dz(z);

    return -(1.0+z) * dtau_dt * dtdz * KBR * (1.0-exp(-xe))/pow(x, 3);
    //return -(1.0+z) * dtau_dt * dtdz * KBR/pow(x, 2); // JC: leads to slightly lower tau at low z
}

double tau_ff(double xi, double z, Cosmos &c)
{
    Integral_Info V; V.c=&c; V.xi=xi;
    double epsInt=1.0e-5, epsabs=0.0, a=log(1.0), b=log(z+1.0);
    return Integrate_using_Patterson_adaptive(a, b, epsInt, epsabs, dtau_ff, &V);
}

//========================================================================================
//
// Ly-c absorption
//
//========================================================================================
struct Data_for_Integral
{
    double z, nu_z;
    double (*sigma)(double nu);
    double (*nu_ion)();
    double (*Ni)(double z, Cosmos &cosm);
    Cosmos *cosm;
};

Photoionization_cross_section_SH LycHI(1, 0, 1, 1.0);
Photoionization_cross_section_SH LycHeII(1, 0, 2, const_malpha_mp);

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

double sigma_Lyc_HeI(double nu){ return LycHI.sig_phot_ion(nu/1.808123983152288); }
double nu_ion_Lyc_HeI(){ return 1.808123983152288*LycHI.Get_nu_ionization(); }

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
double tau_Lyc(double x, double z, double zs, Cosmos &cosm)
{
    double tau_HI=tau_Lyc_func(x, z, zs, cosm, sigma_Lyc_HI, nu_ion_Lyc_HI, N1sHI_Lyc);
    double tau_HeI=tau_Lyc_func(x, z, zs, cosm, sigma_Lyc_HeI, nu_ion_Lyc_HeI, N1sHeI_Lyc);
    double tau_HeII=tau_Lyc_func(x, z, zs, cosm, sigma_Lyc_HeII, nu_ion_Lyc_HeII, N1sHeII_Lyc);

    //return tau_HI;
    //return tau_HeI;
    return tau_HeII;
    //return tau_HI+tau_HeII;
    return tau_HI+tau_HeI+tau_HeII;
}

//========================================================================================
// between from z until z=0
//========================================================================================
double tau_Lyc(double x, double z, Cosmos &cosm)
{ return tau_Lyc(x, 0, z, cosm); }

//========================================================================================
//
// energy loss rate for electrons by Compton scattering in eV s^-1
//
//========================================================================================
double dE_dt_Compton(double Ekin_eV, double z, Cosmos &cosm)
{
    double mec2_eV=const_me*1.0e+3;
    double gamma=1.0+Ekin_eV/mec2_eV;
    double eta=sqrt(gamma*gamma-1.0);

    return 4.0/3.0*const_cl*const_sigT*eta*eta*mec2_eV*cosm.rho_g_1_cm3(z);
}

//========================================================================================
//
// energy loss rate for electrons by e-e scattering in eV s^-1
//
//========================================================================================
double dE_dt_ee(double Ekin_eV, double z, Cosmos &cosm)
{
    double mec2_eV=const_me*1.0e+3;
    double logL=20.0;
    double eps=Ekin_eV/mec2_eV;
    double Ne=cosm.Ne(z);

    //return 2.24*1.0e-13*1.0e+6*Ne/sqrt(eps);
    return 21.0*logL/20.0/sqrt(eps)*mec2_eV*(1.0+0.570*eps-1.745e-2*eps*eps)*const_cl*Ne*const_sigT;
}

double dE_dt_ee_all(double Ekin_eV, double z, Cosmos &cosm)
{
    double mec2_eV=const_me*1.0e+3;
    double logL=20.0;
    double eps=Ekin_eV/mec2_eV;
    double Ne_eff=cosm.Ne(z)+cosm.N1s(z)+2.0*cosm.NHeI1s(z)+cosm.NHeII1s(z);
    //double Ne_eff=cosm.NH(z)+2.0*cosm.NHe(z);

    return 21.0*logL/20.0/sqrt(eps)*mec2_eV*(1.0+0.570*eps-1.745e-2*eps*eps)*const_cl*Ne_eff*const_sigT;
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

    return const_cl*sig*beta*cosm.N1s(z)*(Ekin_eV-13.6)*(Ekin_eV/mec2_eV);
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

//==================================================================================================
double Sigma1_recoil(double omega0)
{
    double x = 1.0+2.0*omega0;

    return (2.0-5.0*x-3.0*pow(x,2)-71.0*pow(x,3)+5.0*pow(x,4))/(8.0*pow(1.0-x,2)*pow(x,3))
            -3.0*(7.0+6.0*x-pow(x,2))*log(x)/(4.0*pow(1.0-x,3));
}

}

//========================================================================================
// absorption frequency for chosen process
//========================================================================================
struct Search_Data_abs
{
    Cosmos *c;
    double z, tauval;
};

double root_func_compute_x_abs(double *lxabs, void *p)
{
    Search_Data_abs *d=((Search_Data_abs *)p);
    double x=exp(*lxabs);

    // free-free
    double G=Cool_absorption_regimes::tau_ff(x, d->z, *(d->c));

    return G/d->tauval-1.0;
}

double compute_x_abs(double z, double tauval, Cosmos &c);
double compute_x_abs(double z, double xmin, double xmax, double tauval, Cosmos &c)
{
    if(xmin>=xmax) return compute_x_abs(z, tauval, c);

    Search_Data_abs d={&c, z, tauval};
    double lx1=log(xmin), lx2=log(xmax), lxacc=1.0e-4;

    return exp(find_root_brent(root_func_compute_x_abs, &d, lx1, lx2, lxacc,
                               "compute_x_abs"));
}

double compute_x_abs(double z, double tauval, Cosmos &c)
{
    return compute_x_abs(z, 1.0e-9, 1.0e+1, tauval, c);
}

//========================================================================================
// absorption frequency for Ly-c
//========================================================================================
double root_func_compute_x_abs_Lyc(double *lxabs, void *p)
{
    Search_Data_abs *d=((Search_Data_abs *)p);
    double x=exp(*lxabs);

    // Ly-c
    double G=Cool_absorption_regimes::tau_Lyc(x, d->z, *(d->c));
    return G/d->tauval-1.0;
}

double compute_x_abs_Lyc(double z, double tauval, Cosmos &c);
double compute_x_abs_Lyc(double z, double xmin, double xmax, double tauval, Cosmos &c)
{
    if(xmin>=xmax) return compute_x_abs_Lyc(z, tauval, c);

    Search_Data_abs d={&c, z, tauval};
    double lx1=log(xmin), lx2=log(xmax), lxacc=1.0e-4;

    return exp(find_root_brent(root_func_compute_x_abs_Lyc, &d, lx1, lx2, lxacc,
                               "compute_x_abs_Lyc"));
}

double compute_x_abs_Lyc(double z, double tauval, Cosmos &c)
{
    return compute_x_abs_Lyc(z, 1.0e-0, 1.0e+2, tauval, c);
}

//========================================================================================
double root_func_compute_loss_Compton_Coll_ion(double *lE, void *p)
{
    Search_Data_abs *d=((Search_Data_abs *)p);
    double Ekin=exp(*lE);
    using namespace Cool_absorption_regimes;
    double dE_CS=dE_dt_Compton(Ekin, d->z, *d->c);

//    double dE_ic=dE_dt_coll_ion_HI(Ekin, d->z, *d->c)
//                +dE_dt_coll_ion_HeI(Ekin, d->z, *d->c)
//                +dE_dt_coll_ion_HeII(Ekin, d->z, *d->c);

    //double dE_ee=dE_dt_ee(Ekin, d->z, *d->c);
    double dE_ee=dE_dt_ee_all(Ekin, d->z, *d->c);

    //return dE_CS-(dE_ic+dE_ee);
    //return dE_ic-dE_ee;
    return dE_CS-dE_ee;
}

double compute_loss_Compton_Coll_ion(double z, double Emin, double Emax, Cosmos &c)
{
    Search_Data_abs d={&c, z, 0};
    void *p=&d;
    double lE1=log(Emin), lE2=log(Emax), lEacc=1.0e-5;

    return exp(find_root_brent(root_func_compute_loss_Compton_Coll_ion, p, lE1, lE2, lEacc,
                               "compute_loss_Compton_Coll_ion"));
}

//========================================================================================
double root_func_compute_Ecrit_gamma(double *lE, void *p)
{
    Search_Data_abs *d=((Search_Data_abs *)p);
    double Eg=exp(*lE);
    double Sig1=-Cool_absorption_regimes::Sigma1_recoil(Eg/(const_me*1.0e+3));

    return d->tauval-Sig1*Eg;
}

double compute_Ecrit_gamma(double z, double Ecrit_eV, double Egmin, double Egmax, Cosmos &c)
{
    Search_Data_abs d={&c, z, Ecrit_eV};
    void *p=&d;

    double lE1=log(Egmin), lE2=log(Egmax), lEacc=1.0e-5;

    return exp(find_root_brent(root_func_compute_Ecrit_gamma, p, lE1, lE2, lEacc,
                               "compute_Ecrit_gamma"));
}

//========================================================================================
//double func_compute_photon_energy_non_thermal(double *lEg, void *p)
//{
//    Search_Data *d=((Search_Data *)p);
//    double Omega=exp(*lEg)/(const_me*1.0e+3);
//
//    return d->val + DE_per_scat_KN(Omega);
//}
//
//double Cosmos :: compute_photon_energy_non_thermal(double z, double Emin, double Emax)
//{
//    double Ekin=compute_loss_Compton_Coll_ion(z, Emin, Emax);
//
//    Search_Data d={z, 0, Ekin, this};
//    void *p=&d;
//    double lE1=log(Ekin), lE2=log(2.0e+9), lEacc=1.0e-5;
//
//    return exp(find_root_brent(func_compute_photon_energy_non_thermal, p, lE1, lE2, lEacc,
//                               "compute_photon_energy_non_thermal"));
//}

//==================================================================================================
//
// output routines for figures
//
//==================================================================================================
void output_tau_ff_Fig(string fname, double ze, double zs, Cosmos &cosm)
{
    cout << fname << endl;
    ofstream ofile(fname.c_str());
    ofile.precision(8);

    int np=2000;
    vector<double> zarr(np);
    init_xarr(ze, zs, zarr, np, 1, 0);

    cout << "\n Computing outputs for tau_ff" << endl;

    for(int k=0; k<np; k++)
    {
        ofile << zarr[k] << " "
             << Cool_absorption_regimes::tau_ff(1e-4, zarr[k], cosm) << " "
             << Cool_absorption_regimes::tau_ff(1e-3, zarr[k], cosm) << " "
             << Cool_absorption_regimes::tau_ff(1e-2, zarr[k], cosm) << " "
             << Cool_absorption_regimes::tau_ff(1e-1, zarr[k], cosm) << " "
             << Cool_absorption_regimes::tau_ff(1e-0, zarr[k], cosm) << " "
             << endl;

        cout << "\033[2K" << zarr[k] << endl << "\033[1A";
    }

    zarr.clear();
    ofile.close();

    cout << " Done. " << endl << endl;

    return;
}

//==================================================================================================
//
// tau~1 contours
//
//==================================================================================================
void output_Regimes_Fig(string fname, double zs, double ze, Cosmos &cosm)
{
    ofstream ofile(fname.c_str());
    ofile.precision(16);
    cout << fname << endl;

    int np=1000;
    vector<double> zarr(np);
    init_xarr(zs, ze, zarr, np, 1, 0);

    cout << "\n Computing outputs for tau~1 domains" << endl;

    double xabs_Lyc=20.0;
    double xabs_Lyc_II=20000.0;
    for(int k=np-1; k>=0; k--)
    {
        double xabs    =compute_x_abs(zarr[k], 1.0, cosm);
        xabs_Lyc=compute_x_abs_Lyc(zarr[k], xabs_Lyc/2.0, xabs_Lyc*2.0, 1.0, cosm);
        xabs_Lyc_II=compute_x_abs_Lyc(zarr[k], xabs_Lyc*2.0, 1.0e+10, 1.0, cosm);

        ofile << zarr[k] << " "
              << xabs << " " << min(xabs_Lyc, 1e+10) << " " << min(xabs_Lyc_II, 1e+10) << " "
              << endl;

        cout << "\033[2K" << zarr[k] << endl << "\033[1A";
    }

    zarr.clear();
    ofile.close();

    cout << " Done. " << endl << endl;

    return;
}

void output_Regimes_Fig_z(string fname, double xs, double xe, Cosmos &cosm)
{
    ofstream ofile(fname.c_str());
    ofile.precision(16);
    cout << fname << endl;

    int np=1000;
    vector<double> xarr(np);
    init_xarr(xs, xe, xarr, np, 1, 0);

    cout << "\n Computing outputs for tau~1 domains x-z" << endl;

    double zabs=1000.0;
    for(int k=np-1; k>=0; k--)
    {
        zabs=cosm.compute_z_abs(xarr[k], zabs/10.0, zabs*10.0, 1.0);

        ofile << xarr[k] << " " << zabs << " " << xarr[k]*cosm.ThetaCMB(zabs)*const_me << endl;

        cout << "\033[2K" << xarr[k] << endl << "\033[1A";
    }

    xarr.clear();
    ofile.close();

    cout << " Done. " << endl << endl;

    return;
}

//==================================================================================================
//
// cooling times
//
//==================================================================================================
void output_Regimes_Fig_cool(string fname, double zs, double ze, Cosmos &cosm)
{
    ofstream ofile(fname.c_str());
    ofile.precision(16);
    cout << fname << endl;

    int np=1000;
    vector<double> zarr(np);
    init_xarr(zs, ze, zarr, np, 1, 0);

    cout << "\n Computing outputs for cooling times " << endl;

    double mec2_eV=const_me*1.0e+3;
    double Ecrit=100.0; // in eV
    double Ecrit_g_full=sqrt(Ecrit/mec2_eV)*mec2_eV;

    for(int k=np-1; k>=0; k--)
    {
        Ecrit=compute_loss_Compton_Coll_ion(zarr[k], Ecrit/10.0, Ecrit*10.0, cosm);

        double Ecrit_g=sqrt(Ecrit/mec2_eV)*mec2_eV;
        Ecrit_g_full=compute_Ecrit_gamma(zarr[k], Ecrit, Ecrit_g_full/10.0, Ecrit_g_full*10.0, cosm);

        ofile << zarr[k] << " "
              << Ecrit/1000.0 << " " << Ecrit/mec2_eV/cosm.ThetaCMB(zarr[k]) << " "
              // approximate critical photon energy
              << Ecrit_g/1000.0 << " " << Ecrit_g/mec2_eV/cosm.ThetaCMB(zarr[k]) << " "
              << Ecrit_g_full/1000.0 << " " << Ecrit_g_full/mec2_eV/cosm.ThetaCMB(zarr[k]) << " "
              << endl;

        cout << "\033[2K" << zarr[k] << endl << "\033[1A";
    }

    zarr.clear();
    ofile.close();

    cout << " Done. " << endl << endl;

    return;
}

//==================================================================================================
//==================================================================================================
