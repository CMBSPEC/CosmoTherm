// Author: Jens Chluba

//==================================================================================================
//
// parameter classes for photon conversion cases
//
//==================================================================================================
#ifndef DEFINE_PDE_PC_H
#define DEFINE_PDE_PC_H

#include "Cosmos.h"
#include "Definitions.h"
#include "Spectral_functions.h"
#include "routines.h"

#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

//==================================================================================================
//
// photon conversion parameters (heating mode = 10)
//
//==================================================================================================
double convert_gamma_to_eps(double gamma, double zcon, double m_X, Cosmos &cosm, string con_case);

class Photon_Conversion_pars
{
private:
    
    double xkDn_xkn_int(double Tin_TCMB, int pow);

public:

    // available models
    string con_case;
    int verbosity;           // define how much feedback
    
    // input parameters
    double Drho_rho, DN_N;   // both relative to the initial temperature
    double m_X;
    double eps_X;
    double gamma_X;          // alternative setup (==proxy for Drho/rho)

    // derived parameters
    double P1, P1_in;        // conversion probability at x=1 and xin=1.0
    double zcon;             // conversion redshift for Gaussian f(z)
    double DT_TCMB;          // change of the initial to final temperature
    double DTN_Tin;          // DTN/T|in based on number integral
    
    Photon_Conversion_pars()
    {
        verbosity=-1;
        con_case="dark-photon";
        Drho_rho=DN_N=0.0;
        m_X=0.0;
        eps_X=gamma_X=0.0;
        
        P1=P1_in=0.0;
        zcon=0.0;
        DT_TCMB=DTN_Tin=0.0;
    }
    
    ~Photon_Conversion_pars(){}
    
    void set_params(double zcon, Cosmos &cosm);

    double P_con(double xin); // P_con=1-exp(-tau)
    double P_sur(double xin); // P_sur=1-P_con=exp(-tau)

    double Drho_rho_int(double Tin_TCMB);
    double DN_N_int(double Tin_TCMB);

    double DTin_TCMB();
    double DT_N_Tin();       // temperature based on Number density
    double xc_func(double zcon);

    // distortion approximations
    double nD_func(double x){ return G11_Int_pl/3.0/G21_Int_pl*nG_func(x)-nbb_func(x)/x; }
    double nA_func(double x){ return G31_Int_pl/3.0/G21_Int_pl*nG_func(x)-nbb_func(x)*x; }

    // output methods
    void output_Px(string path, double xmin, double xmax, int np=200);
    void output_Drho_DN_int(string path, double DTin_TCMB_min, double DTin_TCMB_max, int np=200);
    void output_Initial_condition(string path, double numin, double numax, int np=200);

    void create_sstring_input(std::ostringstream &str) const
    {
        str.precision(16);
        
        if(zcon==0.0)
            str << " photon conversion: parameters not set yet" << endl;
        else
        {
            str << " photon conversion: input parameters:" << endl;
            str << " photon conversion: case = " << con_case << endl;
            str << " photon conversion: m_X = " << m_X << endl;
            str << " photon conversion: eps_X = " << eps_X << endl;
            str << " photon conversion: gamma_X = " << gamma_X << endl;
        }
    }

    void create_sstring_derived(std::ostringstream &str) const
    {
        str.precision(16);

        if(zcon==0.0)
            str << " photon conversion: parameters not set yet" << endl;
        else
        {
            str << " photon conversion: derived parameters:" << endl;
            str << " photon conversion: zcon = " << zcon << endl;
            str << " photon conversion: Drho_rho = " << Drho_rho << endl;
            str << " photon conversion: DN_N = " << DN_N << endl;
            str << " photon conversion: P1 = " << P1 << endl;
            str << " photon conversion: P1_in = " << P1_in << endl;
            str << " photon conversion: DT_TCMB = " << DT_TCMB << endl;
            str << " photon conversion: DTN_Tin = " << DTN_Tin << endl;
        }
    }

    void create_sstring(std::ostringstream &str) const
    { create_sstring_input(str); create_sstring_derived(str); }
    
    void show_input() const
    { std::ostringstream str; create_sstring_input(str); cout << str.str() << endl; }
    void show_derived() const
    { std::ostringstream str; create_sstring_derived(str); cout << str.str() << endl; }
    void show() const
    { std::ostringstream str; create_sstring(str); cout << str.str() << endl; }
};

//==================================================================================================
//
// allows treatment of multiple conversions valid at late times when Drho/rho is always << 1
// This treatment assumes that the change DT/T of the CMB blackbody spectrum is negligible.
// This limits the treatment to cases z < 10^6
//
//==================================================================================================
class Photon_Conversion_pars_multiple
{
private:

    // single conversion
    double fz_single(double z, double zcon);

    // frequency grid in x=hnu/kTz
    int nx;
    vector<double> xa;
    
public:

    // available models
    string con_case;
    bool shift_G2;
    int verbosity;                     // define how much feedback
    
    double sig;                        // width for delta-function conversion [best not change...]
    
    // input parameters
    double m_X;
    double eps_X;
    double gamma_X;                    // alternative setup (==proxy for Drho/rho)
    double zcon_crit;                  // critical conversion redshift at which initial condition is used

    // derived parameters
    double zcon_max, zcon_min;         // maximal & minimal conversion redshift
    vector<vector<double> > zcon;      // conversion redshifts for Gaussian injection in z
    vector<vector<double> > gamma;     // gamma <--> P = 1-exp(-gamma) at all x and all conversion redshifts

    Photon_Conversion_pars_multiple()
    {
        verbosity=-1;
        con_case="dark-photon";
        shift_G2=0;
        m_X=0.0;
        eps_X=gamma_X=0.0;
        zcon_crit=1.0e+4;
        zcon_max=0.0;
        zcon_min=1.0e+6;
        
        sig=0.01;  // [best not change...]
    }
    
    ~Photon_Conversion_pars_multiple(){}
    
    void set_params(vector<double> xa, Cosmos &cosm);
    void set_gammas(double eps_X, Cosmos &cosm);

    // time-dependence of conversion process
    double dtau_con_dz(int ix, double z);
    double P_con(int ix); // cummulative conversion probability
    double P_sur(int ix); // cummulative survival probability
    void approx_solutions(double T0, vector<double> &nu_GHz, vector<double> &DI_l, vector<double> &DI_m);

    void output_dtau_con_dz(string path, double zmin, double zmax);
    void output_Px(string path);
    void output_approx_solution(string path, double T0=2.7255);
    void output_approximate_limits(double T0=2.7255);

    void create_sstring_input(std::ostringstream &str) const
    {
        str.precision(16);
        
        if(zcon.size()==0)
            str << " photon conversion multiple: parameters not set yet" << endl;
        else
        {
            str << " photon conversion multiple: input parameters:" << endl;
            str << " photon conversion multiple: case = " << con_case << endl;
            str << " photon conversion multiple: m_X = " << m_X << endl;
            str << " photon conversion multiple: eps_X = " << eps_X << endl;
            str << " photon conversion multiple: gamma_X = " << gamma_X << endl;
            str << " photon conversion multiple: zcon_crit = " << zcon_crit << endl;
            str << " photon conversion multiple: sig = " << sig << endl;
        }
    }

    void create_sstring_derived(std::ostringstream &str) const
    {
        str.precision(16);

        if(zcon.size()==0)
            str << " photon conversion multiple: parameters not set yet" << endl;
        else
        {
            str << " photon conversion multiple: derived parameters:" << endl;
            str << " photon conversion multiple: zcon_max = " << zcon_max << endl;
            str << " photon conversion multiple: zcon_min = " << zcon_min << endl;
        }
    }

    void create_sstring(std::ostringstream &str) const
    { create_sstring_input(str); create_sstring_derived(str); }
    
    void show_input() const
    { std::ostringstream str; create_sstring_input(str); cout << str.str() << endl; }
    void show_derived() const
    { std::ostringstream str; create_sstring_derived(str); cout << str.str() << endl; }
    void show() const
    { std::ostringstream str; create_sstring(str); cout << str.str() << endl; }
};

#endif
//==================================================================================================
//==================================================================================================
