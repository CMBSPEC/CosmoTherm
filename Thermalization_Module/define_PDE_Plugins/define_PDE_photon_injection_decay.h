// Author: Jens Chluba

//==================================================================================================
//
// parameter classes for decaying particle photon injection cases
//
//==================================================================================================
#ifndef DEFINE_PDE_PI_H
#define DEFINE_PDE_PI_H

#include "Cosmos.h"

#include <iostream>
#include <sstream>
#include <string>

using namespace std;

//==================================================================================================
//
// Gaussian photon injection used in Bolliet, Chluba and Battye [https://arxiv.org/abs/2012.07292]
//
//==================================================================================================
class Photon_Injection_pars
{
private:
    

public:

    // input parameters
    double f_dec, DN_N, Drho_rho;
    double x_dec, Gamma_dec, sig_dec;
    bool stim;

    // derived parameters
    double x_crit, z_crit;

    Photon_Injection_pars()
    {
        f_dec=DN_N=Drho_rho=0.0;
        x_dec=Gamma_dec=0.0; sig_dec=0.05;
        stim=0;
        
        x_crit=z_crit=0.0;
    }
    
    ~Photon_Injection_pars(){}
    
    //double Ir = int_0^te Gamma exp(-Gamma t) dt // total release integral
    void set_params(double xmin);

    void create_sstring_input(std::ostringstream &str) const
    {
        str << " photon injection: input parameters:" << endl;
        str << " photon injection: f_dec = " << f_dec << endl;
        str << " photon injection: DN_N = " << DN_N << endl;
        str << " photon injection: Drho_rho = " << Drho_rho << endl;
        str << " photon injection: x_dec = " << x_dec << endl;
        str << " photon injection: Gamma_dec = " << Gamma_dec << endl;
        str << " photon injection: sig_dec = " << sig_dec << endl;
    }

    void create_sstring_derived(std::ostringstream &str) const
    {
        str << " photon injection: derived parameters:" << endl;
        str << " photon injection: x_crit = " << x_crit << endl;
        str << " photon injection: z_crit = " << z_crit << endl;
    }

    void create_sstring(std::ostringstream &str) const
    { create_sstring_input(str); create_sstring_derived(str); }
    
    void show_input() const
    { std::ostringstream str; create_sstring_input(str); cout << str.str() << endl; }
    void show_derived() const
    { std::ostringstream str; create_sstring_derived(str); cout << str.str() << endl; }
    void show() const
    { std::ostringstream str; create_sstring(str); cout << str.str() << endl; }
    
    // decay times with stimulated terms
    double t_dec_stim(double z, Cosmos &cosm);
};

//==================================================================================================
//
// soft photon emission parameters (heating mode = 8)
//
//==================================================================================================
class Soft_Photon_Injection_pars
{
private:

    // defintion of Ncdm / rho_CMB * f(z) ~ f(z)/(1+z) --> f(z) per dln (1+z)
    double fz_decay(double z, double t);
    double fz_power(double z, double t);
    double fz_single(double z, double t);

public:

    // available models
    string model;            // decay  : decaying f(z)
                             // power  : power-law f(z)
                             // single : single-injection f(z)

    // options for emission model
    string emission_model;   // M1: dn/dt ~ exp(-x/xav) / x^gamma
                             // M2: dn/dt ~ 1 / x^gamma at x<xmax

    // input parameters
    double fdm, Drho_rho, xinj;
    double Gamma_inj;
    double eps_soft, gamma;
    bool ion_exc_heat;

    // derived parameters
    double finj_E;           // dlnrho/dt =finj_E Gamma_inj exp(-Gamma_inj t)
    double finj_N;           // dlnN/dt   =finj_N Gamma_inj exp(-Gamma_inj t)
    double Gamma_norm;       // soft photon integral norm factor
    double zion;             // redshift at which ionization treatment starts
    double zlow;             // redshift at which no more heat is added for photons at xmax < x < xLya

    double power;         // power-law index of f(z)
    double zinj;          // redshift of injection for Gaussian f(z)

    Soft_Photon_Injection_pars()
    {
        model="decay";
        emission_model="M1";
        fdm=Drho_rho=xinj=Gamma_inj=0.0;
        eps_soft=1.0, gamma=3.0;
        ion_exc_heat=0;
        
        finj_E=finj_N=Gamma_norm=0.0;
        zion=zlow=0.0;
        power=1.0;
        zinj=0.0;
    }
    
    ~Soft_Photon_Injection_pars(){}
    
    //double Ir = int_0^te Gamma exp(-Gamma t) dt // total release integral
    // fdm overwrites Drho/rho if set
    void set_params(double Ir, double O_DM_Og);

    // time-dependence of injection process
    double fz_func(double z, double t);

    void create_sstring_input(std::ostringstream &str) const
    {
        str << " soft emission: input parameters:" << endl;
        str << " soft emission: model = " << model << endl;
        str << " soft emission: emission model = " << emission_model << endl;
        str << " soft emission: fdm = " << fdm << endl;
        str << " soft emission: Drho_rho = " << Drho_rho << endl;
        str << " soft emission: xinj = " << xinj << endl;
        str << " soft emission: eps_soft = " << eps_soft << endl;
        str << " soft emission: gamma = " << gamma << endl;
        str << " soft emission: ion_exc_heat = " << ion_exc_heat << endl;
        
        if(model=="decay")
            str << " soft emission: Gamma_inj = " << Gamma_inj << endl;
        if(model=="power")
            str << " soft emission: power = " << power << endl;
        if(model=="single")
            str << " soft emission: zinj = " << zinj << endl;
    }

    void create_sstring_derived(std::ostringstream &str) const
    {
        str << " soft emission: derived parameters:" << endl;
        str << " soft emission: finj_N = " << finj_N << endl;
        str << " soft emission: finj_E = " << finj_E << endl;
        str << " soft emission: Gamma_norm = " << Gamma_norm << endl;
        str << " soft emission: zion = " << zion << endl;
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
