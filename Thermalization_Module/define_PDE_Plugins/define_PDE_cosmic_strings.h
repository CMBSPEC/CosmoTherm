// Author: Jens Chluba

//==================================================================================================
//
// cosmic string injection (heating mode = 9)
//
//==================================================================================================
#ifndef DEFINE_PDE_CS_H
#define DEFINE_PDE_CS_H

#include <iostream>
#include <sstream>

using std::cout;
using std::endl;

class Cosmic_String_pars
{
private:
    
    double omega_c_coef;

public:

    // input parameters
    double Gmu, cur, alpha, beta;
    double gamma_grav, gamma_gamma;
    bool add_matter_CS;
    bool ion_exc_heat;

    // derived parameters
    double crit_cur;
    double gamma_tot;
    double zeta_rho_CS, zeta_N_CS;
    double zion;             // redshift at which ionization treatment starts
    double zlow;             // redshift at which no more heat is added for photons at xmax < x < xLya
    double Ehigh;            // energy [eV] of high energy treatment at z<zion. Usually ==10.2eV

    Cosmic_String_pars()
    {
        Gmu=cur=0.0;
        alpha=0.18;
        beta=0.1;
        gamma_grav=100.0;
        gamma_gamma=10.0;
        add_matter_CS=0;
        ion_exc_heat=0;
        
        crit_cur=gamma_tot=zeta_rho_CS=zeta_N_CS=0.0;
        zion=zlow=0.0;
    }
    
    ~Cosmic_String_pars(){}
    
    void set_params(double Gmu, double cur, double alpha,
                    double gamma_grav, double gamma_gamma,
                    bool add_matter_CS, bool ion_exc_heat);
    void set_params();

    void create_sstring_input(std::ostringstream &str) const
    {
        str << " cosmic-string: input parameters:" << endl;
        str << " cosmic-string: Gmu = " << Gmu << endl;
        str << " cosmic-string: cur = " << cur << endl;
        str << " cosmic-string: alpha = " << alpha << endl;
        str << " cosmic-string: gamma_grav = " << gamma_grav << endl;
        str << " cosmic-string: gamma_gamma = " << gamma_gamma << endl;
        str << " cosmic-string: add_matter_CS = " << add_matter_CS << endl;
        str << " cosmic-string: ion_exc_heat = " << ion_exc_heat << endl;
    }
    
    void create_sstring_derived(std::ostringstream &str) const
    {
        str << " cosmic-string: derived parameters:" << endl;
        str << " cosmic-string: crit_cur = " << crit_cur << endl;
        str << " cosmic-string: gamma_tot = " << gamma_tot << endl;
        str << " cosmic-string: zeta_rho_CS = " << zeta_rho_CS << endl;
        str << " cosmic-string: zeta_N_CS = " << zeta_N_CS << endl;
    }
    
    void create_sstring(std::ostringstream &str) const
    { create_sstring_input(str); create_sstring_derived(str); }
    
    void show_input() const
    { std::ostringstream str; create_sstring_input(str); cout << str.str() << endl; }
    void show_derived() const
    { std::ostringstream str; create_sstring_derived(str); cout << str.str() << endl; }
    void show() const
    { std::ostringstream str; create_sstring(str); cout << str.str() << endl; }

    double omega_c(double t_GeV) const { return omega_c_coef/t_GeV; }
};

#endif
//==================================================================================================
//==================================================================================================
