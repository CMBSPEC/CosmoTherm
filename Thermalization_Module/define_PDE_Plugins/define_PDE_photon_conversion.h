//==================================================================================================
//
// parameter classes for photon conversion cases
//
//==================================================================================================
#ifndef DEFINE_PDE_PC_H
#define DEFINE_PDE_PC_H

#include "Cosmos.h"
#include "define_PDE.h"

#include <string>

using namespace std;

//==================================================================================================
//
// photon conversion parameters (heating mode = 10)
//
//==================================================================================================
class Photon_Conversion_pars
{
private:

    // single conversion
    double fz_single(double z);

public:

    // available models
    string model;            // single : single-injection f(z)

    // input parameters
    double Drho_rho;

    // derived parameters
    double fcon_E;           // int dlnrho/dt dt =fcon_E
    double zcon;             // conversion redshift for Gaussian f(z)

    Photon_Conversion_pars()
    {
        model="single";
        Drho_rho=0.0;
        
        fcon_E=0.0;
        zcon=0.0;
    }
    
    ~Photon_Conversion_pars(){}
    
    void set_params(double Ir);

    // time-dependence of conversion process
    double fz_func(double z, double t);

    void create_sstring_input(std::ostringstream &str) const
    {
        str << " soft conversion: input parameters:" << endl;
        str << " soft conversion: model = " << model << endl;
        str << " soft conversion: Drho_rho = " << Drho_rho << endl;
        
        if(model=="single")
            str << " soft conversion: zcon = " << zcon << endl;
    }

    void create_sstring_derived(std::ostringstream &str) const
    {
        str << " soft conversion: derived parameters:" << endl;
        str << " soft conversion: fcon_E = " << fcon_E << endl;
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
