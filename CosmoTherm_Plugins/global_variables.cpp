//==============================================================================================
// Info for 'Greens' and 'visibility' runmodes
// for passing on the data about cosmology and initial parameters
//==================================================================================================

#include "global_variables.h"

Greens_info::Greens_info()
{
    nz=0;                    // 400 was the setting for Greens paper
    zup =5.0e+6;             // this was the original setting;
    zlow=1.0e+3;             // this was the original setting;
    zend=200.0;              // this was the original setting;
    Drho_rho=1.0e-5;
}

void Greens_info::show() const
{
    cout << " nz = " << nz << endl;
    cout << " zlow= " << scientific << zlow
         << " zup " << zup << " zend= " << zend << endl;
    cout << " Drho_rho = " << scientific << Drho_rho << endl;
}
//==================================================================================================

Visibility_info::Visibility_info() : Greens_info()
{
    scenario="delta-z";
}

void Visibility_info::show() const
{
    cout << " scenario = " << scenario << endl;
    Greens_info::show();
}
//==================================================================================================

Parameters_form_initfile::Parameters_form_initfile()
{
    runmode="default";
    path="./outputs/"; addname=".dat";
    verbosity=0;
}

void Parameters_form_initfile::show() const
{
    cout << " Parameters_form_initfile: " << endl;
    cout << " runmode= " << runmode << endl;
    cout << " path= " << path << " addname= " << addname << endl;
    cout << " verbosity= " << verbosity << endl;
    cout << endl;
}
//==================================================================================================
//==================================================================================================
