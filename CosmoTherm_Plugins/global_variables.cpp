#include "global_variables.h"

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

Parameters_form_initfile parameters;

//==================================================================================================
// for Cosmology object
//==================================================================================================
Cosmos cosmos;

//==================================================================================================
//==================================================================================================
