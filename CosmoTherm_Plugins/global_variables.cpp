//==================================================================================================
// for passing on the data about cosmology and initial parameters
//==================================================================================================
struct Parameters_form_initfile {

    //==============================================================================================
    // CosmoTherm run variables
    //==============================================================================================
    string runmode;
    string path, addname;            // output path and extension at end of name
    int verbosity;                   // level of messages printed while running
    
    int pertmode;                    // for anisotropy computations
    int lmax, kpts;
    double kmin, kmax;               // in Mpc^-1
    
    //==============================================================================================
    // cosmological parameter structure as defined in Cosmos.h --> Class Cosmos
    //==============================================================================================
    Cosmos::parameters cosm_pars;    // defaults initially according to Cosmos-object settings
    bool set_reionization;
    
    //==============================================================================================
    // These are defined in Solve_PDE.h and provide the interface to the PDE problem setup.
    //==============================================================================================
    inputs_Solve_PDE SPDE_pars;
    
    //==============================================================================================
    // defaults
    //==============================================================================================
    Parameters_form_initfile()
    {
        runmode="default";
        path="./outputs/"; addname=".dat";
        verbosity=0;
        set_reionization=0;
    }

    void show() const
    {
        cout << " Parameters_form_initfile: " << endl;
        cout << " runmode= " << runmode << endl;
        cout << " path= " << path << " addname= " << addname << endl;
        cout << " verbosity= " << verbosity << endl;
        cout << " set reionization= " << set_reionization << endl;
        cout << endl;
    }
};

Parameters_form_initfile parameters;

//==================================================================================================
// for Cosmology object
//==================================================================================================
Cosmos cosmos;

//==================================================================================================
//==================================================================================================
