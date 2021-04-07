//==================================================================================================
// for passing on the data about cosmology and initial parameters
//==================================================================================================
struct Parameters_from_initfile {

    //==============================================================================================
    // CosmoTherm run variables
    //==============================================================================================
    string runmode;
    string path, addname;            // output path and extension at end of name
    int verbosity;                   // level of messages printed while running
    
    int pertmode;                    // for anisotropy computations
    int lmax, kpts;
    double kmin, kmax;               // in Mpc^-1

    // driver info for energy injection Greens function setup [see https://arxiv.org/pdf/1304.6120]
    int Greens_nz;                   // number of intermediate heating redshifts
    double Greens_zlow, Greens_zup;  // lower and upper heating redshift
    double Greens_zend;              // ending redshift for run of Cosmotherm

    //==============================================================================================
    // cosmological parameter structure as defined in Cosmos.h --> Class Cosmos
    //==============================================================================================
    Cosmos::parameters cosm_pars;    // defaults initially according to Cosmos-object settings
    
    //==============================================================================================
    // These are defined in Solve_PDE.h and provide the interface to the PDE problem setup.
    //==============================================================================================
    inputs_Solve_PDE SPDE_pars;
    
    //==============================================================================================
    // defaults
    //==============================================================================================
    Parameters_from_initfile()
    {
        runmode="default";
        path="./outputs/"; addname=".dat";
        verbosity=0;

        Greens_nz=0;        // 400 was the setting for
        Greens_zup =5.0e+6; // this was the original setting;
        Greens_zlow=1.0e+3; // this was the original setting;
        Greens_zend=200.0;  // this was the original setting;
    }

    void show() const
    {
        cout << " Parameters_from_initfile: " << endl;
        cout << " runmode= " << runmode << endl;
        cout << " path= " << path << " addname= " << addname << endl;
        cout << " verbosity= " << verbosity << endl;
        cout << " Greens: nz = " << Greens_nz << endl;
        cout << " Greens: zlow= " << scientific << Greens_zlow
             << " zup " << Greens_zup
             << " zend= " << Greens_zend;
        cout << endl;
    }
};

Parameters_from_initfile parameters;

//==================================================================================================
// for Cosmology object
//==================================================================================================
Cosmos cosmos;

//==================================================================================================
//==================================================================================================
