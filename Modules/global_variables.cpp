//==================================================================================================
// level of messages printed while running
//==================================================================================================
int show_Thermalize_mess=1;

//==================================================================================================
// for passing on the data about cosmology and initial parameters
//==================================================================================================
struct Parameters_form_initfile {

    //==============================================================================================
    // CosmoTherm variables
    //==============================================================================================
    string path, addname;
    int pertmode;                    // for anisotropy computations
    int lmax, kpts;
    double kmin, kmax;               // in Mpc^-1
    
    //==============================================================================================
    // cosmological parameter structure as defined in Cosmos.h --> Class Cosmos
    //----------------------------------------------------------------------------------------------
    // This structure contains:
    //----------------------------------------------------------------------------------------------
    // initialization of redshift dependent function interpolations:
    //
    // double zstart, zend
    //----------------------------------------------------------------------------------------------
    // the usual cosmological parameters:
    //
    // double h100, T0, Yp, Nnu;
    // double Omega_m, Omega_b;      // Omega_m == Omega_cdm + Omega_b
    // double Omega_L, Omega_k;      // if Omega_L <= 0 set internally assuming Omega_tot=1
    //----------------------------------------------------------------------------------------------
    // recombination specific:
    //
    // double fudge;                 // old recfast recombination fudge factor [not used really]
    // double fDM_annihilation;      // DM annihilation efficiency
    // bool CR_correction;           // switch to include CosmoRec correction functions
    //----------------------------------------------------------------------------------------------
    Cosmos::parameters cosm_pars;    // defaults initially according to Cosmos-object settings
    
    //==============================================================================================
    // PDE problem variables. These are defined in Solve_PDE.h and provide the interface to the
    // PDE problem setup.
    //----------------------------------------------------------------------------------------------
    // This structure contains:
    //----------------------------------------------------------------------------------------------
    //
    //----------------------------------------------------------------------------------------------
    inputs_Solve_PDE SPDE_pars;
};

Parameters_form_initfile parameters;

//==================================================================================================
// for Cosmology object
//==================================================================================================
Cosmos cosmos;

//==================================================================================================
//==================================================================================================
