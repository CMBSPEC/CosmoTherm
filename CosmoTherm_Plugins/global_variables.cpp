//==============================================================================================
// Info for 'Greens' and 'visibility' runmodes
//==============================================================================================
struct Greens_info
{
    int nz;                      // number of intermediate heating redshifts
    double zlow, zup;            // lower and upper heating redshift
    double zend;                 // ending redshift for run of Cosmotherm
    double Drho_rho;             // total energy injection

    Greens_info()
    {
        nz=0;                    // 400 was the setting for Greens paper
        zup =5.0e+6;             // this was the original setting;
        zlow=1.0e+3;             // this was the original setting;
        zend=200.0;              // this was the original setting;
        Drho_rho=1.0e-5;
    }

    void show() const
    {
        cout << " nz = " << nz << endl;
        cout << " zlow= " << scientific << zlow
             << " zup " << zup << " zend= " << zend << endl;
        cout << " Drho_rho = " << scientific << Drho_rho << endl;
    }
};

struct Visibility_info : Greens_info
{
    string scenario;             // 'decay'   == decaying particle case
                                 // 'delta-t' == quasi-instantaneous at t = tcos(z_h)
                                 // 'delta-z' == quasi-instantaneous in z = z_h

    Visibility_info() : Greens_info()
    {
        scenario="delta-z";
    }

    void show() const
    {
        cout << " scenario = " << scenario << endl;
        Greens_info::show();
    }
};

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
    Greens_info Greens;

    // visibility function setups
    Visibility_info Vis;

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
    }

    void show() const
    {
        cout << " Parameters_from_initfile: " << endl;
        cout << " runmode= " << runmode << endl;
        cout << " path= " << path << " addname= " << addname << endl;
        cout << " verbosity= " << verbosity << endl;

        if(runmode=="Greens")
        {
            cout << " Greens function setup: " << endl;
            Greens.show();
        }
        else if(runmode=="visibility")
        {
            cout << " Visibility setup: " << endl;
            Vis.show();
        }
    }
};

//==================================================================================================
//==================================================================================================
