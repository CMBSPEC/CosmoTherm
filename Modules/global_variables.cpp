//==================================================================================================
// level of messages printed while running
//==================================================================================================
int show_Thermalize_mess=3;

//==================================================================================================
// for passing on the data about cosmology and initial parameters
//==================================================================================================
struct Parameters_form_initfile {
    int npts;
    double YP;
    double fHe;
    double To;
    double Nnu;
    double Omega0;    /* Omega matter    */
    double OmegaB;    /* Omega Baryons   */
    double OmegaK;    /* Omega Curvature */
    double OmegaL;    /* Omega Lambda    */
    double zstart;
    double zend;
    double F;
    double H0;
    double h100;
    double xmin, xmax;
    int Te_mode;
    double f_ann;
    double z_h;
    string path, addname;
    int pertmode;
};

Parameters_form_initfile parameters;

//==================================================================================================
// for Cosmology object
//==================================================================================================
Cosmos cosmos;

//==================================================================================================
//==================================================================================================
