//==================================================================================================
//
// simple setup routines for thermalization code.
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2011
// last modification: June 2011
//
//==================================================================================================


//==================================================================================================
//
// reading startup parameters from startup file
//
//==================================================================================================
void read_entries_from_parameter_file(ifstream &paramfile, double *param, 
                                      string &path, string &add, 
                                      int &Te_mode, double &f_ann, double &z_h, 
                                      int &pertmode)
{
    for(int i=0; i<14; i++) paramfile >> param[i];
    
    paramfile >> Te_mode;
    paramfile >> f_ann;
    paramfile >> z_h;
    paramfile >> pertmode;
    
    paramfile >> path;
    paramfile >> add;
    
    return;
}

//==================================================================================================
void convert_startup_data(double params[14], Parameters_form_initfile &inp)
{
    //==============================================================================================
    // params has to contain 11 parameters in the following sequence: 
    // nzpts, zs, ze, Y_p, T0, OmT, OmB, OmL, OmK, h100, fudge
    // if the fudge factor ==0.0 --> will use standard value 1.14
    //==============================================================================================
    
    inp.npts=(int)params[0];
    inp.zstart=params[1];
    inp.zend=params[2];
    inp.xmin=params[3];
    inp.xmax=params[4];
    inp.YP=params[5];
    inp.To=params[6];
    inp.Omega0=params[7];
    inp.OmegaB=params[8];
    inp.OmegaL=params[9];
    inp.OmegaK=params[10];
    inp.h100 = params[11];
    inp.Nnu  = params[12];
    if(params[13]==0.0) inp.F=1.14;
    else    inp.F=params[13];
    
    inp.H0 = params[11]*100.0*1.0e+5/const_Mpc;
    inp.fHe=cosmos.fHe(params[5]);
    
    return;
}


//==================================================================================================
//
// set cosmology object
//
//==================================================================================================
void set_cosmology(Parameters_form_initfile &inp, Cosmos &cosmos, double fDM_ann, int CR_corr)
{
    //==============================================================================================
    // for the interpolation function for Xe in Cosmos class
    //==============================================================================================
    double dens[7];
    //==============================================================================================
    
    if(show_Thermalize_mess>=2) print_message(" Initializing cosmology object ");
    
    dens[0]=inp.Omega0+inp.OmegaL+inp.OmegaK;
    dens[1]=inp.Omega0*pow(inp.h100, 2);
    dens[2]=inp.OmegaB*pow(inp.h100, 2);
    dens[3]=inp.OmegaL;
    dens[4]=inp.F;
    dens[5]=fDM_ann;
    dens[6]=CR_corr;
    
    //==============================================================================================
    // initializing cosmos object...
    //==============================================================================================
    cosmos.init(inp.h100, inp.To, inp.YP, dens, inp.zstart, 1.0e-10, inp.Nnu);
    
    cosmos.init_splines();
    
    if(show_Thermalize_mess>=2) cosmos.display_cosmology();
    
    return;
}


//==================================================================================================
//
// setting the startup parameters according to param[12]
//
//==================================================================================================
void set_startup_data(string filename,
                      Parameters_form_initfile &inp,
                      Cosmos &cos, int wait=0)
{
    if(show_Thermalize_mess>=0) cout << endl;
    
    //==============================================================================================
    // compute Omega_L according to Omega_K
    //==============================================================================================
    if(inp.OmegaL<=0.0)
        inp.OmegaL=1.0-inp.Omega0-inp.OmegaK-cos.calc_Orel(inp.To, inp.Nnu, inp.h100);
    
    if(show_Thermalize_mess>=1)
    {
        if(filename!="") cout << " Using parameters corresponding to " << filename << endl;
        cout << "\n zs: " << inp.zstart << "\t ze: " << inp.zend << "\t nzpts: "
             << inp.npts << endl;
        cout << " Y_p: " << inp.YP << "\t TCMB: " << inp.To << endl;
        cout << " OmegaM: " << inp.Omega0 << "\t OmegaB: " << inp.OmegaB
             << "\n OmegaL: " << inp.OmegaL << "\t OmegaK: " << inp.OmegaK
             << "\t Omega_rel: " << cos.calc_Orel(inp.To, inp.Nnu, inp.h100)
             << " Nnu= " << inp.Nnu << endl;
        cout << " Hubble constant in units of 100 km s-1 Mpc-1: " << inp.h100 << endl;
        cout << " Fudge factor for H recombination: " << inp.F << endl;
    }
            
    if(show_Thermalize_mess>=0)
    {
        cout << "\n output-path: " << inp.path << endl;
        cout << " addname    : " << inp.addname << endl;
    }
    
    set_cosmology(inp, cos, inp.Te_mode==1 ? inp.f_ann : 0, 1);

    print_message(" Te-mode ");
    
    if(inp.Te_mode==0)
    {
        if(show_Thermalize_mess>=0) 
            cout << " No external heating is included into computation." << endl;
            
        inp.f_ann=inp.z_h=0.0;
    }            
    else if(inp.Te_mode==1)
    {
        if(show_Thermalize_mess>=0) 
        {
            cout << " Heating by annihilating particles."
                 << "\n Injection efficiency f_ann = " << inp.f_ann << " eV s^-1"  << endl;
            
            if(inp.f_ann>1.0e-23)
                cout << " You are exceeding the recommended values by a lot."
                     << " No garantee for results can be given...." << endl;
        }
        
        inp.z_h=0.0;
    }            
    else if(inp.Te_mode==2)
    {
        if(show_Thermalize_mess>=0) 
        {
            cout << " Heating by decaying particles."
                 << "\n Effective lifetime of particle 1/Gamma_X = " << cos.t(inp.z_h)
                 << " sec " << endl;
            cout << " Assumed efficiency parameter f_X = " << inp.f_ann << " eV" << endl;

            if(inp.f_ann/inp.z_h>160.0)
                cout << " You are exceeding the recommended values by a lot."
                     << " No garantee for results can be given...." << endl;
        }
    }                
    else if(inp.Te_mode==3)
    {
        if(show_Thermalize_mess>=0) 
        {
            cout << " Quasi-instantaneous heating."
                 << "\n Injection occurs at z_h = " << inp.z_h << endl;
            cout << " Assumed efficiency parameter f_delta = " << inp.f_ann << endl;
        }
    }                
    
    if(show_Thermalize_mess>=0) cout << endl;
    
    if(wait==1) wait_f_r();

    return;
}

//==================================================================================================
void read_startup_data(string filename, 
                       Parameters_form_initfile &inp,
                       Cosmos &cos, int wait=0)
{
    ifstream paramfile(filename.c_str());

    if(!paramfile)
    { 
        cerr << " read_startup_data :: Error opening parameter file. Exiting. " << endl; 
        exit(0); 
    }
    
    double param[14];
    read_entries_from_parameter_file(paramfile, param, inp.path, inp.addname,
                                     inp.Te_mode, inp.f_ann, inp.z_h,
                                     inp.pertmode);
    
    paramfile.close();
    
    convert_startup_data(param, inp);
    
    set_startup_data(filename, inp, cos, wait);
    
    return;
}   

//==================================================================================================
void read_startup_data_parser(string filename,
                              Parameters_form_initfile &inp,
                              Cosmos &cos, int wait=0)
{
    //==============================================================================================
    // set default values
    //==============================================================================================
    inp.npts=2000;
    inp.zstart=1.0e+6;
    inp.zend=200.0;
    inp.xmin=1.0e-5;
    inp.xmax=1.0e+2;
    // cosmology
    inp.YP=0.24;
    inp.To=2.726;
    inp.Omega0=0.26;
    inp.OmegaB=0.044;
    inp.OmegaL=0.0;
    inp.OmegaK=0.0;
    inp.h100=0.71;
    inp.Nnu=3.046;
    inp.F=1.14;
    // runmode specific
    inp.Te_mode=0;
    inp.path="./";
    inp.addname=".dat";
    inp.f_ann=0;
    inp.z_h=1.0;
    inp.pertmode=0;
    
    //==============================================================================================
    // read values (if given) from file
    //==============================================================================================
    int ival;
    bool found, show_params=1;
    double dval;
    string sval;
    
    file_content pfc;
    parser_read_file(filename, pfc, 0);
    
    //==============================================================================================
    // frequency grid setup and solver settings
    //==============================================================================================
    parser_read(pfc, "npts", ival, found, show_params);
    if(found) inp.npts=ival;

    parser_read(pfc, "zstart", dval, found, show_params);
    if(found) inp.zstart=dval;

    parser_read(pfc, "zend", dval, found, show_params);
    if(found) inp.zend=dval;

    parser_read(pfc, "xmin", dval, found, show_params);
    if(found) inp.xmin=dval;

    parser_read(pfc, "xmax", dval, found, show_params);
    if(found) inp.xmax=dval;

    parser_read(pfc, "Heating runmode", ival, found, show_params);
    if(found) inp.Te_mode=ival;

    parser_read(pfc, "efficiency parameter", dval, found, show_params);
    if(found) inp.f_ann=dval;

    parser_read(pfc, "time-scale parameter", dval, found, show_params);
    if(found) inp.z_h=dval;

    parser_read(pfc, "anisotropy mode", ival, found, show_params);
    if(found) inp.pertmode=ival;

    //==============================================================================================
    // cosmological parameters
    //==============================================================================================
    parser_read(pfc, "Yp", dval, found, show_params);
    if(found) inp.YP=dval;
    inp.fHe=cosmos.fHe(inp.YP);

    parser_read(pfc, "T0", dval, found, show_params);
    if(found) inp.To=dval;

    parser_read(pfc, "Omega_m", dval, found, show_params);
    if(found) inp.Omega0=dval;

    parser_read(pfc, "Omega_b", dval, found, show_params);
    if(found) inp.OmegaB=dval;

    parser_read(pfc, "Omega_L", dval, found, show_params);
    if(found) inp.OmegaL=dval;

    parser_read(pfc, "Omega_k", dval, found, show_params);
    if(found) inp.OmegaK=dval;

    parser_read(pfc, "h100", dval, found, show_params);
    if(found) inp.h100=dval;
    inp.H0 = inp.h100*100.0*1.0e+5/const_Mpc;  // 1.0e+5 km --> cm

    parser_read(pfc, "N_eff", dval, found, show_params);
    if(found) inp.Nnu=dval;

    //==============================================================================================
    // file names and output path
    //==============================================================================================
    parser_read(pfc, "path for output", sval, found, show_params);
    if(found) inp.path=sval;

    parser_read(pfc, "addition to filename at end", sval, found, show_params);
    if(found) inp.addname=sval;

    parser_free(pfc);
    
    //==============================================================================================
    // set parameters
    //==============================================================================================
    set_startup_data(filename, inp, cos, wait);
    
    return;
}

//==================================================================================================
//
// memory setup
//
//==================================================================================================

//==================================================================================================
// initialization of array dimensions
//==================================================================================================
void set_array_dimensions_and_parameters(int wait=0)
{
    //==============================================================================================
    
    if(wait==1) wait_f_r();
    
    return;
}

//==================================================================================================
void allocate()
{

    return;
}

//==================================================================================================
void deallocate()
{
    
    return;
}
//==================================================================================================
//==================================================================================================


