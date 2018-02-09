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
// set cosmology object
//
//==================================================================================================
void set_cosmology(Cosmos::parameters &cosm_pars, Cosmos &cosmos, double fDM_ann, bool CR_corr)
{
    if(show_Thermalize_mess>=2) print_message(" Initializing cosmology object ");
    
    //==============================================================================================
    // initializing cosmos object...
    //==============================================================================================
    cosm_pars.fDM_annihilation=fDM_ann;
    cosm_pars.CR_correction=CR_corr;

    cosmos.init(cosm_pars);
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
    
    if(show_Thermalize_mess>=1)
    {
        if(filename!="") cout << " Using parameters corresponding to " << filename << endl;
        cout << "\n zs: " << inp.zstart << "\t ze: " << inp.zend << "\t nzpts: " << inp.npts << endl;
        cout << " Y_p: " << inp.cosm_pars.Yp << "\t TCMB: " << inp.cosm_pars.T0 << endl;
        cout << " Omega_m: " << inp.cosm_pars.Omega_m << "\t Omega_b: " << inp.cosm_pars.Omega_b
             << "\n Omega_sL: " << inp.cosm_pars.Omega_L << "\t Omega_k: " << inp.cosm_pars.Omega_k
             << "\t Omega_rel: " << cos.calc_Orel(inp.cosm_pars.T0, inp.cosm_pars.Nnu, inp.cosm_pars.h100)
             << " Nnu= " << inp.cosm_pars.Nnu << endl;
        cout << " Hubble constant in units of 100 km s-1 Mpc-1: " << inp.cosm_pars.h100 << endl;
        cout << " Fudge factor for H recombination: " << inp.cosm_pars.fudge << endl;
    }
            
    if(show_Thermalize_mess>=0)
    {
        cout << "\n output-path: " << inp.path << endl;
        cout << " addname    : " << inp.addname << endl;
    }

    //==============================================================================================
    // determine heating mode and give message
    //==============================================================================================
    print_message(" Heating-mode ");
    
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

    //==============================================================================================
    // setting cosmology object using cosmology parameters
    //==============================================================================================
    set_cosmology(inp.cosm_pars, cos, inp.Te_mode==1 ? inp.f_ann : 0, 1);
    
    if(show_Thermalize_mess>=0) cout << endl;
    
    if(wait==1) wait_f_r();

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
    inp.cosm_pars.zstart=inp.zstart;
    inp.cosm_pars.zend=inp.zend;
    inp.xmin=1.0e-5;
    inp.cosm_pars.Yp=0.24;
    inp.cosm_pars.T0=2.726;
    inp.cosm_pars.Omega_m=0.26;
    inp.cosm_pars.Omega_b=0.044;
    inp.cosm_pars.Omega_L=0.0;
    inp.cosm_pars.Omega_k=0.0;
    inp.cosm_pars.h100=0.71;
    inp.cosm_pars.Nnu=3.046;
    inp.cosm_pars.fudge=1.14;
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
    if(found) inp.zstart=inp.cosm_pars.zstart=dval;

    parser_read(pfc, "zend", dval, found, show_params);
    if(found) inp.zend=inp.cosm_pars.zend=dval;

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
    if(found) inp.cosm_pars.Yp=dval;

    parser_read(pfc, "T0", dval, found, show_params);
    if(found) inp.cosm_pars.T0=dval;

    parser_read(pfc, "Omega_m", dval, found, show_params);
    if(found) inp.cosm_pars.Omega_m=dval;

    parser_read(pfc, "Omega_b", dval, found, show_params);
    if(found) inp.cosm_pars.Omega_b=dval;

    parser_read(pfc, "Omega_L", dval, found, show_params);
    if(found) inp.cosm_pars.Omega_L=dval;

    parser_read(pfc, "Omega_k", dval, found, show_params);
    if(found) inp.cosm_pars.Omega_k=dval;

    parser_read(pfc, "h100", dval, found, show_params);
    if(found) inp.cosm_pars.h100=dval;

    parser_read(pfc, "N_eff", dval, found, show_params);
    if(found) inp.cosm_pars.Nnu=dval;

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
// reading startup parameters from startup file (old routines for old version of parameter files)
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
    // cosmological parameters
    inp.cosm_pars.zstart=inp.zstart;
    inp.cosm_pars.zend=inp.zend;
    inp.cosm_pars.Yp=params[5];
    inp.cosm_pars.T0=params[6];
    inp.cosm_pars.Omega_m=params[7];
    inp.cosm_pars.Omega_b=params[8];
    inp.cosm_pars.Omega_L=params[9];
    inp.cosm_pars.Omega_k=params[10];
    inp.cosm_pars.h100 = params[11];
    inp.cosm_pars.Nnu  = params[12];
    if(params[13]==0.0) inp.cosm_pars.fudge=1.14;
    else inp.cosm_pars.fudge=params[13];
    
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
//==================================================================================================


