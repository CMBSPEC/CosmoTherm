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
void set_startup_data(double params[14], Parameters_form_initfile &inparams)
{
    //==============================================================================================
    // params has to contain 11 parameters in the following sequence: 
    // nzpts, zs, ze, Y_p, T0, OmT, OmB, OmL, OmK, h100, fudge
    // if the fudge factor ==0.0 --> will use standard value 1.14
    //==============================================================================================
    
    inparams.npts=(int)params[0];
    inparams.zstart=params[1];
    inparams.zend=params[2];
    inparams.xmin=params[3];
    inparams.xmax=params[4];
    inparams.YP=params[5];
    inparams.To=params[6];
    inparams.Omega0=params[7];
    inparams.OmegaB=params[8];
    inparams.OmegaL=params[9];
    inparams.OmegaK=params[10];
    inparams.h100 = params[11];
    inparams.Nnu  = params[12];
    if(params[13]==0.0) inparams.F=1.14;
    else    inparams.F=params[13];
    
    inparams.H0 = params[11]*100.0*1.0e+5/const_Mpc;
    inparams.fHe=cosmos.fHe(params[5]);
    
    return;
}


//==================================================================================================
//
// set cosmology object
//
//==================================================================================================
void set_cosmology(Parameters_form_initfile &inparams, Cosmos &cosmos, double fDM_ann, int CR_corr)
{
    //==============================================================================================
    // for the interpolation function for Xe in Cosmos class
    //==============================================================================================
    double dens[7];
    //==============================================================================================
    
    if(show_Thermalize_mess>=2) print_message(" Initializing cosmology object ");
    
    dens[0]=inparams.Omega0+inparams.OmegaL+inparams.OmegaK; 
    dens[1]=inparams.Omega0*pow(inparams.h100, 2);
    dens[2]=inparams.OmegaB*pow(inparams.h100, 2);
    dens[3]=inparams.OmegaL;
    dens[4]=inparams.F;
    dens[5]=fDM_ann;
    dens[6]=CR_corr;
    
    //==============================================================================================
    // initializing cosmos object...
    //==============================================================================================
    cosmos.init(inparams.h100, inparams.To, inparams.YP, dens, 
                inparams.zstart, 1.0e-10, inparams.Nnu);
    
    cosmos.init_splines();
    
    if(show_Thermalize_mess>=2) cosmos.display_cosmology();
    
    return;
}


//==================================================================================================
//
// setting the startup parameters according to param[12]
//
//==================================================================================================
void set_startup_data(string filename, double param[14], 
                      Parameters_form_initfile &inparams, 
                      Cosmos &cos, int wait=0)
{
    if(show_Thermalize_mess>=0) cout << endl;
    
    //==============================================================================================
    // compute Omega_L according to Omega_K
    //==============================================================================================
    if(param[9]<=0.0) param[9]=1.0-param[7]-param[10]-cos.calc_Orel(param[6], param[12], param[11]);
    
    if(show_Thermalize_mess>=1)
    {
        if(filename!="") cout << " Using parameters corresponding to " << filename << endl;
        cout << "\n zs: " << param[1] << "\t ze: " << param[2] << "\t nzpts: " 
             << (int)param[0] << endl;
        cout << " Y_p: " << param[5] << "\t TCMB: " << param[6] << endl;
        cout << " OmegaM: " << param[7] << "\t OmegaB: " << param[8] 
             << "\n OmegaL: " << param[9] << "\t OmegaK: " << param[10] 
             << "\t Omega_rel: " << cos.calc_Orel(param[6], param[12], param[11]) 
             << " Nnu= " << param[12] << endl;
        cout << " Hubble constant in units of 100 km s-1 Mpc-1: " << param[11] << endl;
        cout << " Fudge factor for H recombination: " << param[13] << endl;
    }
            
    set_startup_data(param, inparams);
    
    if(show_Thermalize_mess>=0)
    {
        cout << "\n output-path: " << inparams.path << endl;
        cout << " addname    : " << inparams.addname << endl;
    }
    
    set_cosmology(inparams, cos, inparams.Te_mode==1 ? inparams.f_ann : 0, 1); 

    print_message(" Te-mode ");
    
    if(inparams.Te_mode==0) 
    {
        if(show_Thermalize_mess>=0) 
            cout << " No external heating is included into computation." << endl;
            
        inparams.f_ann=inparams.z_h=0.0;
    }            
    else if(inparams.Te_mode==1) 
    {
        if(show_Thermalize_mess>=0) 
        {
            cout << " Heating by annihilating particles."
                 << "\n Injection efficiency f_ann = " << inparams.f_ann << " eV s^-1"  << endl;
            
            if(inparams.f_ann>1.0e-23)
                cout << " You are exceeding the recommended values by a lot."
                     << " No garantee for results can be given...." << endl;
        }
        
        inparams.z_h=0.0;
    }            
    else if(inparams.Te_mode==2) 
    {
        if(show_Thermalize_mess>=0) 
        {
            cout << " Heating by decaying particles."
                 << "\n Effective lifetime of particle 1/Gamma_X = " << cos.t(inparams.z_h) 
                 << " sec " << endl;
            cout << " Assumed efficiency parameter f_X = " << inparams.f_ann << " eV" << endl;

            if(inparams.f_ann/inparams.z_h>160.0)
                cout << " You are exceeding the recommended values by a lot."
                     << " No garantee for results can be given...." << endl;
        }
    }                
    else if(inparams.Te_mode==3) 
    {
        if(show_Thermalize_mess>=0) 
        {
            cout << " Quasi-instantaneous heating."
                 << "\n Injection occurs at z_h = " << inparams.z_h << endl;
            cout << " Assumed efficiency parameter f_delta = " << inparams.f_ann << endl;
        }
    }                
    
    if(show_Thermalize_mess>=0) cout << endl;
    
    if(wait==1) wait_f_r();

    return;
}

//==================================================================================================
void read_startup_data(string filename, 
                       Parameters_form_initfile &inparams, 
                       Cosmos &cos, int wait=0)
{
    ifstream paramfile(filename.c_str());

    if(!paramfile)
    { 
        cerr << " read_startup_data :: Error opening parameter file. Exiting. " << endl; 
        exit(0); 
    }
    
    double param[14];
    read_entries_from_parameter_file(paramfile, param, inparams.path, inparams.addname, 
                                     inparams.Te_mode, inparams.f_ann, inparams.z_h, 
                                     inparams.pertmode);
    
    paramfile.close();
    
    set_startup_data(filename, param, inparams, cos, wait);
    
    return;
}   

//==================================================================================================
void read_startup_data_parser(string filename,
                              Parameters_form_initfile &inparams,
                              Cosmos &cos, int wait=0)
{
    file_content pfc;
    parser_read_file(filename, pfc);
    
    int ival, found;
    double dval;
    string sval;
    
    parser_read(pfc, "testing", dval, found, 1);
    
    parser_read(pfc, "notest", ival, found, 1);
    
    parser_read(pfc, "yyy", sval, found, 1);
    
    exit(0);
    
    //double param[14];
    //read_entries_from_parameter_file(paramfile, param, inparams.path, inparams.addname,
    //                                 inparams.Te_mode, inparams.f_ann, inparams.z_h,
    //                                 inparams.pertmode);
    
    //set_startup_data(filename, param, inparams, cos, wait);
    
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


