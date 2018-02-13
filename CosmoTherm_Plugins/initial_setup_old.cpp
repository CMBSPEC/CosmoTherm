//==================================================================================================
//
// simple setup routines for thermalization code (old startup files)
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
void read_startup_data_old(string filename,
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
