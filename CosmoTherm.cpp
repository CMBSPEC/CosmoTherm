//==================================================================================================
//
// This code is supposed to compute the thermalization problem after some energy injection in the
// early universe. Different runmodes are available for DM annihilation, decaying particles,
// single energy injection.
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2011
// last modification: Dec 2017
//
//==================================================================================================
// 11/02/2018 moved some of the global CosmoTherm function to files in CosmoTherm_Plugins [JC]
// 04/12/2017 updated cosmology object, Recfast++ and physical constants file
// 19/12/2013 added runmode for Greens function of frequency injection

//==================================================================================================
// Standards
//==================================================================================================
#include <stdio.h>
#include <iostream>
#include <fstream>
#include <string>
#include <sstream>
#include <ctime>
#include <iomanip>
#include <cmath>
#include <limits.h>
#include <vector>

//==================================================================================================
// required libs
//==================================================================================================
#include "CosmoTherm.h"
#include "routines.h"
#include "parser.h"
#include "Cosmos.h"
#include "Anisotropies.hpp"
#include "GW_evolution.h"
#include "T2_approx.hpp"
#include "Integration_routines.h"
#include "spectral_shapes.hpp"
#include "freq_hierarchy.hpp"
#include "parameters_21cm_modelling.h" //JDMOD: Added 21cm modelling
#include "Heater_mixing_terms.hpp"

//==================================================================================================
// data likelihoods for quick estimates
//==================================================================================================
#include "Xe_PCA_module.hpp"
#include "Measurement_Likelihoods.hpp"
#include "Distortion_branching_ratios.h"
#include "Scalar-window-functions.h"

//==================================================================================================
// CosmoTherm labels
//==================================================================================================
double const_HI_A2s_1s = const_HI_A2s_1s_0;                         // initial setting of the values
double const_sigT      = const_sigT_0;
double const_HeI_A2s_1s = const_HeI_A2s_1s_0;

//==================================================================================================
// Thermalization problem setup
//==================================================================================================
#include "Solve_PDE.h"

//==================================================================================================
// namespaces
//==================================================================================================
using namespace std;

//==================================================================================================
// these are several Module (i.e. plugin) that are directly loaded when compiling. If there are
// changes to these files one should usually type "make clean" before "make"
//==================================================================================================
#include "global_variables.h"
#include "./CosmoTherm_Plugins/global_variables.cpp"
#include "./CosmoTherm_Plugins/global_functions.cpp"
#include "./CosmoTherm_Plugins/initial_setup.cpp"
#include "./CosmoTherm_Plugins/functions_Aniso_runmodes.cpp"
#include "./CosmoTherm_Plugins/Cooling_and_absorption_regimes.cpp"
#include "./CosmoTherm_Plugins/Cosmic_String_functions.cpp"
#include "./CosmoTherm_Plugins/Photon_conversion_functions.cpp"

//==================================================================================================
//
// Available heating modes (i.e., Mechanisms) with parameters set below
//
//==================================================================================================
//
//    heating_mode==0: no extra heating;
//    heating_mode==1: DM annihilation;
//    heating_mode==2: decaying particles;
//    heating_mode==3: quasi-instantaneous injection (Gaussian in cosmic time or redshift)
//    heating_mode==4: damping of acoustic waves;
//    heating_mode==5: tabulated energy injection history
//    heating_mode==6: const mu=1.4 Drho/rho at zi
//    heating_mode==7: photon injection [following C2015]
//    heating_mode==8: soft emission + heating setup
//    heating_mode==9: cosmic string setup
//    heating_mode==10: photon conversion
//
//==================================================================================================
Results_Data run_CosmoTherm_default(const Parameters_from_initfile &pars, Cosmos &cosm)
{
    //output_Ne_visibility(pars.path, pars.addname, cosm); exit(0);
    
    if(pars.verbosity>=0) print_message(" Starting thermalization computation");

    Results_Data results;
    inputs_Solve_PDE SPDE_pars=pars.SPDE_pars;
    SPDE_pars.RP.Set_verbosity_PDE_Solver(pars.verbosity-1);

    //===================================================================================
    //
    // heating modes 0-10
    //
    //===================================================================================
    int heating_mode=SPDE_pars.def_PDE_vars.heating_mode;

    if(heating_mode<=10)
    {
        //===========================================================================
        // CosmoTherm call
        //===========================================================================
        Solve_Thermalization_Problem(SPDE_pars, cosm, results);
    }
    else throw_error("CosmoTherm", "runmode not defined", 1);

    return results;
}

//==================================================================================================
// To create batch scripts for runs over parameters [13.03.2023 JC]
//==================================================================================================
void run_CosmoTherm_batch(Parameters_from_initfile &parameters)
{
    // this is the basic parameter file as it is present
    file_content pfc;
    parser_read_file(parameters.parameter_file, pfc, 0);
    
    batch_info b=parameters.batch;
    if(b.pcallid=="" || b.pname=="")
        throw_error("run_CosmoTherm_batch", "no batch info set", 1);

    // setup computation for various values of p
    vector<double> pv;
    if(b.pvals.size()==0)
        init_xarr(b.pmin, b.pmax, pv, b.np, (b.logscaling ? 1 : 0), 0);
    else pv=b.pvals;
    
    // decide if this is part of a multi-loop run
    bool single_loop=0;
    if(parameters.loop.pcallid=="" || parameters.loop.pname=="") single_loop=1;

    string path="./runfiles-batch/";
    create_directory_if_it_does_not_exist(path, 1);
    create_directory_if_it_does_not_exist(parameters.path, 1);
    
    vector<int> s_index(1, 0);
    do { s_index.push_back(b.chunk+s_index.back()); }
    while (s_index.back()<(int)pv.size());
    s_index.back()=pv.size();
    
    for(int s=0; s<(int)s_index.size()-1; s++)
    {
        string jobfile=path+"job.batch." + int_to_string(s);
        ofstream call_file(jobfile.c_str());
        
        call_file << "echo '\n'" << endl;
        call_file << "echo ' executing file " + path + jobfile + "'" << endl;
        call_file << "cd .." << endl;
        call_file << "export OMP_NUM_THREADS=1" << endl;
        
        int zeros_name=3;
        if(b.np>999) zeros_name=4;
        if(b.np>9999) zeros_name=5;

        for(int r=s_index[s]; r<s_index[s+1]; r++)
        {
            string add=b.pname + "_" +int_to_string(r+1, zeros_name)+parameters.addname;
            string npfile=path+"parameters."+add;
            ofstream pfile(npfile.c_str());
            
            // first write out old parameters
            pfile << "# old parameters from original input file " << endl << endl;
            for(int l=1; l<(int)pfc.lines.size(); l++)
                if(pfc.lines[l].size()>0)
                    pfile << pfc.lines[l] << endl;
            
            pfile << "\n# added batch mode settings [this overwrites above settings]\n\n";
            
            // run setups for single value of p
            string runmode=parameters.runmode;
            runmode.erase(runmode.end()-6, runmode.end()); // remove 'batch' part
            if(single_loop) pfile << endl << "runmode = " + runmode << endl;
            else
            {
                // do the loop setup only for 'default mode'
                if(runmode=="default") pfile << "runmode = default-loop" << endl;
                else throw_error("run_CosmoTherm_batch", "no loop mode for runmode = " + runmode, 3);
            }
            
            std::ostringstream str;
            str.clear();
            //if(parameters.path.back()=='/') parameters.path.pop_back();
            str << b.pcallid << " = " << pv[r] << endl;
            str << "path for output = " << parameters.path << "batch/" << endl;
            str << "addition to filename at end = _" << add << endl;
            
            if(!single_loop)
            {
                str << "loop: fixed pname = " << b.pname << endl;
                str << "loop: fixed val  = " << pv[r] << endl;
            }
            
            // silence code for multiple core runs
            //str << "write output = 0" << endl;
            str << "show video = 0" << endl;
            str << "verbosity level CosmoTherm  = -1" << endl;
            
            pfile << str.str();
            pfile.close();
            
            call_file << "echo ' ./CosmoTherm " + npfile << " > " +npfile+"-log &'" << endl;
            call_file << "./CosmoTherm " + npfile << " > " +npfile+"-log &" << endl;
            //call_file << "./CosmoTherm " + npfile << endl;
        }
        
        call_file.close();
        
        // make runfile executable
        change_to_executable(jobfile);
    }

    // submit runfiles
    system(("cd "+path+"; ./job.batch.0").c_str());
    
    if((int)s_index.size()>2)
    {
        system("echo '\n'");
        system("echo ' 'First part of job is running on $HOST;");
        system("echo ' You will need to submit the other parts manually on other machines'");
    }
}

//==================================================================================================
// run loop over single parameter [13.03.2023 JC]
//==================================================================================================
void run_CosmoTherm_default_loop(Parameters_from_initfile &parameters)
{
    batch_info l=parameters.loop;
    bool issecondloop=(l.fixed_pname!=""  ? 1 : 0);
    
    parameters.runmode="default";
    
    //===========================================================================
    // setup grid in log p
    //===========================================================================
    vector<double> pv;
    if(l.pvals.size()==0)
        init_xarr(l.pmin, l.pmax, pv, l.np, (l.logscaling ? 1 : 0), 0);
    else pv=l.pvals;

    //===========================================================================
    // CosmoTherm call for reference Xe
    //===========================================================================
    Parameters_from_initfile pref=parameters;
    
    if(pref.SPDE_pars.solver!="PDE" && pref.SPDE_pars.solver!="PDE-non-linear")
        throw_error("run_CosmoTherm_default_loop", "check PDE setting", 1);
    
    pref.SPDE_pars.def_PDE_vars.heating_mode=0;
    //pref.SPDE_pars.Grace_video=0;
    //pref.SPDE_pars.write_outputs=0;
    pref.verbosity=-1;
    
    //===========================================================================
    // reference run according to the parameters
    //===========================================================================
    cout << " performing reference run" << endl;

    Cosmos cosm_ref;
    pref.SPDE_pars.zs=1.0e+6;         // to make reference run less demanding
    set_startup_data(pref, cosm_ref);

    Results_Data res0=run_CosmoTherm_default(pref, cosm_ref);
    
    //===========================================================================
    // prepare directories
    //===========================================================================
    string root  =pref.path+"./Likelihood/";
    string rootDI=pref.path+"./DI/";
    string rootXe=pref.path+"./Xe/";
    string root21=pref.path+"./21cm/";

    create_directory_if_it_does_not_exist(pref.path, 1);
    create_directory_if_it_does_not_exist(root  , 1);
    create_directory_if_it_does_not_exist(rootDI, 1);
    create_directory_if_it_does_not_exist(rootXe, 1);
    create_directory_if_it_does_not_exist(root21, 1);

    //===========================================================================
    // analysis settings
    //===========================================================================
    Xe_PCA_basis XePCA;
    FIRAS_Data FIRAS(2.7255);
    PIXIE_Data PIXIE(2.7255, 5.0);
    ARCADE_Data ARC(1), ARCD(0);
    LLFSS_Data Dow(1), DowD(0);
    EDGES_Data EDGES;
    
    //===========================================================================
    // standard call over multiple cosmic string models
    //===========================================================================
    vector<Results_Data> resv(pv.size());
    
    cout << "\n Will perform PCA projection & other data checks\n" << endl;
    
    ofstream ofilep1p2((root+"./Like_"+l.pname+pref.addname).c_str());
    ofilep1p2.precision(8);
    
    ofilep1p2 << "# model number |";
    
    if(issecondloop) ofilep1p2 << " " << l.fixed_pname << " |";
    ofilep1p2 << " " << l.pname << " |";

    ofilep1p2 << " Xe |"
              << " FIRAS | FIRAS-T | FIRAS-Tgal | FIRAS-Tygal |"
              << " PIXIE | PIXIE-T | PIXIE-Ty |"
              << " ARCADE-lim | Dowell-lim |"
              << " ARCADE-lim + Dowell-lim |"
              << " ARCADE-det | Dowell-det |"
              << " ARCADE-det + Dowell-det | EDGES | tau |"
              << " y_FIRAS | y_FIRAS-T | y_FIRAS-Tgal | y_FIRAS-Tygal |"
              << " y_PIXIE | y_PIXIE-T | y_PIXIE-Ty " << endl;

    //double lnL_tau0=XePCA.lnLike_tau(res0.pyRes.z, res0.pyRes.Xe, cosm_ref);

    //===========================================================================
    // open parameter file for use in loop
    //===========================================================================
    Cosmos cosm;
    set_startup_data(parameters, cosm);

    Parameters_from_initfile pvar=parameters;

    file_content pfc;
    parser_read_file(pvar.parameter_file, pfc, 0);
    pfc.lines.push_back(""); // add one entry to lines to communicate parameter
    
    double p1=l.fixed_pval;
    for(int i=0; i<(int)pv.size(); i++)
    {
        //=======================================================================
        // main call
        //=======================================================================
        ostringstream parameter_str;
        string add="_"+l.pname+"_"+int_to_string(i+1, 3)+pref.addname;
        parameter_str << l.pcallid << " = " << pv[i] << endl;
        
        // this uses pfc to reset the parameters as if it was a new file
        pfc.lines.back()=parameter_str.str(); // set modified run parameter
        convert_entries(pfc, pvar, 0);
        //pvar.SPDE_pars.Grace_video=0;
        pvar.SPDE_pars.addname=add;
        //pvar.SPDE_pars.write_outputs=0;
        pvar.verbosity=-1;

        if(issecondloop) cout << " " << l.fixed_pname << " = " << p1;
        cout << " " << l.pname << " = " << pv[i] << endl;
        
        reset_startup_data(pvar, cosm);
        resv[i]=run_CosmoTherm_default(pvar, cosm);
        
        //=======================================================================
        // PCA projections and tau results
        //=======================================================================
        ofilep1p2 << i+1 << " ";
        if(issecondloop) ofilep1p2 << scientific << p1 << " ";
        ofilep1p2 << scientific << pv[i] << " ";
        
        vector<double> mui=XePCA.convert(resv[i].pyRes.z, resv[i].pyRes.Xe,
                                         res0   .pyRes.z, res0   .pyRes.Xe);
        
        vector<double> lnL=XePCA.lnLike(mui);
        
        vector<double> tau_results=XePCA.lnLike_tau(resv[i].pyRes.z, resv[i].pyRes.Xe,
                                                    res0   .pyRes.z, res0   .pyRes.Xe, cosm);

        //=======================================================================
        // checking other data tensions
        //=======================================================================
        vector<double> lnLFIRAS     =FIRAS.lnLike(resv[i].nu, resv[i].DI, 0, 0, 0);
        vector<double> lnLFIRAS_T   =FIRAS.lnLike(resv[i].nu, resv[i].DI, 1, 0, 0);
        vector<double> lnLFIRAS_Tgal=FIRAS.lnLike(resv[i].nu, resv[i].DI, 1, 0, 1);
        vector<double> lnLFIRAS_Tygal=FIRAS.lnLike(resv[i].nu, resv[i].DI, 1, 1, 1);

        vector<double> lnLPIXIE   =PIXIE.lnLike(resv[i].nu, resv[i].DI, 0, 0);
        vector<double> lnLPIXIE_T =PIXIE.lnLike(resv[i].nu, resv[i].DI, 1, 0);
        vector<double> lnLPIXIE_Ty=PIXIE.lnLike(resv[i].nu, resv[i].DI, 1, 1);
        
        double lnLARCADE =ARC  .lnLike(resv[i].nu, resv[i].DI);
        double lnLDowell =Dow  .lnLike(resv[i].nu, resv[i].DI);
        double lnLARCADED=ARCD .lnLike(resv[i].nu, resv[i].DI);
        double lnLDowellD=DowD .lnLike(resv[i].nu, resv[i].DI);
        double lnLEDGES  =EDGES.lnLike(resv[i].Sol21cm.za,
                                       resv[i].Sol21cm.dTba);

        //=======================================================================
        // output of likelihoods
        //=======================================================================
         ofilep1p2 << scientific
                   << lnL.back() << " "
                   << lnLFIRAS[0] << " " << lnLFIRAS_T[0] << " " << lnLFIRAS_Tgal[0] << " " << lnLFIRAS_Tygal[0] << " "
                   << lnLPIXIE[0] << " " << lnLPIXIE_T[0] << " " << lnLPIXIE_Ty  [0] << " "
                   //
                   << lnLARCADE << " " << lnLDowell << " "
                   << lnLARCADE+lnLDowell << " "
                   << lnLARCADED << " " << lnLDowellD << " "
                   << lnLARCADED+lnLDowellD << " "
                   << lnLEDGES << " " << tau_results.back() << " "
                   // y-values from deprojection
                   << lnLFIRAS[2] << " " << lnLFIRAS_T[2] << " " << lnLFIRAS_Tgal[2] << " " << lnLFIRAS_Tygal[2] << " "
                   << lnLPIXIE[2] << " " << lnLPIXIE_T[2] << " " << lnLPIXIE_Ty  [2] << " "
                   << endl;
        
        // free memory
        resv[i].pyRes.clear();

        //=======================================================================
        // output recombination histories spectra
        //=======================================================================
        ofstream ofileXe((rootXe+"./Xe"+add).c_str());
        ofileXe.precision(8);
        ofileXe << "# z | Xe | Te || tau = " << tau_results[0]
                << " tau_ref = " << tau_results[1]
                << " lnL_tau = " << tau_results.back()
                << " lnL_PCA = " << lnL.back() << endl;
        
        for(int iz=0; iz<(int)resv[i].pyRes.z.size(); iz++)
            ofileXe << scientific
                    << resv[i].pyRes.z [iz] << " "
                    << resv[i].pyRes.Xe[iz] << " "
                    << resv[i].pyRes.Te[iz] << endl;
        
        ofileXe.close();
        
        //=======================================================================
        // output 21cm signal
        //=======================================================================
        ofstream ofile21((root21+"./21cm"+add).c_str());
        ofile21.precision(8);
        ofile21 << "# z | Te | TR | TS | DTb " << endl;
        
        for(int iz=0; iz<(int)resv[i].Sol21cm.za.size(); iz++)
            ofile21 << scientific
                    << resv[i].Sol21cm.za [iz] << " "
                    << resv[i].Sol21cm.TMa[iz] << " "
                    << resv[i].Sol21cm.TRa[iz] << " "
                    << resv[i].Sol21cm.TSa[iz] << " "
                    << resv[i].Sol21cm.dTba[iz] << endl;
        
        ofile21.close();
    }
 
    ofilep1p2.close();

    //===========================================================================
    // output distortion spectra
    //===========================================================================
    ofstream ofileDI((rootDI+"./DI_"+l.pname+pref.addname).c_str());
    ofileDI.precision(8);
    if(issecondloop) ofileDI << "# " << l.fixed_pname << " = " << p1 << endl;
    ofileDI << "# " << l.pname << " | ref | ";
    for(int i=0; i<(int) pv.size(); i++) ofileDI << pv[i] << " ";
    ofileDI << endl;
    ofileDI << "# x | DIref | DI1 | ... | DIN [Jy/sr] " << endl;
    
    for(int ix=0; ix<(int)res0.pyRes.x.size(); ix++)
    {
        ofileDI << scientific << res0.pyRes.x[ix] << " " << res0.DI[ix] << " ";
        
        for(int i=0; i<(int) pv.size(); i++)
            ofileDI << scientific << resv[i].DI[ix] << " ";
        
        ofileDI << endl;
    }
    
    ofileDI.close();
    parser_free(pfc);

    return;
}

//==================================================================================================
//
// run-mode to compute distortion visibilities (including large release cases) [added SKA&JC]
//
//==================================================================================================
void compute_visibility(const Parameters_from_initfile &pars, Cosmos &cosm)
{
    inputs_Solve_PDE SPDE_pars=pars.SPDE_pars;
    SPDE_pars.RP.Set_verbosity_PDE_Solver(pars.verbosity-1);

    //===============================================================================
    // settings for various cases
    //===============================================================================
    if(pars.Vis.scenario=="decay") SPDE_pars.def_PDE_vars.heating_mode=2;
    else if(pars.Vis.scenario=="delta-t")
    {
        SPDE_pars.def_PDE_vars.heating_mode=3;
        SPDE_pars.def_PDE_vars.variable_h="time";
    }
    else if(pars.Vis.scenario=="delta-z")
    {
        SPDE_pars.def_PDE_vars.heating_mode=3;
        SPDE_pars.def_PDE_vars.variable_h="redshift";
    }
    else if(pars.Vis.scenario=="const-mu") SPDE_pars.def_PDE_vars.heating_mode=6;
    else throw_error("compute_visibility", "please choose a valid scenario", 1);

    //===============================================================================
    // solver settings
    //===============================================================================
    if(pars.Vis.scenario=="decay") SPDE_pars.RP.No_careful_initial_part();
    else SPDE_pars.RP.Do_careful_initial_part();

    SPDE_pars.RP.Do_temperature_shift();
    SPDE_pars.RP.No_overshooting();
    SPDE_pars.RP.eps_thresh=0.75;            // it turns out to be very important at high z
    SPDE_pars.def_PDE_vars.include_Hubble=0; // no Hubble cooling included
    SPDE_pars.ze=pars.Vis.zend;

    //===============================================================================
    int nzp=pars.Vis.nz;
    vector<double> zv_arr(nzp);
    init_xarr(pars.Vis.zlow, pars.Vis.zup, &zv_arr[0], nzp, 1, 0);

    string name=pars.path+"visibility."+pars.Vis.scenario+pars.addname;
    ofstream ofile(name.c_str());
    ofile.precision(10);

    //===============================================================================
    double start_fac=1.0;
    if(pars.Vis.scenario=="decay") start_fac=3.0;
    else if(pars.Vis.scenario=="delta-t") start_fac=1.1;
    else if(pars.Vis.scenario=="delta-z") start_fac=1.01;

    //===============================================================================
    // conversion of Drho_rho input
    //===============================================================================
    double Drho_rho_CMB=pars.Vis.Drho_rho;
    double Drho_rho_in =pars.Vis.Drho_rho/(1.0-pars.Vis.Drho_rho);

    ofile << "# using Drho/rho|initial = " << Drho_rho_in
          << " or Drho/rho|CMB = " << Drho_rho_CMB
          << " and ze = " << SPDE_pars.ze << endl;

    if(pars.Vis.scenario=="decay") ofile << "# z_X | Gamma_X | t_X | f_X ";
    else if(pars.Vis.scenario=="const-mu") ofile << "# z_mu | Jmu ";
    else ofile << "# z_h | f_h ";

    // common to all cases
    ofile << "| Drho_rho_d | Jd | Tg_Tz | Te_Tg " << endl;

    //===============================================================================
    // output spectral distortion visibility function
    //===============================================================================
    for(int i_hl=0; i_hl<nzp; i_hl++)
    {
        std::ostringstream str;
        vector<Results_Data> results;

        ofile << scientific << zv_arr[i_hl] << " ";

        if(pars.Vis.scenario=="decay")
        {
            SPDE_pars.def_PDE_vars.z_X=           zv_arr[i_hl];
            SPDE_pars.zs              = max(1.0e+7, start_fac*zv_arr[i_hl]);
            SPDE_pars.addname=".z_X_"+int_to_string(i_hl, 3)+pars.addname;
            SPDE_pars.def_PDE_vars.f_X=SPDE_pars.def_PDE_vars.z_X;
            SPDE_pars.def_PDE_vars.Drho_rho=pars.Vis.Drho_rho;
            double Gamma_dec=1.0/cosm.t(SPDE_pars.def_PDE_vars.z_X);

            str << " Entering run for z_X = " << zv_arr[i_hl]
                << " with Drho/rho = " << SPDE_pars.def_PDE_vars.Drho_rho;
            ofile << Gamma_dec << " " << 1.0/Gamma_dec << " ";
        }
        else if(pars.Vis.scenario=="const-mu")
        {
            SPDE_pars.def_PDE_vars.mu_in=1.401*pars.Vis.Drho_rho;
            SPDE_pars.zs                = zv_arr[i_hl];
            SPDE_pars.addname=".z_mu_"+int_to_string(i_hl, 3)+pars.addname;

            str << " Entering run for z_mu = " << zv_arr[i_hl]
                << " with mu_in = " << SPDE_pars.def_PDE_vars.mu_in;
        }
        else
        {
            SPDE_pars.def_PDE_vars.z_h=           zv_arr[i_hl];
            SPDE_pars.zs              = start_fac*zv_arr[i_hl];
            SPDE_pars.addname=".z_h_"+int_to_string(i_hl, 3)+pars.addname;

            SPDE_pars.def_PDE_vars.f_h= pars.Vis.Drho_rho;

            str << " Entering run for z_h = " << zv_arr[i_hl]
                << " with f_h = " << SPDE_pars.def_PDE_vars.f_h;
            ofile << SPDE_pars.def_PDE_vars.f_h << " ";
        }

        //===========================================================================
        // CosmoTherm call
        //===========================================================================
        print_message(str.str());

        Solve_Thermalization_Problem(SPDE_pars, cosm, results);

        for(int k=0; k<(int)results.size(); k++)
        {
            cout << " Energy visibility for solver-mode " << results[k].solver_mode
                 << " at ze = " << SPDE_pars.ze << " is " << results[k].Jd << endl;

            if(pars.Vis.scenario=="decay") ofile << results[k].f_X << " ";
            if(pars.Vis.scenario=="const-mu") ofile << results[k].Jmu << " ";

            ofile << results[k].Drho_rho_d << " "
                  //<< results[k].Jd << " "
                  // use corrected total energy since zstart was set to avoid long loss period
                  << results[k].Drho_rho_d/pars.Vis.Drho_rho << " "
                  << results[k].Tg_Tz << " "
                  << results[k].Te_Tg << " ";
        }

        cout << endl;
        ofile << endl;

        // check how small mu is and exit is very small...
        if(results[0].Drho_rho_d/pars.Vis.Drho_rho<=1.0e-12) break;
    }

    ofile.close();

    return;
}

//==================================================================================================
//
// do delta-function energy injections [added 06.04.2013 and modified 22.03.2021]
//
//==================================================================================================
// for details see https://arxiv.org/pdf/1304.6120
//--------------------------------------------------------------------------------------------------
void compute_Greens_function_z(const Parameters_from_initfile &pars, Cosmos &cosm)
{
    if(pars.verbosity>=0)
        print_message(" Starting thermalization computation for heating Greens function");

    inputs_Solve_PDE SPDE_pars=pars.SPDE_pars;
    SPDE_pars.RP.Set_verbosity_PDE_Solver(pars.verbosity-1);

    SPDE_pars.RP.Do_temperature_shift();
    SPDE_pars.RP.No_overshooting();

    SPDE_pars.def_PDE_vars.heating_mode=3;   // single energy injections in z
    SPDE_pars.def_PDE_vars.variable_h="redshift";
    SPDE_pars.def_PDE_vars.include_Hubble=0; // no Hubble cooling included
    SPDE_pars.ze=pars.Greens.zend;
    SPDE_pars.zlate=0.0;                     // do not use late solver
    SPDE_pars.special_outputs="Greens";

    int nzp=pars.Greens.nz;
    vector<double> zsarr(nzp);
    init_xarr(pars.Greens.zlow, pars.Greens.zup, &zsarr[0], nzp, 1, 0);

    for(int k=0; k<nzp; k++)
    {
        SPDE_pars.ze=pars.Greens.zend;
        SPDE_pars.zs=zsarr[k]*1.2; // start heating a bit before injection redshift
        SPDE_pars.def_PDE_vars.z_h=zsarr[k];             // heating redshift
        SPDE_pars.def_PDE_vars.f_h=pars.Greens.Drho_rho; // total energy injection

        SPDE_pars.addname=".k_"+int_to_string(k, 3)+pars.addname;

        cout << " Greens run for z_h= " << SPDE_pars.def_PDE_vars.z_h << endl;

        //===========================================================================
        // CosmoTherm call
        //===========================================================================
        Solve_Thermalization_Problem(SPDE_pars, cosm);
    }
}

//=======================================================================================
//
// do delta-function injection at various nu [added 19.12.2013]
//
//=======================================================================================
// for details see https://arxiv.org/pdf/1506.06582
//---------------------------------------------------------------------------------------
void compute_Greens_function_nu(const Parameters_from_initfile &pars, Cosmos &cosm)
{
    inputs_Solve_PDE SPDE_pars=pars.SPDE_pars;
    SPDE_pars.RP.Set_verbosity_PDE_Solver(pars.verbosity-1);

    SPDE_pars.def_PDE_vars.heating_mode=7;
    SPDE_pars.def_PDE_vars.include_Hubble=0; // no Hubble cooling included
    SPDE_pars.def_PDE_vars.DN_N=-1.0e-8;
    SPDE_pars.ze=200.0;
    SPDE_pars.zlate=0.0;                     // do not use late solver
    SPDE_pars.special_outputs="Greens-nu";

    string addnm=pars.addname;

    //int nx0=10;
    //double x0arr[10]={0.001, 0.005, 0.01, 0.05, 0.1, 0.5, 1.0, 3.6, 5.0, 10.0};
    //string x0starr[10]={".x0_0.001", ".x0_0.005", ".x0_0.01", ".x0_0.05", ".x0_0.1",
    //                    ".x0_0.5", ".x0_1.0", ".x0_3.6", ".x0_5.0", ".x0_10.0"};

    int nx0=30;
    vector<double> x0arr;
    init_xarr(1.0e-3, 15.0, x0arr, nx0, 1, 0);

    ofstream ofile((pars.path+"visibility.xinj"+addnm).c_str());
    ofile.precision(16);

    // save initial values for x-range
    double xmin=SPDE_pars.xmin, xmax=SPDE_pars.xmax;

    for(int k=nx0-1; k>=0; k--)
    {
        Results_Data results;
        //string addnmk=x0starr[k]+addnm;
        SPDE_pars.addname="-"+int_to_string(k)+addnm;
        double xlow=xmin, xup=xmax;

        // to allow varying frequency range
        SPDE_pars.xmin=xlow;
        SPDE_pars.xmax=xup;
        SPDE_pars.def_PDE_vars.xinj=x0arr[k];

        //===========================================================================
        // CosmoTherm call
        //===========================================================================
        Solve_Thermalization_Problem(SPDE_pars, cosm, results);

        ofile << scientific << x0arr[k] << " " << results.JN << " " << results.Jrho
                                        << " " << results.Jd << " " << results.JrhoN
                                        << " " << results.Jrho/results.JN
                                        << " " << 1.401*x0arr[k]*0.3702*results.Jd
                                        << endl;
    }

    ofile.close();
}

//=======================================================================================
//
// do delta-function injection at nu0 and various redshifts [added 19.12.2013]
//
//=======================================================================================
// for details see https://arxiv.org/pdf/1506.06582
//---------------------------------------------------------------------------------------
void compute_Greens_function_nu_z(const Parameters_from_initfile &pars, Cosmos &cosm)
{
    inputs_Solve_PDE SPDE_pars=pars.SPDE_pars;
    SPDE_pars.RP.Set_verbosity_PDE_Solver(pars.verbosity-1);

    SPDE_pars.def_PDE_vars.heating_mode=7;
    SPDE_pars.def_PDE_vars.include_Hubble=0; // no Hubble cooling included
    SPDE_pars.def_PDE_vars.DN_N=-1.0e-7;
    SPDE_pars.ze=200.0;
    SPDE_pars.zlate=0.0;                     // do not use late solver
    SPDE_pars.special_outputs="Greens-nu";

    string addnm=pars.addname;

    int nx0=14;
    double zarr[14]={5.0e+3, 1.0e+4, 2.0e+4, 3.0e+4, 4.0e+4, 5.0e+4,
                     6.0e+4, 7.0e+4, 8.0e+4, 9.0e+4, 1.0e+5, 1.5e+5,
                     2.0e+5, 3.0e+5};

    string zstarr[14]={".zi_5.0e+3", ".zi_1.0e+4", ".zi_2.0e+4", ".zi_3.0e+4",
                       ".zi_4.0e+4", ".zi_5.0e+4", ".zi_6.0e+4", ".zi_7.0e+4",
                       ".zi_8.0e+4", ".zi_9.0e+4", ".zi_1.0e+5", ".zi_1.5e+5",
                       ".zi_2.0e+5", ".zi_3.0e+5"};

    ofstream ofile((pars.path+"visibility.xinj"+addnm).c_str());
    ofile.precision(16);

    for(int k=0; k<nx0; k++)
    {
        Results_Data results;
        SPDE_pars.addname=zstarr[k]+addnm;
        SPDE_pars.zs=zarr[k];

        //===========================================================================
        // CosmoTherm call
        //===========================================================================
        Solve_Thermalization_Problem(SPDE_pars, cosm, results);

        ofile << scientific << zarr[k] << " " << results.JN << " " << results.Jrho
                                       << " " << results.Jd << " " << results.JrhoN
                                       << " " << results.Jrho/results.JN
                                       << endl;
    }

    ofile.close();
}

//==================================================================================================
//
// main call of CosmoTherm. Here parameters and runmodes (several defined above) are handled.
//
//==================================================================================================
int main(int narg, char *args[])
{
    //=======================================================================================
    // System call to clear screen
    //=======================================================================================
    system("clear");

    int numthreads=min(get_max_threads(), 32);
    string str_numthreads=int_to_string(numthreads);
    system(("export OMP_NUM_THREADS="+str_numthreads).c_str());
    setenv("OMP_NUM_THREADS", str_numthreads.c_str(), true);
    set_num_threads(numthreads);

    //=======================================================================================
    // preparing all arguments
    //=======================================================================================
    string filename=args[narg-1], ending;

    if(narg==2){}      // runs mode according to runfile settings
    else if(narg==3){} // obtaines mode from command line --> parameters.runmode below
    else throw_error("main", "Too many/few parameters");

    //=======================================================================================
    // entering main runs now
    //=======================================================================================
    print_message((string)(" Entering ")+CosmoThermVersion);

    //=======================================================================================
    // reading input data. For any empty entry, default values will be set
    // [see ./CosmoTherm_Plugins/initial_setup.cpp --> read_startup_data_parser()]
    //=======================================================================================
    Parameters_from_initfile parameters;
    read_startup_data_parser(filename, parameters);
    
    Cosmos cosmos;
    set_startup_data(parameters, cosmos);

    // runmode chosen in terminal overwrites the one set in .ini file
    if(narg==3) parameters.runmode=args[narg-2];
    if(parameters.verbosity>=0)
        print_message("The chosen run mode is '" + parameters.runmode +"'");

    //=======================================================================================
    // selected outputs
    //=======================================================================================
    //output_tau_ff_Fig(parameters.path+"tau_ff"+parameters.addname, 0.1, 2.0e+5, cosmos);
    //output_Regimes_Fig(parameters.path+"Regimes"+parameters.addname, 0.0009, 2.0e+5, cosmos);
    //output_Regimes_Fig_z(parameters.path+"Regimes_x"+parameters.addname, 1.0e-8, 1.0e+10, cosmos);
    //output_Regimes_Fig_cool(parameters.path+"Regimes_cool"+parameters.addname, 0.0009, 2.0e+6, cosmos);
    //output_cosmic_string_analytics(parameters.path+"./Cosmic_Strings/", cosmos);
    //output_approximate_limits(parameters.path, 2.7255, "axion", cosmos);
    //output_approximate_limits(parameters.path, 2.7255, "dark-photon", cosmos);
    //output_Ne_visibility(parameters.path, parameters.addname, cosmos);
    //exit(0);

    //=======================================================================================
    //
    // all default modes for heating and photon injection rate problems. This is
    // where all single thermalization scenarios are handled.
    //
    //=======================================================================================
    if(parameters.runmode=="default")

        run_CosmoTherm_default(parameters, cosmos);

    else if(parameters.runmode=="default-batch" ||
            parameters.runmode=="default-Analysis-batch" ||
            parameters.runmode=="Freq_hierarchy_sing-batch")

        run_CosmoTherm_batch(parameters);

    else if(parameters.runmode=="default-loop")

        run_CosmoTherm_default_loop(parameters);

    else if(parameters.runmode=="default-Analysis")
    {
        parameters.runmode="default";

        //===========================================================================
        // CosmoTherm call for reference Xe
        //===========================================================================
        Parameters_from_initfile pref=parameters;
        //pref.SPDE_pars.solver="PDE";
        pref.SPDE_pars.def_PDE_vars.heating_mode=0;
        //pref.SPDE_pars.Grace_video=0;
        //pref.SPDE_pars.write_outputs=0;
        pref.SPDE_pars.zs=1.0e+2;         // to make reference run less demanding

        if(pref.verbosity>=0) print_message(" default-Analysis: reference run");

        Results_Data res0=run_CosmoTherm_default(pref, cosmos);

        //===========================================================================
        // distortion call
        //===========================================================================
        if(pref.verbosity>=0) print_message(" default-Analysis: main run");

        Results_Data res1=run_CosmoTherm_default(parameters, cosmos);
        
        //===========================================================================
        // PCA projection
        //===========================================================================
        cout << "\n Performing PCA projection " << endl;
        
        Xe_PCA_basis XePCA;

        vector<double> mui=XePCA.convert(res1.pyRes.z, res1.pyRes.Xe,
                                         res0.pyRes.z, res0.pyRes.Xe);
        
        vector<double> lnL=XePCA.lnLike(mui);
        XePCA.lnLike_tau(res1.pyRes.z, res1.pyRes.Xe,
                         res0.pyRes.z, res0.pyRes.Xe, cosmos);

        //===========================================================================
        // checking other data tensions
        //===========================================================================
        cout << "\n Performing spectral analysis " << endl;

        FIRAS_Data FIRAS(2.7255);
        PIXIE_Data PIXIE(2.7255, 5.0);
        ARCADE_Data ARC, ARCD(0);
        LLFSS_Data Dow, DowD(0);
        EDGES_Data EDGES;

        cout << " reference run " << endl;
        FIRAS.lnLike(res0.nu, res0.DI, 0, 0, 0);
        FIRAS.lnLike(res0.nu, res0.DI, 1, 0, 0);
        FIRAS.lnLike(res0.nu, res0.DI, 1, 0, 1);
        FIRAS.lnLike(res0.nu, res0.DI, 1, 1, 1);
        //
        PIXIE.lnLike(res0.nu, res0.DI, 0, 0);
        PIXIE.lnLike(res0.nu, res0.DI, 1, 0);
        PIXIE.lnLike(res0.nu, res0.DI, 1, 1);
        //
        ARC.lnLike(res0.nu, res0.DI);
        Dow.lnLike(res0.nu, res0.DI);
        ARCD.lnLike(res0.nu, res0.DI);
        DowD.lnLike(res0.nu, res0.DI);
        EDGES.lnLike(res0.Sol21cm.za, res0.Sol21cm.dTba);

        cout << "\n main run " << endl;
        FIRAS.lnLike(res1.nu, res1.DI, 0, 0, 0);
        FIRAS.lnLike(res1.nu, res1.DI, 1, 0, 0);
        FIRAS.lnLike(res1.nu, res1.DI, 1, 0, 1);
        FIRAS.lnLike(res1.nu, res1.DI, 1, 1, 1);
        //
        PIXIE.lnLike(res1.nu, res1.DI, 0, 0);
        PIXIE.lnLike(res1.nu, res1.DI, 1, 0);
        PIXIE.lnLike(res1.nu, res1.DI, 1, 1);
        //
        ARC.lnLike(res1.nu, res1.DI);
        Dow.lnLike(res1.nu, res1.DI);
        ARCD.lnLike(res1.nu, res1.DI);
        DowD.lnLike(res1.nu, res1.DI);
        EDGES.lnLike(res1.Sol21cm.za, res1.Sol21cm.dTba);

        // some outputs of deprojected spectra
        FIRAS.Save_Deprojected_DI(parameters.path, parameters.addname, res1.nu, res1.DI, 1, 0, 0);
        FIRAS.Save_Deprojected_DI(parameters.path, parameters.addname, res1.nu, res1.DI, 1, 0, 1);
        FIRAS.Save_Deprojected_DI(parameters.path, parameters.addname, res1.nu, res1.DI, 1, 1, 1);
        PIXIE.Save_Deprojected_DI(parameters.path, parameters.addname, res1.nu, res1.DI, 1, 0);
        PIXIE.Save_Deprojected_DI(parameters.path, parameters.addname, res1.nu, res1.DI, 1, 1);
    }

    //=======================================================================================
    //
    // Setup of Cosmic String grid in log Gmu and log Ic
    //
    //=======================================================================================
    else if(parameters.runmode=="default-Cosmic-string-database")
    {
        run_Cosmic_string_database(parameters);
    }

    //=======================================================================================
    //
    // large energy release with loop over fX but fixed zX
    //
    //=======================================================================================
    else if(parameters.runmode=="visibility")
    {
        compute_visibility(parameters, cosmos);
    }

    // to setup multiple runs using submission script
    else if(parameters.runmode=="visibility-batch")
    {
        file_content pfc;
        parser_read_file(filename, pfc, 0);

        // setup computation for various values of Drho/rho_CMB
        int nr=64;
        vector<double> eps_rho_arr(nr);
        init_xarr(1.0e-4, 10.0, &eps_rho_arr[0], nr, 1, 0);
        // convert from Drho_rho_initial to Drho_rho_CMB (gives better spacing)
        for(int r=0; r<nr; r++) eps_rho_arr[r]=eps_rho_arr[r]/(1.0+eps_rho_arr[r]);

        string path="./runfiles-vis/";
        create_directory_if_it_does_not_exist(path, 1);
        string filejob=path+"job.batch";
        ofstream call_file(filejob.c_str());
        call_file << "echo '\n executing file" + path + "job.batch \n'" << endl;
        call_file << "cd .." << endl;
        call_file << "export OMP_NUM_THREADS=1" << endl;

        for(int r=0; r<nr; r++)
        {
            std::ostringstream str;
            str.clear();
            string npfile=path+"parameters."+int_to_string(r, 3)+".dat";
            ofstream pfile(npfile.c_str());

            pfile << "runmode = visibility " << endl;

            for(int l=1; l<(int)pfc.lines.size(); l++)
                pfile << pfc.lines[l] << endl;

            str << endl << "visibility: Drho/rho = " << eps_rho_arr[r] << endl;
            str << "addition to filename at end = .Dlnrho_" << int_to_string(r, 3) << ".dat" << endl;

            pfile << str.str();
            pfile.close();

            call_file << "echo ' ./CosmoTherm " + npfile << " > " +npfile+"-log &'" << endl;
            call_file << "./CosmoTherm " + npfile << " > " +npfile+"-log &" << endl;
        }

        call_file.close();

        // make runfile executable
        change_to_executable(filejob);

        // make runfile executable
        system(("cd "+path+"; ./job.batch").c_str());
    }

    //=======================================================================================
    //
    // do delta-function energy injections [added 06.04.2013 and modified 22.03.2021]
    //
    //=======================================================================================
    else if(parameters.runmode=="Greens")

        compute_Greens_function_z(parameters, cosmos);

    //=======================================================================================
    //
    // do delta-function injection in nu and z Greens function [added 19.12.2013]
    //
    //=======================================================================================
    else if(parameters.runmode=="Greens-nu")

        compute_Greens_function_nu(parameters, cosmos);

    //=======================================================================================
    else if(parameters.runmode=="Greens-nu-z")

        compute_Greens_function_nu_z(parameters, cosmos);

    //=======================================================================================
    //=======================================================================================

    //=======================================================================================
    //
    // runmodes that include the anisotropy modules. These are usually related to
    // computing the acoustic heating rates accurately
    //
    //=======================================================================================
    else if(parameters.runmode=="scalar-Windows")
    {
        string path="./scalar-Windows/";
        create_directory_if_it_does_not_exist(path, 1);
        int nJ=400, nW=600;
        
        JX_functions_Method_A JX_A;
        JX_functions_Method_B JX_B;
        JX_functions_Method_C JX_C;
        JX_functions_Method_D JX_D;
        JX_functions_Method_PCA JX_PCA;
        
        JX_A.output_JX(path+"./JX_A.dat", nJ);
        JX_B.output_JX(path+"./JX_B.dat", nJ);
        JX_C.output_JX(path+"./JX_C.dat", nJ);
        JX_D.output_JX(path+"./JX_D.dat", nJ);
        JX_PCA.output_JX(path+"./JX_PCA.dat", nJ);

        output_Wk_ymu(path+"./Wk_A.dat", nW, cosmos, "A");
        output_Wk_ymu(path+"./Wk_B.dat", nW, cosmos, "B");
        output_Wk_ymu(path+"./Wk_C.dat", nW, cosmos, "C");
        output_Wk_ymu(path+"./Wk_D.dat", nW, cosmos, "D");
        output_Wk_ymu(path+"./Wk_PCA.dat", nW, cosmos, "PCA");
    }
    
    else if(parameters.runmode=="Aniso_sing")
    {
        cosmos.output_json(parameters.path + "cosmos");

        print_message(" Starting perturbation computation");
        parameters.path+="Aniso.";

        Aniso_sing_controller *output_controller = new Aniso_sing_controller(&parameters, &cosmos);

        output_controller->create_output_file(); // JC: Seg fault is generated in here...
        //output_controller->analytic_approx_comp();
        //output_controller->create_output_json();

        delete output_controller;
    }

    else if(parameters.runmode=="Aniso_heating")
    {
        print_message(" Starting perturbation computation");

        parameters.path+="Aniso.";

        Aniso_integrated_controller *output_controller = new Aniso_integrated_controller(&parameters, &cosmos);

        output_controller->perform_k_integration();
        output_controller->k_integrated_outputs();
        output_controller->create_output_json();

        delete output_controller;
    }

    else if(parameters.runmode=="Aniso_window")
    {
        print_message(" Starting perturbation computation");

        parameters.path+="Aniso.";

        vector<double> kvals(parameters.kpts);
        init_xarr(parameters.kmin, parameters.kmax, &kvals[0], kvals.size(), 1, 0);
        vector<double> y_window(kvals.size());
        vector<double> mu_window(kvals.size());
        vector<double> T_window(kvals.size());

        int nthreads=get_max_threads();
        vector<Anisotropies> Aniso_solvers(nthreads);
        for (int i=0; i<nthreads; i++)
        {
            Aniso_solvers[i].init(&parameters, &cosmos);
            Aniso_solvers[i].set_power_spectrum(0.96, 0.0, 0.05, 1.0);
        }

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(none), schedule(guided), \
        shared(cout, Aniso_solvers, kvals, y_window ,mu_window ,T_window, parameters, cosmos)
#endif
            for (size_t i=0; i<kvals.size(); i++)
            {
                int thread_num=get_thread_num();
                Anisotropies* Aniso = &Aniso_solvers[thread_num];
                Aniso->set_k(kvals[i]);

                vector<double> zvec;
                zvec.resize(parameters.zpts);
                auto zs = full_aniso_z_range(kvals[i], &cosmos, &parameters);
                init_xarr(get<0>(zs), get<1>(zs), &zvec[0], parameters.zpts, 1, 0);

        vector<Aniso_solution_data> solution_data;
                Aniso->solve_anisotropy(zvec, &solution_data);

                Aniso_sing_controller *output_controller = new Aniso_sing_controller(&parameters,
                                                                                     &cosmos,
                                                                                     solution_data);
                y_window[i] = output_controller->get_y_window();
                mu_window[i] = output_controller->get_mu_window();
                T_window[i] = output_controller->get_T_window();
                delete output_controller;
    	}

        Aniso_solvers.clear();

        ofstream ofile;
        string fname = parameters.path + parameters.addname + ".dat";

        ofile.open(fname.c_str());
        if(!ofile) throw_error("CosmoTherm", "Unable to open output file " + fname, 1);
        ofile.precision(16);

        ofile << "# k\\,[Mpc^{-1}] W_{y} W_{\\mu} W_{T}" << endl;
        for (int i=0; i<parameters.kpts; i++)
        {
            ofile << kvals[i] << " "
                  << y_window[i] << " "
                  << mu_window[i] << " "
                  << T_window[i] << endl;
        }

        ofile.close();
    }

    else if(parameters.runmode=="Aniso_approx")
    {
        print_message(" Starting perturbation computation");
        parameters.path+="Aniso.";

        Anisotropies_approx *Aniso = new Anisotropies_approx(&parameters, &cosmos);
        Aniso->create_output_file();
        delete Aniso;
    }

    else if(parameters.runmode=="Aniso_bulk")
    {
        print_message(" Starting perturbation computation");
        parameters.path+="Aniso.";

        Aniso_integrated_controller *output_controller = new Aniso_integrated_controller(&parameters, &cosmos);
        output_controller->full_grid_output();
        delete output_controller;
    }

    //=======================================================================================
    else if(parameters.runmode=="GW_transfer")
    {
        GW_macro_args args(parameters, &cosmos);
        args.gstar = false;
        args.today = false;
        args.precision_damping = true;

        GW_sing_macro(args);
    }

    else if(parameters.runmode=="GW_transfer_today")
    {
        GW_macro_args args(parameters, &cosmos);
        args.gstar = false;
        args.precision_damping = false;

        //GW_today_macro(args);
        GW_today_env_macro(args);
    }

    else if(parameters.runmode=="GW_transfer_grid")
    {
        GW_macro_args args(parameters, &cosmos);
        args.gstar = false;
        args.today = true;
        args.precision_damping = false;

        GW_grid_macro(args);
    }

    else if(parameters.runmode=="GW_transfer_gstar")
    {
        GW_macro_args args(parameters, &cosmos);
        args.precision_damping = true;

        GW_gstar_macro(args);
    }

    else if(parameters.runmode=="GW_transfer_damping")
    {
        GW_macro_args args(parameters, &cosmos);
        args.gstar = true;
        args.precision_damping = true;

        GW_damping_width_macro(args);
    }

    else if(parameters.runmode=="GW_fnu0")
    {
        GW_macro_args args(parameters, &cosmos);
        args.gstar = false;
        args.today = false;
        args.precision_damping = true;

        GW_fnu0_macro(args);
    }

    //=======================================================================================
    else if(parameters.runmode=="T2_approx")
    {
        parameters.path+="T2.";

        T2_approx *T2_obj = new T2_approx(&parameters, &cosmos);

        //cosmos.output_json(parameters.path + "cosmos");

        //T2_obj->load_WT_spline("Anisotropy_Module/T2_Module/spline_data/WT_spline_full.dat");
        //T2_obj->load_WT_spline("Anisotropy_Module/T2_Module/spline_data/WT_spline_approx.dat");

        //T2_obj->generate_WT_approx_spline(256, 256, "Anisotropy_Module/T2_Module/spline_data/WT_spline_approx_cutoff.dat");
        //T2_obj->generate_WT_full_spline(100, 100);
        //T2_obj->generate_WT_stack_approx(100, 100, 100);
        //T2_obj->generate_WT_stack_full(100, 100, 100, "Anisotropy_Module/T2_Module/spline_data/WTstack_full/");

        //T2_obj->generate_k2int_approx_spline(256, 256);
        //T2_obj->generate_k2int_full_spline(100, 100);
        //T2_obj->generate_k2int_approx_stack(100, 100);
        //T2_obj->generate_k2int_full_stack(100, 100);

        //T2_obj->debug_output("debug.");
        //T2_obj->PT_output("PT_deltas_full");
        T2_obj->spline_validation("spline_validation");

        delete T2_obj;
    }

    //=======================================================================================
    else if(parameters.runmode=="Freq_hierarchy_final_state")
    {
        parameters.FH.show();
        FH_finalstate_macro(&parameters, &cosmos);
    }

    else if(parameters.runmode=="Freq_hierarchy_sing")
    {
        parameters.FH.show();
        FH_sing_macro(&parameters, &cosmos);
    }

    else if(parameters.runmode=="Freq_hierarchy_batch_k")
    {
        parameters.FH.show();
        FH_final_k_macro(&parameters, &cosmos);
    }

    else if(parameters.runmode=="Freq_hierarchy_batch")
    {
        parameters.FH.show();
        FH_batch_macro(&parameters, &cosmos);
    }

    else if(parameters.runmode=="Freq_hierarchy_spectral_templates")
    {
        int npts{ 500 };
        vector<double> xvals;
        xvals.resize(npts, 0.0);
        init_xarr(1e-2, 1e2, &xvals[0], npts, 1, 0);

        ofstream ofile;
        ofile.open("outputs/freq_hierarchy/spectral_templates.dat");
        ofile.precision(12);

        for (auto& str : {"#x", "G", "Y", "Y1", "Y2", "Y3", "Y4", "Y5", "Y6",
                          "Y7", "Y8", "Y9", "Y10", "Y11", "Y12", "Y13", "Y14", "Y15", "M"})
            ofile << left << setw(18) << setprecision(16) << str << " ";

        for (double& val : xvals)
        {
            ofile << endl
                  << left << setw(16) << setprecision(12) << val << " "
                  << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::G(val) << " "
                  << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::Ysz(val) << " "
                  << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::Yn(val, 1) << " "
                  << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::Yn(val, 2) << " "
                  << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::Yn(val, 3) << " "
                  << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::Yn(val, 4) << " "
                  << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::Yn(val, 5) << " "
                  << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::Yn(val, 6) << " "
                  << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::Yn(val, 7) << " "
                  << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::Yn(val, 8) << " "
                  << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::Yn(val, 9) << " "
                  << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::Yn(val, 10) << " "
                  << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::Yn(val, 11) << " "
                  << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::Yn(val, 12) << " "
                  << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::Yn(val, 13) << " "
                  << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::Yn(val, 14) << " "
                  << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::Yn(val, 15) << " "
                  << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::M(val);
        }

        ofile.close();
    }

    else if(parameters.runmode=="Freq_hierarchy_power_spectrum")
    {
        parameters.FH.show();
        //FH_power_spectrum_macro_TK(&parameters, &cosmos);
        FH_power_spectrum_macro_TK_mod(&parameters, &cosmos);
        //FH_power_spectrum_macro_JC(&parameters, &cosmos);
        //FH_power_spectrum_macro(&parameters, &cosmos);
        //FH_power_spectrum_macro_II(&parameters, &cosmos);
    }

    else if(parameters.runmode=="Freq_hierarchy_HR")
    {
//        int nkT=100, ell=0;
//        vector<double> kTvals(nkT);
//        init_xarr(0.001, 0.5, kTvals, nkT, 1, 0);

        int nkT=5, ell=0;
        vector<double> kTvals{1.0e-4, 1.0e-2, 5.0e-2, 1.0e-1, 2.0e-1};

        Heater_mixing HH(cosmos);

//        ofstream ofile("./test_k_dep.dat");
//        ofile.precision(16);
//
//        double zsel=1.0e+6;
//        int iz=0;
//        // find closest reshift
//        for(; iz<HH.Get_nz(); iz++) if(HH.Get_z(iz)>=zsel) break;
//
//        vector<double> k_vec=HH.Get_k_arr();
//        vector<double> T_vec0=HH.Get_Theta_ell_k(iz, 0);
//        vector<double> T_vec1=HH.Get_Theta_ell_k(iz, 1);
//        vector<double> T_vec2=HH.Get_Theta_ell_k(iz, 2);
//
//        for(int ik=0; ik<(int)k_vec.size(); ik++)
//            ofile << k_vec[ik] << " "
//                  << T_vec0[ik] << " "
//                  << T_vec1[ik] << " "
//                  << T_vec2[ik] << endl;

        ofstream ofile("./frequency_hierarchy_module/Heating_ell_"+int_to_string(ell)+"-nopol.dat");
        ofile.precision(16);

        ofile << "# " << nkT << " ";
        for(int ikT=0; ikT<nkT; ikT++) ofile << kTvals[ikT] << " ";
        ofile << endl;

        for(int iz=0; HH.Get_z(iz)<=1.0e+7 && iz<HH.Get_nz(); iz+=1)
        {
            double z=HH.Get_z(iz);

            ofile << z << " " << 1.0/(1.0+z) << " ";

            for(int ikT=0; ikT<nkT; ikT++)
            //int ikT=0;
            {
                HH.Set_k(kTvals[ikT]);
                cout << "\033[2K" << " z= " << z << " k= " << kTvals[ikT] << endl << "\033[1A";
                ofile << HH.kp_integral(iz, ell) << " ";
            }

//            ofile << HH.Theta(iz, 0.1, 2) << " " << HH.Theta_tc(iz, 0.1, 2) << " ";
//            ofile << HH.Theta(iz, 0.5, 2) << " " << HH.Theta_tc(iz, 0.5, 2) << " ";
//            ofile << HH.Theta(iz, 1.0, 2) << " " << HH.Theta_tc(iz, 1.0, 2) << " ";
//            ofile << HH.Theta(iz, 5.0, 2) << " " << HH.Theta_tc(iz, 5.0, 2) << " ";
//            ofile << HH.Theta(iz, 10.0, 2) << " " << HH.Theta_tc(iz, 10.0, 2) << " ";
//            ofile << HH.Theta(iz, 100.0, 2) << " " << HH.Theta_tc(iz, 100.0, 2) << " ";
//            ofile << HH.Theta(iz, 1000.0, 2) << " " << HH.Theta_tc(iz, 1000.0, 2) << " ";
//            ofile << HH.Theta(iz, 1.0, 0) << " " << HH.Theta(iz, 10.0, 0) << " ";
//            ofile << HH.Theta(iz, 100.0, 0) << " " << HH.Theta(iz, 1000.0, 0) << " ";

            ofile << endl;
        }

        ofile.close();

/*
        Heater_mixing HH(0.01);

        ofstream ofile("./test.dat");
        ofile.precision(16);

        vector<double> kvals;
        int nk=300, iz=800;
        init_xarr(0.01, 99.0, kvals, nk, 1, 0);

        for(int ik=0; ik<nk; ik++)
        {
            ofile << kvals[ik] << " "
                  << HH.Theta(iz, kvals[ik], 0) << " "
                  << HH.Theta(iz, kvals[ik], 1) << " "
                  << HH.Theta(iz, kvals[ik], 2) << endl;
        }

        ofile.close();

        cout << HH.kt_integral(iz, 0.001, 2) << endl;
        exit(1);
*/
    }
    /*
    //=======================================================================================
    else if(parameters.runmode=="Aniso_sing_old")
    {
        if(parameters.verbosity>=0) print_message(" Starting perturbation computation");

        parameters.path+="Aniso";
        int lmax_g=parameters.lmax, lmax_Nu=2*lmax_g;
        double nS=SPDE_pars.def_PDE_vars.nS;
        double n_run=SPDE_pars.def_PDE_vars.nrun;
        double k0=SPDE_pars.def_PDE_vars.k0;
        double A0=SPDE_pars.def_PDE_vars.A0;

        cout << lmax_g << " " << nS << " " << n_run << " k= " << parameters.kmin << " Mpc^-1" << endl;
        cout << parameters.path << endl;
        // [TKITE] Removed wait for ease of running
        //wait_f_r();

        Anisotropies Aniso(cosmos);
        Aniso.set_power_spectrum(nS, n_run, k0, A0);
        Aniso.set_perturbation_mode(parameters.pertmode);
        Aniso.set_verbosity(parameters.verbosity);

        vector<double> k_vector;
        k_vector.push_back(parameters.kmin);

        Aniso.solve_anisotropy(parameters.path, zstart, zend,
                                          k_vector,
                                          1, lmax_g, lmax_Nu,
                                          false); // [TODO] implement sing+fast
    }

    else if(parameters.runmode=="Aniso_old")
    {
        print_message(" Starting perturbation computation");
        if (parameters.kpts == 1)
        {
          cout << "Can't run this mode for only 1 k point. Did you mean to run Aniso_fast?" << endl;
          exit(0);
        }

        parameters.path+="Aniso";
        int lmax=parameters.lmax;
        double nS=parameters.SPDE_pars.def_PDE_vars.nS;
        double n_run=parameters.SPDE_pars.def_PDE_vars.nrun;


        cout << " lmax= " << lmax << " nS= " << nS << " nrun= " << n_run << endl << endl;
        cout << " pert_mode = " << parameters.pertmode << endl << endl;

        Anisotropies Aniso(cosmos);
        Aniso.set_power_spectrum(nS, n_run, k0, A0);
        Aniso.set_perturbation_mode(parameters.pertmode);
        Aniso.set_verbosity(parameters.verbosity);

        vector<double> k_vector;
        k_vector.push_back(parameters.kmin);
        k_vector.push_back(parameters.kmax);

        if(parameters.runmode=="Aniso")
            Aniso.solve_anisotropy(parameters.path,
                                   zstart, zend,
                                   parameters.kmin, parameters.kmax,
                                   parameters.kpts, lmax, lmax);
        else
            Aniso.solve_anisotropy_fast(parameters.path,
                                        zstart, zend,
                                        parameters.kmin, parameters.kmax, ending,
                                        parameters.kpts, lmax, lmax);
    }

    //=======================================================================================
    else if(parameters.runmode=="Aniso_ampl_old")
    {
        if(parameters.verbosity>=0)
            print_message(" Starting perturbation computation for mode amplitude");

        parameters.path+=parameters.addname;
        double nS=parameters.SPDE_pars.def_PDE_vars.nS;
        double n_run=parameters.SPDE_pars.def_PDE_vars.nrun;
        double kref=10.0;

        int nNnu=20;
        double Rnu_min=0.2, Rnu_max=0.6;
        vector<double> Rnu(nNnu);
        init_xarr(Rnu_min, Rnu_max, &Rnu[0], nNnu, 1, 0);

        cout << " k = " << kref << endl;

        double nS=SPDE_pars.def_PDE_vars.nS;
        double n_run=SPDE_pars.def_PDE_vars.nrun;
        double k0=SPDE_pars.def_PDE_vars.k0;
        double A0=SPDE_pars.def_PDE_vars.A0;

        Anisotropies AA(cosmos);
        AA.set_power_spectrum(nS, n_run, k0, A0);
        AA.set_perturbation_mode(parameters.pertmode);
        AA.set_verbosity(parameters.verbosity);

        string path=parameters.path;
        ofstream resfile((parameters.path+".fit_Amplitudes"+AA.define_name(".dat")).c_str());
        resfile.precision(8);

        vector<double> avals;
        vector<double> sol;
        vector<double> cosf;
        vector<double> sinef;

        for(int k=0; k<nNnu; k++)
        {
            parameters.cosm_pars.Nnu=cosmos.Nnu_func(Rnu[k]);
            parameters.cosm_pars.Rec.f_ann=0;
            parameters.cosm_pars.Rec.include_CF=0;
            set_cosmology(parameters.cosm_pars, cosmos);

            Anisotropies Aniso(cosmos);
            Aniso.set_power_spectrum(nS, n_run, k0, A0);
            Aniso.set_perturbation_mode(parameters.pertmode);
            Aniso.set_verbosity(parameters.verbosity);

            parameters.path=path+"."+int_to_string(k, 3);

            vector<double> k_vector;
            k_vector.push_back(kref);

            Aniso.solve_anisotropy(parameters.path, zstart, zend, k_vector, 1, 12, 25, false);

            //========================================================================================
            // load solution
            //========================================================================================
            string fname=parameters.path+".gamma"+Aniso.define_name(".dat");
            ifstream ifile(fname.c_str());
            double dum;
            double aval, amin=5.0e-6, amax=5.0e-5;
            int cols=19;

            avals.clear();
            sol.clear();
            cosf.clear();
            sinef.clear();

            while(ifile)
            {
                ifile >> aval;

                if(!ifile) break;

                for(int l=1; l<cols-3; l++) ifile >> dum;

                if(aval<=amax && aval>=amin)
                {
                    avals.push_back(aval);
                    ifile >> dum;
                    sol.push_back(dum);
                    ifile >> dum;
                    cosf.push_back(dum);
                    ifile >> dum;
                    sinef.push_back(dum);
                }
                else for(int l=0; l<3; l++) ifile >> dum;
            }

            double Ac, As;
            find_best_fit(sol, cosf, sinef, Ac, As);

            cout << sol.size() << endl;
            cout << Ac << " " << As << endl;

            ofstream ofile((parameters.path+".fit"+int_to_string(k, 3)+Aniso.define_name(".dat")).c_str());
            ofile.precision(8);

            for(int l=0; l<(int)avals.size(); l++)
                ofile << avals[l] << " " << sol[l] << " " << Ac*cosf[l]+As*sinef[l] << endl;

            ofile.close();

            resfile << Rnu[k] << " " << cosmos.Nnu_func(Rnu[k]) << " " << Ac << " " << As << " "
                    << sqrt(Ac*Ac+As*As) << " " << cosmos.k_eq()/(kref/const_Mpc) << endl;
        }

    }

    //=======================================================================================
    else if(parameters.runmode=="Aniso_regs_old")
    {
        if(parameters.verbosity>=0)
            print_message(" Starting perturbation computation for different k-ranges");

        parameters.path+=parameters.addname;
        int lmax=parameters.lmax;
        double nS=parameters.SPDE_pars.def_PDE_vars.nS;
        double n_run=parameters.SPDE_pars.def_PDE_vars.nrun;

        cout << " lmax= " << lmax << " nS= " << nS << " nrun= " << n_run << endl;
        cout << " pert_mode = " << parameters.pertmode << endl << endl;

        Anisotropies Aniso(cosmos);
        Aniso.set_power_spectrum(nS, n_run, k0, A0);
        Aniso.set_perturbation_mode(parameters.pertmode);
        Aniso.set_verbosity(parameters.verbosity);

        double kmin=1.0e-4;
        int nkp=14, nreg=9;
        if(parameters.pertmode==3 || parameters.pertmode==4) nkp=14;

        for(int r=0; r<nreg; r++)
        {
            vector<double> k_vector;
            k_vector.push_back(kmin);
            k_vector.push_back(kmin*10.);

            Aniso.solve_anisotropy(parameters.path+".reg"+int_to_string(r),
                                   zstart, zend, k_vector,
                                   nkp, lmax, lmax, true);

            kmin*=10;
            nkp*=2;
        }

        //========================================================================
        // combine all heating rates to one file
        //========================================================================
        if(parameters.verbosity>=0) print_message(" Reading heating rates ");
        vector<double> nvals;
        vector<vector<double> > reg_vals;
        vector<vector<vector<double> > > all_rates(nreg);
        string nm;
        char strdum[256];

        int ncol;
        double dum;

        for(int r=0; r<nreg; r++)
        {
            nm=parameters.path+".reg"+int_to_string(r)+".heating.var_nS"+ending;
            ifstream ifile(nm.c_str());

            ifile.getline(strdum, 256);
            ifile >> nm;
            ifile >> ncol;

            // read values of nS
            ifile >> nm;
            nvals.resize(ncol-2);
            for(int l=2; l<ncol; l++) ifile >> nvals[l-2];

            vector<double> vals(ncol);
            reg_vals.clear();

            while(ifile)
            {
                for(int l=0; l<ncol && ifile; l++) ifile >> vals[l];

                if(ifile) reg_vals.push_back(vals);
            }

            all_rates[r]=reg_vals;

            ifile.close();
        }

        //========================================================================
        // output all rates
        //========================================================================
        if(parameters.verbosity>=0) print_message(" Writing heating rates ");
        nm=parameters.path+".all_regs.heating.var_nS"+ending;
        ofstream ofile(nm.c_str());
        ofile.precision(16);

        vector<double> Int_y(ncol, 0.0), Int_y_kg1(ncol, 0.0), Int_mu(ncol, 0.0);

        for(int k=1; k<(int)all_rates[0].size(); k++)
        {
            ofile << scientific << all_rates[0][k][0] << " "  << all_rates[0][k][1] << " ";

           for(int c=2; c<ncol; c++)
            {
                dum=0.0;
                double Dlna=log(all_rates[0][k][0]/all_rates[0][k-1][0]);

                for(int r=4; r<nreg; r++) dum+=all_rates[r][k][c];

                // only part from k>=1 Mpc^-1
                if(1.0/all_rates[0][k][0]<=5e+4)
                    Int_y_kg1[c]+=dum*Dlna;

                for(int r=0; r<(int)min(4, nreg); r++) dum+=all_rates[r][k][c];

                // all part
                if(1.0/all_rates[0][k][0]<=5e+4)
                    Int_y[c] +=dum*Dlna;
                else
                    Int_mu[c]+=dum*Dlna*exp(-pow(1.0/all_rates[0][k][0]/1.98e+6, 2.5));

                ofile << scientific << dum << " ";
            }

            ofile << endl;
        }

        ofile.close();

        //========================================================================
        // output y and mu - tntegrals
        //========================================================================
        if(parameters.verbosity>=0) print_message(" Writing y/mu-Ints ");
        nm=parameters.path+".y_mu_Ints"+ending;
        ofile.open(nm.c_str());
        ofile.precision(16);

        for(int c=2; c<ncol; c+=3)
            ofile << scientific << nvals[c-2] << " " << 0.25*Int_y_kg1[c] << " "
                  << 0.25*Int_y[c] << " " << 1.4*Int_mu[c] << endl;

        ofile.close();
    }

    //=======================================================================================
    else if(parameters.runmode=="Approx_old")
    {
        if(parameters.verbosity>=0)
            print_message(" Starting computation for heating approximations");
        parameters.path+="dQdz"+parameters.addname;
        double nS=parameters.SPDE_pars.def_PDE_vars.nS;
        double n_run=parameters.SPDE_pars.def_PDE_vars.nrun;

        cout << parameters.path << endl;
        wait_f_r();

        double nS=SPDE_pars.def_PDE_vars.nS;
        double n_run=SPDE_pars.def_PDE_vars.nrun;
        double k0=SPDE_pars.def_PDE_vars.k0;
        double A0=SPDE_pars.def_PDE_vars.A0;
        Anisotropies Aniso(cosmos);
        Aniso.set_power_spectrum(nS, n_run, k0, A0);
        Aniso.set_perturbation_mode(parameters.pertmode);
        Aniso.set_verbosity(parameters.verbosity);

        Aniso.compute_approximations(parameters.path, zstart, zend);
    }
    */
    //=======================================================================================
    else
    {
        stringstream err_mess;
        err_mess << "the chosen runmode \"" << parameters.runmode
                 << "\" does not exist or contains a typo ";
        print_error(err_mess.str());
    }

    //=======================================================================================
    // cleaning up
    //=======================================================================================
    free_all_splines_JC(parameters.verbosity);

    if(parameters.verbosity>=0) print_message((string)(" Exiting ")+CosmoThermVersion);

    return 0;
}
//==================================================================================================
//==================================================================================================
