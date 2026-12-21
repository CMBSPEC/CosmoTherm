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

/**
 * @file CosmoTherm.cpp
 * @brief The top-level program: turns a parameter file into a thermalization run.
 *
 * This file holds the CosmoTherm executable's `main()` — the top of the program, where
 * execution begins when you run it from the command line. Its job is small and fixed:
 * read a `.ini` parameter file, build the background @ref Cosmos, then look at the
 * `runmode` key and hand off to the routine that does the real work. It owns no physics
 * of its own — every calculation lives in a module it calls (the physics starts at each
 * module's own entry point, e.g. Solve_Thermalization_Problem()).
 *
 * @par How a run flows
 * 1. `main()` reads the parameter-file name from the command line.
 * 2. read_startup_data_parser() (in `CosmoTherm_Plugins/initial_setup.cpp`) fills a
 *    ::Parameters_from_initfile from the file, applying defaults for anything left out.
 * 3. set_startup_data() builds the @ref Cosmos object from those parameters.
 * 4. `main()` dispatches on the `runmode` key to one of the run functions in this file,
 *    which in turn call a module's entry point (e.g. Solve_Thermalization_Problem()).
 *
 * @par Run modes (the `runmode` runfile key)
 * `runmode` picks which kind of run to do. The everyday one is `default`: a single
 * thermalization solve (run_CosmoTherm_default()). The other modes handled in this file —
 * parameter sweeps, Green's functions, visibility — each have their own run function
 * below, documented there. The rest simply hand off to another module (anisotropy,
 * gravitational-wave, frequency-hierarchy), which is where they are documented.
 */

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
#include <thread>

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
#include "PS_models.hpp"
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
/**
 * @brief Run one standard thermalization solve for the configured heating scenario.
 *
 * The `default` run mode. Copies the solver inputs out of @p pars, then calls
 * Solve_Thermalization_Problem() to advance the photon-spectrum PDE through cosmic
 * history. Which physical heating term is active is set by `heating_mode` (0–10, listed
 * in the comment block above).
 *
 * @param pars  Parsed runfile parameters (solver settings, heating mode, ...).
 * @param cosm  Background cosmology the solve evolves against.
 * @return The distortion spectrum and derived quantities for this run.
 */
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
/**
 * @brief Run many `default` solves in parallel, one background process per value of a
 *        swept parameter.
 *
 * The `*-batch` run modes. Reads the batch settings (`batch: ...` runfile keys), writes
 * one parameter file per value of the swept parameter under `runfiles-batch/`, and
 * generates a shell script that launches the CosmoTherm executable on each file as its
 * own background process. By default all of them run at once on the current machine
 * (the available OpenMP threads are divided between them) and the script is started for
 * you — nothing to launch by hand.
 *
 * The optional `batch: chunk` key splits the values into groups of that size; only the
 * first group is then started automatically and the rest are written out as separate
 * scripts for you to launch yourself — the intended way to spread a very large sweep
 * across several machines. Left unset, `chunk` covers all values in one group, i.e. the
 * single-machine default above.
 *
 * @note How this differs from run_CosmoTherm_default_loop(): batch parallelises the
 * sweep across independent processes (and, optionally, machines), and each process just
 * writes its own normal run outputs. The loop instead runs the values one after another in a
 * single process and adds the PCA / data-likelihood analysis on top. The two can be
 * combined: a batch run writes `runmode = default-loop` into each generated file, so
 * each spawned process can itself loop over a second parameter (a 2D scan).
 *
 * @param parameters  Parsed runfile parameters, including the `batch` sweep description.
 */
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

    // create info file
    string info_filename=parameters.path+"Info_file_"+b.pname+parameters.addname;
    cout << " Writing batch info file " << info_filename << endl;
    ofstream info_file(info_filename.c_str());
    info_file << "# pcallid  = " << b.pcallid << endl;
    info_file << "# n values = " << pv.size() << endl;
    for(int s=0; s<(int)pv.size(); s++) info_file << s+1 << " " << scientific << pv[s] << endl;
    info_file.close();

    // check for how many max threads
    //int numthreads=max(1, min(get_max_threads()/((int)pv.size()), b.NUM_threads));
    int numthreads=max(1, min(std::thread::hardware_concurrency()/((int)pv.size()), b.NUM_threads));

    for(int s=0; s<(int)s_index.size()-1; s++)
    {
        string jobfile=path+"job.batch." + int_to_string(s);
        ofstream call_file(jobfile.c_str());
        
        call_file << "echo '\n'" << endl;
        call_file << "echo ' executing file " + path + jobfile + "'" << endl;
        call_file << "cd .." << endl;
        call_file << "export OMP_NUM_THREADS=" + int_to_string(numthreads) << endl;
        
        int npts_actual = (int)pv.size();
        int zeros_name=3;
        if(npts_actual>999) zeros_name=4;
        if(npts_actual>9999) zeros_name=5;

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
/**
 * @brief Scan one parameter in a single process, running each value in turn and
 *        analysing the results.
 *
 * The `*-loop` run modes. Runs a heating-free reference solve first, then re-runs for
 * each value of the swept parameter — sequentially, in this one process, reusing the
 * cosmology between values (reset_startup_data()). For every run it projects the result
 * against the recombination-history PCA and the FIRAS/PIXIE/ARCADE/Dowell/EDGES data
 * sets, and collects per-model likelihoods, ionization histories, 21cm signals, and
 * distortion spectra into sub-folders of the output path.
 *
 * @note How this differs from run_CosmoTherm_batch(): the loop is sequential and
 * self-contained — one process, with the analysis and combined output files built in —
 * whereas batch spawns a separate process per value for parallel or multi-machine runs
 * and leaves each to write only its own raw outputs.
 *
 * @param parameters  Parsed runfile parameters, including the `loop` sweep description.
 */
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

    //double lnL_tau0=XePCA.lnLike_tau(res0.history.z, res0.history.Xe, cosm_ref);

    //===========================================================================
    // open parameter file for use in loop
    //===========================================================================
    // TODO: this main cosmology is built from scratch even though main() already built
    // an identical Cosmos (via set_startup_data) before dispatching here. Because
    // run_CosmoTherm_default_loop() and run_CosmoTherm_batch() take only 'parameters'
    // and not a Cosmos, that up-front build is wasted for these run modes. Pass the
    // already-built Cosmos in and reuse it here instead of calling set_startup_data
    // again. (The reference cosmology 'cosm_ref' above is genuinely different — heating
    // off, zs=1e6 — so it would still be built locally.)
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
        try { convert_entries(pfc, pvar, 0); }
        catch(const invalid_argument &error) { throw_error("convert_entries", error.what(), 1); }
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
        
        vector<double> mui=XePCA.convert(resv[i].history.z, resv[i].history.Xe,
                                         res0   .history.z, res0   .history.Xe);
        
        vector<double> lnL=XePCA.lnLike(mui);
        
        vector<double> tau_results=XePCA.lnLike_tau(resv[i].history.z, resv[i].history.Xe,
                                                    res0   .history.z, res0   .history.Xe, cosm);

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
        resv[i].history.clear();

        //=======================================================================
        // output recombination histories spectra
        //=======================================================================
        ofstream ofileXe((rootXe+"./Xe"+add).c_str());
        ofileXe.precision(8);
        ofileXe << "# z | Xe | Te || tau = " << tau_results[0]
                << " tau_ref = " << tau_results[1]
                << " lnL_tau = " << tau_results.back()
                << " lnL_PCA = " << lnL.back() << endl;
        
        for(int iz=0; iz<(int)resv[i].history.z.size(); iz++)
            ofileXe << scientific
                    << resv[i].history.z [iz] << " "
                    << resv[i].history.Xe[iz] << " "
                    << resv[i].history.Te[iz] << endl;
        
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
    
    for(int ix=0; ix<(int)res0.history.x.size(); ix++)
    {
        ofileDI << scientific << res0.history.x[ix] << " " << res0.DI[ix] << " ";
        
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
/**
 * @brief Map out the distortion visibility function across injection redshift.
 *
 * The `visibility` run mode. Repeats a single-injection solve at a grid of redshifts for
 * the chosen scenario (`decay`, `delta-t`, `delta-z`, or `const-mu`, set by
 * `visibility: ...` keys) and records how much of the injected energy survives as an
 * observable distortion at each one. Stops early once the surviving distortion becomes
 * negligible.
 *
 * @param pars  Parsed runfile parameters, including the `visibility: ...` settings.
 * @param cosm  Background cosmology the solves evolve against.
 */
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
/**
 * @brief Build the redshift-dependent thermalization Green's function.
 *
 * The `Greens` run mode. Injects a delta-function of energy at each redshift in a grid
 * and solves the thermalization problem for each, so the set of outputs is the Green's
 * function relating energy release at redshift z to the final distortion. Method
 * described in https://arxiv.org/pdf/1304.6120.
 *
 * @param pars  Parsed runfile parameters, including the `Greens: ...` settings.
 * @param cosm  Background cosmology the solves evolve against.
 */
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
/**
 * @brief Build the Green's function for photon injection across injection frequency.
 *
 * The `Greens-nu` run mode. Like compute_Greens_function_z(), but injects photons at a
 * grid of dimensionless frequencies x (at a fixed starting redshift) rather than
 * releasing energy at a grid of redshifts. Method described in
 * https://arxiv.org/pdf/1506.06582.
 *
 * @param pars  Parsed runfile parameters, including the `Greens: ...` settings.
 * @param cosm  Background cosmology the solves evolve against.
 */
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
/**
 * @brief Build the photon-injection Green's function across injection redshift.
 *
 * The `Greens-nu-z` run mode. Photon injection (as in compute_Greens_function_nu())
 * repeated over a grid of starting redshifts at a fixed injection frequency. Method
 * described in https://arxiv.org/pdf/1506.06582.
 *
 * @param pars  Parsed runfile parameters, including the `Greens: ...` settings.
 * @param cosm  Background cosmology the solves evolve against.
 */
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
/**
 * @brief Program `main()`: read parameters, build the cosmology, dispatch on `runmode`.
 *
 * Expects the parameter-file path as the last command-line argument; an optional
 * argument before it overrides the file's `runmode` key. The whole flow is described
 * under the @ref CosmoTherm.cpp file overview — this function is the dispatch layer,
 * not where any physics happens.
 *
 * @param narg  Argument count (2 = `<exe> <file>`, 3 = `<exe> <runmode> <file>`).
 * @param args  Command-line arguments; `args[narg-1]` is the parameter file.
 * @return 0 on normal exit.
 */
int main(int narg, char *args[])
{
    //=======================================================================================
    // System call to clear screen
    //=======================================================================================
    system("clear");

    //int numthreads=min(get_max_threads(), 32);
    //int numthreads=std::thread::hardware_concurrency();
    //string str_numthreads=int_to_string(numthreads);
    //system(("export OMP_NUM_THREADS="+str_numthreads).c_str());
    //setenv("OMP_NUM_THREADS", str_numthreads.c_str(), true);
    //set_num_threads(numthreads);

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
    //output_conversion_function(1.0e-5, cosmos);
    //exit(0);

    //=======================================================================================
    //
    // all default modes for heating and photon injection rate problems. This is
    // where all single thermalization scenarios are handled.
    //
    //=======================================================================================
    if(parameters.runmode=="default")

        run_CosmoTherm_default(parameters, cosmos);

    // else if(parameters.runmode=="default-batch" ||
    //         parameters.runmode=="default-Analysis-batch" ||
    //         parameters.runmode=="Freq_hierarchy_sing-batch")

    else if( parameters.runmode.size() >= 6 &&
             parameters.runmode.compare(parameters.runmode.size() - 6, 6, "-batch") == 0
             && parameters.runmode != "visibility-batch") // this case is already treated below in a different way

        run_CosmoTherm_batch(parameters);

    else if(parameters.runmode.size() >= 5 &&
            parameters.runmode.compare(parameters.runmode.size() - 5, 5, "-loop") == 0)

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

        vector<double> mui=XePCA.convert(res1.history.z, res1.history.Xe,
                                         res0.history.z, res0.history.Xe);
        
        vector<double> lnL=XePCA.lnLike(mui);
        XePCA.lnLike_tau(res1.history.z, res1.history.Xe,
                         res0.history.z, res0.history.Xe, cosmos);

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
                  << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::Ysz(val) << " ";
            
            for(int k=1; k<=15; k++)
                ofile << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::Yn(val, 1) << " ";
            
            ofile << left << setw(16) << setprecision(12) << pow(val, 3.0)*spectra::M(val);
        }

        ofile.close();
    }

    else if(parameters.runmode=="Freq_hierarchy_power_spectrum")
    {
        // overwrite file settings
        parameters.FH.kmin=1.0e-5; parameters.FH.kmax=0.5; // make sure to keep upper limit matched with heating rates...
        parameters.FH.zs=1.0e+7; parameters.FH.ze=1.0e-2;
        parameters.FH.show();

        if(parameters.FH.ode_def=="aniso_system_tensor")
            FH_power_spectrum_macro_tensor(&parameters, &cosmos);
        else
        {
            FH_power_spectrum_macro_JC_Codex(&parameters, &cosmos);
            //FH_power_spectrum_macro_JC(&parameters, &cosmos);
            //FH_power_spectrum_macro_TK_mod(&parameters, &cosmos);
            //FH_power_spectrum_macro_adaptive(&parameters, &cosmos);
        }
    }

    else if(parameters.runmode=="Freq_hierarchy_HR-Database")
    {
        cout << endl << " Starting Database run " << endl;

        FH_Database_macro(parameters, &cosmos);

        //Heater_mixing HH(cosmos, 3);
        //HH.write_k_slices("Transfer_Database/./test_0.dat", 0);
        //HH.write_k_slices("Transfer_Database/./test_1.dat", 1);
        //HH.write_k_slices("Transfer_Database/./test_2.dat", 2);

        cout << " Database run done " << endl;
    }
    else if(parameters.runmode=="Freq_hierarchy_HR")
    {
        vector<double> kvals;
        string tag=parameters.FH.TDB_tag;
        string DBpath="./Transfer_Database/";
        parameters.FH.init_PS();
        parameters.FH.PSM->output_Delta(DBpath, tag, 1.0e-4, 1.0e+6, 1000);
        //parameters.FH.show(); exit(2);

        // if tight coupling is used, do not load database when generating the tables
        Heater_mixing HH(cosmos, parameters.FH.PSM, (parameters.FH.use_TC_approx ? -1 : 1)*5);
        
        //HH.output_Theta_ell_k_examples(5.0e+4, "./test.dat", parameters.FH.use_TC_approx);
        //HH.output_Heating_rates_examples(1.0e-2, DBpath+"./test_heating_0.01.dat", parameters.FH.use_TC_approx);
        
        //HH.output_integrand_k1(1.0e+6, 0.5, DBpath+"./test_heating_0.5_1e6.dat", parameters.FH.use_TC_approx);
        //HH.output_integrand_k1(1.0e+5, 0.5, DBpath+"./test_heating_0.5_1e5.dat", parameters.FH.use_TC_approx);
        //HH.output_integrand_k1(1.0e+4, 0.5, DBpath+"./test_heating_0.5_1e4.dat", parameters.FH.use_TC_approx);
        //HH.output_integrand_k1(1.0e+3, 0.5, DBpath+"./test_heating_0.5_1e3.dat", parameters.FH.use_TC_approx);
        //exit(1);
        
        //kvals={0.001, 0.01, 0.1, 1.0};
        //HH.create_Heating_rate_Database("-Fig", kvals, parameters.FH.damping_lmax, parameters.FH.use_TC_approx);
        //exit(1);

        // for fNL2 models the fNL^2 term is only needing average heating
        if(parameters.FH.PSM->Get_model().compare(0, 4, "fNL2")==0) init_xarr(1.0e-4, 1.0e-3, kvals, 20, 0, 0);
        else init_xarr(1.0e-3, 1.01, kvals, 500, 0, 0);
        HH.create_Heating_rate_Database(tag, 120, kvals, parameters.FH.damping_lmax, parameters.FH.use_TC_approx);

        vector<double> z_arr;
        init_xarr(1.0e+2, 5.0e+6, z_arr, 800, 1, 0);
        HH.load_Heating_rate_Database(tag, parameters.FH.damping_lmax, parameters.FH.use_TC_approx);
        
        ofstream ofile(DBpath+"./test"+tag+"_"+HH.Get_model()+(parameters.FH.use_TC_approx ? "_TC" : "")+".dat");
        ofile.precision(16);
        for(int iz=0; iz<(int)z_arr.size(); iz++)
        {
            ofile << z_arr[iz] << " "
                  << HH.eval_Source_function(z_arr[iz], 0.001, 0) << " "
                  << HH.eval_Source_function(z_arr[iz], 0.01, 0) << " "
                  << HH.eval_Source_function(z_arr[iz], 0.1, 0) << " "
                  << HH.eval_Source_function(z_arr[iz], 1.0, 0) << " "
            << endl;
        }
        ofile.close();
    }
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
