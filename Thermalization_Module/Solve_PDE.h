//==================================================================================================
//
// Solve the thermalization problem for given initial spectrum
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2011
// last modification   : Feb  2018
//
//==================================================================================================
// 29.05.2018: tidied up code into sub-files
// 11.02.2018: added structures to communicate run-parameters
// 08.11.2017: memory was wasted when resetting Tg [JC]
// 05.06.2015: tidied code up; created extra file for special output functions
// 03.04.2012: added runmode that starts with mu=const
// 08.04.2013: added possibility to reset reference temperature
// 14.10.2013: changed step-size setting and update function for temperature shift

#ifndef Solve_PDE_H
#define Solve_PDE_H

#include <sstream>
#include <iomanip>
#include <cmath>
#include "Cosmos.h"
#include "define_PDE.h"

using namespace std;

//==================================================================================================
//
// General control of runs
//
//==================================================================================================
struct Solver_Run_parameters
{
    bool do_temperature_shift;      // default == 0
    double eps_thresh;              // default == 0.5, threshold for temperature shifting
    double eps_dis;                 // default == 0.0, Drho_rho_d threshold for stopping T shifting
    bool do_fine_start;             // default == 0
    bool num_jac_PDE;               // numerical derivative just for testing
    bool overshoot;                 // decide if overshooting is allowed
    bool solve_g_energetics;        // default == 1; estimates energetics using ODE solve.

    // verbosity
    int show_messages;
    int glob_message_injection;

    // output counter for files and Grace
    int output_count;
    bool output_headers;

    // default values
    Solver_Run_parameters()
    {
        do_temperature_shift=0;
        eps_thresh=0.5;
        eps_dis=0.0;
        do_fine_start=0;
        overshoot=0;
        solve_g_energetics=1;
        show_messages=0;
        glob_message_injection=0;
        num_jac_PDE=0;
        output_count=0;
    }

    //--------------------------------------------------------------------------------------------------
    // settings for output steps
    //--------------------------------------------------------------------------------------------------
    void Do_careful_initial_part()      // if set, then the inital 0.02 of redshift range is sampled
                                        // very finely. This can be required for high accuracy
    { do_fine_start=1; return; }

    void No_careful_initial_part(){ do_fine_start=0; return; }

    //--------------------------------------------------------------------------------------------------
    // perform temperature shifts between outputs
    //--------------------------------------------------------------------------------------------------
    void Do_temperature_shift(){ do_temperature_shift=1; return; }
    void No_temperature_shift(){ do_temperature_shift=0; return; }

    //--------------------------------------------------------------------------------------------------
    // flags for message output
    //--------------------------------------------------------------------------------------------------
    void Set_verbosity_PDE_Solver(int v){ show_messages=v; return; }
    void Silence_PDE_Solver(){ show_messages=-1; return; }

    //--------------------------------------------------------------------------------------------------
    // control overshooting, overwriting internal setting
    //--------------------------------------------------------------------------------------------------
    void Do_overshooting(){ overshoot=1; return; }
    void No_overshooting(){ overshoot=0; return; }
};

//==================================================================================================
//
// structure with additional information relevant to the Solve_PDE-part only
//
//==================================================================================================
struct inputs_Solve_PDE
{
    // frequency grid
    int npts;
    double xmin, xmax;

    // redshifts
    double zs, ze;
    double zlate;           // redshift below which only sources are integrated [semi-analytic...]
    
    // file for external heating rate
    string heating_file_name;
    
    // file name setup
    int write_outputs;      // <=0: none;
                            //   1: just spectrum at final redshift
                            //   2: 1 + temperature info
                            //   3: 2 + Xi and rho info
                            // >=4: all standard outputs
    string path, addname;

    // special output setups for spectrum
    string special_outputs;  // 'Greens'    --> energy Greens function
                            // 'Greens-nu' --> photon-injection Greens function
    
    // Settings for Grace output et al.
    bool Grace_video, Grace_file_save, Grace_JPEG_save;
    string Grace_print_sel; // values DIx and Ix (the latter for total Ix)
    
    // input variables for def_PDE part
    initial_def_PDE_vars def_PDE_vars;

    // main run parameters for solver
    Solver_Run_parameters RP;

    // solver setup
    string solver;         // == 'exact', 'exact-Msc', 'PDE', 'PDE-non-linear'
    
    string setup;          // == 'single' [also default]
                           //    'PDE_treatments'
                           //    'PDE_lin_nonlin'
                           //    'PDE_kernel'
                           //    'convergence'
    
    //================================================================================
    // default values set through constructor. This will do adiabatic heating case
    //================================================================================
    inputs_Solve_PDE()
    {
        xmin=1.0e-5; xmax=150.0; npts=4000;
        zs=1.0e+7; ze=200.0, zlate=-1.0;
        heating_file_name="./dQdz.dat";
        write_outputs=2;
        path="./"; addname=".dat";
        special_outputs="none";
        Grace_video=0; Grace_file_save=0; Grace_JPEG_save=0; // SE: Grace video is on by default, but can be turned off if not desired. Problematic for python interface
        Grace_print_sel="DIx";
        solver="PDE-non-linear";
        setup="single";
    }

    //================================================================================
    void create_sstring(std::ostringstream &str, bool show_dPDE=1) const
    {
        str << setfill('=') << setw(80) << "=" << endl;
        str << " inputs_Solve_PDE :: show() " << endl;
        str << setfill('=') << setw(80) << "=" << endl;
        str << " xmin= " << xmin << " xmax= " << xmax << " npts= " << npts << endl;
        str << " zs= " << zs << " ze= " << ze << " zlate= " << zlate << endl;
        str << " heating_file_name= " << heating_file_name << endl;
        str << " write_outputs= " << write_outputs << endl;
        str << " path= " << path << " addname= " << addname << endl;
        str << " show Grace video= " << Grace_video
            << " save Grace files= " << Grace_file_save
            << " save Grace JPEG= " << Grace_JPEG_save << endl;
        str << " solver = " << solver << endl;
        str << endl;
        
        if(show_dPDE) def_PDE_vars.create_sstring(str);
    }
    
    //================================================================================
    void show() const
    { std::ostringstream str; create_sstring(str); cout << str.str() << endl; }
};

//==================================================================================================
//
// JDMOD:
// structures that returns any desired variables to the Python end of code
// (may also be useful for accessing these results elsewhere) 
//
//==================================================================================================
class py_Results{

public:

    //==============================================================================================
    // Variables of interest
    //==============================================================================================

    vector<double> z; //Redshifts

    vector<double> x; //Frequency grid (len(z) !=len(x))

    //Spectral distortion
    vector<vector<double>> Dnx;      // Dnx  == nx-npl(x, Tg) is the distortion
                                     // the first dimension is redshift z, second is frequency x.

    //Temperature arrays -- radiation (both) and electron/mattter
    vector<double> Tz, Tg, Te;
    vector<double> Drho;  // Drho == Te/Tg - 1

    //Fractional density arrays - useful for testing reionization
    vector<double> Xe, XHI, XHII, XHeI, XHeII, XHeIII;

    // Native output histories, all sampled on z (no extra spectral arrays).
    vector<double> Tg_N; // Photon-number effective temperature [K]
    vector<double> Tg_rho; // Photon-energy effective temperature [K]
    vector<double> DTg_Tg_N; // Accurate Tg_N/Tg - 1
    vector<double> DTg_Tg_rho; // Accurate Tg_rho/Tg - 1
    vector<double> ye; // Integrated electron Compton y
    vector<double> Dye; // Integrated excess electron Compton y
    vector<double> yg; // Integrated reference-photon Compton y
    vector<double> DG21_G21; // Fractional photon-number distortion relative to Tg
    vector<double> DG31_G31; // Fractional photon-energy distortion relative to Tg
    vector<double> DT_Tg_shift_tot; // Accumulated reference-temperature shift
    vector<double> DTg_Tz_rho_in; // Initial energy-temperature shift relative to Tz
    vector<double> DTg_Tz_N_in; // Initial number-temperature shift relative to Tz
    vector<double> drhodlnz_external; // Native Heating_rates column: (1+z)*drhodz_external
    vector<double> drhodlnz_Hubble; // Native Heating_rates column: (1+z)*drhodz_Hubble
    vector<double> drhodlnz_CS; // Native Heating_rates column: (1+z)*drhodz_CS
    vector<double> drhodlnz_em; // Native Heating_rates column: (1+z)*drhodz_em
    vector<double> drhodlnz_Lyc; // Native Heating_rates column: (1+z)*drhodz_Lyc
    vector<double> drhodlnz_reion; // Native Heating_rates column: (1+z)*drhodz_reion
    vector<double> drhodlnz_low; // Native Heating_rates column: (1+z)*drhodz_low
    vector<double> drhodlnz_high_heat; // Native Heating_rates column: (1+z)*drhodz_high_heat
    vector<double> Te_bg; // Background electron temperature [K]
    vector<double> Xe_bg; // Background electron fraction Ne/NH
    vector<double> Te_Tg_bg; // Background electron/photon temperature ratio
    vector<double> Idc; // Native double-Compton emission integral
    vector<double> dXHI1s_dz_phot; // Net native HI photoionization contribution per redshift; zero when disabled
    vector<double> dXHeI1s_dz_phot; // Net native HeI photoionization contribution per redshift; zero when disabled
    vector<double> dXHeII1s_dz_phot; // Net native HeII photoionization contribution per redshift; zero when disabled

    void init_xarr(const vector<double> x)
    {
        this->x = x;
    }

    void update_solution(const vars_PDE_def &V)
    {
        z.push_back(V.z);
        Dnx.push_back(V.Dnx);
        Tz.push_back(V.Tz); Tg.push_back(V.Tg); Te.push_back(V.Te);
        Drho.push_back(V.Drho);
        Tg_N.push_back(V.Get_Tg_eff_N());
        Tg_rho.push_back(V.Get_Tg_eff_rho());
        DTg_Tg_N.push_back(V.Get_DTg_Tg_eff_N());
        DTg_Tg_rho.push_back(V.Get_DTg_Tg_eff_rho());
        ye.push_back(V.Get_ye());
        Dye.push_back(V.Get_Dye());
        yg.push_back(V.Get_yg());
        DG21_G21.push_back(V.Get_DG21_G21());
        DG31_G31.push_back(V.Get_DG31_G31());
        DT_Tg_shift_tot.push_back(V.Get_DT_Tg_shift_tot());
        DTg_Tz_rho_in.push_back(V.Get_DTg_Tz_rho_in());
        DTg_Tz_N_in.push_back(V.Get_DTg_Tz_N_in());
        drhodlnz_external.push_back((1.0+V.z)*V.drhodz_external);
        drhodlnz_Hubble.push_back((1.0+V.z)*V.drhodz_Hubble);
        drhodlnz_CS.push_back((1.0+V.z)*V.drhodz_CS);
        drhodlnz_em.push_back((1.0+V.z)*V.drhodz_em);
        drhodlnz_Lyc.push_back((1.0+V.z)*V.drhodz_Lyc);
        drhodlnz_reion.push_back((1.0+V.z)*V.drhodz_reion);
        drhodlnz_low.push_back((1.0+V.z)*V.drhodz_low);
        drhodlnz_high_heat.push_back((1.0+V.z)*V.drhodz_high_heat);
        Te_bg.push_back(V.cosm->Te(V.z));
        Xe_bg.push_back(V.cosm->Xe(V.z));
        Te_Tg_bg.push_back(V.cosm->Te_Tg(V.z));
        Idc.push_back(V.Idc);
        dXHI1s_dz_phot.push_back(V.inputs.initial.include_Lyc_absorption ? V.Get_dXHI1s_dz_phot() : 0.0);
        dXHeI1s_dz_phot.push_back(V.inputs.initial.include_Lyc_absorption ? V.Get_dXHeI1s_dz_phot() : 0.0);
        dXHeII1s_dz_phot.push_back(V.inputs.initial.include_Lyc_absorption ? V.Get_dXHeII1s_dz_phot() : 0.0);
        Xe.push_back(V.Xe); XHI.push_back(V.XHI); XHII.push_back(V.Xp); 
        XHeI.push_back(V.XHeI); XHeII.push_back(V.XHeII); XHeIII.push_back(V.XHeIII);
    }
    
    void clear()
    {
        z.clear(); x.clear(); Dnx.clear();
        Tz.clear(); Tg.clear(); Te.clear();
        Drho.clear();
        Tg_N.clear();
        Tg_rho.clear();
        DTg_Tg_N.clear();
        DTg_Tg_rho.clear();
        ye.clear();
        Dye.clear();
        yg.clear();
        DG21_G21.clear();
        DG31_G31.clear();
        DT_Tg_shift_tot.clear();
        DTg_Tz_rho_in.clear();
        DTg_Tz_N_in.clear();
        drhodlnz_external.clear();
        drhodlnz_Hubble.clear();
        drhodlnz_CS.clear();
        drhodlnz_em.clear();
        drhodlnz_Lyc.clear();
        drhodlnz_reion.clear();
        drhodlnz_low.clear();
        drhodlnz_high_heat.clear();
        Te_bg.clear();
        Xe_bg.clear();
        Te_Tg_bg.clear();
        Idc.clear();
        dXHI1s_dz_phot.clear();
        dXHeI1s_dz_phot.clear();
        dXHeII1s_dz_phot.clear();
        Xe.clear(); XHI.clear(); XHII.clear();
        XHeI.clear(); XHeII.clear(); XHeIII.clear();
    }
};

//==================================================================================================
//
// structures to return solution info
//
//==================================================================================================
struct Temperature_Data
{
    vector<double> za, TMa, TRa, TSa, dTba;
};

struct Results_Data
{
    string solver_mode;  // stores solver mode (e.g., "PDE" or "exact" or "PDE-non-linear")
    
    double Drho_rho_inj; // total injected Drho_rho
    double Drho_rho_d;   // total Drho_rho in distortion
    double f_X;          // derived f_X in decaying particle case
    
    double Jmu;          // distortion visibility based on final mu value at x=10
    double Jd;           // distortion visibility based on final distortion energy density
    
    // from photon injection greens function paper [JC 2015 http://arxiv.org/abs/1506.06582]
    double JN;           // distortion visibility based on final photon number
    double Jrho;         // distortion visibility based on final photon energy density
    double JrhoN;        // distortion visibility based on final difference between photon energy and number
    double Tg_Tz, Te_Tg;
    
    // python solution for processing
    py_Results pyRes;    //JDMOD: See above for class definition
    Temperature_Data Sol21cm;
    
    // save spectrum and other info
    vector<double> nu, DI;
    
    Results_Data()
    {
        solver_mode="";
        f_X=0.0;
    }
    
    void update_Results(const vars_PDE_def &V, double T0);
};

//==================================================================================================
//
// call solver to get solutions at different redshifts
//
//--------------------------------------------------------------------------------------------------
// Heating modes are set using 'inputs_SPDE.def_PDE_vars.heating_mode'
//--------------------------------------------------------------------------------------------------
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
//
//==================================================================================================
void Solve_Thermalization_Problem(const inputs_Solve_PDE &inputs_SPDE,
                                  Cosmos &cosm,
                                  vector<Results_Data> &results);

void Solve_Thermalization_Problem(const inputs_Solve_PDE &inputs_SPDE,
                                  Cosmos &cosm,
                                  Results_Data &results);

void Solve_Thermalization_Problem(const inputs_Solve_PDE &inputs_SPDE,
                                  Cosmos &cosm);

#endif

//==================================================================================================
//==================================================================================================
