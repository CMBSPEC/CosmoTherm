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
        overshoot=1;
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
    string Greens_outputs;  // 'Greens'    --> energy Greens function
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
        xmin=1.0e-5; xmax=100.0; npts=5000;
        zs=1.0e+7; ze=200.0, zlate=-1.0;
        heating_file_name="./dQdz.dat";
        write_outputs=1;
        path="./"; addname=".dat";
        Greens_outputs="";
        Grace_video=1; Grace_file_save=0; Grace_JPEG_save=0;
        Grace_print_sel="DIx";
        solver="PDE";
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
                                     // the first dimension is frequency x, second is redshift z.

    //Temperature arrays -- radiation (both) and electron/mattter
    vector<double> Tz, Tg, Te;
    vector<double> Drho;  // Drho == Te/Tg - 1

    //Fractional density arrays - useful for testing reionization
    vector<double> Xe, XHI, XHII, XHeI, XHeII, XHeIII;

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
        Xe.push_back(V.Xe); XHI.push_back(V.XHI); XHII.push_back(V.Xp); 
        XHeI.push_back(V.XHeI); XHeII.push_back(V.XHeII); XHeIII.push_back(V.XHeIII);
    }
    
    void clear()
    {
        z.clear(); x.clear(); Dnx.clear();
        Tz.clear(); Tg.clear(); Te.clear();
        Drho.clear();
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
    
    void update_Results(const vars_PDE_def &V, double T0)
    {
        nu=V.x; DI=V.Dnx; // just to copy the vectors
        
        double Tg_Tz=V.Get_Tg_Tz();   // factor between Tref and TCMB
        double Tg0=T0*Tg_Tz;          // this is the temperature Tg at z=0
        double fac=2.0*const_h/const_cl/const_cl/pow(const_h_kb/Tg0, 3)*1.0e+23; // ~ 2.701e+8
        
        // convert into proper units
        for(int ix=0; ix<(int)nu.size(); ix++)
        {
            nu[ix]=V.x[ix]/(const_h_kb/Tg0)/1.0e+9; // in GHz
            
            double Dnlp_x=-temperature_shift(V.x[ix], Tg_Tz-1.0); // == npl[(x)]-npl[x*(1+DT_T)]
            
            DI[ix]=fac*pow(V.x[ix], 3)*(V.Dnx[ix]+Dnlp_x);
        }
    }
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
