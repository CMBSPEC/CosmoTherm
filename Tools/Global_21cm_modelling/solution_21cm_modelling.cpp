//============================================================================================
// Author: Jiten Dhandha
// Last modification: August 2021
//============================================================================================

//STANDARD LIBRARIES
#include <cmath>
#include <iostream>
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
using namespace std;

//TOOLS
#include "physical_consts.h"
#include "Definitions.h"
#include "routines.h"
#include "Integration_routines.h"

//COSMOTHERM LIBRARIES
#include "solution_21cm_modelling.h"
#include "parameters_21cm_modelling.h"
#include "Cosmos.h"

string RF21cm_datapathB=(string)THERMALIZEPATH+"./Tools/Global_21cm_modelling/Data/";
string RF_HH_file=RF21cm_datapathB+"./HH_rates.dat";
string RF_eH_file=RF21cm_datapathB+"./eH_rates.dat";
string RF_pH_file=RF21cm_datapathB+"./pH_rates.dat";

//============================================================================================
//============================================================================================
// Initializing object
//============================================================================================
//============================================================================================
void Global21cmSignal::init(Cosmos& cosm)
{
    //Setting cosmology
    this->cosm = &cosm;

    //Loading collisional spin-exchange rate data
    load_data_from_file_loglog(RF_HH_file, 2, HH_spline_index);
    load_data_from_file_loglog(RF_eH_file, 2, eH_spline_index);
    load_data_from_file_loglog(RF_pH_file, 2, pH_spline_index);
}


//============================================================================================
//============================================================================================
// COLLISIONAL COUPLING functions
//============================================================================================
//============================================================================================

// The data for spin-exchange rates for collisions with hydrogen, electrons and protons are
// stored in .dat files, taken from the following sources:
// HH rates: "Hyperfine level–changing collisions of hydrogen atoms and tomography of the dark
//            age universe"; Zygelman, 2005
//         & "Cosmology at low frequencies: The 21 cm transition and the high-redshift universe";
//            Furlanetto, Oh & Briggs, 2006
// eH rates: "Spin-exchange rates in electron–hydrogen collisions"; Furlanetto & Furlanetto, 2007
// pH rates: "Spin-exchange rates in proton–hydrogen collisions"; Furlanetto & Furlanetto, 2007
//
// NOTE: The spin-exchange rates data only exists for a limited temperature range.
// For H, the range is TM = 1K to 10000K and for e and p, TM = 1K to 20000K.
// For values beyond this range, the spin-exchange rates are set equal to the those at the
// boundary. This approximation is untested but the matter temperature does not drop below
// 1K in realistic scenarios of reionization (and even if it does, the matter density
// is too low for collisional coupling to be significant), hence the lower limit approximation
// is likely to be okay. The upper limit approximation is important during two eras:
// Very early epochs: the spin temperature is very strongly coupled, so likely doesn't matter
// Very late epochs: after reionization, the matter density is low enough that collisional coupling
// will likely not matter.

//============================================================================================
// Spin exchange rate for hydrogen-hydrogen collisions [in m^3 s^-1]
//============================================================================================
double Global21cmSignal::kappa_HH(double TM)
{
    double T=max(1.0, min(TM, 10000.0));
    return exp(calc_spline_JC(log(T),HH_spline_index[0],"_"));
}

//========================================================================================
// Spin exchange rate for electron-hydrogen collisions [in m^3 s^-1]
//========================================================================================
double Global21cmSignal::kappa_eH(double TM)
{
    double T=max(1.0, min(TM, 10000.0));
    return exp(calc_spline_JC(log(T),eH_spline_index[0],"_"));
}

//========================================================================================
// Spin exchange rate for proton-hydrogen collisions [in m^3 s^-1]
//========================================================================================
double Global21cmSignal::kappa_pH(double TM)
{
    double T=max(1.0, min(TM, 10000.0));
    return exp(calc_spline_JC(log(T),pH_spline_index[0],"_"));
}

//============================================================================================
//============================================================================================
// WOUTHUYSEN-FIELD COUPLING functions
//============================================================================================
//============================================================================================

//============================================================================================
// Function for star formation rate density [in kg m^-3 s^-1]
//============================================================================================
double Global21cmSignal::SFRD(double z)
{
    double f_star = get_21cm_parameters().f_star; //NOTE: Using the scaling factor f_star
    double rho_b_mean = (3.0*pow(cosm->H(0),2)*cosm->Get_O_b())/(8.0*PI*const_G*1.0e-3); 
                    //Cosmic mean baryon density
                    //Converting const_G from cm^3 g^-1 s^-2 to m^3 kg^-1 s^-2

    return -f_star*rho_b_mean*(1.0+z)*cosm->H(z)*dFcoll_dz(z);
}

//============================================================================================
// Function for evaluating Lyman-alpha source emissivity
//============================================================================================
double Global21cmSignal::emissivity_alpha(double E, double z)
{

    double f_alpha = get_21cm_parameters().f_alpha; //NOTE: Using the scaling factor f_alpha

    double m_b = 1.22*const_mH_gr*1.0e-3; //average baryon mass (Note: converting mH from g to kg)
    double phi_E;   //spectral energy distribution - number of photons per energy [in eV] per baryon

    double E_alpha = const_EH_inf * (1.0-1.0/4.0);  //Lyman alpha energy [in eV]
    double E_beta  = const_EH_inf * (1.0-1.0/9.0);  //Lyman beta energy [in eV]
    double E_infinite = const_EH_inf; //Lyman limit [in eV]

    // Broken-power law assuming PopII stars. See "Lyman-alpha coupling and heating at Cosmic Dawn";
    // Mittal & Kulkarni, 2020.
    // Which itself is based on Barkana & Loeb, 2005, the seminal paper on this topic.
    // Total photons from Lyman-alpha to Lyman-continuum (= 6520 + 3170) = 9690.
    if(E>E_alpha && E<E_beta)
        phi_E = 2902.91 * pow(E/E_infinite,-0.86); //corresponding to 6520 photons per baryon 
                                                   //and spectral index s = 0.14
    else if(E>E_beta && E<E_infinite)
        phi_E = 1303.34 * pow(E/E_infinite,-7.66); //corresponding to 3170 photons per baryon
    else
        phi_E = 0.0; //This line isn't required but it stops warnings

    phi_E *= const_h * 6.242e+11; //converting from [eV^-1] to [Hz^-1]
                                  //const_h is in ergs sec --> eV sec

    return f_alpha*phi_E*SFRD(z)/m_b;
}

//============================================================================================
// Calculating the total Lyman-alpha flux
//============================================================================================

//This struct is used for storing information of a photon of energy E' (or E_prime) emitted 
//at z' (or z_prime) and absorbed at E and z.
struct Redshifted_photon
{
    Global21cmSignal* temp21cm; //pointer to the current
    double E; //Energy of the redshifted photon when it is absorbed
    double z; //Redshift at which photon was absorbed
};

//The flux integral to be evaluated
double flux_integral(double z_prime, void *p)
{
    Redshifted_photon *d = (Redshifted_photon*) p;
    double E_prime = d->E*(1.0+z_prime)/(1.0+d->z); 
    return d->temp21cm->emissivity_alpha(E_prime, z_prime)/d->temp21cm->cosm->H(z_prime);
}

//The main function that finds Lyman-alpha flux [in m^-2 s^-1 Hz^-1 sr^-1]
double Global21cmSignal::J_alpha(double z)
{
    //========================================================================================
    // Probabilites of radiative cascade from (n,p) state leading to a Lyman-alpha photon
    // being released, starting from n=2 to n=30.
    // See Hirata, 2006 or Pritchard & Furlanetto, 2006.
    //========================================================================================
    vector<double> P_np = {1.0000, 0.0000, 0.2609, 0.3078, 0.3259, 0.3353, 0.3410, 0.3448,
                0.3476, 0.3496, 0.3512, 0.3524, 0.3535, 0.3543, 0.3550, 0.3556, 0.3561,
                0.3565, 0.3569, 0.3572, 0.3575, 0.3578, 0.3580, 0.3582, 0.3584, 0.3586,
                0.3587, 0.3589, 0.3590};

    double J_alpha=0.0;

    int n_max = 23; //See Barkana & Loeb, 2005 for more information on this limit

    //Summing over all radiative cascades
    for(int n=2;n<=n_max;n++)
    {
        //Setting up integral
        double z_max = (1.0-pow(1.0+n,-2))/(1.0-pow(1.0*n,-2)) * (1.0+z) - 1.0;
        double E_n = const_EH_inf * (1.0-pow(1.0*n,-2)); //Energy of Lyman line [in eV]

        Redshifted_photon d = {this, E_n, z};
        void *p = &d;

        double epsInt=1.0e-12, epsabs=1.0e-12; 

        J_alpha += (P_np[n-2]) * Integrate_gk_GSL(6, z, z_max, epsInt, epsabs, flux_integral, p);
    }

    J_alpha *= (const_cl*1.0e-2/(4.0*PI))*pow(1.0+z,2);  //Adding constants in the formula
                //Converting speed of light from cm/s to m/s

    return J_alpha;
}


//============================================================================================
//============================================================================================
// MASTER FUNCTIONS
//============================================================================================
//============================================================================================

//============================================================================================
// Main function which evaluates 21cm spin temperature at specific redshift z
//============================================================================================
double Global21cmSignal::evaluate_TS(double z, double TR, double TM,
                                     double Ne, double Np, double NHI)
{
    // 21 cm modeling above this redshift is not reasonable
    if(z>=1000.0) return 0.0;
    
    // numerical errors
    NHI=max(0.0, NHI);
    Np =max(0.0, Np);
    Ne =max(0.0, Ne);

    //Declaring coupling coefficient variables
    double xr_z, xc_z, xa_z;    //Radiattive coupling, collisional coupling and
                                //Wouthuysen-Field coupling

    //Declaring involved temperatures
    double TR_z, TM_z, TCeff_z; //Radiation temperature, matter temperature and
                                //effective colour temperature of Lyman-alpha background

    //Declaring main spin temperature
    double TS_z;

    //Setting radiation and matter temperature
    TR_z = TR; TM_z = TM;

    //Hubble constant - useful for calculations
    double Hz = cosm->H(z);
 
    //========================================================================================
    // Calculating the collisional coupling coefficient - xc
    //========================================================================================

    //Variables involved
    double kappa_HH_z = kappa_HH(TM);   //HH collision spin-exchange rate
    double kappa_eH_z = kappa_eH(TM);   //eH collision spin-exchange rate
    double kappa_pH_z = kappa_pH(TM);   //pH collision spin-exchange rate

    //Coupling coefficient
    xc_z = xc(kappa_HH_z, kappa_eH_z, kappa_pH_z, NHI, Ne, Np, TR_z);

    //========================================================================================
    // Calculating the Wouthuysen-Field (Lyman-alpha) coupling coefficient - xa
    //========================================================================================

    //WF coupling is only relevant if star-formation/reionization is turned on
    //For z>50, dFcoll/dz ~ 0 => no star formation so no Wouthuysen-Field coupling
    if(get_21cm_parameters().reion && z<50.0)
    {

        //Constants involved
        double Xi = pow(1.0e-7*tau_GP(NHI, Hz),1.0/3.0)*pow(TM_z,-2.0/3.0); //Useful quantity

        //Variables involved
        double S_alpha_z;                 //Correction factor
        double J_alpha_z = J_alpha(z);  //Total Lyman-alpha flux

        // Iteratively finding S_alpha and TC_eff. The implementation is based on:
        // "Wouthuysen-Field coupling strength and application to high-redshift 21 cm radiation"; Hirata, 2006

        //Initial conditions for iteration. Note: Hirata, 2006 assumes xr = 1.
        xr_z = 1.0, TS_z = TR_z;
        for(int i=0;i<10;i++)
        {
            //TODO: Sandeep: check for better version / limits
            //Evaluating S_alpha and TCeff
            S_alpha_z = (1.0 - 0.0631789*pow(TM_z,-1) + 0.115995*pow(TM_z,-2) 
                        - 0.401403*pow(TS_z,-1)*pow(TS_z,-1) + 0.336463*pow(TS_z,-1)*pow(TM_z,-2)) 
                        / (1.0 + 2.98394*Xi + 1.53583*pow(Xi,2) + 3.85289*pow(Xi,3));
            TCeff_z = TM_z/(1.0 + 0.405535*(1.0/TS_z - 1.0/TM_z));

            //Evaluating TS
            xa_z = xa(S_alpha_z, J_alpha_z, TR_z);
            TS_z = TS(xr_z, xc_z, xa_z, TR_z, TM_z, TCeff_z);
        }
    }
    else
    {
        xa_z = 0.0;
        TCeff_z = 1.0; //Setting this to arbitrary non-zero value to avoid division by zero later
    }

    //========================================================================================
    // Calculating the radiative coupling coefficient - xr
    //========================================================================================

    //Variables involved
    double tau_21cm_z;  //21cm optical depth

    /*
    Iteratively finding x_r. Implementation is based on: 
    "Signature of excess radio background in the 21-cm global signal and power spectrum"; 
    Anastasia Fialkov, Rennan Barkana, 2019
    */

    xr_z = 1.0; //Initial condition
    for(int i=0;i<10;i++)
    {
        //Evaluating TS
        TS_z = TS(xr_z, xc_z, xa_z, TR_z, TM_z, TCeff_z);

        //Evaluating x_r
        tau_21cm_z = tau_21cm(NHI, Hz, TS_z);
        xr_z = one_minus_exp_mx(tau_21cm_z)/tau_21cm_z;
    }

    //========================================================================================
    // Finally calculating the spin temperature
    //========================================================================================

    TS_z = TS(xr_z, xc_z, xa_z, TR_z, TM_z, TCeff_z);

    return TS_z;
}

//============================================================================================
// Main function which evaluates 21cm differential brightness temperature at specific redshift z
//============================================================================================
double Global21cmSignal::evaluate_dTb(double z, double TS, double TR, double NHI)
{
    double Hz = cosm->H(z);
    double tau_21cm_z = tau_21cm(NHI, Hz, TS);
    double delta_Tb = dTb(z, TR, TS, tau_21cm_z); //Note: converting K to mK here

    return delta_Tb;
}

//============================================================================================
// Function to compute distortion at 1.4 GHz
//============================================================================================
double distortion_temp(double z, vars_PDE_def &V)
{
    int j=0;
    double xi=(1.4204/56.75)/(1.0+z); // location of 21cm line

    if(xi<=V.x[0] || xi>=V.x.back()) return 0.0;

    // find location of 21cm line in x-array
    for(int i=0; i<V.nx; i++)
    {
       double x=V.x[i];
       if(x<xi) j=i;
       else break;
    }

    // simple interpolation of distortion around xi
    double y=V.Dnx[j]+((V.Dnx[j+1]-V.Dnx[j])/(V.x[j+1]-V.x[j]))*(xi-V.x[j]);
    double npl_x=nbb_func(xi); // JC: evaluate blackbody at line center
    double delT_Tz=fabs(y/npl_x);
    
    //cout << z << " " << delT_Tz << endl;

    // TODO: Sandeep: is this actually needed??
    // for some additional outputs
/*  double T0=SI.T0;
    double Tg=SI.Tg;
    double Te=SI.Te;
    //double T0=2.726;
    double fac=2.0*const_h/const_cl/const_cl/pow(const_h_kb/T0, 3)*1.0e+23; // ~ 2.701e+8
    if(SI.z<50.0)
    {
         ofile << z
              << " " << j << " "
              << " " << y*pow(V.x[j], 3) << " " << (npl_x)*pow(V.x[j], 3) << " " << fabs(y/npl_x)
              << " " << V.x[j] << " "
              << " " << fabs(y) << " "
              << endl;
    }
    ofile.close();
*/
    return delT_Tz;
}

//============================================================================================
// Main function that advances the 21cm solution at each redshift step
//============================================================================================
void Global21cmSignal::advance_solution(double z, vars_PDE_def &V)
{
    // DT/Tz from distortion at 21cm line
    double dist_temp=0.0;

    if(z<1000.0)
    {
        dist_temp=distortion_temp(z, V);
        //dista.push_back(dist_temp);
        //  printf("%lf %.10lf\n",z,dist_temp);
    }
    else return;
    
    //Extending redshift array
    za.push_back(z);

    //Saving info
    double Ne = V.Get_Ne();
    double Np = V.Get_Np();
    double NHI = V.Get_NHI();
    
    //Extending TR and TM arrays
    double TR = V.Get_Tz()*(1.0+dist_temp);
    TRa.push_back(TR);
    double TM = V.Get_Te();
    TMa.push_back(TM);
    // printf("%lf %lf %lf %.10lf\n",z,TR,TM,dist_temp);

    //Calculating TS
    double TS = evaluate_TS(z, TR, TM, Ne, Np, NHI); // TODO: Sandeep: check about TR
    TSa.push_back(TS);

    //Calculating Tb
    double dTb = evaluate_dTb(z, TS, TR, NHI);  // TODO: Sandeep: check about TR
    dTba.push_back(dTb);

    //Extending fractional density arrays
    xe.push_back(V.Get_Xe());
    xHI.push_back(V.Get_XHI()) ;
    xHII.push_back(V.Get_Xp());
    xHeI.push_back(V.Get_XHeI());
    xHeII.push_back(V.Get_XHeII());
    xHeIII.push_back(V.Get_XHeIII());

    return;
}

//============================================================================================
//============================================================================================
// Saving the results
//============================================================================================
//============================================================================================
void Global21cmSignal::save_results(ofstream &ofile)
{
    ofile << "####################################################################################" << endl;
    ofile << "# Output for global 21cm signal modelling. The columns are:                         " << endl;
    ofile << "# z | TR [K] | TM [K] | TS [K] | dTb [mK] | xe | xHI | xHII | xHeI | xHeII | xHeIII " << endl;
    ofile << "####################################################################################" << endl;
    for(int i=0; i<(int)za.size(); i++)
    {
        if(za[i]<200.0)
        {
        ofile << za[i] << " " << TRa[i] << " " << TMa[i] << " " << TSa[i] << " " << dTba[i] << " "
              << xe[i] << " " << xHI[i] << " " << xHII[i] << " " << xHeI[i] << " " << xHeII[i] << " "
              << xHeIII[i] << " " << endl;
        }
    }
    return;
}

void Global21cmSignal::save_results(string oname)
{
    ofstream ofile(oname.c_str());
    ofile.precision(8);

    save_results(ofile);

    ofile.close();

    return;
}

//============================================================================================
//============================================================================================
