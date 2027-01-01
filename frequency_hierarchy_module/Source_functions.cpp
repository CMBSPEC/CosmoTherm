//========================================================================================
// Author: Tom Kite (2023), Sara Evangelista (2025)
// Last modification: December 2025
// University of Manchester
// All rights reserved.
//========================================================================================

#include "Source_functions.hpp"
#include "freq_hierarchy.hpp"  // For bg_quantities definition
#include "routines.h"          // For Gaussian function
#include "Cosmos.h"            // For Cosmos class
#include "spectral_shapes.hpp" // For yspectrum_builder class, writing the dark_photon spectrum
#include "Heater_mixing_terms.hpp"

//============================================================================//
// Gaussian_heating implementation
//============================================================================//
double Gaussian_heating::eval(const bg_quantities& bg) const
{
    double dQ_dz = Gaussian(bg.zv, mean, std) * Drho_rho;
    return dQ_dz; // normalised in redshift
}

double Gaussian_heating::eval_pert(const bg_quantities& bg,
                                   double delta_cdm,
                                   double delta_b,
                                   double psi,
                                   double dt_cdm) const
{
    // include change in timing only
    return eval(bg) * psi;
}

double Gaussian_heating::suggested_Dzabs(const bg_quantities& bg) const
{
    // take smaller steps around injection time
    if(fabs(bg.zv-mean)/std<=1.0) return std/5.0;
    if(fabs(bg.zv-mean)/std<=2.0) return std/4.0;
    if(fabs(bg.zv-mean)/std<=4.0) return std/2.0;
    if(fabs(bg.zv-mean)/std<=10.0) return std;
    if(fabs(bg.zv-mean)/std<=100.0) return 2.0*std;

    return bg.zv;
}

//============================================================================//
// Decay_heating implementation
//============================================================================//
double Decay_heating::eval(const bg_quantities& bg) const
{
    double dQ_dz = 4.85e+3 * fdm * Gamma_X * exp(-Gamma_X * bg.tcos) / (1.0 + bg.zv);
    return dQ_dz / (bg.Hz * (1.0 + bg.zv));
}

double Decay_heating::eval_pert(const bg_quantities& bg,
                                double delta_cdm,
                                double delta_b,
                                double psi,
                                double dt_cdm) const
{
    // The particles have the density and the velocity of the cold dark matter, but they decay with
    // their own proper time: N_X ~ exp(-Gamma_X t), so delta_X = delta_cdm - Gamma_X dt_cdm.
    return eval(bg) * (delta_cdm - Gamma_X * dt_cdm + psi);
}

double Decay_heating::suggested_Dzabs(const bg_quantities& bg) const
{  return bg.zv; } // no limit on stepsize

//============================================================================//
//
// photon source terms
//
//============================================================================//

//============================================================================//
// Photon_Darkphoton_conversion implementation
//============================================================================//
Photon_Darkphoton_conversion::Photon_Darkphoton_conversion(const double& zcon, const double& m,
                                                           const double& eps, double& gamma, const double& rel_width,
                                                           Cosmos& cosm, bool Xe_evol, int ynmax_in):
zcon{zcon}, sig{rel_width}, m_dp{m}, eps_dp{eps}, gamma_dp{gamma}
{
    bool verbose=0;
    
    number_eqs = ynmax_in + 3; // Basis size from parameter file

    //load coefficients precomputed with Mathematica from file
    // Decomposition of the Dark Photon spectrum D(x) into the Yn basis

    string Jbb_filename=(string)THERMALIZEPATH+"./frequency_hierarchy_module/Photon-conversion-data/Dp_conv_coefs.dat";
    vector<vector<double>> data = load_data_from_file(Jbb_filename, 18, verbose); // File has 18 columns
    // we map the length of heat_coeffs to the corresponding row in the coefs matrix
    int row = (number_eqs == 3) ? 0 : (number_eqs - 2)/2; // only odd values of yn are allowed and included in the file, except for y0.
                                                 // 2*row + 2 = length of heat_coeffs

    // Check if the requested row exists in the data file
    if (row >= (int)data.size()) {
        throw_error("Photon_Darkphoton_conversion",
                   "Requested row out of bounds in coefficient data file", 1);
    }

    // representation of D(x)
    coeffs.resize(number_eqs, 0.0); // Resize coeffs to hold all data columns
    for (int i=0; i<number_eqs; ++i) {
        coeffs[i] = data[row][i];   // Fill coeffs with the corresponding row from data
    }
    
    // add G term to make it S_d(x)
    coeffs[0]+=Dkappa_d;

    //print for our interest the D(x) spectrum with the coefficients loaded from file
    //write_spectrum(data); exit(0);

    //definition of gamma parameter if not provided
    if (gamma_dp == 0.0)
    {
        if(eps_dp==0.0 || m_dp==0.0) // invalid input
        {
            throw_error("Source_function::Photon_Darkphoton_conversion", "first set main inputs", 1);

        } else
        {
            double H_z_con_eV = cosm.H(zcon)*const_hbar_GeV*1.0e+9; // converts into eV
            double T_z_con_eV = cosm.Get_T_CMB_eV(zcon);            // CMB temperature at conversion redshift in eV
            // | d ln omega^2 / dz |^-1 at resonance using that at resonance omega = m_gamma (z_con) = m_dp
            double adiab_val  = fabs( pow( cosm.dm2_gamma_eV_dz(zcon)/(m_dp*m_dp), -1) );
            
            gamma_dp = PI*pow(m_dp * eps_dp, 2)/T_z_con_eV * adiab_val/( H_z_con_eV*(1.0+zcon) );
        }
    }

    // Return the strength actually used to the caller's FH settings. The source
    // may have derived it from epsilon; Python records these settings after setup.
    gamma = gamma_dp;

    // set parameters for anisotropic heating
    xi_e=(Xe_evol ? cosm.xi_e(zcon) : 1);
    dlngamma_dlnz_0=cosm.dlngamma_con_0_dlnz(zcon, Xe_evol, 1, 1);
    Hc=cosm.H(zcon)/const_cl/(1.0+zcon);

    if(verbose) show();
}

//============================================================================//
void Photon_Darkphoton_conversion::show()
{
    cout << " Photon-Dark photon conversion parameters: " << endl;
    cout << " m_dp = " << m_dp << " eV " << endl;
    cout << " eps_dp = " << eps_dp << endl;
    cout << " gamma_dp = " << gamma_dp << endl;
    cout << " zcon = " << zcon << " sig = " << sig << endl;
}

//============================================================================//
vector<double> Photon_Darkphoton_conversion::y_initial(const bg_quantities& bg, int ymax) const
{
    vector<double> yin(ymax+3, 0.0);

    yin[0]=gamma_dp*FH_constants::Gpl2/(4.0*FH_constants::Gpl3); // Initial temperature shift bar{Theta} G(x) = Gpl2/(4.0*Gpl3)

    return yin;
}

//============================================================================//
vector<double> Photon_Darkphoton_conversion::eval(const bg_quantities& bg) const
{
//    vector<double> null_vec(number_eqs, 0.0); return null_vec;
    vector<double> Source = coeffs;                            // Copy template coefficients for D
    double dS_dz = gamma_dp * Gaussian(bg.zv, zcon, sig*zcon); // <--> gamma_dp x delta(z-zcon)
    
    for(int i = 0; i < number_eqs; ++i) // comment: dS_dz > 0 by definition
        Source[i] *= dS_dz;

    return Source;
}

//============================================================================//
vector<double> Photon_Darkphoton_conversion::eval_pert(const bg_quantities& bg,
                                                       double theta0,
                                                       double delta_b,
                                                       double psi,
                                                       double ddelta_b,
                                                       bool eval_deriv) const
{
//    vector<double> null_vec(number_eqs, 0.0); return null_vec;
    vector<double> Source = coeffs;                            // Copy template coefficients for D
    double dS_dz = gamma_dp * Gaussian(bg.zv, zcon, sig*zcon); // <--> gamma_dp x delta(z-zcon)
    double chi   = ( ddelta_b/(3.0*Hc) - dlngamma_dlnz_0/3.0 * delta_b )/xi_e;

    for(int i = 0; i < number_eqs; ++i) // add S_d terms
        Source[i] *= dS_dz * (chi + psi);

    //extra sources of fluctuating temperature anisotropies from DS_d
    Source[0]    += dS_dz * theta0 * (-1.0/betaM);
    
    //extra source of mu distortion fluctuations from DS_d
    Source.back()+= dS_dz * theta0;

    return Source;
}

//============================================================================//
vector<double> Photon_Darkphoton_conversion::eval_pert_ell(const bg_quantities& bg,
                                                           double theta_ell,
                                                           int ell,
                                                           bool eval_deriv) const
{
//    vector<double> null_vec(number_eqs, 0.0); return null_vec;
    vector<double> Source(number_eqs, 0.0); // set all the coefficients to zero at first
    double dS_dz = gamma_dp * Gaussian(bg.zv, zcon, sig*zcon); // <--> gamma_dp x delta(z-zcon)

    // extra sources of fluctuating temperature anisotropies from DS_d for ell > 0
    Source[0]    += dS_dz * theta_ell * (-1.0/betaM);

    // extra source of mu distortion fluctuations from DS_d
    Source.back()+= dS_dz * theta_ell;

    return Source;
}

//============================================================================//
double Photon_Darkphoton_conversion::suggested_Dzabs(const bg_quantities& bg) const
{
    // take smaller steps around injection time
    double std=(sig*zcon);
    if(fabs(bg.zv-zcon)/std<=1.0) return std/5.0;
    if(fabs(bg.zv-zcon)/std<=2.0) return std/4.0;
    if(fabs(bg.zv-zcon)/std<=4.0) return std/2.0;
    if(fabs(bg.zv-zcon)/std<=10.0) return std;
    if(fabs(bg.zv-zcon)/std<=100.0) return 2.0*std;

    return bg.zv;
}

//============================================================================//
void Photon_Darkphoton_conversion::write_spectrum(vector<vector<double>>& data)
{

    yspectrum_builder builder;
    vector<double> xs = builder.get_xvals();
    vector<double> nmax = {0,1,3,5,7,9,11,13,15}; // default to y0 only, we want to cycle to all the coefficients
    vector<vector<double>> spectrum(nmax.size());

    for (int row = 0; row < (int)data.size(); ++row)
    {
        vector<double> yi(nmax[row]+3, 0.0);
        
        for (int i = 0; i < (int)nmax[row]+3; ++i)
            yi[i] = data[row][i];
        
        spectrum[row] = builder.get_distortion(yi);
    }
    
    output_spec_file("D(x)_spectrum_nmax_0_15.dat", xs, nmax, spectrum);
}

//============================================================================//
// Average temperature source function
//============================================================================//
Inject_Temperature_shift::Inject_Temperature_shift(const double& zcon,
                                                   const double& sig,
                                                   const double& Drho_rho_inj,
                                                   const string& model,
                                                   const double beta, const double zstart,
                                                   Cosmos& cosm, int ynmax_in):
zcon{zcon}, sig{sig}, Drho_rho_inj{Drho_rho_inj}, model{model}, beta{beta}, zstart{zstart}
{
    bool verbose=0;

    number_eqs = ynmax_in + 3; // Basis size from parameter file
    coeffs.resize(number_eqs, 0.0); // Resize coeffs to hold all data columns

    //definition of gamma parameter if not provided
    if (Drho_rho_inj == 0.0)
        throw_error("Source_function::Inject_Temperature_shift", "first set main inputs", 1);

    if(verbose) show();
}

//============================================================================//
void Inject_Temperature_shift::show()
{
    cout << " Temperature injection parameters: " << endl;
    if(model=="delta")
    {
        cout << " Inject_Temperature_shift: delta model" << endl;
        cout << " zcon = " << zcon << " sig = " << sig << endl;
        cout << " Drho_rho_inj = " << Drho_rho_inj << endl;
    }
    
    if(model=="power-law")
    {
        cout << " Inject_Temperature_shift: power-law model" << endl;
        cout << " beta = " << beta << endl;
        cout << " zstart = " << zstart << endl;
    }
}

//============================================================================//
vector<double> Inject_Temperature_shift::y_initial(const bg_quantities& bg, int ymax) const
{
    vector<double> yin(ymax+3, 0.0);

    // shift to lower temperature initally
    if(model=="delta") yin[0]=-Drho_rho_inj/4.0;
    else if(model=="delta-initial") yin[0]=-Drho_rho_inj/4.0;
    else if(model=="power-law") {}

    return yin;
}

//============================================================================//
vector<double> Inject_Temperature_shift::eval(const bg_quantities& bg) const
{
    vector<double> Source = coeffs; // Copy template coefficients for D
    double dS_dz = 0.0;
    
    if(model=="delta")
    {
        dS_dz = Drho_rho_inj * Gaussian(bg.zv, zcon, sig*zcon);
        
        Source[0]=dS_dz/4.0;
    }
    else if(model=="delta-initial") {} // only initial injection
    else if(model=="power-law")
    {
        double Thetabar=pow(1.0+bg.zv, -beta)-1.0;
        double dS_dz=beta*(1.0+Thetabar)/(1.0+bg.zv); // note that a positive sign is enforced by definition
        dS_dz*=tanh_switch(1.0+bg.zv, 1.0+zstart, 0.1*(1.0+zstart));
        
        Source[0]=dS_dz;
        
        // source up to second order
        //Source[0]=(1.0+2.0*Thetabar)*dS_dz;
        //Source[1]=Thetabar*dS_dz;
    }

    return Source;
}

//============================================================================//
vector<double> Inject_Temperature_shift::eval_pert(const bg_quantities& bg,
                                                   double theta0,
                                                   double delta_b,
                                                   double psi,
                                                   double ddelta_b,
                                                   bool eval_deriv) const
{
    vector<double> Source = eval(bg);

    for(int i = 0; i < number_eqs; ++i) Source[i] *= psi;

    return Source;
}

//============================================================================//
double Inject_Temperature_shift::suggested_Dzabs(const bg_quantities& bg) const
{
    // take smaller steps around injection time
    double std=(sig*zcon);
    if(fabs(bg.zv-zcon)/std<=1.0) return std/5.0;
    if(fabs(bg.zv-zcon)/std<=2.0) return std/4.0;
    if(fabs(bg.zv-zcon)/std<=4.0) return std/2.0;
    if(fabs(bg.zv-zcon)/std<=10.0) return std;
    if(fabs(bg.zv-zcon)/std<=100.0) return 2.0*std;

    return bg.zv;
}

//============================================================================//
// Acoustic heating
//============================================================================//
Anisotropic_dissipation::Anisotropic_dissipation(Heater_mixing HH, double fNL_,
                                                 double kval_, int lmax_, int ynmax_,
                                                 string dissipation_mode_):
//fNL{fNL}, kval{kval}, lmax{lmax}, ynmax{ynmax}, dissipation_mode{dissipation_mode} // BUG fixed 06/09/2026 [JC+Codex]
fNL{fNL_}, kval{kval_}, lmax{lmax_}, ynmax{ynmax_}, dissipation_mode{dissipation_mode_}
{
    // kval=1.0e-3; // to use only large scale (k-independent) heating
    bool verbose=0;
    
    // for fNL2 models the fNL^2 term is only used for average heating
    if(HH.Get_model().compare(0, 4, "fNL2")==0) dissipation_mode="isotropic";
    
    // check if average heating
    if(dissipation_mode=="isotropic"){ lmax=0; kval=0.0; }
    
    if(dissipation_mode=="isotropic+anisotropic")
        throw_error("Anisotropic_dissipation", "'isotropic+anisotropic' mode is currently not setup consistently", 3);

    number_eqs = ynmax + 3;         // Basis size from parameter file
    coeffs.resize(number_eqs, 0.0); // Resize coeffs to hold all data columns

    HR_Tables.resize(lmax+1, vector<double>(nz));
    init_xarr(1.0e+2, 5.0e+6, zarr, nz, 1, 0);

    for(int ell=0; ell<=lmax; ell++)
        for(int iz=0; iz<nz; iz++)
            HR_Tables[ell][iz]=HH.eval_Source_function(zarr[iz], kval, ell);
    
    for(int iz=0; iz<nz; iz++) zarr[iz]=log(zarr[iz]);
    
    if(verbose) show();
}

//============================================================================//
double Anisotropic_dissipation::Compute_interpolated_value(double z, int ell) const
{   // TODO: I suspect the interpolation makes the code slow. Should check again...
    if(z>=5.0e+6 || z<=1.0e+2) return 0; // added safeguard 06/09/2026 [JC]

    double y, dy;
    int istart=0;
    polint_JC(&zarr[0], &HR_Tables[ell][0], nz, log(z), istart, 3, &y, &dy);
    return y;
}

//============================================================================//
void Anisotropic_dissipation::show() const
{
    cout << " Anisotropic_dissipation parameters: " << endl;
    cout << " Anisotropic_dissipation:" << endl;
    cout << " kval = " << kval << endl;
    cout << " lmax = " << lmax << " ynmax = " << ynmax << endl;
    cout << " dissipation mode = " << dissipation_mode << endl;
}

//============================================================================//
vector<double> Anisotropic_dissipation::eval(const bg_quantities& bg) const
{
    // no average heating unless dissipation_mode == "isotropic" || "isotropic+anisotropic"
    if(dissipation_mode=="anisotropic") return coeffs;
    
    vector<double> Source=coeffs;  // set all the coefficients to zero at first
    
    double dSell_dz = Compute_interpolated_value(bg.zv, 0);

    Source[1] = dSell_dz/(1.0+bg.zv); // COMMENT: heating rates are stored as dS/dlnz

    return Source;
}

//============================================================================//
vector<double> Anisotropic_dissipation::eval_pert(const bg_quantities& bg,
                                                  double theta0,
                                                  double delta_b,
                                                  double psi,
                                                  double ddelta_b,
                                                  bool eval_deriv) const
{
    // no average heating unless dissipation_mode == "anisotropic" || "isotropic+anisotropic"
    if(dissipation_mode=="isotropic") return coeffs;
    
    return Anisotropic_dissipation::eval_pert_ell(bg, theta0, 0, eval_deriv);
}

//============================================================================//
vector<double> Anisotropic_dissipation::eval_pert_ell(const bg_quantities& bg,
                                                      double theta_ell,
                                                      int ell,
                                                      bool eval_deriv) const
{
    // no average heating unless dissipation_mode == "anisotropic" || "isotropic+anisotropic"
    if(dissipation_mode=="isotropic" || eval_deriv || kval>0.3) return coeffs; // TODO: check 0.3 again
    
    vector<double> Source=coeffs;  // set all the coefficients to zero at first
    
    double dSell_dz = 0.0, z=bg.zv;
    if(ell<=lmax)
        //dSell_dz = HH->eval_Source_function(z, kval, ell);
        dSell_dz = 12.0/5.0*fNL*Compute_interpolated_value(z, ell);

    Source[1] = dSell_dz/(1.0+z); // COMMENT: heating rates are stored as dS/dlnz

    return Source;
}

//========================================================================================
//========================================================================================
