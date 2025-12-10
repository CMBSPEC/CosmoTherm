//========================================================================================
// Author: Tom Kite (2023)
// Last modification: December 2025
// University of Manchester
// All rights reserved.
//========================================================================================
// December 2025: Sara Evangelista added Photon_Darkphoton_conversion heating function
// and modified the return type of eval_pert functions to void (previously std::vector<double>)


//============================================================================//
// Includes
//============================================================================//
//#include <list>
//#include <fstream>
//#include <utility>
//#include <unordered_map>
//#include <functional>

//#include <boost/math/interpolators/cardinal_cubic_b_spline.hpp>

#include "Cosmos.h"
//#include "ODE_solver.h"
//#include "spectral_shapes.hpp"
#include "Anisotropies.hpp"


//============================================================================//
// Heating functions (implemented using the 'Strategy' design pattern)
//============================================================================//
//    We asume the enrgy is injected into the electrons first, which in turn
//   heat the photons via Compton scattering, leading to y-type distortions.
//===========================================================================//
#ifndef SOURCE_H
#define SOURCE_H

class Heating_function
{
public:

    virtual Heating_function() = default;
    virtual ~Heating_function() = default;

    // Return the heting term which goes into the Y component only
    virtual double heat(const bg_quantities& bg) const = 0;
    
    // Evaluate perturbed heating
    virtual double heat_pert(const bg_quantities& bg, double delta_cdm) const = 0;
};

class No_heating final : public Heating_function
{
public:

    No_heating() = default;
    ~No_heating() = default;

    double heat(const bg_quantities& bg) const override { 
        return 0.0;  // no heating
    }
    
    double heat_pert(const bg_quantities& bg, double delta_cdm) const override { 
        return 0.0;  // no heating
    }
};

//----------------------------------------------------------------------------//

class Gaussian_heating final : public Heating_function
{
private:

    double Drho_rho, mean, std;

public:

    Gaussian_heating(const double& Drho_rho, const double& mean, const double& std):
    Drho_rho{Drho_rho}, mean{mean}, std{std} {}
    ~Gaussian_heating() = default;

    double heat(const bg_quantities& bg) const override
    {
        double dQ_dz = Gaussian(bg.zv, mean, std)*Drho_rho; //TWOPI= 2 * pi, defined in Definitions.h
        return dQ_dz;
    }

    double heat_pert(const bg_quantities& bg, double delta_cdm) const override { 
        return 0.0;  // No perturbations by definition
    }
};

//----------------------------------------------------------------------------//

class Decay_heating final : public Heating_function
{
protected:

    double fdm, Gamma_X;

public:

    Decay_heating(const double& fdm, const double& Gamma_X): fdm{fdm}, Gamma_X{Gamma_X} {}
    ~Decay_heating() = default;

    double heat(const bg_quantities& bg) const override
    {
        double dQ_dz = 4.85e+3*fdm*Gamma_X*exp(-Gamma_X*bg.tcos)/(1.0+bg.zv);
        return dQ_dz/(bg.Hz*(1.0+bg.zv))/4.0; // JC: '-' not there per definition...
                                            // Take into account the normalisation factor 1/4 
    }

    double heat_pert(const bg_quantities& bg, double delta_cdm) const override {
        return heat(bg) * delta_cdm;  // Multiply all coefficients by delta_cdm (no extra /4.0 needed)
    }
};

//----------------------------------------------------------------------------//

class Approx_acoustic_heating final : public Heating_function
{
private:

    mutable Anisotropies_approx aniso_obj; // to allow const eval function, in principle one should set heat_approx as const inseatd

public:

    Approx_acoustic_heating(Parameters_from_initfile* params_in, Cosmos *cosm_ptr):
    aniso_obj{params_in, cosm_ptr} {}
    ~Approx_acoustic_heating() = default;

    double heat(const bg_quantities& bg) const override { 
        return aniso_obj.heat_approx(bg.zv)/4.0;  // Store scalar result in y
    }
    
    double heat_pert(const bg_quantities&, std::vector<double>& heat_coeffs, double) const override { 
        return 0;  // No perturbations
    }
};

//============================================================================//
// Source Functions
//============================================================================//
// Photons are directly injected into the CMB, the spectrum is not 
// just a Y distortion anymore but a superposition of Yn basis functions.
//============================================================================//

class Source_function
{
protected:  // variables can be accessed by derived classes

    mutable vector<double> coeffs;
    int number_eqs;

public:

    virtual Source_function() = default;
    virtual ~Source_function() = default;

    // Return the source term in Yn basis
    // Coefficient layout: [theta, y0, y1, y2, ..., yn_max, mu]
    virtual vector<double> source(const bg_quantities& bg) const = 0;   // return by value, optimiised in latest C++ versions
    
    // Evaluate perturbed heating
    virtual vector<double> source_pert(const bg_quantities& bg, double delta_cdm) const = 0;
};

//----------------------------------------------------------------------------//

class No_Source final : public Source_function
{
public:

    No_Source() = default;
    No_Source(int ynmax){
        number_eqs=ynmax+3; // Basis size from parameter file
        coeffs.resize(number_eqs, 0.0); // Default size, can be changed in derived classes
    }
    ~No_Source() = default;

    vector<double> source(const bg_quantities&) const override { 
        return coeffs; // All entries zero (no heating)
    }
    
    vector<double> source_pert(const bg_quantities&) const override { 
        return coeffs; // no heating
    }
};

//----------------------------------------------------------------------------//

class Photon_Darkphoton_conversion final : public Source_function
{
private:

    double zcon, std, m_dp, eps_dp, gamma_dp; // Dark photon mass, mixing parameter, conversion parameter and conversion redshift

public:

    Photon_Darkphoton_conversion(const double& zcon, const double& std, 
        const double& m, const double& eps, double& gamma,  Cosmos& cosm, int ynmax_in): 
        zcon{zcon}, std{std}, m_dp{m}, eps_dp{eps}, gamma_dp{gamma}
    {

        number_eqs = ynmax_in + 3; // Basis size from parameter file

        //load coefficients precomputed with Mathematica from file
        // Decomposition of the Dark Photon spectrum D(x) into the Yn basis 
        //(excluding the temperature shift because is negligible). 

        string Jbb_filename="./frequency_hierarchy_module/Photon-conversion-data/Dp_conv_coefs.dat";
        vector<vector<double>> data = load_data_from_file(Jbb_filename, 18, true); // File has 18 columns
        // we map the length of heat_coeffs to the corresponding row in the coefs matrix
        int row = (length == 3) ? 0 : (length - 2)/2; // only odd values of yn are allowed and included in the file, except for y0. 
                                                     // 2*row + 2 = length of heat_coeffs

        // Check if the requested row exists in the data file
        if (row >= (int)data.size()) {
            throw_error("Photon_Darkphoton_conversion", 
                       "Requested row out of bounds in coefficient data file", 1);
        }

        coeffs.resize(number_eqs, 0.0); // Resize coeffs to hold all data columns
        for (int i=0; i<number_eqs; ++i) {
            coeffs[i] = data[row][i]; // Fill coeffs with the corresponding row from data
        }
        
        //definition of gamma parameter if not provided
        if (gamma_dp == 0.0) 
        {
            if(eps_dp==0.0 || m_dp==0.0) // invalid input
            {
                throw_error("Source_function::Photon_Darkphoton_conversion", "first set main inputs", 1);

            } else 
            {
                double H_z_con_eV = cosm.H(zcon)*const_hbar_GeV*1.0e+9; // converts into eV
                double T_z_con_eV = cosm.Get_T_CMB_eV(zcon); //CMB temperature at conversion redshift in eV
                double adiab_val  = fabs( pow( cosm.dm2_gamma_eV_dz(zcon)/(m_dp*m_dp), -1) ); // | d ln omega^2 / dz |^-1 at resonance
                                                                                          // using that at resonance omega = m_gamma (z_con) = m_dp
                gamma_dp = PI*pow(m_dp * eps_dp, 2)/T_z_con_eV * adiab_val/( H_z_con_eV*(1.0+zcon) );  

            }
    
        }

    }

    ~Photon_Darkphoton_conversion() = default;

    vector<double> source(const bg_quantities& bg) const override
    {
        vector<double> Source = coeffs;  // Copy template coefficients
        double dS_dz = 0.5421 * Gaussian(bg.zv, zcon, std)*gamma_dp; // energy normalisation coefficient * normalized Gaussian in redshift * conversion efficiency
                                                                    // Drrho /rho * gaussian
        
        for (int i=0; i<number_eqs; ++i) {
            Source[i] = ( Source[i]  / 0.5421 ) * dS_dz ; // multiplication by the energy normalised spectrum. 
                                                               // The coefficient 0.5421 cancels out
                                                               // JC: '-' not there per definition...
        }
        return Source;
        
    }

    vector<double> source_pert(const bg_quantities& bg, double delta_cdm) const override {
        vector<double> Source = source(bg);  // Get unperturbed heating
        for (int i = 0; i < number_eqs; ++i) {
            Source[i] *= delta_cdm;  // Multiply all coefficients by delta_cdm
        }
        return Source;
    }
    
    
};

//----------------------------------------------------------------------------//

#endif // SOURCE_H