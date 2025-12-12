//========================================================================================
// Author: Tom Kite (2023), Sara Evangelista (2025)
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
//#include "ODE_solver.h"
//#include "spectral_shapes.hpp"

//#include <boost/math/interpolators/cardinal_cubic_b_spline.hpp>

#include "Cosmos.h"
#include "Anisotropies.hpp"

//============================================================================//
// Forward declarations
//============================================================================//
struct bg_quantities;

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

    Heating_function() = default;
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

    double heat(const bg_quantities& bg) const override;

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

    double heat(const bg_quantities& bg) const override;
    double heat_pert(const bg_quantities& bg, double delta_cdm) const override;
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

    double heat(const bg_quantities& bg) const override;
    
    double heat_pert(const bg_quantities&, double) const override { 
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

    Source_function() = default;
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
    
    vector<double> source_pert(const bg_quantities&, double) const override { 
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
        const double& m, const double& eps, double& gamma,  Cosmos& cosm, int ynmax_in);

    ~Photon_Darkphoton_conversion() = default;

    vector<double> source(const bg_quantities& bg) const override;
    vector<double> source_pert(const bg_quantities& bg, double delta_cdm) const override;
    
    
};

//----------------------------------------------------------------------------//

#endif // SOURCE_H