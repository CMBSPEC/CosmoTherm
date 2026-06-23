//========================================================================================
// Author: Tom Kite (2023), Sara Evangelista (2025), Jens Chluba (2026)
// Last modification: February 2026
// University of Manchester
// All rights reserved.
//========================================================================================
// December 2025: Sara Evangelista added Photon_Darkphoton_conversion heating function,
// separated heating and source functions and updated the return types to allow for more generality
// February 2026: added suggested step size, and Inject Temperature_shift heating function,
//      complete perturbed term for the Dp_p_conversion

#ifndef SOURCE_H
#define SOURCE_H

#include "Cosmos.h"
#include "Anisotropies.hpp"
#include "Heater_mixing_terms.hpp"

//============================================================================//
// Forward declarations
//============================================================================//
struct bg_quantities;

//============================================================================//
// Heating functions (implemented using the 'Strategy' design pattern)
//============================================================================//
// We asume the enrgy is injected into the electrons first, which in turn
// heat the photons via Compton scattering, leading to y-type distortions.
//============================================================================//
class Heating_function
{
public:

    Heating_function() = default;
    virtual ~Heating_function() = default;

    // double g_heat(double Xp, double ZHe, double fHe, string treatment) const; how to acess al these data? DEF.cosm

    // to communicate initial condition
    virtual vector<double> y_initial(const bg_quantities& bg, int ymax) const
    { vector<double> yin(ymax+3, 0.0); return yin; }

    // Return the heating term which goes into the Y component only
    virtual double eval(const bg_quantities& bg) const = 0;
    
    // Evaluate perturbed heating
    virtual double eval_pert(const bg_quantities& bg,
                             double delta_cdm,
                             double delta_b,
                             double psi) const = 0;

    // to communicate stepsize suggestions
    virtual double suggested_Dzabs(const bg_quantities& bg) const = 0;
};

//----------------------------------------------------------------------------//
class No_heating final : public Heating_function
{
public:

    No_heating() = default;
    ~No_heating() = default;

    double eval(const bg_quantities& bg) const override { return 0.0; } // no heating
    
    double eval_pert(const bg_quantities& bg,
                     double delta_cdm,
                     double delta_b,
                     double psi) const override
    { return 0.0; } // no pert heating

    double suggested_Dzabs(const bg_quantities& bg) const override
    { return 1e+300; } // no limit on stepsize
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

    double eval(const bg_quantities& bg) const override;

    double eval_pert(const bg_quantities& bg,
                     double delta_cdm,
                     double delta_b,
                     double psi) const override;

    double suggested_Dzabs(const bg_quantities& bg) const override;
};

//----------------------------------------------------------------------------//
class Decay_heating final : public Heating_function
// TODO: defined differently in define_PDE_heating.cpp
{
protected:

    double fdm, Gamma_X;

public:

    Decay_heating(const double& fdm, const double& Gamma_X): fdm{fdm}, Gamma_X{Gamma_X} {}
    ~Decay_heating() = default;

    double eval(const bg_quantities& bg) const override;

    double eval_pert(const bg_quantities& bg,
                     double delta_cdm,
                     double delta_b,
                     double psi) const override;

    double suggested_Dzabs(const bg_quantities& bg) const override;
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

    double eval(const bg_quantities& bg) const override;
    
    double eval_pert(const bg_quantities& bg,
                     double delta_cdm,
                     double delta_b,
                     double psi) const override
    { return 0; } // No perturbations

    double suggested_Dzabs(const bg_quantities& bg) const override;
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

    // to communicate initial condition
    virtual vector<double> y_initial(const bg_quantities& bg, int ymax) const
    { vector<double> yin(ymax+3, 0.0); return yin; }

    // Return the source term in Yn basis
    // Coefficient layout: [theta, y0, y1, y2, ..., yn_max, mu]
    virtual vector<double> eval(const bg_quantities& bg) const = 0; // return by value, optimised in latest C++ versions
    
    // Evaluate perturbed heating
    virtual vector<double> eval_pert(const bg_quantities& bg,
                                     double theta0,
                                     double delta_b,
                                     double psi,
                                     double ddelta_b,
                                     bool eval_deriv=0) const = 0;

    virtual vector<double> eval_pert_ell(const bg_quantities& bg,
                                         double theta_ell,
                                         int ell,
                                         bool eval_deriv=0) const = 0;

    // to communicate stepsize suggestions
    virtual double suggested_Dzabs(const bg_quantities& bg) const = 0;
};

//----------------------------------------------------------------------------//
class No_Source final : public Source_function
{
public:

    No_Source() = default;
    No_Source(int ynmax)
    {
        number_eqs=ynmax+3;             // Basis size from parameter file
        coeffs.resize(number_eqs, 0.0); // Default size, can be changed in derived classes
    }
    ~No_Source() = default;

    vector<double> eval(const bg_quantities&) const override
    { return coeffs; } // All entries zero (no heating)
    
    vector<double> eval_pert(const bg_quantities& bg,
                             double theta0,
                             double delta_b,
                             double psi,
                             double ddelta_b,
                             bool eval_deriv=0) const override
    { return coeffs; } // no heating

    vector<double> eval_pert_ell(const bg_quantities& bg,
                                 double theta_ell,
                                 int ell,
                                 bool eval_deriv=0) const override
    { return coeffs; } // no heating

    double suggested_Dzabs(const bg_quantities& bg) const override
    { return 1e+300; } // no limit on stepsize
};

//----------------------------------------------------------------------------//
class Photon_Darkphoton_conversion final : public Source_function
{
private:

    double zcon, sig;              // conversion redshift and width
    double m_dp, eps_dp, gamma_dp; // Dark photon mass, mixing parameter, conversion parameter and conversion redshift

    const double kappa_d =-0.13551991832618863619; // == Gpl2/4.0/Gpl3-Gpl1/3.0/Gpl2;
    const double Dkappa_d=-0.22807212960336764596; // == -Gpl1/3.0/Gpl2;
    const double betaM   = 2.1922889082043154962;  // == 18 zeta(3)/Pi^2

    // anisotropic heating parameters at zcon
    double xi_e, dlngamma_dlnz_0, Hc;

public:

    Photon_Darkphoton_conversion(const double& zcon, const double& m,
                                 const double& eps, double& gamma, const double& rel_width,
                                 Cosmos& cosm, bool Xe_evol, int ynmax_in);

    ~Photon_Darkphoton_conversion() = default;

    vector<double> y_initial(const bg_quantities& bg, int ymax) const override;

    vector<double> eval(const bg_quantities& bg) const override;

    vector<double> eval_pert(const bg_quantities& bg,
                             double theta0,
                             double delta_b,
                             double psi,
                             double ddelta_b,
                             bool eval_deriv=0) const override;

    virtual vector<double> eval_pert_ell(const bg_quantities& bg,
                                         double theta_ell,
                                         int ell,
                                         bool eval_deriv=0) const override;

    void show();
    void write_spectrum(vector<vector<double>>& data);

    double suggested_Dzabs(const bg_quantities& bg) const override;
};

//----------------------------------------------------------------------------//
class Inject_Temperature_shift final : public Source_function
{
private:

    double zcon, sig;              // conversion redshift and width
    double Drho_rho_inj;           // amount of injection
    string model;                  // 'delta' or 'power-law'
    double beta;                   // power-law index
    double zstart;                 // redshift at which injection starts

public:

    Inject_Temperature_shift(const double& zcon,
                             const double& sig,
                             const double& Drho_rho_inj,
                             const string& model,
                             const double beta, const double zstart,
                             Cosmos& cosm, int ynmax_in);

    ~Inject_Temperature_shift() = default;

    vector<double> y_initial(const bg_quantities& bg, int ymax) const override;

    vector<double> eval(const bg_quantities& bg) const override;

    vector<double> eval_pert(const bg_quantities& bg,
                             double theta0,
                             double delta_b,
                             double psi,
                             double ddelta_b,
                             bool eval_deriv=0) const override;

    vector<double> eval_pert_ell(const bg_quantities& bg,
                                 double theta_ell,
                                 int ell,
                                 bool eval_deriv=0) const override
    { return coeffs; } // no perturbed source

    void show();

    double suggested_Dzabs(const bg_quantities& bg) const override;
};

//----------------------------------------------------------------------------//
class Anisotropic_dissipation final : public Source_function
{
private:

    double kval;
    int lmax{0}, ynmax;
    
    int nz{1000};
    vector<double> zarr;
    vector<vector<double>> HR_Tables;
    double Compute_interpolated_value(double z, int ell) const;

public:

    Anisotropic_dissipation(Cosmos& cosm, double kval, int lmax, int ynmax, bool use_TC_approx);
    Anisotropic_dissipation(Heater_mixing HH, double kval, int lmax, int ynmax); // copy of HH needed

    ~Anisotropic_dissipation() = default;

    vector<double> y_initial(const bg_quantities& bg, int ymax) const override
    { return coeffs; } // no initial distortion

    vector<double> eval(const bg_quantities& bg) const override
    { return coeffs; } // no isotropic source

    vector<double> eval_pert(const bg_quantities& bg,
                             double theta0,
                             double delta_b,
                             double psi,
                             double ddelta_b,
                             bool eval_deriv=0) const override;

    vector<double> eval_pert_ell(const bg_quantities& bg,
                                 double theta_ell,
                                 int ell,
                                 bool eval_deriv=0) const override;

    void show();

    double suggested_Dzabs(const bg_quantities& bg) const override
    { return 1e+300; } // no limit on stepsize
};

//----------------------------------------------------------------------------//
//----------------------------------------------------------------------------//
#endif // SOURCE_H
