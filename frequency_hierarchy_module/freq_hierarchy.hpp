//============================================================================//
// Author: Tom Kite and Jens Chluba (April 2022)
// Last modification: August 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#pragma once

//============================================================================//
// Includes
//============================================================================//
#include <list>
#include <fstream>
#include <utility>
#include <unordered_map>
#include <functional>

#include <boost/math/interpolators/cardinal_cubic_b_spline.hpp>

#include "Cosmos.h"
#include "ODE_solver.h"
#include "spectral_shapes.hpp"
#include "Anisotropies.hpp"
#include "Source_functions.hpp"

//============================================================================//
// Classes that will be made available below
//============================================================================//
struct bg_quantities;

// class Heating_function;
// class No_heating;
// class Gaussian_heating;
// class Decay_heating;
// class Approx_acoustic_heating;
// class Photon_Darkphoton_conversion;

class FH_ODE_def;
class yn_system;
class aniso_system;
class yn_aniso_system;
class aniso_system_deltae; // system with electron fluctations

class FH_Observer;
class FH_solver;

class FH_Subject;
class FH_custom_output;
class FH_screen_update;
class FH_full_state_observer;
class FH_custom_state_observer;
class FH_final_state_observer;
class FH_final_spectrum_observer;
class FH_LOS_mediator;

//============================================================================//
// Map utilities
//============================================================================//
struct pair_hash
{
    template <class T1, class T2>
    std::size_t operator() (const std::pair<T1, T2> &pair) const {
        return std::hash<T1>()(pair.first) ^ std::hash<T2>()(pair.second);
    }
};

template<class K, class V>
bool is_in(const K& key, const unordered_map<K, V>& dict)
{
    return dict.find(key) != dict.end();
}

//============================================================================//
// FH constants
//============================================================================//
namespace FH_constants
{
    const double Gpl1 = 1.644934066848226;
    const double Gpl2 = 2.404113806319189;
    const double Gpl3 = 6.493939402266829;
    const double Gpl4 = 24.88626612344088;
    const double Gpl5 = 122.0811674381339;

    const double Zeta3 = 1.2020569031595942853997381615114;

    const double kappa_rho_c = 8.0*Gpl1/Gpl2 - 9.0*Gpl2/Gpl3;
    const double gamma_N = 4.0/Gpl2/kappa_rho_c;
    const double gamma_rho = 3.0/kappa_rho_c;

    const double gamma_T = gamma_N/gamma_rho/4.0;
}

//============================================================================//
// FH bessel routines
//============================================================================//
namespace FH_bessel
{
    constexpr int k_chebyshev_power = 13;   // 12 is ok at the ~10% level
    constexpr int keta_chebyshev_power = 10;

    constexpr int ellmax = 4000;

    constexpr double zmax = 2000;
    constexpr double zmin = 1.0e-3;

    vector<int> ell_generator(int Dl_high=10);

    double j_ell   (int, double);
    double j_ell_10(int, double);
    double j_ell_20(int, double);
    double j_ell_22(int, double);
}

class bessel_cache
{
public:
    static bessel_cache& get_instance(){ static bessel_cache instance; return instance; }
    void initialise();
    boost::math::interpolators::cardinal_cubic_b_spline<double>& operator[](int ell){ return cache[ell]; }

    void verify();

private:
    constexpr static double keta_max = 7500.0;
    constexpr static double keta_min = 0.0;
    constexpr static int    steps    = 12000;
    constexpr static double stepsize = (keta_max - keta_min)/(double)steps;

    unordered_map<int, boost::math::interpolators::cardinal_cubic_b_spline<double>> cache;

    bessel_cache() {}
    bessel_cache(bessel_cache const&) = delete;
    void operator=(bessel_cache const&) = delete;
};

class spline_cache
{
public:
    using bspline = boost::math::interpolators::cardinal_cubic_b_spline<double>;
    static spline_cache& get_instance(){ static spline_cache instance; return instance; }
    bool check_initialised(){ return is_initialised; }
    void initialise(Cosmos&);
    void verify(Cosmos&);

    inline double eta_to_z(const double& eta){ return splines["eta_to_z"](log(eta)); }
    inline double eta(const double& z){ return splines["eta"](log(z)); }
    inline double tcos(const double& z){ return exp(splines["tcos"](log(z))); }
    inline double tau(const double& z){ return exp(splines["tau"](log(z))); }
    inline double dtau_deta(const double& z){ return exp(splines["dtau_deta"](log(z))); }
    inline double r_s(const double& z){ return exp(splines["r_s"](log(z))); }
    inline double f_visi(const double& z){ return exp(-tau(z))*const_Mpc; }
    inline double g_visi(const double& z){ return dtau_deta(z)*exp(-tau(z)); }

private:
    constexpr static double lz_max = log(1.0e+12);
    constexpr static double lz_min = log(1.0e-4);
    constexpr static size_t points = 5000;
    constexpr static double stepsize = (lz_max - lz_min)/(double)points;

    bool is_initialised = false;

    unordered_map<string, bspline> splines;

    spline_cache() {}
    spline_cache(bessel_cache const&) = delete;
    void operator=(bessel_cache const&) = delete;
};

enum PS_request { T, E, y, mu, r1, r2, r3, r4, r5 };
string PS_request_to_string(PS_request);

//============================================================================//
// Forward declarations
//============================================================================//
double kD_Mpc_from_z(double z);
double z_from_kD_Mpc(double kD_Mpc);
pair<double, double> full_aniso_z_range(double k_Mpc, Cosmos* cosm_ptr);

// TODO Make an FH namespace?
vector<vector<double>> FH_read_matrix(string);
void transpose_matrix_in_place(vector<vector<double>>&);
vector<double> M_dot_V(const vector<vector<double>>&, const vector<double>&);
ostream& operator<<(ostream& os, const vector<vector<double>>& mat);

template<class T>
ostream& operator<<(ostream& os, const vector<T>& vec)
{
    for (size_t i{0}; i<vec.size(); ++i)
    {
        if (i==0) os << "( ";
        os << left << setw(14) << setprecision(5) << vec[i];
        if (i+1==vec.size()) os << " )";
    }
    return os;
}

//============================================================================//
// class for treating xc, Imu and Jbb treatment
//============================================================================//
class xc_Imu_Jbb_treatment
{
private:
    int spline_mem_lnJbb, spline_mem_dlnJbb_dz, spline_mem_Imu;

    string pre_selection;

    double Theta_CMB_0;
    double Theta_CMB(double z);

public:

    void init(Cosmos &cosm, string selection="xc_dc");
    xc_Imu_Jbb_treatment();
    xc_Imu_Jbb_treatment(Cosmos &cosm, string selection="xc_dc");
    ~xc_Imu_Jbb_treatment();

    // critical frequencies
    double get_x_dc(double z);
    double get_x_dc_rel(double z);
    double get_x_br(double z);
    double get_x_dcbr(double z, bool relativistic=0);
    double get_x_crit(double z, string selection);
    double get_x_crit(double z);

    // functions provided by class
    double get_lnJbb(double z);
    double get_dlnJbb_dz(double z);
    double get_Jbb(double z);
    double get_Imu(double z);

    // output functions
    void output_Jbb(string filename);
    void output_dlnJbb_dz(string filename);
    void output_all_info(string filename);
};

//============================================================================//
// Helper structure for Aniso solvers
//============================================================================//
struct bg_quantities
{
    double zv;
    double Hz, a, tcos;
    double Hc, kappa;
    double R, dtau_deta, sig_s2;
    double eta, deta_dz, theta_cmb, dysc_deta, r_s;
    
    // new Thomson scattering terms
    double tauc, sigmae, alpha, zetae, f1, f2, f3, f2P;
    double g_visi, f_visi;

    double rho_dm, rho_b;
    double rho_g, rho_Nu;

    double TCMB, NH, Xe;

    double del_rho_m0;
    double del_rho_r0;
    double del_rho_r2;
    double psi, dpsi;
    double xc;
    double imu;
    double aT, amu;
    
    bg_quantities(){ tauc=sigmae=zetae=f1=f2=f3=f2P=0.0; }
};

//============================================================================//
// modelling of pre-loaded recombination history
//============================================================================//
class recombination_splines
{
private:
    
    vector<int> spline_index;
    void load_recombination_info(string Ne_name, string s2e_name, double sigb);
    double eval_spline(const double& z, int index);
    double sig2b;
    
public:

    recombination_splines(){};
    recombination_splines(string model);
    ~recombination_splines();
    
    void initialise(string model);    
    double Ne_model (const double& z);
    double s2e_model(const double& z);
    double Get_sig2b(){ return sig2b; }
};

//============================================================================//
// modelling of pre-loaded recombination history changes DNe_Ne
//============================================================================//
class recombination_sig2b
{
private:
    
    vector<double> sig2b_vals;
    vector<int> spline_index;

    void clear();
    void load_recombination_info(string database_fname);
    double eval_spline(const double& z, int is);
    
public:

    recombination_sig2b();
    ~recombination_sig2b();
    
    void initialise();
    double DNe_Ne(const double z, const double sigb);
};

// //============================================================================//
// // Heating functions (implemented using the 'Strategy' design pattern)
// //============================================================================//
// class Heating_function
// {
// public:

//     explicit Heating_function() = default;
//     virtual ~Heating_function() = default;

//     // Fill heat_coeffs with heating source term in Yn basis
//     // Coefficient layout: [theta, y0, y1, y2, ..., yn_max, mu]
//     virtual void eval(const bg_quantities&, std::vector<double>& heat_coeffs) const = 0;
    
//     // Evaluate perturbed heating
//     virtual void eval_pert(const bg_quantities&, std::vector<double>& heat_coeffs, double delta_cdm) const = 0;
// };

// class No_heating final : public Heating_function
// {
// public:

//     No_heating() = default;
//     ~No_heating() = default;

//     void eval(const bg_quantities&, std::vector<double>& heat_coeffs) const override { 
//         std::fill(heat_coeffs.begin(), heat_coeffs.end(), 0.0);  // All entries zero (no heating)
//     }
    
//     void eval_pert(const bg_quantities&, std::vector<double>& heat_coeffs, double) const override { 
//         std::fill(heat_coeffs.begin(), heat_coeffs.end(), 0.0);  // no heating
//     }
// };

// //----------------------------------------------------------------------------//

// class Gaussian_heating final : public Heating_function
// {
// private:

//     double Drho_rho, mean, std;

// public:

//     Gaussian_heating(const double& Drho_rho, const double& mean, const double& std):
//     Drho_rho{Drho_rho}, mean{mean}, std{std} {}
//     ~Gaussian_heating() = default;

//     void eval(const bg_quantities& bg, std::vector<double>& heat_coeffs) const override
//     {
//         std::fill(heat_coeffs.begin(), heat_coeffs.end(), 0.0);

//         double dQ_dz = Gaussian(bg.zv, mean, std)*Drho_rho; //TWOPI= 2 * pi, defined in Definitions.h
//         heat_coeffs[1] = (dQ_dz > 1.0e-20) ? dQ_dz/4.0 : 0.0;  // Store in y only, basis is assumed to be (theta,mu,y,y1,...,yn), 
//          // All the other entries are set to zero
//     }

//     void eval_pert(const bg_quantities&, std::vector<double>& heat_coeffs, double) const override { 
//         std::fill(heat_coeffs.begin(), heat_coeffs.end(), 0.0);  // No perturbations by definition
//     }
// };

// //----------------------------------------------------------------------------//

// class Decay_heating final : public Heating_function
// {
// protected:

//     double fdm, Gamma_X;

// public:

//     Decay_heating(const double& fdm, const double& Gamma_X): fdm{fdm}, Gamma_X{Gamma_X} {}
//     ~Decay_heating() = default;

//     void eval(const bg_quantities& bg, std::vector<double>& heat_coeffs) const override
//     {
//         std::fill(heat_coeffs.begin(), heat_coeffs.end(), 0.0);

//         double dQ_dz = 4.85e+3*fdm*Gamma_X*exp(-Gamma_X*bg.tcos)/(1.0+bg.zv);
//         heat_coeffs[1] = dQ_dz/(bg.Hz*(1.0+bg.zv))/4.0; // JC: '-' not there per definition...
//                                                         // Take into account the normalisation factor 1/4 
//     }

//     void eval_pert(const bg_quantities& bg, std::vector<double>& heat_coeffs, double delta_cdm) const override {
//         eval(bg, heat_coeffs);  // Fill with unperturbed heating (already includes /4.0 normalization)
//         for (auto& coeff : heat_coeffs) {
//             coeff *= delta_cdm;  // Multiply all coefficients by delta_cdm (no extra /4.0 needed)
//         }
//     }
// };

// //----------------------------------------------------------------------------//

// class Photon_Darkphoton_conversion final : public Heating_function
// {
// private:

//     vector<vector<double>> coefs; // coefficients precomputed with Mathematica. 
//                                   // Decomposition of the Dark Photon spectrum D(x) into the Yn basis 
//                                   //(excluding the temperature shift because is negligible). 

//     double zcon, std, m_dp, eps_dp, gamma_dp; // Dark photon mass, mixing parameter, conversion parameter and conversion redshift
//     //yspectrum_builder spec_builder;

// public:

//     Photon_Darkphoton_conversion(const double& zcon, const double& std, 
//         const double& m, const double& eps, double& gamma,  Cosmos& cosm): 
//         zcon{zcon}, std{std}, m_dp{m}, eps_dp{eps}, gamma_dp{gamma} //, spec_builder{"analytical"}
//     {

//         //load precomputed coefficients from file
//         string Jbb_filename="./frequency_hierarchy_module/Photon-conversion-data/Dp_conv_coefs.dat";
//         coefs = load_data_from_file(Jbb_filename, 18, true); // File has 18 columns and 9 rows
        


//         //definition of gamma parameter if not provided
//         if (gamma_dp == 0.0) 
//         {
//             if(eps_dp==0.0 || m_dp==0.0) // invalid input
//             {
//                 throw_error("Heating_function::Photon_Darkphoton_conversion", "first set main inputs", 1);

//             } else 
//             {
//                 double H_z_con_eV = cosm.H(zcon)*const_hbar_GeV*1.0e+9; // converts into eV
//                 double T_z_con_eV = cosm.Get_T_CMB_eV(zcon); //CMB temperature at conversion redshift in eV
//                 double adiab_val  = fabs( pow( cosm.dm2_gamma_eV_dz(zcon)/(m_dp*m_dp), -1) ); // | d ln omega^2 / dz |^-1 at resonance
//                                                                                           // using that at resonance omega = m_gamma (z_con) = m_dp
//                 gamma_dp = PI*pow(m_dp * eps_dp, 2)/T_z_con_eV * adiab_val/( H_z_con_eV*(1.0+zcon) );  

//             }
    
//         }

//         cout << "Photon-Dark Photon conversion heating function initialized with:\n";
//         cout << "  m_dp = " << m_dp << " eV\n";
//         cout << "  eps_dp = " << eps_dp << "\n";
//         cout << "  z_con = " << zcon << "\n";
//         cout << "  std = " << std << "\n";
//         cout << "  gamma_dp = " << gamma_dp << "\n";
//         // Debug: output distortion spectrum 
//         //ofstream MyFile("Dx.dat");
//         //vector<double> distortion = spec_builder.get_distortion(coefs[8]);
//         //for (size_t i=0; i<distortion.size(); ++i)
//         //{
//         //    MyFile << spec_builder.get_xvals()[i] << " " << distortion[i] << "\n";
//         //}
//         //MyFile.close();


//     }

//     ~Photon_Darkphoton_conversion() = default;

//     void eval(const bg_quantities& bg, std::vector<double>& heat_coeffs) const override
//     {

//         int length = heat_coeffs.size();
//         int row;

//         double dQ_dz = 0.5421 * Gaussian(bg.zv, zcon, std)*gamma_dp; // energy normalisation coefficient * normalized Gaussian in redshift * conversion efficiency
//                                                                     // Drrho /rho * gaussian

//         // we map the length of heat_coeffs to the corresponding row in the coefs matrix
//         if (length == 3) row = 0;
//         else row = (length - 2)/2; // only odd values of yn are allowed and included in the file, except for y0. 
//                                    //we map the length of the vector to the corresponding row: 2*row + 2 = length of heat_coeffs
        
//         // Check if the requested row exists in the data file
//         if (row >= (int)coefs.size()) {
//             fprintf(stderr, "ERROR: Requested row %d but coefs only has %d rows. Using last available row %d.\n", 
//                    row, (int)coefs.size(), (int)coefs.size()-1);
//             row = (int)coefs.size() - 1;  // Use the last available row
//         }

//         for (int i=0; i<length; ++i) {

//             heat_coeffs[i] = ( coefs[row][i]  / 0.5421 ) * dQ_dz ; // multiplication of the energy injection rate by the energy normalised spectrum. 
//                                                                // The coefficient 0.5421 cancels out
//                                                                // JC: '-' not there per definition...
//         }

        
//     }

//     //TODO; check here
//     void eval_pert(const bg_quantities& bg, std::vector<double>& heat_coeffs, double delta_cdm) const override {
//         eval(bg, heat_coeffs);  // Fill with unperturbed heating
//         for (auto& coeff : heat_coeffs) {
//             coeff *= delta_cdm;  // Multiply all coefficients by delta_cdm
//         }
//     }
    
    
// };

// //----------------------------------------------------------------------------//

// class Approx_acoustic_heating final : public Heating_function
// {
// private:

//     mutable Anisotropies_approx aniso_obj; // to allow const eval function, in principle one should set heat_approx as const inseatd

// public:

//     Approx_acoustic_heating(Parameters_from_initfile* params_in, Cosmos *cosm_ptr):
//     aniso_obj{params_in, cosm_ptr} {}
//     ~Approx_acoustic_heating() = default;

//     void eval(const bg_quantities& bg, std::vector<double>& heat_coeffs) const override { 
//         std::fill(heat_coeffs.begin(), heat_coeffs.end(), 0.0);
//         heat_coeffs[1] = aniso_obj.heat_approx(bg.zv)/4.0;  // Store scalar result in y
//     }
    
//     void eval_pert(const bg_quantities&, std::vector<double>& heat_coeffs, double) const override { 
//         std::fill(heat_coeffs.begin(), heat_coeffs.end(), 0.0);  // No perturbations
//     }
// };


//============================================================================//
// ODE definitions (implemented using the 'Strategy' design pattern)
//============================================================================//
class FH_ODE_def
{
protected:
    friend FH_solver;

    ODE_solver::ODE_solver_Solution _state{};
    ODE_solver::ODE_solver_accuracies tolerance{};
    int number_eqs, nOAE{ 0 };
    int num_jac{ 1 };
    double tol_abs{ 1.0e-12 };
    double tol_rel{ 1.0e-4 };
    vector<double> dum_state_vector;

    unordered_map<string, int> index_map{};

    void set_neq(int neq){ _state.neq = tolerance.neq = number_eqs = neq; }
    void set_nOAE(int nOAE){ this->nOAE=nOAE; }
    void set_abs_tol() { tolerance.abs.resize(number_eqs, tol_abs); }
    void set_rel_tol() { tolerance.rel.resize(number_eqs, tol_rel); }
    
    //========================================================================//
    // This function sets all important parameters, and must be called by any
    // derived class unless neq is specified upon construction
    //========================================================================//
    void initialise()
    {
        _state.neq = tolerance.neq = number_eqs;
        _state.y.resize(number_eqs, 0.0); _state.dy.resize(number_eqs, 0.0);
        dum_state_vector.resize(number_eqs, 0.0);
        set_abs_tol(); set_rel_tol();
    }

    virtual double get_j_00_source(PS_request) { return 0.0; };
    virtual double get_j_10_source(PS_request) { return 0.0; };
    virtual double get_j_20_source(PS_request) { return 0.0; };
    virtual double get_j_22_source(PS_request) { return 0.0; };

public:
    FH_ODE_def(int neq, double rel, double abs): number_eqs{neq}, tol_abs{abs}, tol_rel{rel} { initialise(); };
    FH_ODE_def(int neq): number_eqs{neq} { initialise(); };
    FH_ODE_def() {};
    virtual ~FH_ODE_def(){};

    void set_abs_tol(const double& tol) { tol_abs = tol; set_abs_tol(); }
    void set_rel_tol(const double& tol) { tol_rel = tol; set_rel_tol(); }
    unordered_map<string, int> get_index_map() { return index_map; }
    void set_state(int index, double val) { _state.y[index] = val; }
    
    vector<string> get_state_header();
    vector<double> get_state() const;
    virtual vector<string> get_redshift_info_header() { return {}; }
    virtual vector<double> get_redshift_info() { return {}; }
    virtual double get_eta(double z){ throw_error("get_eta", "forgot setting function!", 10); return 0.0; }

    virtual void def_ODE(int, double, double*, double*, int) = 0;
};

//============================================================================//
// Greens function ODE definition
//============================================================================//
struct yn_system_pars
{
    int n_max;              // nmax in yn hierarchy [==0, 1, 3,..., 13, 15]
    string xc_treatment;    // "xc_dc"       : DC only (non-relativistic)
                            // "xc_dc_rel"   : DC only (relativistic)
                            // "xc_br"       : BR only
                            // "xc_dc+xc_br" : DC + BR relativistic
                            // "xc_corr" : DC*Imu at high redshift, DC+BR at low redshift
    
    yn_system_pars(){ n_max=0; xc_treatment="xc_dc+xc_br"; }
};

//============================================================================//
class yn_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    bg_quantities bg;
    Heating_function* heater;
    Source_function * source;
    spline_cache* splines;
    xc_Imu_Jbb_treatment xc_functions;
    yn_system_pars pars;
    
    vector<vector<double>> mixing_matrix;

    int index_y{-1}, index_mu{-1}, index_theta{-1};

    int set_indices();

    void background_update(double);

public:
    yn_system(Cosmos*, yn_system_pars pars);
    ~yn_system() { delete heater; }

    void set_heating(Heating_function* heat_in) { delete heater; heater = heat_in; }
    void set_source(Source_function* source_in) { delete source; source = source_in; }

    void def_ODE(int, double, double*, double*, int);
};

//============================================================================//
// standard anisotropy definition
//============================================================================//
struct aniso_system_pars
{
    int ell_max_nu;         // ellmax for neutrino hierarchy
    int ell_max_T;          // ellmax for theta hierarchy
    bool include_pol;       // add polarization terms
    
    string delta_e_model;   // "none"   : normal modeling
                            // "tau_c-sigma_e"  : given tau_c & sigma_e
                            // "zeta_e-Deta_c"  : given zeta_e & Deta_c
                            // "zeta_e-tau_c"   : given zeta_e & tau_c
                            // "zeta_e-sigma_e" : given zeta_e & sigma_e
    string stat_model;      // "Gaussian"
                            // "log-normal"
    
    double zcrit;           // no fluctuations before this redshift
    double zeta_r, Deta_r;  // parameter values are recombination
    double tau_r, sigma_r;
    double Deta_r_rs;       // for fixing Deta_r / r_s
    double gamma;

    bool include_DXe;

    aniso_system_pars()
    {
        ell_max_nu=ell_max_T=5; include_pol=1;
        delta_e_model="none";
        stat_model="Gaussian";
        zcrit=1.0e+15;
        zeta_r=Deta_r=0.0;
        tau_r=sigma_r=0.0;
        Deta_r_rs=1.0;
        gamma=0.0;
        include_DXe=0;
    }
};

//============================================================================//
class aniso_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    double k_Mpc, kv;
    bg_quantities bg;
    aniso_system_pars pars;
    
    int n_neutrino, n_theta;
    int index_phi{-1};
    int index_delta_dm{-1}, index_v_dm{-1};
    int index_delta_b{-1}, index_v_b{-1};
    int index_theta{-1}, index_theta_P{-1}, index_neutrino{-1};

    spline_cache* splines;
    recombination_splines rec_splines;
    recombination_sig2b rec_sig2b;

    using bspline = boost::math::interpolators::cardinal_cubic_b_spline<double>;
    unordered_map<string, bspline> splines_e;

    void construct_visibility_function(int nz);
    double lzmin_e, lzmax_e;
    double DNe_Ne(const double& z);
    double dtau_deta_e(const double& z);
    double tauz_e(const double& z);
    double f_visi_e(const double& z){ return exp(-tauz_e(z))*const_Mpc; }
    double g_visi_e(const double& z){ return dtau_deta_e(z)*exp(-tauz_e(z))*const_Mpc; }

    int set_indices();

    double get_j_00_source(PS_request);
    double get_j_10_source(PS_request);
    double get_j_20_source(PS_request);
    double get_j_22_source(PS_request);

    void background_update(double);
    void algebraic_update(double, double*, int);

    void add_Psi_terms(double Psi, double *f);
    void add_Phidot_terms(double Phidot, double *f);
    void def_ODE_full(int, double, double*, double*);
    void def_ODE_jac(int, double, double*, double*, int);

public:
    aniso_system(Cosmos*, double, aniso_system_pars pars);
    ~aniso_system() {}

    // type of perturbation: "adiabatic", "baryon-iso", "CDM-iso", "nu-iso", "nuv-iso"
    void set_initial_conditions(double, string sel="adiabatic");

    vector<string> get_redshift_info_header();
    vector<double> get_redshift_info();
    double get_eta(double z){ return splines->eta(z); };
    double get_k_Mpc(){ return k_Mpc; }

    double dtau_dz_e(const double& z){ return dtau_deta_e(z)*cosm->deta_dz(z); }

    void def_ODE(int, double, double*, double*, int);
};

//============================================================================//
// standard anisotropy definition with electron fluctuations
//============================================================================//
struct aniso_system_deltae_pars : aniso_system_pars
{
    int pmax;
    string moment_model;   // "X"
                           // "deltaX"

    aniso_system_deltae_pars()
    {
        pmax=2;
        moment_model="X";
        aniso_system_pars();
    }
};

//============================================================================//
class aniso_system_deltae: public FH_ODE_def
{
private:
    Cosmos* cosm;
    double k_Mpc, kv;
    bg_quantities bg;
    aniso_system_deltae_pars pars;

    int shift, neq_single;
    int n_neutrino, n_theta, n_p;
    
    vector<int> index_phi;
    vector<int> index_delta_dm, index_v_dm;
    vector<int> index_delta_b, index_v_b;
    vector<int> index_theta, index_theta_P, index_neutrino;

    vector<double> Lambda;
    
    spline_cache* splines;
    recombination_splines rec_splines;
    recombination_sig2b rec_sig2b;

    int set_indices();

    double get_j_00_source(PS_request);
    double get_j_10_source(PS_request);
    double get_j_20_source(PS_request);
    double get_j_22_source(PS_request);

    void background_update(double);
    void algebraic_update(int, double, double*, int);

    void add_Psi_terms(int, double Psi, double *f);
    void add_Phidot_terms(int, double Phidot, double *f);
    
    void def_eval_A(int p, double z, double* state, double *f);
    void def_eval_A_jac(int p, double z, double* state, double *f, int col);
    void def_eval_B(int pi, int po, double z, double* state, double *f, double fac=1.0);
    void def_eval_B_jac(int pi, int po, double z, double* state, double *f, int col, double fac=1.0);

    void def_ODE_full(int, double, double*, double*);
    void def_ODE_jac_simp(int, double, double*, double*, int);
    void def_ODE_jac(int, double, double*, double*, int);

public:
    
    aniso_system_deltae(Cosmos *cosm, double k_in, aniso_system_deltae_pars pars);
    ~aniso_system_deltae() {}

    void set_initial_conditions(double, string sel="adiabatic");

    vector<string> get_redshift_info_header();
    vector<double> get_redshift_info();
    double get_eta(double z){ return splines->eta(z); };
    double get_k_Mpc(){ return k_Mpc; }

    void def_ODE(int, double, double*, double*, int);
};

//============================================================================//
// extended Boltzmann hierarchy definition
//============================================================================//
struct yn_aniso_system_pars : yn_system_pars, aniso_system_pars
{
    int ell_max_FH;         // ellmax for frequency hierarchy

    // physics settings
    bool perturbed_heating;
    bool perturbed_therm_em;
    bool perturbed_therm_sc;
    bool Potential_driving;
    bool Doppler_driving;
    bool corr_Theta;

    yn_aniso_system_pars()
    {
        ell_max_FH=5;
        
        perturbed_heating=1;
        perturbed_therm_em=perturbed_therm_sc=1;
        Potential_driving=Doppler_driving=1;
        corr_Theta=0;
        
        yn_system_pars();
        aniso_system_pars();
    }
};

//============================================================================//
class yn_aniso_system: public FH_ODE_def
{
private:
    Cosmos* cosm;
    double k_Mpc, kv;
    bg_quantities bg;
    yn_aniso_system_pars pars;

    Heating_function* heater{ new No_heating{} };
    Source_function* source;
    
    rdistortion_converter r_converter{scattering_basis};
    
    spline_cache* splines;
    xc_Imu_Jbb_treatment xc_functions;

    // ell indices
    int n_neutrino, n_theta, n_FH;
    int index_phi{-1};
    int index_delta_dm{-1}, index_v_dm{-1};
    int index_delta_b{-1}, index_v_b{-1};
    int index_theta{-1}, index_theta_P{-1}, index_neutrino{-1}, index_mu{-1}, index_y{-1};
    int index_y_bg{-1}, index_theta_bg{-1}, index_mu_bg{-1};

    double SD_update_z{-1.0};
    int SD_update_col{-10};
    double j_update_z{-1.0};

    vector<double> y_bg_monopole, y_pert_monopole;  // These include theta
    vector<double> Mk_y00_th, Mk_y10_th;            // These include theta
    vector<double> D_vec_bg, D_vec;                 // These include theta
    vector<double> Q_vec_bg, Q_vec;                 // These include theta
    
    // driving terms: Db terms do not include usual Theta terms
    vector<double> Db_vec_p, Db_vec_v;              // These include theta
    vector<double> b_vec_p, b_vec_v;                // These include theta

    // for jacobian evaluations
    vector<double> dD_vec_bg, dD_vec;               // These include theta
    vector<double> dQ_vec;                          // These include theta
    vector<double> dDb_vec_p, dDb_vec_v;            // These include theta
    
    vector<double> j00_source_vec, j10_source_vec, j20_source_vec; // In the r basis

    vector<vector<double>> homogeneous_matrix, boost_matrix;
    vector<vector<double>> homogeneous_matrix_th, boost_matrix_th;

    void clear_all_vectors();
    
    int set_indices();

    void background_update(double);
    void algebraic_update(double, double*, int);
    void SD_vector_update(double, double*, int);
    void j_source_update();

    void add_Psi_terms_T(double Psi, double *f);
    void add_Psi_terms_SD(double Psi, const vector<double> &Db, double *f);
    void add_Psi_terms(double Psi, const vector<double> &Db, double *f);
    void add_Phidot_terms_T(double Phidot, double *f);
    void add_Phidot_terms_SD(double Phidot, const vector<double> &Db, double *f);
    void add_Phidot_terms(double Phidot, const vector<double> &Db, double *f);
    void def_ODE_full(int, double, double*, double*);
    void def_ODE_jac(int, double, double*, double*, int);

    double get_j_00_source(PS_request);
    double get_j_10_source(PS_request);
    double get_j_20_source(PS_request);
    double get_j_22_source(PS_request);

public:
    yn_aniso_system(Cosmos* cosm_ptr, double k_in, yn_aniso_system_pars pars);
    ~yn_aniso_system() { delete heater; clear_all_vectors(); }

    void set_adiabatic(double z);
    void set_heating(Heating_function* heat_in) { delete heater; heater = heat_in; }
    void set_source(Source_function* source_in) { delete source; source = source_in; }

    vector<string> get_redshift_info_header();
    vector<double> get_redshift_info();
    double get_eta(double z){ return splines->eta(z); };
    double get_k_Mpc(){ return k_Mpc; }

    void def_ODE(int, double, double*, double*, int);
};

//============================================================================//
// Event managers (implemented using the 'Observer' design pattern)
//============================================================================//
enum FH_events { solver_start, solver_step, solver_finished, solver_destroyed };

class FH_Observer
{
public:
    virtual ~FH_Observer(){};
    virtual void update(size_t, const FH_events&) = 0;
};

class FH_Subject
{
private:
    size_t subject_ID;
    void request_ID(){ static size_t subject_counter{0}; subject_ID = subject_counter++; }
protected:
    FH_Subject(){ request_ID(); };
public:
    virtual ~FH_Subject(){};
    virtual void add_observer(FH_Observer*) = 0;
    virtual void remove_observer(FH_Observer*) = 0;
    virtual void notify(const FH_events&) = 0;
    size_t get_ID(){ return subject_ID; }
};

//============================================================================//
// Solver for the frequency system
//============================================================================//
class FH_solver: public FH_Subject
{
private:
    FH_ODE_def* ode_def{ nullptr };

    int verbosity{ 0 };

    // Observer pattern functionality //
    list<FH_Observer*> observers{};

public:
    // Contructors & Destructors //
    FH_solver(){};
    FH_solver(FH_ODE_def* ode_ptr): ode_def{ode_ptr} {}
    ~FH_solver(){ notify(solver_destroyed); delete ode_def; }

    // ODE definition //
    void set_ode_def(FH_ODE_def*);

    // Simple accessors //
    FH_solver& set_verbosity(const int& verb) { verbosity = verb; return *this; }
    FH_ODE_def* get_ode_def() { return ode_def; }

    // ODE transparent access //
    void set_state(int ind, double val) { ode_def->set_state(ind, val); }
    vector<string> get_state_header() const { return ode_def->get_state_header(); }
    vector<double> get_state() const { return ode_def->get_state(); }
    vector<string> get_redshift_info_header() { return ode_def->get_redshift_info_header(); }
    vector<double> get_redshift_info() { return ode_def->get_redshift_info(); }
    void set_abs_tol(const double& tol) { ode_def->set_abs_tol(tol); }
    void set_rel_tol(const double& tol) { ode_def->set_rel_tol(tol); }
    unordered_map<string, int> get_index_map() { return ode_def->get_index_map(); }

    double get_j_00_source(PS_request req) { return ode_def->get_j_00_source(req); };
    double get_j_10_source(PS_request req) { return ode_def->get_j_10_source(req); };
    double get_j_20_source(PS_request req) { return ode_def->get_j_20_source(req); };
    double get_j_22_source(PS_request req) { return ode_def->get_j_22_source(req); };
    double get_eta(double z){ return ode_def->get_eta(z); };

    // Run solver //
    void solve_system(const double&, const double&, const int&);

    // Observer pattern functionality //
    void add_observer(FH_Observer* o){ observers.push_back(o); }
    void remove_observer(FH_Observer* o){ observers.remove(o); }
    void notify(const FH_events& event) { for (auto& o : observers) o->update(get_ID(), event); }
};

//============================================================================//
// Helper functions for observers
//============================================================================//
vector<double> get_y_vec(const vector<double>&, const unordered_map<string, int>&, string, int);
void output_spec_file(string, const vector<double>&, const vector<double>&, const vector<vector<double>>&);
void output_state_file(string, const vector<string>&, const vector<vector<double>>&);
void output_state_file(string, const vector<string>&, const vector<vector<double>>&, const vector<double>&);

//============================================================================//
// Observers for data analysis
//============================================================================//
class FH_custom_output: public FH_Observer
{
private:
    FH_solver* subject;
    bool connected;
    vector<int> selected_vars;
    vector<vector<double>> data;
    ofstream ofile;

    void write_file();
    
public:
    FH_custom_output(FH_solver* fs, const string& fname);
    ~FH_custom_output();

    void update(size_t, const FH_events&);
    const vector<double>& Get_last_observation() { return data.back(); }
};

class FH_transfer_dump: public FH_Observer
{
private:
    unordered_map<size_t, FH_solver*> subjects;
    unordered_map<size_t, double> k_vals;
    unordered_map<size_t, vector<vector<double>>> data;
    unordered_map<string, int> index_map;
    string fname;

    int ell_max = 8;

    vector<double> extract_data(const vector<double>&);

    void write_files();
    
public:
    FH_transfer_dump(const string& fname);
    ~FH_transfer_dump();

    void add_subject(FH_solver*, const double&);

    void update(size_t, const FH_events&);
};

//============================================================================//
// Screen update
//============================================================================//
class FH_screen_update: public FH_Observer
{
private:
    FH_solver* subject;
    bool connected;
public:
    FH_screen_update(FH_solver*);
    ~FH_screen_update();

    void update(size_t, const FH_events&);
};

//============================================================================//
// State files
//============================================================================//
class FH_full_state_observer: public FH_Observer
{
private:
    FH_solver* subject;
    bool connected;
    string fname;

    vector<string> header;
    unordered_map<string, int> index_map;
    vector<vector<double>> data;

    void write_file();
    
public:
    FH_full_state_observer(FH_solver*, const string&);
    ~FH_full_state_observer();

    void update(size_t, const FH_events&);
};

//============================================================================//
// State files with control over selected outputs
//============================================================================//
class FH_custom_state_observer: public FH_Observer
{
private:
    FH_solver* subject;
    bool connected;
    string path, label, addname, fname;

    vector<int> selected_vars;
    vector<string> header;
    vector<vector<double>> data;

    vector<string> redshift_info_header;
    vector<vector<double>> redshift_info;

    void write_file();
    
public:
    FH_custom_state_observer(FH_solver*,
                             string path, string label, string addname,
                             vector<string> &requested_variables);
    ~FH_custom_state_observer();

    void update(size_t, const FH_events&);
};

//============================================================================//
// final state observer
//============================================================================//
class FH_final_state_observer: public FH_Observer
{
private:
    unordered_map<size_t, FH_solver*> subjects;
    unordered_map<size_t, double> solver_vals;
    unordered_map<size_t, vector<double>> final_states;
    unordered_map<string, int> index_map;
    string fname;
    vector<string> file_header{};

    void write_file();
    
public:
    FH_final_state_observer(const string& fname);
    ~FH_final_state_observer();

    void add_subject(FH_solver*, const double&);

    void update(size_t, const FH_events&);
};

//============================================================================//
// Spectrum files
//============================================================================//
class FH_full_spectrum_observer: public FH_Observer
{
private:
    FH_solver* subject;
    bool connected;
    unordered_map<string, int> index_map;
    vector<vector<double>> data;
    string fname, M_treatment;

    // Function for writing all files
    void write_files();
    
public:
    FH_full_spectrum_observer(FH_solver* fs, const string& fname, const string& M_treatment);
    ~FH_full_spectrum_observer();

    void update(size_t, const FH_events&);
};

class FH_final_spectrum_observer: public FH_Observer
{
private:
    unordered_map<size_t, FH_solver*> subjects;
    unordered_map<size_t, double> solver_vals;
    unordered_map<size_t, vector<double>> final_states;
    unordered_map<string, int> index_map;
    string fname, M_treatment;

    // Function for writing all files
    void write_files();
    
public:
    FH_final_spectrum_observer(const string& fname, const string& M_treatment);
    ~FH_final_spectrum_observer();

    void add_subject(FH_solver*, const double&);

    void update(size_t, const FH_events&);
};

//============================================================================//
// LOS helper class
//============================================================================//
class FH_LOS_mediator: public FH_Observer
{
private:
    FH_solver* subject;
    bool connected;

    vector<PS_request> variable_request;

    vector<double> eta_store;
    vector<vector<double>> j00_store, j10_store, j20_store, j22_store;
    gsl_loglin_interp_1d j00_interp{};
    gsl_loglin_interp_1d j10_interp{};
    gsl_loglin_interp_1d j20_interp{};
    gsl_loglin_interp_1d j22_interp{};

    unordered_map<string, int> index_map{};
    int yn_max{-1};

    void establish_request();

public:
    FH_LOS_mediator(FH_solver*);
    ~FH_LOS_mediator();

    unordered_map<int, double> results;
    void update(size_t, const FH_events&);

    bool has_variable(PS_request);
    void build_interps(PS_request);

    double get_eta_min(){ return eta_store[0]; }
    double get_eta_max(){ return eta_store.back(); }

    double get_j00_source(const double&);
    double get_j10_source(const double&);
    double get_j20_source(const double&);
    double get_j22_source(const double&);
};

//============================================================================//
// FH macros for various runmodes
//============================================================================//
Heating_function* create_heating_function(Parameters_from_initfile*, Cosmos*);
Source_function* create_source_function(Parameters_from_initfile*, Cosmos*, int);

FH_ODE_def* create_ode_def(Parameters_from_initfile*, Cosmos*, double);
FH_ODE_def* create_ode_def(Parameters_from_initfile*, Cosmos*);

void FH_finalstate_macro(Parameters_from_initfile*, Cosmos*);

void FH_sing_macro(Parameters_from_initfile*, Cosmos*);

void FH_final_k_macro(Parameters_from_initfile*, Cosmos*);

void FH_batch_macro(Parameters_from_initfile*, Cosmos*);

void FH_power_spectrum_macro_TK(Parameters_from_initfile*, Cosmos*);
void FH_power_spectrum_macro_TK_mod(Parameters_from_initfile*, Cosmos*);
void FH_power_spectrum_macro_JC(Parameters_from_initfile*, Cosmos*);
void FH_power_spectrum_macro(Parameters_from_initfile*, Cosmos*);
void FH_power_spectrum_macro_II(Parameters_from_initfile* params, Cosmos* cosm);

//============================================================================//
//============================================================================//
