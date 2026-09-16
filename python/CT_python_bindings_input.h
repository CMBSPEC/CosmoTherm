//========================================================================================
// Author: Jiten Dhandha
// Last edited: August 2022
//========================================================================================

//====================================================================================================================
// INCLUDES
//====================================================================================================================

//STL
#include<iostream>
#include<vector>
#include<string>
#include<sstream>
#include<stdexcept>
#include<memory>
using namespace std;

//Pybind11
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/numpy.h>
namespace py = pybind11;

//Custom
#include<global_variables.h>
#include<global_functions.h>
#include<Cosmos.h>
#include<initial_setup.h>
#include<Solve_PDE.h>
#include<parser.h>

//====================================================================================================================
// INPUT RELATED FUNCTIONS
//====================================================================================================================

// Native Cosmos_parameters contains reion_model, but its source settings live in
// a separate Pars21cm object. Group both here so Python users can configure them
// through one CosmologyParameters object without an extra solver argument.
// This inherits the native cosmology fields and holds the native source object;
// it does not duplicate their definitions. Each Python object retains its own settings.
// Both parts are copied into the executable's configuration layout at solve time.
struct py_CosmologyParameters : Cosmos_parameters
{
    Pars21cm P21cm;
    py_CosmologyParameters() = default;
    py_CosmologyParameters(const Cosmos_parameters &cosm, const Pars21cm &sources)
        : Cosmos_parameters(cosm), P21cm(sources) {}
};

void bind_input_classes(py::module_ &m)
{
    //###############################################################
    // Solver parameters
    //###############################################################

    py::class_<inputs_Solve_PDE>(m, "SolverParameters", "Class to store solver parameters")
        .def_readwrite("solver", &inputs_Solve_PDE::solver, "Solver type: 'exact', 'exact-Msc', 'PDE', 'PDE-non-linear'")

        // --- Output files ---
        .def_readwrite("path", &inputs_Solve_PDE::path, "Output directory, used when the solver output level is positive")
        .def_readwrite("addname", &inputs_Solve_PDE::addname, "Suffix for native output filenames")
        .def_readwrite("write_outputs", &inputs_Solve_PDE::write_outputs, "Native output level: <0 main outputs off, 0 parameter report only, 1 initial/final spectra, 2 also temperature history, 3 also energy/ionization history, >3 additional files")

        // --- Frequency and redshift grids ---
        .def_readwrite("xmin", &inputs_Solve_PDE::xmin, "Lower frequency limit")    
        .def_readwrite("xmax", &inputs_Solve_PDE::xmax, "Upper frequency limit")
        .def_readwrite("npts", &inputs_Solve_PDE::npts, "Number of frequency points (recommended >2000)")
        .def_readwrite("zs", &inputs_Solve_PDE::zs, "Upper redshift limit") 
        .def_readwrite("ze", &inputs_Solve_PDE::ze, "Lower redshift limit") 
        .def_readwrite("zlate", &inputs_Solve_PDE::zlate, "Redshift below which only sources are integrated")

        // --- Temperature-shift and integration controls ---
        .def_property("do_temperature_shift",
            [](inputs_Solve_PDE& self) -> const bool& 
            {
                return self.RP.do_temperature_shift;
            },
            [](inputs_Solve_PDE& self, const bool& value)
            {
                self.RP.do_temperature_shift = value;
            },
             "Switch to turn on temperature shifting (improves precision of the distortion solution)")
        .def_property("eps_thresh",
            [](inputs_Solve_PDE& self) -> const double& 
            {
                return self.RP.eps_thresh;
            },
            [](inputs_Solve_PDE& self, const double& value)
            {
                self.RP.eps_thresh = value;
            },
             "Threshold for shifting (if activated; usually eps=0.2-0.75 is good)")
        .def_property("eps_dis",
            [](const inputs_Solve_PDE &self) { return self.RP.eps_dis; },
            [](inputs_Solve_PDE &self, double value) { self.RP.eps_dis = value; },
            "Drho_rho_d threshold for stopping temperature shifting")
        .def_property("do_fine_start",
            [](inputs_Solve_PDE& self) -> const bool& 
            {
                return self.RP.do_fine_start;
            },
            [](inputs_Solve_PDE& self, const bool& value)
            {
                self.RP.do_fine_start = value;
            },
             "Switch to start solver slowly to resolve initial evolution")
        .def_property("overshoot",
            [](inputs_Solve_PDE& self) -> const bool& 
            {
                return self.RP.overshoot;
            },
            [](inputs_Solve_PDE& self, const bool& value)
            {
                self.RP.overshoot = value;
            },
             "Switch to allow overshooting at each time-step (solves faster but can become less accurate)")
        
         .def(py::init([](const py::kwargs& kwargs) {
            auto self = std::make_unique<inputs_Solve_PDE>();
            // Defaults come from inputs_Solve_PDE() and its nested
            // Solver_Run_parameters constructor in Solve_PDE.h.
            // Python defaults to no files; explicit keywords can enable output.
            self->write_outputs = -1;
            // Only explicitly supplied Python keywords override them below.
            // The temporary owner cleans up if a keyword conversion throws.
            //PARAMETERIZED CONSTRUCTION
            for (auto item : kwargs)
            {
                string par = item.first.cast<string>();
                if(par=="solver")
                    self->solver = item.second.cast<string>();
                else if(par=="path")
                    self->path = item.second.cast<string>();
                else if(par=="addname")
                    self->addname = item.second.cast<string>();
                else if(par=="write_outputs")
                    self->write_outputs = item.second.cast<int>();
                else if(par=="xmin")
                    self->xmin = item.second.cast<double>();
                else if(par=="xmax")
                    self->xmax = item.second.cast<double>();
                else if(par=="npts")
                    self->npts = item.second.cast<int>();
                else if(par=="zs")
                    self->zs = item.second.cast<double>();
                else if(par=="ze")
                    self->ze = item.second.cast<double>();
                else if(par=="zlate")
                    self->zlate = item.second.cast<double>();
                else if(par=="do_temperature_shift")
                    self->RP.do_temperature_shift = item.second.cast<int>();
                else if(par=="eps_thresh")
                    self->RP.eps_thresh = item.second.cast<double>();
                else if(par=="eps_dis")
                    self->RP.eps_dis = item.second.cast<double>();
                else if(par=="do_fine_start")
                    self->RP.do_fine_start = item.second.cast<int>();
                else if(par=="overshoot")
                    self->RP.overshoot = item.second.cast<int>();
                else
                     throw invalid_argument("SolverParameters() got an unexpected keyword argument '"+par+"'");
            }
            return self.release();
            }))

        .def(py::init(
            [](const inputs_Solve_PDE &self) {
                return new inputs_Solve_PDE(self);
            }))
        .def("__repr__",
            [](const inputs_Solve_PDE &self) {
                ostringstream str;
                str << "<cosmotherm.SolverParameters object at " << &self << ">";
                return str.str();
            })
        .def("__str__",
            [](const inputs_Solve_PDE &self) {
                ostringstream str;
                str << "<cosmotherm.SolverParameters object at " << &self << ">: ";
                str << "{'solver' = '" << self.solver << "', ";
                str << "'path' = '" << self.path << "', ";
                str << "'addname' = '" << self.addname << "', ";
                str << "'write_outputs' = " << self.write_outputs << ", ";
                str << "'xmin' = " << self.xmin << ", ";
                str << "'xmax' = " << self.xmax << ", ";
                str << "'npts' = " << self.npts << ", ";
                str << "'zs' = " << self.zs << ", ";
                str << "'ze' = " << self.ze << ", ";
                str << "'zlate' = " << self.zlate << ", ";
                str << "'do_temperature_shift' = " << self.RP.do_temperature_shift << ", ";
                str << "'eps_thresh' = " << self.RP.eps_thresh << ", ";
                str << "'eps_dis' = " << self.RP.eps_dis << ", ";
                str << "'do_fine_start' = " << self.RP.do_fine_start << ", ";
                str << "'overshoot' = " << self.RP.overshoot << "}";
                return str.str();
            });

    //###############################################################
    // Cosmology parameters
    //###############################################################

    py::class_<py_CosmologyParameters>(m, "CosmologyParameters", "Class to store cosmology parameters")
        .def_readwrite("T0", &Cosmos_parameters::T0, "Present day CMB temperature in K")
        .def_readwrite("Omega_m", &Cosmos_parameters::Omega_m, "Total matter density")
        .def_readwrite("Omega_b", &Cosmos_parameters::Omega_b, "Baryon density")
        .def_readwrite("Omega_k", &Cosmos_parameters::Omega_k, "Curvature density")
        .def_readwrite("Omega_L", &Cosmos_parameters::Omega_L, "Dark energy density")
        .def_readwrite("h100", &Cosmos_parameters::h100, "Hubble constant in units of 100 km/s/Mpc")
        .def_readwrite("Yp", &Cosmos_parameters::Yp, "Primordial helium mass fraction")
        .def_readwrite("Nnu", &Cosmos_parameters::Nnu, "Effective number of relativistic species")

        // --- Baryon density enhancement and variance ---
        .def_readwrite("Fb", &Cosmos_parameters::Fb, "Baryon density enhancement")
        .def_readwrite("sigma_b", &Cosmos_parameters::sigma_b, "Baryon density variance")

        // --- Reionization ---
        .def_property("reion_model",
            [](py_CosmologyParameters& self) -> const int&
            {
                return self.Rec.reion_model;
            },
            [](py_CosmologyParameters& self, const int& value)
            {
                self.Rec.reion_model = value;
            },
             "Reionization model: 0 none, 1 Poulin, 2 JC, 3 complete, 4 slow, 5 tanh")

        .def_property("model_21cm",
            [](const py_CosmologyParameters &self) { return self.P21cm.model_21cm; },
            [](py_CosmologyParameters &self, bool value) { self.P21cm.model_21cm = value; },
            "Compute the native global 21cm signal (incompatible with reionization models 1 and 2)")

        // --- Source parameters for reionization models 3 and 4 ---
        .def_property("f_star_21cm",
            [](const py_CosmologyParameters &self) { return self.P21cm.f_star; },
            [](py_CosmologyParameters &self, double value) { self.P21cm.f_star = value; },
            "Star formation efficiency")
        .def_property("N_ion_21cm",
            [](const py_CosmologyParameters &self) { return self.P21cm.N_ion; },
            [](py_CosmologyParameters &self, double value) { self.P21cm.N_ion = value; },
            "Ionizing photons per baryon")
        .def_property("f_esc_21cm",
            [](const py_CosmologyParameters &self) { return self.P21cm.f_esc; },
            [](py_CosmologyParameters &self, double value) { self.P21cm.f_esc = value; },
            "Ionizing photon escape fraction")
        .def_property("f_X_21cm",
            [](const py_CosmologyParameters &self) { return self.P21cm.f_X; },
            [](py_CosmologyParameters &self, double value) { self.P21cm.f_X = value; },
            "X-ray emission scaling (distinct from HeatingParameters.f_X)")
        .def_property("f_alpha_21cm",
            [](const py_CosmologyParameters &self) { return self.P21cm.f_alpha; },
            [](py_CosmologyParameters &self, double value) { self.P21cm.f_alpha = value; },
            "Lyman-alpha background scaling; retained with native 21cm settings")

        .def(py::init([](const py::kwargs& kwargs) {
            auto self = std::make_unique<py_CosmologyParameters>();
            // Defaults come from Cosmos_parameters() in Cosmos.h and the nested
            // RecPars constructor. Keep them shared with the C++ runfile path;
            // only explicitly supplied Python keywords override them below.
            //PARAMETERIZED CONSTRUCTION
            for (auto item : kwargs)
            {
                string par = item.first.cast<string>();
                if(par=="T0")
                    self->T0 = item.second.cast<double>();
                else if(par=="Omega_m")
                    self->Omega_m = item.second.cast<double>();
                else if(par=="Omega_b")
                    self->Omega_b = item.second.cast<double>();
                else if(par=="Omega_k")
                    self->Omega_k = item.second.cast<double>();
                else if(par=="Omega_L")
                    self->Omega_L = item.second.cast<double>();
                else if(par=="h100")
                    self->h100 = item.second.cast<double>();
                else if(par=="Yp")
                    self->Yp = item.second.cast<double>();
                else if(par=="Nnu")
                    self->Nnu = item.second.cast<double>();
                else if(par=="Fb")
                    self->Fb = item.second.cast<double>();
                else if(par=="sigma_b")
                    self->sigma_b = item.second.cast<double>();
                else if(par=="model_21cm")
                    self->P21cm.model_21cm = item.second.cast<bool>();
                else if(par=="f_star_21cm")
                    self->P21cm.f_star = item.second.cast<double>();
                else if(par=="N_ion_21cm")
                    self->P21cm.N_ion = item.second.cast<double>();
                else if(par=="f_esc_21cm")
                    self->P21cm.f_esc = item.second.cast<double>();
                else if(par=="f_X_21cm")
                    self->P21cm.f_X = item.second.cast<double>();
                else if(par=="f_alpha_21cm")
                    self->P21cm.f_alpha = item.second.cast<double>();
                else if(par=="reion_model")
                    self->Rec.reion_model = item.second.cast<int>();
                else
                     throw invalid_argument("CosmologyParameters() got an unexpected keyword argument '"+par+"'");
            }
            return self.release();
            }))
            
        .def(py::init(
            [](const py_CosmologyParameters &self) {
                return new py_CosmologyParameters(self);
            }))

        .def("__repr__",
            [](const py_CosmologyParameters &self) {
                ostringstream str;
                str << "<cosmotherm.CosmologyParameters object at " << &self << ">";
                return str.str();
            })

        .def("__str__",
            [](const py_CosmologyParameters &self) {
                ostringstream str;
                str << "<cosmotherm.CosmologyParameters object at " << &self << ">: ";
                str << "{'T0' = " << self.T0 << ", ";
                str << "'Omega_m' = " << self.Omega_m << ", ";
                str << "'Omega_b' = " << self.Omega_b << ", ";
                str << "'Omega_L' = " << self.Omega_L << ", ";
                str << "'Omega_k' = " << self.Omega_k << ", ";
                str << "'h100' = " << self.h100 << ", ";
                str << "'Yp' = " << self.Yp << ", ";
                str << "'Nnu' = " << self.Nnu << ", ";
                str << "'Fb' = " << self.Fb << ", ";
                str << "'sigma_b' = " << self.sigma_b << ", ";
                str << "'model_21cm' = " << self.P21cm.model_21cm << ", ";
                str << "'f_star_21cm' = " << self.P21cm.f_star << ", ";
                str << "'N_ion_21cm' = " << self.P21cm.N_ion << ", ";
                str << "'f_esc_21cm' = " << self.P21cm.f_esc << ", ";
                str << "'f_X_21cm' = " << self.P21cm.f_X << ", ";
                str << "'f_alpha_21cm' = " << self.P21cm.f_alpha << ", ";
                str << "'reion_model' = " << self.Rec.reion_model << "}";
                return str.str();
            });

    //###############################################################
    // Heating parameters
    //###############################################################

    py::class_<initial_def_PDE_vars>(m, "HeatingParameters", "Class to store heating parameters")
        //HEATING MODE
        .def_readwrite("heating_mode", &initial_def_PDE_vars::heating_mode, "Heating modes or mechanisms (0 to 10)")

        //COMMON PARAMETERS
        .def_readwrite("include_Hubble", &initial_def_PDE_vars::include_Hubble, "Switch to turn Hubble cooling term on / off")
        .def_readwrite("emission_mode", &initial_def_PDE_vars::emission_mode, "Emission/absorption mode (<0 to 4)")
        .def_readwrite("exclude_CMB", &initial_def_PDE_vars::exclude_CMB, "Switch to include CMB blackbody for evolution")
        .def_readwrite("include_Lyc_absorption", &initial_def_PDE_vars::include_Lyc_absorption, "Switch to include HI, HeI and HeII Lyc absorption")
        .def_readwrite("evolve_Xe", &initial_def_PDE_vars::evolve_Xe, "0: no; 1: evolve XHI & XHeII")
        .def_readwrite("include_collisions", &initial_def_PDE_vars::include_collisions, "Switch to include collisional processes from ground-state")
        .def_readwrite("branching_ratios", &initial_def_PDE_vars::branching_ratios, "Branching ratios for heating (CK4 or full)")
        .def_readwrite("solve_Idc_integral", &initial_def_PDE_vars::solve_Idc_integral, "Switch to explicitly solve int x^4 n(1+n) dx for DC")

        .def_readwrite("zlate", &initial_def_PDE_vars::zlate, "Redshift for late electron-scattering treatment; set SolverParameters.zlate separately for late source integration")

        // Photon injection from decay
        .def_readwrite("include_photon_injection_decay", &initial_def_PDE_vars::include_photon_injection_decay, "Enable photon injection from decay")
        .def_readwrite("HFdens", &initial_def_PDE_vars::HFdens, "Photon-injection HFdens control; requires photon injection from decay")
        .def_readwrite("pi_energy_norm", &initial_def_PDE_vars::pi_energy_norm, "Photon-injection energy normalization: 0 simple, 1 Jens estimate, 2 global energetics")

        //ATOMIC SOURCES PARAMETERS
        .def_readwrite("include_Atomic_Source_term", &initial_def_PDE_vars::include_Atomic_Source_term, "Switch to include atomic emission terms")
        .def_readwrite("nptsx", &initial_def_PDE_vars::nptsx, "Atomic frequency points")
        .def_readwrite("nShells", &initial_def_PDE_vars::nShells, "Number of shells")
        .def_readwrite("bb_trans", &initial_def_PDE_vars::bb_trans, "Switch to include bound-bound transitions")
        .def_readwrite("fb_trans", &initial_def_PDE_vars::fb_trans, "Switch to include free-bound transitions")
        .def_readwrite("include_HeII", &initial_def_PDE_vars::include_HeII, "Switch to include helium II")

        // --- Particle annihilation (heating mode 1) ---
        .def_readwrite("f_ann", &initial_def_PDE_vars::f_ann, "Annihilation efficiency as in CS2012")

        // --- Particle decay heating (heating mode 2) ---
        .def_readwrite("f_X", &initial_def_PDE_vars::f_X, "Decay efficiency as in CS2012")
        .def_readwrite("z_X", &initial_def_PDE_vars::z_X, "Lifetime of particle by Gamma_X=1/t(z_X)")
        .def_readwrite("include_hubble_change", &initial_def_PDE_vars::include_hubble_change, "Switch to include effect on Hubble")
        .def_readwrite("Drho_rho", &initial_def_PDE_vars::Drho_rho, "Total Drho/rho [f_X ignored]")

        // --- Single energy release (heating mode 3) ---
        .def_readwrite("f_h", &initial_def_PDE_vars::f_h, "Total energy release efficiency")
        .def_readwrite("z_h", &initial_def_PDE_vars::z_h, "Heating redshift")     
        .def_readwrite("variable", &initial_def_PDE_vars::variable_h, "'time': delta in t; 'redshift': delta in z")

        // --- Dissipation of acoustic modes (heating mode 4) ---
        .def_readwrite("A0", &initial_def_PDE_vars::A0, "Amplitude of scalar perturbation")
        .def_readwrite("k0", &initial_def_PDE_vars::k0, "Pivot scale")     
        .def_readwrite("nS", &initial_def_PDE_vars::nS, "Spectral index")
        .def_readwrite("nrun", &initial_def_PDE_vars::nrun, "Running of spectral index")
        .def_readwrite("treatment", &initial_def_PDE_vars::treatment, "'CKS': CKS2012 approximation; 'Hu' : Hu et al. 1996")

        // --- Heating from a file (heating mode 5) ---
        .def_readwrite("heating_file_name", &initial_def_PDE_vars::heating_file_name, "File for external heating rate")

        // --- Initial chemical potential (heating mode 6) ---
        .def_readwrite("mu_in", &initial_def_PDE_vars::mu_in, "Mu-parameter for constant initialization with mu")

        // --- Single photon injection (heating mode 7) ---
        .def_readwrite("xinj", &initial_def_PDE_vars::xinj, "Injection frequency x = h nu_inj/k Tz")
        .def_readwrite("DN_N", &initial_def_PDE_vars::DN_N, "Total DN/N")

        // Flat Python properties for the nested C++ physics settings.
        // Prefixes distinguish independent parameters with the same C++ name.
        // Conversion settings shared by PCpars and PCpars_m must stay synchronized.
        // Internal caches and derived values are not inputs. In particular, PCpars
        // recomputes DN_N and Drho_rho in set_params(), despite their header label.

        // --- Photon injection from decay (PIpars) ---
        .def_property("f_dec",
            [](const initial_def_PDE_vars &self) { return self.PIpars.f_dec; },
            [](initial_def_PDE_vars &self, double value) { self.PIpars.f_dec = value; },
            "photon injection: f_dec")
        .def_property("DN_N_dec",
            [](const initial_def_PDE_vars &self) { return self.PIpars.DN_N; },
            [](initial_def_PDE_vars &self, double value) { self.PIpars.DN_N = value; },
            "photon injection: DN_N_dec")
        .def_property("Drho_rho_dec",
            [](const initial_def_PDE_vars &self) { return self.PIpars.Drho_rho; },
            [](initial_def_PDE_vars &self, double value) { self.PIpars.Drho_rho = value; },
            "photon injection: Drho_rho_dec")
        .def_property("x_dec",
            [](const initial_def_PDE_vars &self) { return self.PIpars.x_dec; },
            [](initial_def_PDE_vars &self, double value) { self.PIpars.x_dec = value; },
            "photon injection: x_dec")
        .def_property("Gamma_dec",
            [](const initial_def_PDE_vars &self) { return self.PIpars.Gamma_dec; },
            [](initial_def_PDE_vars &self, double value) { self.PIpars.Gamma_dec = value; },
            "photon injection: Gamma_dec")
        .def_property("sig_dec",
            [](const initial_def_PDE_vars &self) { return self.PIpars.sig_dec; },
            [](initial_def_PDE_vars &self, double value) { self.PIpars.sig_dec = value; },
            "photon injection: sig_dec")
        .def_property("stimulated",
            [](const initial_def_PDE_vars &self) { return self.PIpars.stim; },
            [](initial_def_PDE_vars &self, bool value) { self.PIpars.stim = value; },
            "photon injection: stimulated")

        // --- Soft photon emission (SEpars, heating mode 8) ---
        .def_property("soft_model",
            [](const initial_def_PDE_vars &self) { return self.SEpars.model; },
            [](initial_def_PDE_vars &self, string value) { self.SEpars.model = value; },
            "soft emission: model")
        .def_property("soft_emission_model",
            [](const initial_def_PDE_vars &self) { return self.SEpars.emission_model; },
            [](initial_def_PDE_vars &self, string value) { self.SEpars.emission_model = value; },
            "soft emission: emission model")
        .def_property("soft_fdm",
            [](const initial_def_PDE_vars &self) { return self.SEpars.fdm; },
            [](initial_def_PDE_vars &self, double value) { self.SEpars.fdm = value; },
            "soft emission: fdm")
        .def_property("soft_Drho_rho",
            [](const initial_def_PDE_vars &self) { return self.SEpars.Drho_rho; },
            [](initial_def_PDE_vars &self, double value) { self.SEpars.Drho_rho = value; },
            "soft emission: Drho_rho")
        .def_property("soft_xinj",
            [](const initial_def_PDE_vars &self) { return self.SEpars.xinj; },
            [](initial_def_PDE_vars &self, double value) { self.SEpars.xinj = value; },
            "soft emission: cutoff frequency xinj0")
        .def_property("soft_Gamma_inj",
            [](const initial_def_PDE_vars &self) { return self.SEpars.Gamma_inj; },
            [](initial_def_PDE_vars &self, double value) { self.SEpars.Gamma_inj = value; },
            "soft emission: Gamma_inj")
        .def_property("soft_eps_soft",
            [](const initial_def_PDE_vars &self) { return self.SEpars.eps_soft; },
            [](initial_def_PDE_vars &self, double value) { self.SEpars.eps_soft = value; },
            "soft emission: eps_soft")
        .def_property("soft_gamma",
            [](const initial_def_PDE_vars &self) { return self.SEpars.gamma; },
            [](initial_def_PDE_vars &self, double value) { self.SEpars.gamma = value; },
            "soft emission: gamma")
        .def_property("soft_ion_exc_heat",
            [](const initial_def_PDE_vars &self) { return self.SEpars.ion_exc_heat; },
            [](initial_def_PDE_vars &self, bool value) { self.SEpars.ion_exc_heat = value; },
            "soft emission: ion-exc-heat")
        .def_property("soft_power",
            [](const initial_def_PDE_vars &self) { return self.SEpars.power; },
            [](initial_def_PDE_vars &self, double value) { self.SEpars.power = value; },
            "soft emission: f(z) power-law index")
        .def_property("soft_zinj",
            [](const initial_def_PDE_vars &self) { return self.SEpars.zinj; },
            [](initial_def_PDE_vars &self, double value) { self.SEpars.zinj = value; },
            "soft emission: f(z) zinj")

        // --- Cosmic strings (CSpars, heating mode 9) ---
        .def_property("cs_Gmu",
            [](const initial_def_PDE_vars &self) { return self.CSpars.Gmu; },
            [](initial_def_PDE_vars &self, double value) { self.CSpars.Gmu = value; },
            "cosmic-string: Gmu")
        .def_property("cs_cur",
            [](const initial_def_PDE_vars &self) { return self.CSpars.cur; },
            [](initial_def_PDE_vars &self, double value) { self.CSpars.cur = value; },
            "cosmic-string: cur")
        .def_property("cs_alpha",
            [](const initial_def_PDE_vars &self) { return self.CSpars.alpha; },
            [](initial_def_PDE_vars &self, double value) { self.CSpars.alpha = value; },
            "cosmic-string: alpha")
        .def_property("cs_beta",
            [](const initial_def_PDE_vars &self) { return self.CSpars.beta; },
            [](initial_def_PDE_vars &self, double value) { self.CSpars.beta = value; },
            "cosmic-string: beta")
        .def_property("cs_gamma_grav",
            [](const initial_def_PDE_vars &self) { return self.CSpars.gamma_grav; },
            [](initial_def_PDE_vars &self, double value) { self.CSpars.gamma_grav = value; },
            "cosmic-string: gamma_grav")
        .def_property("cs_gamma_gamma",
            [](const initial_def_PDE_vars &self) { return self.CSpars.gamma_gamma; },
            [](initial_def_PDE_vars &self, double value) { self.CSpars.gamma_gamma = value; },
            "cosmic-string: gamma_gamma")
        .def_property("cs_add_matter_CS",
            [](const initial_def_PDE_vars &self) { return self.CSpars.add_matter_CS; },
            [](initial_def_PDE_vars &self, bool value) { self.CSpars.add_matter_CS = value; },
            "cosmic-string: add_matter_CS")
        .def_property("cs_ion_exc_heat",
            [](const initial_def_PDE_vars &self) { return self.CSpars.ion_exc_heat; },
            [](initial_def_PDE_vars &self, bool value) { self.CSpars.ion_exc_heat = value; },
            "cosmic-string: ion-exc-heat")

        // --- Photon conversion (PCpars and PCpars_m, heating mode 10) ---
        .def_property("conversion_case",
            [](const initial_def_PDE_vars &self) { return self.PCpars.con_case; },
            [](initial_def_PDE_vars &self, string value) { self.PCpars.con_case = self.PCpars_m.con_case = value; },
            "photon-conversion: case")
        .def_property("conversion_m_X",
            [](const initial_def_PDE_vars &self) { return self.PCpars.m_X; },
            [](initial_def_PDE_vars &self, double value) { self.PCpars.m_X = self.PCpars_m.m_X = value; },
            "photon-conversion: m_X")
        .def_property("conversion_eps_X",
            [](const initial_def_PDE_vars &self) { return self.PCpars.eps_X; },
            [](initial_def_PDE_vars &self, double value) { self.PCpars.eps_X = self.PCpars_m.eps_X = value; },
            "photon-conversion: eps_X")
        .def_property("conversion_gamma_X",
            [](const initial_def_PDE_vars &self) { return self.PCpars.gamma_X; },
            [](initial_def_PDE_vars &self, double value) { self.PCpars.gamma_X = self.PCpars_m.gamma_X = value; },
            "photon-conversion: gamma_X")
        .def_property("conversion_verbosity",
            [](const initial_def_PDE_vars &self) { return self.PCpars.verbosity; },
            [](initial_def_PDE_vars &self, int value) { self.PCpars.verbosity = self.PCpars_m.verbosity = value; },
            "photon-conversion: verbosity")
        .def_property("conversion_zcon_crit",
            [](const initial_def_PDE_vars &self) { return self.PCpars_m.zcon_crit; },
            [](initial_def_PDE_vars &self, double value) { self.PCpars_m.zcon_crit = value; },
            "photon-conversion: zcon_crit")
        .def_property("conversion_shift_G2",
            [](const initial_def_PDE_vars &self) { return self.PCpars_m.shift_G2; },
            [](initial_def_PDE_vars &self, bool value) { self.PCpars_m.shift_G2 = value; },
            "photon-conversion: shift G2")
        .def_property("conversion_sig",
            [](const initial_def_PDE_vars &self) { return self.PCpars_m.sig; },
            [](initial_def_PDE_vars &self, double value) { self.PCpars_m.sig = value; },
            "photon-conversion: sig")
        .def_property("conversion_zcon",
            [](const initial_def_PDE_vars &self) { return self.PCpars.zcon; },
            [](initial_def_PDE_vars &self, double value) { self.PCpars.zcon = value; },
            "photon-conversion: zcon")

        .def(py::init([](const py::kwargs& kwargs) {
            auto self = std::make_unique<initial_def_PDE_vars>();
            // Defaults come from initial_def_PDE_vars() in define_PDE.h.
            // Only explicitly supplied Python keywords override them below.

            //PARAMETERIZED CONSTRUCTION
            for (auto item : kwargs)
            {
                string par = item.first.cast<string>();
                
                if(par=="heating_mode")
                    self->heating_mode = item.second.cast<int>();

                else if(par=="include_Hubble")
                    self->include_Hubble = item.second.cast<int>();
                else if(par=="emission_mode")
                    self->emission_mode = item.second.cast<int>();
                else if(par=="exclude_CMB")
                    self->exclude_CMB = item.second.cast<int>();
                else if(par=="include_Lyc_absorption")
                    self->include_Lyc_absorption = item.second.cast<int>();
                else if(par=="evolve_Xe")
                    self->evolve_Xe = item.second.cast<int>();
                else if(par=="include_collisions")
                    self->include_collisions = item.second.cast<int>();
                else if(par=="branching_ratios")
                    self->branching_ratios = item.second.cast<string>();
                else if(par=="solve_Idc_integral")
                    self->solve_Idc_integral = item.second.cast<int>();

                else if(par=="include_photon_injection_decay")
                    self->include_photon_injection_decay = item.second.cast<bool>();
                else if(par=="HFdens")
                    self->HFdens = item.second.cast<int>();
                else if(par=="pi_energy_norm")
                    self->pi_energy_norm = item.second.cast<int>();
                else if(par=="zlate")
                    self->zlate = item.second.cast<double>();

                else if(par=="include_Atomic_Source_term")
                    self->include_Atomic_Source_term = item.second.cast<int>();
                else if(par=="nptsx")
                    self->nptsx = item.second.cast<int>();
                else if(par=="nShells")
                    self->nShells = item.second.cast<int>();
                else if(par=="bb_trans")
                    self->bb_trans = item.second.cast<int>();
                else if(par=="fb_trans")
                    self->fb_trans = item.second.cast<int>();
                else if(par=="include_HeII")
                    self->include_HeII = item.second.cast<int>();

                else if(par=="f_ann")
                    self->f_ann = item.second.cast<double>();

                else if(par=="f_X")
                    self->f_X = item.second.cast<double>();
                else if(par=="z_X")
                    self->z_X = item.second.cast<double>();
                else if(par=="include_hubble_change")
                    self->include_hubble_change = item.second.cast<int>();
                else if(par=="Drho_rho")
                    self->Drho_rho = item.second.cast<double>();

                else if(par=="f_h")
                    self->f_h = item.second.cast<double>();
                else if(par=="z_h")
                    self->z_h = item.second.cast<double>();
                else if(par=="variable")
                    self->variable_h = item.second.cast<string>();

                else if(par=="A0")
                    self->A0 = item.second.cast<double>();
                else if(par=="k0")
                    self->k0 = item.second.cast<double>();
                else if(par=="nS")
                    self->nS = item.second.cast<double>();
                else if(par=="nrun")
                    self->nrun = item.second.cast<double>();
                else if(par=="treatment")
                    self->treatment = item.second.cast<string>();

                else if(par=="heating_file_name")
                    self->heating_file_name = item.second.cast<string>();

                else if(par=="mu_in")
                    self->mu_in = item.second.cast<double>();

                else if(par=="xinj")
                    self->xinj = item.second.cast<double>();
                else if(par=="DN_N")
                    self->DN_N = item.second.cast<double>();

                // --- Photon injection from decay (PIpars) ---
                else if(par=="f_dec")
                    self->PIpars.f_dec = item.second.cast<double>();
                else if(par=="DN_N_dec")
                    self->PIpars.DN_N = item.second.cast<double>();
                else if(par=="Drho_rho_dec")
                    self->PIpars.Drho_rho = item.second.cast<double>();
                else if(par=="x_dec")
                    self->PIpars.x_dec = item.second.cast<double>();
                else if(par=="Gamma_dec")
                    self->PIpars.Gamma_dec = item.second.cast<double>();
                else if(par=="sig_dec")
                    self->PIpars.sig_dec = item.second.cast<double>();
                else if(par=="stimulated")
                    self->PIpars.stim = item.second.cast<bool>();
                // --- Soft photon emission (SEpars) ---
                else if(par=="soft_model")
                    self->SEpars.model = item.second.cast<string>();
                else if(par=="soft_emission_model")
                    self->SEpars.emission_model = item.second.cast<string>();
                else if(par=="soft_fdm")
                    self->SEpars.fdm = item.second.cast<double>();
                else if(par=="soft_Drho_rho")
                    self->SEpars.Drho_rho = item.second.cast<double>();
                else if(par=="soft_xinj")
                    self->SEpars.xinj = item.second.cast<double>();
                else if(par=="soft_Gamma_inj")
                    self->SEpars.Gamma_inj = item.second.cast<double>();
                else if(par=="soft_eps_soft")
                    self->SEpars.eps_soft = item.second.cast<double>();
                else if(par=="soft_gamma")
                    self->SEpars.gamma = item.second.cast<double>();
                else if(par=="soft_ion_exc_heat")
                    self->SEpars.ion_exc_heat = item.second.cast<bool>();
                else if(par=="soft_power")
                    self->SEpars.power = item.second.cast<double>();
                else if(par=="soft_zinj")
                    self->SEpars.zinj = item.second.cast<double>();
                // --- Cosmic strings (CSpars) ---
                else if(par=="cs_Gmu")
                    self->CSpars.Gmu = item.second.cast<double>();
                else if(par=="cs_cur")
                    self->CSpars.cur = item.second.cast<double>();
                else if(par=="cs_alpha")
                    self->CSpars.alpha = item.second.cast<double>();
                else if(par=="cs_beta")
                    self->CSpars.beta = item.second.cast<double>();
                else if(par=="cs_gamma_grav")
                    self->CSpars.gamma_grav = item.second.cast<double>();
                else if(par=="cs_gamma_gamma")
                    self->CSpars.gamma_gamma = item.second.cast<double>();
                else if(par=="cs_add_matter_CS")
                    self->CSpars.add_matter_CS = item.second.cast<bool>();
                else if(par=="cs_ion_exc_heat")
                    self->CSpars.ion_exc_heat = item.second.cast<bool>();
                // --- Photon conversion (PCpars and PCpars_m) ---
                else if(par=="conversion_case")
                    self->PCpars.con_case = self->PCpars_m.con_case = item.second.cast<string>();
                else if(par=="conversion_m_X")
                    self->PCpars.m_X = self->PCpars_m.m_X = item.second.cast<double>();
                else if(par=="conversion_eps_X")
                    self->PCpars.eps_X = self->PCpars_m.eps_X = item.second.cast<double>();
                else if(par=="conversion_gamma_X")
                    self->PCpars.gamma_X = self->PCpars_m.gamma_X = item.second.cast<double>();
                else if(par=="conversion_verbosity")
                    self->PCpars.verbosity = self->PCpars_m.verbosity = item.second.cast<int>();
                else if(par=="conversion_zcon_crit")
                    self->PCpars_m.zcon_crit = item.second.cast<double>();
                else if(par=="conversion_shift_G2")
                    self->PCpars_m.shift_G2 = item.second.cast<bool>();
                else if(par=="conversion_sig")
                    self->PCpars_m.sig = item.second.cast<double>();
                else if(par=="conversion_zcon")
                    self->PCpars.zcon = item.second.cast<double>();

                else
                     throw invalid_argument("HeatingParameters() got an unexpected keyword argument '"+par+"'");
            }
            return self.release();
            }))

        .def(py::init(
            [](const initial_def_PDE_vars &self) {
                return new initial_def_PDE_vars(self);
            }))

        .def("__repr__",
            [](const initial_def_PDE_vars &self) {
                ostringstream str;
                str << "<cosmotherm.HeatingParameters object at " << &self << ">";
                return str.str();
            })
        
        .def("__str__",
            [](const initial_def_PDE_vars &self) {
                ostringstream str;
                str << "<cosmotherm.HeatingParameters object at " << &self << ">: ";
                str << "{'heating_mode' = " << self.heating_mode << "; ";
                str << "Common parameters: ";
                str << "'include_Hubble' = " << self.include_Hubble << ", ";
                str << "'emission_mode' = " << self.emission_mode << ", ";
                str << "'exclude_CMB' = " << self.exclude_CMB << ", ";
                str << "'include_Lyc_absorption' = " << self.include_Lyc_absorption << ", ";
                str << "'evolve_Xe' = " << self.evolve_Xe << ", ";
                str << "'include_collisions' = " << self.include_collisions << ", ";
                str << "'branching_ratios' = '" << self.branching_ratios << "', ";
                str << "'zlate' = " << self.zlate << ", ";
                str << "'include_photon_injection_decay' = " << self.include_photon_injection_decay << ", ";
                str << "'HFdens' = " << self.HFdens << ", ";
                str << "'pi_energy_norm' = " << self.pi_energy_norm << ", ";
                str << "'solve_Idc_integral' = " << self.solve_Idc_integral << "; ";
                str << "Atomic source parameters: ";
                str << "'include_Atomic_Source_term' = " << self.include_Atomic_Source_term << ", ";
                str << "'nptsx' = " << self.nptsx << ", ";
                str << "'nShells' = " << self.nShells << ", ";
                str << "'bb_trans' = " << self.bb_trans << ", ";
                str << "'fb_trans' = " << self.fb_trans << ", ";
                str << "'include_HeII' = " << self.include_HeII << "; ";
                str << "Mode #1 parameters: ";
                str << "'f_ann' = " << self.f_ann << "; ";
                str << "Mode #2 parameters: ";
                str << "'f_X' = " << self.f_X << ", ";
                str << "'z_X' = " << self.z_X << ", ";
                str << "'include_hubble_change' = " << self.include_hubble_change << ", ";
                str << "'Drho_rho' = " << self.Drho_rho << "; ";
                str << "Mode #3 parameters: ";
                str << "'f_h' = " << self.f_h << ", ";
                str << "'z_h' = " << self.z_h << ", ";
                str << "'variable' = '" << self.variable_h << "'; ";
                str << "Mode #4: ";
                str << "'A0' = " << self.A0 << ", ";
                str << "'k0' = " << self.k0 << ", ";
                str << "'nS' = " << self.nS << ", ";
                str << "'nrun' = " << self.nrun << ", ";
                str << "'treatment' = '" << self.treatment << "'; ";
                str << "Mode #5 parameters: ";
                str << "'heating_file_name' = '" << self.heating_file_name << "'; ";
                str << "Mode #6 parameters: ";
                str << "'mu_in' = " << self.mu_in << "; ";
                str << "Mode #7 parameters: ";
                str << "'xinj' = " << self.xinj << ", ";
                str << "'DN_N' = " << self.DN_N << "; ";
                str << "'f_dec' = " << self.PIpars.f_dec << "; ";
                str << "'DN_N_dec' = " << self.PIpars.DN_N << "; ";
                str << "'Drho_rho_dec' = " << self.PIpars.Drho_rho << "; ";
                str << "'x_dec' = " << self.PIpars.x_dec << "; ";
                str << "'Gamma_dec' = " << self.PIpars.Gamma_dec << "; ";
                str << "'sig_dec' = " << self.PIpars.sig_dec << "; ";
                str << "'stimulated' = " << self.PIpars.stim << "; ";
                str << "'soft_model' = " << self.SEpars.model << "; ";
                str << "'soft_emission_model' = " << self.SEpars.emission_model << "; ";
                str << "'soft_fdm' = " << self.SEpars.fdm << "; ";
                str << "'soft_Drho_rho' = " << self.SEpars.Drho_rho << "; ";
                str << "'soft_xinj' = " << self.SEpars.xinj << "; ";
                str << "'soft_Gamma_inj' = " << self.SEpars.Gamma_inj << "; ";
                str << "'soft_eps_soft' = " << self.SEpars.eps_soft << "; ";
                str << "'soft_gamma' = " << self.SEpars.gamma << "; ";
                str << "'soft_ion_exc_heat' = " << self.SEpars.ion_exc_heat << "; ";
                str << "'soft_power' = " << self.SEpars.power << "; ";
                str << "'soft_zinj' = " << self.SEpars.zinj << "; ";
                str << "'cs_Gmu' = " << self.CSpars.Gmu << "; ";
                str << "'cs_cur' = " << self.CSpars.cur << "; ";
                str << "'cs_alpha' = " << self.CSpars.alpha << "; ";
                str << "'cs_beta' = " << self.CSpars.beta << "; ";
                str << "'cs_gamma_grav' = " << self.CSpars.gamma_grav << "; ";
                str << "'cs_gamma_gamma' = " << self.CSpars.gamma_gamma << "; ";
                str << "'cs_add_matter_CS' = " << self.CSpars.add_matter_CS << "; ";
                str << "'cs_ion_exc_heat' = " << self.CSpars.ion_exc_heat << "; ";
                str << "'conversion_case' = " << self.PCpars.con_case << "; ";
                str << "'conversion_m_X' = " << self.PCpars.m_X << "; ";
                str << "'conversion_eps_X' = " << self.PCpars.eps_X << "; ";
                str << "'conversion_gamma_X' = " << self.PCpars.gamma_X << "; ";
                str << "'conversion_verbosity' = " << self.PCpars.verbosity << "; ";
                str << "'conversion_zcon_crit' = " << self.PCpars_m.zcon_crit << "; ";
                str << "'conversion_shift_G2' = " << self.PCpars_m.shift_G2 << "; ";
                str << "'conversion_sig' = " << self.PCpars_m.sig << "; ";
                str << "'conversion_zcon' = " << self.PCpars.zcon << "; ";
                str << "}";
                return str.str();
            });

}

bool py_does_file_exist(const string& filename)
{
    ifstream infile(filename);
    return infile.good();
}

//###############################################################
// Runfile reader: reuse native C++ parameter conversion
//###############################################################
py::dict py_read_parameter_file(string filename)
{
    if(!py_does_file_exist(filename)) throw runtime_error("No such file or directory: "+filename);
    file_content pfc;
    parser_read_file(filename, pfc, 0);

    // Check unsupported driver modes before the native reader changes global state.
    bool found;
    string sval = "default";
    parser_read(pfc, "runmode", sval, found, 0);
    if(sval != "default")
        throw invalid_argument("Python currently supports the default runmode only (heating modes 0-10).");
    int ival = 0;
    parser_read(pfc, "Model 21cm signal", ival, found, 0);
    const bool model_21cm = (ival != 0);
    ival = 0;
    parser_read(pfc, "Reionization model", ival, found, 0);
    if(ival < 0 || ival > 5)
        throw invalid_argument("Python currently supports reionization models 0-5.");

    if(model_21cm && (ival==1 || ival==2))
        throw invalid_argument("21cm signal modelling is incompatible with reionization models 1 and 2.");

    // These native reader errors call exit(); report them as Python exceptions instead.
    sval = "PDE";
    parser_read(pfc, "solver selection", sval, found, 0);
    if(sval != "PDE" && sval != "PDE-non-linear" && sval != "exact" && sval != "exact-Msc")
        throw invalid_argument("Invalid solver selection.");
    sval = "single";
    parser_read(pfc, "solver setup", sval, found, 0);
    if(sval != "single") throw invalid_argument("Python supports single solver setup only.");
    ival = 0;
    parser_read(pfc, "Heating mode", ival, found, 0);
    if(ival < 0 || ival > 10) throw invalid_argument("Heating mode must be between 0 and 10.");
    double dval = 3.0;
    if(ival == 8)
    {
        parser_read(pfc, "soft emission: gamma", dval, found, 0);
        if(dval >= 4.0) throw invalid_argument("Soft emission gamma must be less than 4.");
    }

    // Reuse the conversion called by read_startup_data_parser. Override file output
    // in memory so reading a runfile from Python does not create directories.
    int output_level = -1; // Python default when the runfile omits "write output".
    parser_read(pfc, "write output", output_level, found, 0);
    pfc.lines.push_back("write output = -1");
    pfc.lines.push_back("show video = 0");
    pfc.lines.push_back("verbosity level CosmoTherm = -1");
    Parameters_from_initfile parameters;
    parameters.verbosity = -1;
    convert_entries(pfc, parameters, false);
    // Preserve the requested level for the solve, without writing during reading.
    parameters.SPDE_pars.write_outputs = output_level;
    auto &HeatingPars = parameters.SPDE_pars.def_PDE_vars;

    parser_free(pfc);
    py::dict result;
    result["solver_parameters"] = parameters.SPDE_pars;
    result["cosmology_parameters"] = py_CosmologyParameters(parameters.cosm_pars, parameters.P21cm);
    result["heating_parameters"] = HeatingPars;
    return result;
}
