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

void bind_input_classes(py::module_ &m)
{
    //###############################################################
    // Solver parameters
    //###############################################################

    py::class_<inputs_Solve_PDE>(m, "SolverParameters", "Class to store solver parameters")
        .def_readwrite("solver", &inputs_Solve_PDE::solver, "Solver type: 'exact', 'exact-Msc', 'PDE', 'PDE-non-linear'")
        .def_readwrite("xmin", &inputs_Solve_PDE::xmin, "Lower frequency limit")    
        .def_readwrite("xmax", &inputs_Solve_PDE::xmax, "Upper frequency limit")
        .def_readwrite("npts", &inputs_Solve_PDE::npts, "Number of frequency points (recommended >2000)")
        .def_readwrite("zs", &inputs_Solve_PDE::zs, "Upper redshift limit") 
        .def_readwrite("ze", &inputs_Solve_PDE::ze, "Lower redshift limit") 
        .def_readwrite("zlate", &inputs_Solve_PDE::zlate, "Redshift below which only sources are integrated")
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
            inputs_Solve_PDE* self = new inputs_Solve_PDE();
            // Defaults come from inputs_Solve_PDE() and its nested
            // Solver_Run_parameters constructor in Solve_PDE.h.
            // Only explicitly supplied Python keywords override them below.
            //PARAMETERIZED CONSTRUCTION
            for (auto item : kwargs)
            {
                string par = item.first.cast<string>();
                if(par=="solver")
                    self->solver = item.second.cast<string>();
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
                else if(par=="do_fine_start")
                    self->RP.do_fine_start = item.second.cast<int>();
                else if(par=="overshoot")
                    self->RP.overshoot = item.second.cast<int>();
                else
                     throw invalid_argument("SolverParameters() got an unexpected keyword argument '"+par+"'");
            }
            return self;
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
                str << "'xmin' = " << self.xmin << ", ";
                str << "'xmax' = " << self.xmax << ", ";
                str << "'npts' = " << self.npts << ", ";
                str << "'zs' = " << self.zs << ", ";
                str << "'ze' = " << self.ze << ", ";
                str << "'zlate' = " << self.zlate << ", ";
                str << "'do_temperature_shift' = " << self.RP.do_temperature_shift << ", ";
                str << "'eps_thresh' = " << self.RP.eps_thresh << ", ";
                str << "'do_fine_start' = " << self.RP.do_fine_start << ", ";
                str << "'overshoot' = " << self.RP.overshoot << "}";
                return str.str();
            });

    //###############################################################
    // Cosmology parameters
    //###############################################################

    py::class_<Cosmos_parameters>(m, "CosmologyParameters", "Class to store cosmology parameters")
        .def_readwrite("T0", &Cosmos_parameters::T0, "Present day CMB temperature in K")
        .def_readwrite("Omega_m", &Cosmos_parameters::Omega_m, "Total matter density")
        .def_readwrite("Omega_b", &Cosmos_parameters::Omega_b, "Baryon density")
        .def_readwrite("Omega_k", &Cosmos_parameters::Omega_k, "Curvature density")
        .def_readwrite("Omega_L", &Cosmos_parameters::Omega_L, "Dark energy density")
        .def_readwrite("h100", &Cosmos_parameters::h100, "Hubble constant in units of 100 km/s/Mpc")
        .def_readwrite("Yp", &Cosmos_parameters::Yp, "Primordial helium mass fraction")
        .def_readwrite("Nnu", &Cosmos_parameters::Nnu, "Effective number of relativistic species")
        .def_property("reion_model",
            [](Cosmos_parameters& self) -> const int& 
            {
                return self.Rec.reion_model;
            },
            [](Cosmos_parameters& self, const int& value)
            {
                self.Rec.reion_model = value;
            },
             "Reionization model (0 to 2)")

        .def(py::init([](const py::kwargs& kwargs) {
            Cosmos_parameters* self = new Cosmos_parameters();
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
                else if(par=="reion_model")
                    self->Rec.reion_model = item.second.cast<int>();
                else
                     throw invalid_argument("CosmologyParameters() got an unexpected keyword argument '"+par+"'");
            }
            return self;
            }))
            
        .def(py::init(
            [](const Cosmos_parameters &self) {
                return new Cosmos_parameters(self);
            }))

        .def("__repr__",
            [](const Cosmos_parameters &self) {
                ostringstream str;
                str << "<cosmotherm.CosmologyParameters object at " << &self << ">";
                return str.str();
            })

        .def("__str__",
            [](const Cosmos_parameters &self) {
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
                str << "'reion_model' = " << self.Rec.reion_model << "}";
                return str.str();
            });

    //###############################################################
    // Photon injection parameters (PIpars)
    //###############################################################
    py::class_<Photon_Injection_pars>(m, "PhotonInjectionParameters")
        .def(py::init<>())
        .def_readwrite("f_dec", &Photon_Injection_pars::f_dec)
        .def_readwrite("x_dec", &Photon_Injection_pars::x_dec);

    //###############################################################
    // Heating parameters
    //###############################################################

    py::class_<initial_def_PDE_vars>(m, "HeatingParameters", "Class to store heating parameters")
        //HEATING MODE
        .def_readwrite("heating_mode", &initial_def_PDE_vars::heating_mode, "Heating modes or mechanisms (0 to 7)")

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
        .def_readwrite("include_photon_injection_decay", &initial_def_PDE_vars::include_photon_injection_decay, "Enable photon injection from decay (Python solver setup is not yet supported)")
        .def_readwrite("HFdens", &initial_def_PDE_vars::HFdens, "Photon-injection HFdens control; requires photon injection from decay")
        .def_readwrite("pi_energy_norm", &initial_def_PDE_vars::pi_energy_norm, "Photon-injection energy normalization: 0 simple, 1 Jens estimate, 2 global energetics")

        //ATOMIC SOURCES PARAMETERS
        .def_readwrite("include_Atomic_Source_term", &initial_def_PDE_vars::include_Atomic_Source_term, "Switch to include atomic emission terms")
        .def_readwrite("nptsx", &initial_def_PDE_vars::nptsx, "Atomic frequency points")
        .def_readwrite("nShells", &initial_def_PDE_vars::nShells, "Number of shells")
        .def_readwrite("bb_trans", &initial_def_PDE_vars::bb_trans, "Switch to include bound-bound transitions")
        .def_readwrite("fb_trans", &initial_def_PDE_vars::fb_trans, "Switch to include free-bound transitions")
        .def_readwrite("include_HeII", &initial_def_PDE_vars::include_HeII, "Switch to include helium II")

        //Heating mode 1
        .def_readwrite("f_ann", &initial_def_PDE_vars::f_ann, "Annihilation efficiency as in CS2012")

        //Heating mode 2
        .def_readwrite("f_X", &initial_def_PDE_vars::f_X, "Decay efficiency as in CS2012")
        .def_readwrite("z_X", &initial_def_PDE_vars::z_X, "Lifetime of particle by Gamma_X=1/t(z_X)")
        .def_readwrite("include_hubble_change", &initial_def_PDE_vars::include_hubble_change, "Switch to include effect on Hubble")
        .def_readwrite("Drho_rho", &initial_def_PDE_vars::Drho_rho, "Total Drho/rho [f_X ignored]")

        //Heating mode 3
        .def_readwrite("f_h", &initial_def_PDE_vars::f_h, "Total energy release efficiency")
        .def_readwrite("z_h", &initial_def_PDE_vars::z_h, "Heating redshift")     
        .def_readwrite("variable", &initial_def_PDE_vars::variable_h, "'time': delta in t; 'redshift': delta in z")

        //Heating mode 4
        .def_readwrite("A0", &initial_def_PDE_vars::A0, "Amplitude of scalar perturbation")
        .def_readwrite("k0", &initial_def_PDE_vars::k0, "Pivot scale")     
        .def_readwrite("nS", &initial_def_PDE_vars::nS, "Spectral index")
        .def_readwrite("nrun", &initial_def_PDE_vars::nrun, "Running of spectral index")
        .def_readwrite("treatment", &initial_def_PDE_vars::treatment, "'CKS': CKS2012 approximation; 'Hu' : Hu et al. 1996")

        //Heating mode 5
        .def_readwrite("heating_file_name", &initial_def_PDE_vars::heating_file_name, "File for external heating rate")

        //Heating mode 6        
        .def_readwrite("mu_in", &initial_def_PDE_vars::mu_in, "Mu-parameter for constant initialization with mu")

        //Heating mode 7
        .def_readwrite("xinj", &initial_def_PDE_vars::xinj, "Injection frequency x = h nu_inj/k Tz")
        .def_readwrite("DN_N", &initial_def_PDE_vars::DN_N, "Total DN/N")

        // Flat Python properties for the nested C++ physics settings.
        // Prefixes distinguish independent parameters with the same C++ name.
        // Conversion settings shared by PCpars and PCpars_m must stay synchronized.
        // Internal caches and derived values are not inputs. In particular, PCpars
        // recomputes DN_N and Drho_rho in set_params(), despite their header label.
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
            initial_def_PDE_vars* self = new initial_def_PDE_vars();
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
            return self;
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

py::dict py_read_parameter_file(string filename)
{

    //###############################################################
    // Main parameter classes
    //###############################################################

    initial_def_PDE_vars HeatingPars;
    inputs_Solve_PDE SolverPars;
    Cosmos_parameters CosmoPars;

    //###############################################################
    // Local variables
    //###############################################################

    bool found;
    int ival;
    double dval;
    string sval;

    // Read file
    if(!py_does_file_exist(filename)) throw runtime_error("No such file or directory: "+filename);
    file_content pfc;
    parser_read_file(filename, pfc, 0);

    //###############################################################
    // Run mode check!!
    //###############################################################

    parser_read(pfc, "runmode", sval, found, 0);
    if(found)
        if(sval!="default")
            throw invalid_argument("The code currently only supports \"default\" runmode. Please make sure this is entered correctly!");

    //###############################################################
    // COSMOLOGY PARAMETERS
    //###############################################################

    parser_read(pfc, "T0", dval, found, 0);
    if(found) CosmoPars.T0=dval;

    parser_read(pfc, "Omega_m", dval, found, 0);
    if(found) CosmoPars.Omega_m=dval;

    parser_read(pfc, "Omega_b", dval, found, 0);
    if(found) CosmoPars.Omega_b=dval;

    parser_read(pfc, "Omega_L", dval, found, 0);
    if(found) CosmoPars.Omega_L=dval;

    parser_read(pfc, "Omega_k", dval, found, 0);
    if(found) CosmoPars.Omega_k=dval;

    parser_read(pfc, "h100", dval, found, 0);
    if(found) CosmoPars.h100=dval;

    parser_read(pfc, "Yp", dval, found, 0);
    if(found) CosmoPars.Yp=dval;

    parser_read(pfc, "N_eff", dval, found, 0);
    if(found) CosmoPars.Nnu=dval;

    parser_read(pfc, "Reionization model", ival, found, 0);
    if(found) CosmoPars.Rec.reion_model=ival;

    //###############################################################
    // SOLVER PARAMETERS
    //###############################################################

    parser_read(pfc, "solver selection", sval, found, 0);
    if(found) SolverPars.solver=sval;

    parser_read(pfc, "xmin", dval, found, 0);
    if(found) SolverPars.xmin=dval;

    parser_read(pfc, "xmax", dval, found, 0);
    if(found) SolverPars.xmax=dval;

    parser_read(pfc, "npts", ival, found, 0);
    if(found) SolverPars.npts=ival;

    parser_read(pfc, "zstart", dval, found, 0);
    if(found) SolverPars.zs=dval;

    parser_read(pfc, "zend", dval, found, 0);
    if(found) SolverPars.ze=dval;

    parser_read(pfc, "zlate", dval, found, 0);
    if(found) SolverPars.zlate=HeatingPars.zlate=dval;

    parser_read(pfc, "solver do T shift", ival, found, 0);
    if(found) SolverPars.RP.do_temperature_shift=ival;

    parser_read(pfc, "solver T shift eps T", dval, found, 0);
    if(found) SolverPars.RP.eps_thresh=dval;

    parser_read(pfc, "solver careful initial part", ival, found, 0);
    if(found) SolverPars.RP.do_fine_start=ival;

    parser_read(pfc, "solver overshooting", ival, found, 0);
    if(found) SolverPars.RP.overshoot=ival;

    //###############################################################
    // HEATING PARAMETERS
    //###############################################################

    parser_read(pfc, "Heating mode", ival, found, 0);
    if(found) HeatingPars.heating_mode=ival;

    // COMMON PARAMETERS ############################################

    parser_read(pfc, "include Hubble cooling", ival, found, 0);
    if(found) HeatingPars.include_Hubble=ival;

    parser_read(pfc, "emission/absorption mode", ival, found, 0);
    if(found) HeatingPars.emission_mode=ival;

    parser_read(pfc, "switch off CMB background", ival, found, 0);
    if(found) HeatingPars.exclude_CMB=ival;

    parser_read(pfc, "include Lyc absorption", ival, found, 0);
    if(found) HeatingPars.include_Lyc_absorption=ival;

    parser_read(pfc, "evolve Xe", ival, found, 0);
    if(found) HeatingPars.evolve_Xe=(bool)ival;

    parser_read(pfc, "include collisions", ival, found, 0);
    if(found) HeatingPars.include_collisions=ival;

    parser_read(pfc, "branching ratios", sval, found, 0);
    if(found) HeatingPars.branching_ratios=sval;

    parser_read(pfc, "solve DC emission integral", ival, found, 0);
    if(found) HeatingPars.solve_Idc_integral=ival;

    parser_read(pfc, "include photon injection from decaying particle", ival, found, 0);
    if(found) HeatingPars.include_photon_injection_decay=ival;

    if(HeatingPars.include_photon_injection_decay)
    {
        parser_read(pfc, "photon injection: f_dec", dval, found, 0);
        if(found) HeatingPars.PIpars.f_dec=dval;

        if(HeatingPars.PIpars.f_dec==0.0)
        {
            parser_read(pfc, "photon injection: DN_N_dec", dval, found, 0);
            if(found) HeatingPars.PIpars.DN_N=dval;

            if(HeatingPars.PIpars.DN_N==0.0)
            {
                parser_read(pfc, "photon injection: Drho_rho_dec", dval, found, 0);
                if(found) HeatingPars.PIpars.Drho_rho=dval;
            }
        }

        parser_read(pfc, "photon injection: x_dec", dval, found, 0);
        if(found) HeatingPars.PIpars.x_dec=dval;

        parser_read(pfc, "photon injection: mX_dec_in_eV", dval, found, 0);
        if(found) HeatingPars.PIpars.x_dec=dval/(2.0*CosmoPars.T0*const_kB/const_e);

        parser_read(pfc, "photon injection: Gamma_dec", dval, found, 0);
        if(found) HeatingPars.PIpars.Gamma_dec=dval;

        parser_read(pfc, "photon injection: sig_dec", dval, found, 0);
        if(found) HeatingPars.PIpars.sig_dec=dval;

        parser_read(pfc, "photon injection: HFdens", ival, found, 0);
        if(found) HeatingPars.HFdens=ival;

        parser_read(pfc, "photon injection: energy norm", ival, found, 0);
        if(found) HeatingPars.pi_energy_norm=ival;

        parser_read(pfc, "photon injection: stimulated", ival, found, 0);
        if(found) HeatingPars.PIpars.stim=(bool)ival;
    }

    // ATOMIC TRANSITION PARAMETERS #################################

    parser_read(pfc, "atomic trans: include Atomic emission terms", ival, found, 0);
    if(!found) parser_read(pfc, "include Atomic emission terms", ival, found, 0);
    if(found) HeatingPars.include_Atomic_Source_term=ival;

    if(HeatingPars.include_Atomic_Source_term)
    {
        parser_read(pfc, "atomic trans: Atomic frequency points", ival, found, 0);
        if(!found) parser_read(pfc, "Atomic frequency points", ival, found, 0);
        if(found) HeatingPars.nptsx=ival;

        parser_read(pfc, "atomic trans: number of Shells", ival, found, 0);
        if(!found) parser_read(pfc, "number of Shells", ival, found, 0);
        if(found) HeatingPars.nShells=ival;

        parser_read(pfc, "atomic trans: include bound-bound transitions", ival, found, 0);
        if(!found) parser_read(pfc, "include bound-bound transitions", ival, found, 0);
        if(found) HeatingPars.bb_trans=ival;

        parser_read(pfc, "atomic trans: include free-bound transitions", ival, found, 0);
        if(!found) parser_read(pfc, "include free-bound transitions", ival, found, 0);
        if(found) HeatingPars.fb_trans=ival;

        parser_read(pfc, "Atomic Trans: include helium II", ival, found, 0);
        if(!found) parser_read(pfc, "include helium II", ival, found, 0);
        if(found) HeatingPars.include_HeII=ival;
    }

    // HEATING MODE 1 PARAMETERS ####################################
    // annihilating particle cases

    if(true)
    {
        parser_read(pfc, "f_ann", dval, found, 0);
        if(found) HeatingPars.f_ann=dval;
    }

    // HEATING MODE 2 PARAMETERS ####################################
    // decaying particle cases

    if(true)
    {
        parser_read(pfc, "f_X", dval, found, 0);
        if(found) HeatingPars.f_X=dval;

        parser_read(pfc, "z_X", dval, found, 0);
        if(found) HeatingPars.z_X=dval;

        parser_read(pfc, "decay: include Hubble change", ival, found, 0);
        if(found) HeatingPars.include_hubble_change=ival;

        parser_read(pfc, "decay: Drho/rho_CMB", dval, found, 0);
        if(found)
        {
            HeatingPars.f_X=HeatingPars.z_X;
            HeatingPars.Drho_rho=dval;
        }
        else
        {
            parser_read(pfc, "decay: Drho/rho_initial", dval, found, 0);
            if(found)
            {
                HeatingPars.f_X=HeatingPars.z_X;
                HeatingPars.Drho_rho=dval/(1.0+dval);
            }
        }
    }

    // HEATING MODE 3 PARAMETERS ####################################
    // delta-function energy release around heating redshift z_h (in time)

    if(true)
    {
        parser_read(pfc, "f_h", dval, found, 0);
        if(found) HeatingPars.f_h=dval;

        parser_read(pfc, "z_h", dval, found, 0);
        if(found) HeatingPars.z_h=dval;

        parser_read(pfc, "delta: variable", sval, found, 0);
        if(found) HeatingPars.variable_h=sval;
    }

    // HEATING MODE 4 PARAMETERS ####################################
    // acoustic heating cases using approximations

    if(true)
    {
        parser_read(pfc, "amplitude of scalar perturbation A0", dval, found, 0);
        if(found) HeatingPars.A0=dval;

        parser_read(pfc, "pivot scale k0", dval, found, 0);
        if(found) HeatingPars.k0=dval;

        parser_read(pfc, "spectral index nS", dval, found, 0);
        if(found) HeatingPars.nS=dval;

        parser_read(pfc, "running of spectral index nrun", dval, found, 0);
        if(found) HeatingPars.nrun=dval;

        parser_read(pfc, "treatment", sval, found, 0);
        if(found) HeatingPars.treatment=sval;
    }

    // HEATING MODE 5 PARAMETERS ####################################
    // file for external heating rate

    if(true)
    {
        parser_read(pfc, "file with heating rate", sval, found, 0);
        if(found) HeatingPars.heating_file_name=sval;
    }

    // HEATING MODE 6 PARAMETERS ####################################
    // constant initialization for mu

    if(true)
    {
        parser_read(pfc, "initial mu-parameter", dval, found, 0);
        if(found) HeatingPars.mu_in=dval;
    }

    // HEATING MODE 7 PARAMETERS ####################################
    // photon injection problems

    if(true)
    {
        parser_read(pfc, "injection frequency xinj", dval, found, 0);
        if(found) HeatingPars.xinj=dval;

        parser_read(pfc, "fractional DN/N around xinj", dval, found, 0);
        if(found) HeatingPars.DN_N=dval;
    }

    // Modes 8-10 use the same keys and precedence as the native reader.
    if(HeatingPars.heating_mode==8)
    {
        parser_read(pfc, "soft emission: model", sval, found, 0);
        if(found) HeatingPars.SEpars.model=sval;

        parser_read(pfc, "soft emission: emission model", sval, found, 0);
        if(found) HeatingPars.SEpars.emission_model=sval;

        parser_read(pfc, "soft emission: cutoff frequency xinj0", dval, found, 0);
        if(found) HeatingPars.SEpars.xinj=dval;

        parser_read(pfc, "soft emission: fdm", dval, found, 0);
        if(found) HeatingPars.SEpars.fdm=dval;

        if(HeatingPars.SEpars.fdm<=0.0)
        {
            parser_read(pfc, "soft emission: Drho_rho", dval, found, 0);
            if(found) HeatingPars.SEpars.Drho_rho=dval;
        }

        parser_read(pfc, "soft emission: eps_soft", dval, found, 0);
        if(found) HeatingPars.SEpars.eps_soft=dval;

        parser_read(pfc, "soft emission: gamma", dval, found, 0);
        if(found) HeatingPars.SEpars.gamma=dval;

        parser_read(pfc, "soft emission: ion-exc-heat", ival, found, 0);
        if(found) HeatingPars.SEpars.ion_exc_heat=ival;

        if(HeatingPars.SEpars.gamma>=4.0)
            throw invalid_argument("Soft emission gamma must be less than 4.");

        if(HeatingPars.SEpars.model=="decay")
        {
            parser_read(pfc, "soft emission: Gamma_inj", dval, found, 0);
            if(found) HeatingPars.SEpars.Gamma_inj=dval;
        }

        if(HeatingPars.SEpars.model=="power")
        {
            parser_read(pfc, "soft emission: f(z) power-law index", dval, found, 0);
            if(found) HeatingPars.SEpars.power=dval;
        }

        if(HeatingPars.SEpars.model=="single")
        {
            parser_read(pfc, "soft emission: f(z) zinj", dval, found, 0);
            if(found)
            {
                HeatingPars.SEpars.zinj=dval;
                HeatingPars.z_h=dval; // to make the energy integrals more accurate
                HeatingPars.f_h=HeatingPars.SEpars.Drho_rho;
            }
        }

        if(HeatingPars.SEpars.emission_model=="M2") HeatingPars.SEpars.xinj=1.0;
    }

    //-----------------------------------------------------------------------------------------
    // Cosmic string
    //-----------------------------------------------------------------------------------------
    if(HeatingPars.heating_mode==9)
    {
        parser_read(pfc, "cosmic-string: Gmu", dval, found, 0);
        if(found) HeatingPars.CSpars.Gmu=dval;

        parser_read(pfc, "cosmic-string: cur", dval, found, 0);
        if(found) HeatingPars.CSpars.cur=dval;

        parser_read(pfc, "cosmic-string: alpha", dval, found, 0);
        if(found) HeatingPars.CSpars.alpha=dval;

        parser_read(pfc, "cosmic-string: gamma_grav", dval, found, 0);
        if(found) HeatingPars.CSpars.gamma_grav=dval;

        parser_read(pfc, "cosmic-string: gamma_gamma", dval, found, 0);
        if(found) HeatingPars.CSpars.gamma_gamma=dval;

        parser_read(pfc, "cosmic-string: add_matter_CS", ival, found, 0);
        if(found) HeatingPars.CSpars.add_matter_CS=ival;

        parser_read(pfc, "cosmic-string: ion-exc-heat", ival, found, 0);
        if(found) HeatingPars.CSpars.ion_exc_heat=ival;
    }

    //-----------------------------------------------------------------------------------------
    // photon conversion
    //-----------------------------------------------------------------------------------------
    if(HeatingPars.heating_mode==10)
    {
        // Verbosity defaults are supplied by the C++ constructors.

        parser_read(pfc, "photon-conversion: case", sval, found, 0);
        if(found) HeatingPars.PCpars.con_case=HeatingPars.PCpars_m.con_case=sval;

        parser_read(pfc, "photon-conversion: m_X", dval, found, 0);
        if(found) HeatingPars.PCpars.m_X=HeatingPars.PCpars_m.m_X=dval;

        parser_read(pfc, "photon-conversion: eps_X", dval, found, 0);
        if(found) HeatingPars.PCpars.eps_X=HeatingPars.PCpars_m.eps_X=dval;

        parser_read(pfc, "photon-conversion: gamma_X", dval, found, 0);
        if(found) HeatingPars.PCpars.gamma_X=HeatingPars.PCpars_m.gamma_X=dval;

        parser_read(pfc, "photon-conversion: zcon_crit", dval, found, 0);
        if(found) HeatingPars.PCpars_m.zcon_crit=dval;

        parser_read(pfc, "photon-conversion: shift G2", ival, found, 0);
        if(found) HeatingPars.PCpars_m.shift_G2=(bool)ival;
    }

    // Additional configurable C++ settings (Python reader extensions).
    parser_read(pfc, "cosmic-string: beta", dval, found, 0);
    if(found) HeatingPars.CSpars.beta=dval;

    parser_read(pfc, "photon-conversion: verbosity", ival, found, 0);
    if(found) HeatingPars.PCpars.verbosity=HeatingPars.PCpars_m.verbosity=ival;

    parser_read(pfc, "photon-conversion: sig", dval, found, 0);
    if(found) HeatingPars.PCpars_m.sig=dval;

    parser_read(pfc, "photon-conversion: zcon", dval, found, 0);
    if(found) HeatingPars.PCpars.zcon=dval;

    //###############################################################
    // Cleanup
    //###############################################################
    parser_free(pfc);

    //###############################################################
    // Returning read parameters
    //###############################################################
    py::dict dict;
    dict["solver_parameters"] = SolverPars;
    dict["cosmology_parameters"] = CosmoPars;
    dict["heating_parameters"] = HeatingPars;

    return dict;
}
