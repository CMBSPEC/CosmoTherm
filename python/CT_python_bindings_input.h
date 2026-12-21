//========================================================================================
// Author: Jiten Dhandha, original python interface
// Last edited: August 2022
//========================================================================================
// 2026: Sara Evangelista, further development and extensions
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

// Each parameter name is written once, in its class's attribute definitions
// (.def_readwrite / .def_property). The helpers below read that list, so the
// keyword constructor, the printout and saved run configurations cannot drift.

// Read the properties already declared in bindings_input.h. This avoids maintaining
// a second list of parameter names for archives; the flat nested-physics properties
// are included too. Values are plain bool/int/float/string, suitable for JSON.
py::dict py_parameter_values(const py::object& parameters)
{
    py::dict values;
    auto property=py::module_::import("builtins").attr("property");
    for(auto item : py::type::of(parameters).attr("__dict__").attr("items")())
    {
        auto entry=py::reinterpret_borrow<py::tuple>(item);
        if(py::isinstance(entry[1], property))
        {
            string name=entry[0].cast<string>();
            values[entry[0]]=parameters.attr(name.c_str());
        }
    }
    return values;
}

// Keyword constructor shared by all parameter classes. Start from the given
// defaults and set each keyword through its attribute, exactly as obj.name = value
// would: same type conversion, same side effects (e.g. synchronized C++ copies).
template<class T>
T py_parameters_from_kwargs(const T& defaults, const py::dict& kwargs)
{
    py::object self=py::cast(defaults);
    py::object type=py::type::of(self);
    auto property=py::module_::import("builtins").attr("property");
    for(auto item : kwargs)
    {
        string name=item.first.cast<string>();
        if(!py::isinstance(type.attr("__dict__").attr("get")(name), property))
            throw py::type_error(type.attr("__name__").cast<string>()
                                 +"() got an unexpected keyword argument '"+name+"'");
        self.attr(name.c_str())=item.second;
    }
    return self.cast<T>();
}

// Copying and pickling for a parameter class already registered under 'name'.
// copy.copy/deepcopy use the C++ copy, so every field is kept, including native
// settings that have no Python attribute. Pickling (e.g. for multiprocessing)
// stores the attribute values; native settings without an attribute return to
// their defaults. Those only control extra native output (Grace
// plots) or FH modes Python does not run, so a solve is unchanged.
template<class T>
void py_add_copy_and_pickle(py::module_& m, const char* name)
{
    auto cls=py::reinterpret_borrow<py::class_<T>>(m.attr(name));
    cls.def("__copy__", [](const T& self) { return T(self); })
       .def("__deepcopy__", [](const T& self, const py::dict&) { return T(self); }, py::arg("memo"))
       .def(py::pickle(
            [](const py::object& self) {
                py::dict state=py_parameter_values(self);
                // Inherited rates must still follow the legacy preset after unpickling.
                if constexpr(is_same_v<T, initial_def_PDE_vars>)
                {
                    const auto &heat=self.cast<const T&>();
                    if(!heat.DC_override) state.attr("pop")("DC_treatment");
                    if(!heat.BR_override) state.attr("pop")("BR_treatment");
                }
                return state;
            },
            [](const py::dict& state) { return py_parameters_from_kwargs(T(), state); }));
}

string py_parameters_repr(const py::object& self)
{
    ostringstream str;
    str << "<cosmotherm." << py::type::of(self).attr("__name__").cast<string>()
        << " object at " << self.ptr() << ">";
    return str.str();
}

// print(): every parameter, one per line, as CAMB prints CAMBparams.
// A single value is read directly, e.g. heating.f_h.
string py_parameters_str(const py::object& self)
{
    ostringstream str;
    str << "class: <" << py::type::of(self).attr("__name__").cast<string>() << ">";
    for(auto item : py_parameter_values(self))
        str << "\n " << py::str(item.first).cast<string>() << " = " << py::str(item.second).cast<string>();
    return str.str();
}

void bind_input_classes(py::module_ &m)
{
    //###############################################################
    // Solver parameters
    //###############################################################

    py::class_<inputs_Solve_PDE>(m, "SolverParameters", R"doc(
Numerical settings for the thermalization solver.

Create with keyword arguments, for example ``SolverParameters(zs=5e5)``.
Omitted attributes retain their defaults; attributes can also be changed after
creation. ``write_outputs=-1`` is the Python default and disables main C++ file
output. It does not disable the returned Python result.
)doc")
        .def_readwrite("solver", &inputs_Solve_PDE::solver, "Solver type: 'exact', 'exact-Msc', 'PDE', 'PDE-non-linear'")

        // --- Output files ---
        .def_readwrite("path", &inputs_Solve_PDE::path, "Output directory, used when the solver output level is positive")
        .def_readwrite("addname", &inputs_Solve_PDE::addname, "Suffix for native output filenames")
        .def_readwrite("special_outputs", &inputs_Solve_PDE::special_outputs, "Extra native output: 'none', 'Greens' or 'Greens-nu'")
        .def_readwrite("write_outputs", &inputs_Solve_PDE::write_outputs, "Native output level: <0 main outputs off, 0 parameter report only, 1 initial/final spectra, 2 also temperature history, 3 also energy/ionization history, >3 additional files")

        // --- Frequency and redshift grids ---
        .def_readwrite("xmin", &inputs_Solve_PDE::xmin, "Lower frequency limit")    
        .def_readwrite("xmax", &inputs_Solve_PDE::xmax, "Upper frequency limit")
        .def_readwrite("npts", &inputs_Solve_PDE::npts, "Number of frequency points (recommended >2000)")
        .def_readwrite("zs", &inputs_Solve_PDE::zs, "Upper redshift limit") 
        .def_readwrite("ze", &inputs_Solve_PDE::ze, "Lower redshift limit") 
        .def_readwrite("zlate", &inputs_Solve_PDE::zlate, "Shared redshift for late source integration and electron-scattering treatment")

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
        .def_property("implicit_solver_order",
            [](const inputs_Solve_PDE &self) { return self.RP.implicit_solver_order; },
            [](inputs_Solve_PDE &self, int order) { self.RP.set_implicit_solver_order(order); },
            "Maximum adaptive implicit order (1 to 6, default 5). Lyman-continuum absorption can lower this limit.")
        
         .def(py::init([](const py::kwargs& kwargs) {
            // Defaults come from inputs_Solve_PDE() and its nested
            // Solver_Run_parameters constructor in Solve_PDE.h.
            // Python defaults to no files; explicit keywords can enable output.
            inputs_Solve_PDE defaults;
            defaults.write_outputs = -1;
            // Only explicitly supplied Python keywords override them.
            return py_parameters_from_kwargs(defaults, kwargs);
            }))

        .def(py::init(
            [](const inputs_Solve_PDE &self) {
                return new inputs_Solve_PDE(self);
            }))
        .def("__repr__", &py_parameters_repr)
        .def("__str__", &py_parameters_str);

    //###############################################################
    // Cosmology parameters
    //###############################################################

    py::class_<py_CosmologyParameters>(m, "CosmologyParameters", R"doc(
Cosmology, recombination and global 21cm source settings.

Create with keyword arguments, for example ``CosmologyParameters(T0=2.7255)``.
Omitted attributes retain their defaults. The same object type is accepted by
the thermalization and frequency-hierarchy solvers, although the latter supports
only reionization models 0--5 and no global 21cm output.
)doc")
        .def_readwrite("T0", &Cosmos_parameters::T0, "Present day CMB temperature in K")
        .def_readwrite("Omega_m", &Cosmos_parameters::Omega_m, "Total matter density")
        .def_readwrite("Omega_b", &Cosmos_parameters::Omega_b, "Baryon density")
        .def_readwrite("Omega_k", &Cosmos_parameters::Omega_k, "Curvature density")
        .def_readwrite("Omega_L", &Cosmos_parameters::Omega_L, "Dark energy density")
        .def_readwrite("h100", &Cosmos_parameters::h100, "Hubble constant in units of 100 km/s/Mpc")
        .def_readwrite("Yp", &Cosmos_parameters::Yp, "Primordial helium mass fraction")
        .def_readwrite("N_eff", &Cosmos_parameters::Nnu, "Effective number of relativistic species")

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
            // Defaults come from Cosmos_parameters() in Cosmos.h and the nested
            // RecPars constructor. Keep them shared with the C++ runfile path;
            // only explicitly supplied Python keywords override them.
            return py_parameters_from_kwargs(py_CosmologyParameters(), kwargs);
            }))
            
        .def(py::init(
            [](const py_CosmologyParameters &self) {
                return new py_CosmologyParameters(self);
            }))

        .def("__repr__", &py_parameters_repr)
        .def("__str__", &py_parameters_str);

    //###############################################################
    // Heating parameters
    //###############################################################

    py::class_<initial_def_PDE_vars>(m, "HeatingParameters", R"doc(
Heating, photon injection and atomic-source settings for thermalization.

Create with keyword arguments, for example ``HeatingParameters(heating_mode=3)``.
Omitted attributes retain their defaults. ``heating_mode`` selects the mechanism;
only settings relevant to that mechanism are used. Frequency-hierarchy heating
is configured through ``FHParameters`` instead.
)doc")
        //HEATING MODE
        .def_readwrite("heating_mode", &initial_def_PDE_vars::heating_mode, "Heating modes or mechanisms (0 to 10)")

        //COMMON PARAMETERS
        .def_readwrite("include_Hubble", &initial_def_PDE_vars::include_Hubble, "Switch to turn Hubble cooling term on / off")
        .def_property("emission_mode",
            [](const initial_def_PDE_vars &self) { return self.emission_mode; }, &initial_def_PDE_vars::set_emission_mode,
            "Legacy numeric preset. Negative disables both, 0 DC + BR, 1 DC, 2 BR, 3 BRpack, 4 DC + BRpack. "
            "An explicit DC_treatment or BR_treatment overrides that part of the preset.")
        .def_property("DC_treatment",
            [](const initial_def_PDE_vars &self) { return self.DC_treatment; }, &initial_def_PDE_vars::set_DC_treatment,
            "Use off to disable DC or an empty string to inherit emission_mode. "
            "Built-in DC uses G0, G0_rel (temperature), H_rel (frequency) or G0_rel+H_rel (both, default). "
            "DCpack:DC-equivalent changes only the emission coefficient and retains electron balance and heating. "
            "DCpack:emissivity_only uses Compton-temperature balance without electron heating. "
            "DCpack:emissivity_Y (recommended for DCpack) conserves photon energy with a compensating Y distortion. "
            "DCpack:gould uses cold pair redistribution. DCpack:full_Y and DCpack:full include thermal electron exchange "
            "with a Y distortion or thermal pair redistribution.")
        .def_property("BR_treatment",
            [](const initial_def_PDE_vars &self) { return self.BR_treatment; }, &initial_def_PDE_vars::set_BR_treatment,
            "Choose off, BR (Draine), BR_rel (Itoh with Draine fallback, default) or BRpack (tables). "
            "An empty string restores the legacy preset for BR.")
        .def_readwrite("smooth_PDE_grid", &initial_def_PDE_vars::smooth_PDE_grid,
                       "Smooth the logarithmic wings of the thermalization PDE grid by default. Set False for the original grid.")
        .def_readwrite("exclude_CMB", &initial_def_PDE_vars::exclude_CMB, "Switch to include CMB blackbody for evolution")
        .def_readwrite("include_Lyc_absorption", &initial_def_PDE_vars::include_Lyc_absorption, "Switch to include HI, HeI and HeII Lyc absorption")
        .def_readwrite("evolve_Xe", &initial_def_PDE_vars::evolve_Xe, "0: no; 1: evolve XHI & XHeII")
        .def_readwrite("include_collisions", &initial_def_PDE_vars::include_collisions, "Switch to include collisional processes from ground-state")
        .def_readwrite("branching_ratios", &initial_def_PDE_vars::branching_ratios, "Branching ratios for heating (CK4 or full)")
        .def_readwrite("solve_Idc_integral", &initial_def_PDE_vars::solve_Idc_integral, "Built-in DC only. True uses the blackbody integral, False evolves the spectrum integral.")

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
        .def_property("conversion_zcon_crit",
            [](const initial_def_PDE_vars &self) { return self.PCpars_m.zcon_crit; },
            [](initial_def_PDE_vars &self, double value) { self.PCpars_m.zcon_crit = value; },
            "photon-conversion: zcon_crit")
        .def_property("conversion_shift_G2",
            [](const initial_def_PDE_vars &self) { return self.PCpars_m.shift_G2; },
            [](initial_def_PDE_vars &self, bool value) { self.PCpars_m.shift_G2 = value; },
            "photon-conversion: shift G2")

        .def(py::init([](const py::kwargs& kwargs) {
            // Defaults come from initial_def_PDE_vars() in define_PDE.h.
            // Only explicitly supplied Python keywords override them.
            return py_parameters_from_kwargs(initial_def_PDE_vars(), kwargs);
            }))

        .def(py::init(
            [](const initial_def_PDE_vars &self) {
                return new initial_def_PDE_vars(self);
            }))

        .def("__repr__", &py_parameters_repr)
        .def("__str__", &py_parameters_str);

}

bool py_does_file_exist(const string& filename)
{
    ifstream infile(filename);
    return infile.good();
}

//###############################################################
// Runfile reader: reuse native C++ parameter conversion
//###############################################################
// Convert the already-read contents selected by the public runmode dispatcher.
py::dict py_read_parameter_file(file_content& pfc)
{
    bool found;
    string sval;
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

    py::dict result;
    result["solver_parameters"] = parameters.SPDE_pars;
    result["cosmology_parameters"] = py_CosmologyParameters(parameters.cosm_pars, parameters.P21cm);
    result["heating_parameters"] = HeatingPars;
    return result;
}
