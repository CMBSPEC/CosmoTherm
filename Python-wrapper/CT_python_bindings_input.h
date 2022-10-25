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
            //DEFAULT VALUES
            self->solver = "PDE"; //string
            self->xmin = 1.0e-5; //double
            self->xmax = 100.0; //double
            self->npts = 5000; //int
            self->zs = 1.0e+7; //double
            self->ze = 200.0; //double
            self->zlate = -1.0; //double
            self->RP.do_temperature_shift = 0; //bool
            self->RP.eps_thresh = 0.5; //double
            self->RP.do_fine_start = 0; //bool
            self->RP.overshoot = 1; //bool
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

    py::class_<Cosmos::parameters>(m, "CosmologyParameters", "Class to store cosmology parameters")
        .def_readwrite("T0", &Cosmos::parameters::T0, "Present day CMB temperature in K")
        .def_readwrite("Omega_m", &Cosmos::parameters::Omega_m, "Total matter density")
        .def_readwrite("Omega_b", &Cosmos::parameters::Omega_b, "Baryon density")
        .def_readwrite("Omega_k", &Cosmos::parameters::Omega_k, "Curvature density")
        .def_readwrite("Omega_L", &Cosmos::parameters::Omega_L, "Dark energy density")
        .def_readwrite("h100", &Cosmos::parameters::h100, "Hubble constant in units of 100 km/s/Mpc")
        .def_readwrite("Yp", &Cosmos::parameters::Yp, "Primordial helium mass fraction")
        .def_readwrite("Nnu", &Cosmos::parameters::Nnu, "Effective number of relativistic species")
        .def_property("reion_model",
            [](Cosmos::parameters& self) -> const int& 
            {
                return self.Rec.reion_model;
            },
            [](Cosmos::parameters& self, const int& value)
            {
                self.Rec.reion_model = value;
            },
             "Reionization model (0 to 2)")

        .def(py::init([](const py::kwargs& kwargs) {
            Cosmos::parameters* self = new Cosmos::parameters();
            //DEFAULT VALUES
            self->T0 = 2.726; //double
            self->Omega_m = 0.31; //double
            self->Omega_b = 0.044; //double
            self->Omega_k = 0.0; //double
            self->Omega_L = 0.0; //double
            self->h100 = 0.71; //double
            self->Yp = 0.24; //double
            self->Nnu = 3.046; //double
            self->Rec.reion_model = 0; //int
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
            [](const Cosmos::parameters &self) {
                return new Cosmos::parameters(self);
            }))

        .def("__repr__",
            [](const Cosmos::parameters &self) {
                ostringstream str;
                str << "<cosmotherm.CosmologyParameters object at " << &self << ">";
                return str.str();
            })

        .def("__str__",
            [](const Cosmos::parameters &self) {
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
        .def_readwrite("evolve_Xe", &initial_def_PDE_vars::evolve_Xe, "0: no; 1: evolve XHI; 2: evolve XHI & XHeII")
        .def_readwrite("include_collisions", &initial_def_PDE_vars::include_collisions, "Switch to include collisional processes from ground-state")
        .def_readwrite("solve_Idc_integral", &initial_def_PDE_vars::solve_Idc_integral, "Switch to explicitly solve int x^4 n(1+n) dx for DC")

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
        .def_readwrite("variable", &initial_def_PDE_vars::variable, "'time': delta in t; 'redshift': delta in z")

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

        .def(py::init([](const py::kwargs& kwargs) {
            initial_def_PDE_vars* self = new initial_def_PDE_vars();
            //DEFAULT VALUES
            self->heating_mode = 0; //int

            self->include_Hubble = 1; //bool
            self->emission_mode = 0; //int
            self->exclude_CMB = 0; //bool
            self->include_Lyc_absorption = 0; //bool
            self->evolve_Xe = 0; //bool
            self->include_collisions = 0; //int
            self->solve_Idc_integral = 0; //bool

            self->include_Atomic_Source_term = 0; //bool
            self->nptsx = 0; //int
            self->nShells = 0; //int
            self->bb_trans = 0; //bool
            self->fb_trans = 0; //bool
            self->include_HeII = 0; //bool

            self->f_ann = 0.0; //double

            self->f_X = 0.0; //double
            self->z_X = 0.0; //double
            self->include_hubble_change = 0; //bool
            self->Drho_rho = 0.0; //double

            self->f_h = 0.0; //double
            self->z_h = 0.0; //double
            self->variable = "redshift"; //string

            self->A0 = 2.207e-9; //double
            self->k0 = 0.05; //double
            self->nS = 0.96; //double
            self->nrun = 0.0; //double
            self->treatment = "CKS"; //string

            self->heating_file_name = "./dQdz.dat"; //string

            self->mu_in = 0.0; //double

            self->xinj = 0.0; //double
            self->DN_N = 0.0; //double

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
                else if(par=="solve_Idc_integral")
                    self->solve_Idc_integral = item.second.cast<int>();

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
                    self->variable = item.second.cast<string>();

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
                str << "'variable' = '" << self.variable << "'; ";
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
                str << "'DN_N' = " << self.DN_N << "}";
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
    Cosmos::parameters CosmoPars;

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
    if(found) SolverPars.zlate=dval;

    parser_read(pfc, "solver do T shift", ival, found, 0);
    if(found) SolverPars.RP.do_temperature_shift=ival;

    parser_read(pfc, "solver T shift eps", dval, found, 0);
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
    if(found) HeatingPars.evolve_Xe=ival;

    parser_read(pfc, "include collisions", ival, found, 0);
    if(found) HeatingPars.include_collisions=ival;

    parser_read(pfc, "solve DC emission integral", ival, found, 0);
    if(found) HeatingPars.solve_Idc_integral=ival;

    // ATOMIC TRANSITION PARAMETERS #################################

    parser_read(pfc, "include Atomic emission terms", ival, found, 0);
    if(found) HeatingPars.include_Atomic_Source_term=ival;

    if(HeatingPars.include_Atomic_Source_term)
    {
        parser_read(pfc, "Atomic frequency points", ival, found, 0);
        if(found) HeatingPars.nptsx=ival;

        parser_read(pfc, "number of Shells", ival, found, 0);
        if(found) HeatingPars.nShells=ival;

        parser_read(pfc, "include bound-bound transitions", ival, found, 0);
        if(found) HeatingPars.bb_trans=ival;

        parser_read(pfc, "include free-bound transitions", ival, found, 0);
        if(found) HeatingPars.fb_trans=ival;

        parser_read(pfc, "include helium II", ival, found, 0);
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
        if(found) HeatingPars.variable=sval;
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