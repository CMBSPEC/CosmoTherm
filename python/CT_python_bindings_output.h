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
#include<algorithm>
#include<cmath>
using namespace std;

//Pybind11
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/numpy.h>
namespace py = pybind11;

//Custom
#include<physical_consts.h>
#include<global_variables.h>
#include<global_functions.h>
#include<Cosmos.h>
#include<initial_setup.h>
#include<Solve_PDE.h>
#include<Spectral_functions.h>
#include<parser.h>

//====================================================================================================================
// OUTPUT RELATED FUNCTIONS
//====================================================================================================================

// py_Solution groups the native Solution_History and Temperature_Data in the wrapper.

// These arrays are writable from Python, so validate them before C++ indexing.
void py_check_spectrum_shape(const vector<double>& z, const vector<double>& x,
                             const vector<vector<double>>& Dnx)
{
    if(Dnx.size()!=z.size())
        throw invalid_argument("Dnx must have one row per redshift.");
    for(const auto& row : Dnx)
        if(row.size()!=x.size())
            throw invalid_argument("Each Dnx row must have one entry per frequency.");
}

// Existing native fit, defined in Solve_PDE_Plugins/Solve_PDE_outputs.cpp.
// Coefficient order is D_T, mu, y (the native text header has an old label order).
vector<double> decompose_GMY(const vector<double>& x, const vector<double>& Dnx);

void py_check_derived_spectra(const py_Solution& self)
{
    py_check_spectrum_shape(self.z, self.x, self.Dnx);
    for(size_t j=0; j<self.x.size(); ++j)
        if(!std::isfinite(self.x[j]) || self.x[j]<=0.0 ||
           (j>0 && self.x[j]<=self.x[j-1]))
            throw invalid_argument("Derived spectra require finite, positive, increasing frequencies.");
    for(const auto& row : self.Dnx)
        for(double value : row)
            if(!std::isfinite(value))
                throw invalid_argument("Derived spectra require finite Dnx values.");
}

vector<double> py_decompose_GMY(const vector<double>& x, const vector<double>& Dnx)
{
    if(x.size()<3)
        throw invalid_argument("G/mu/y decomposition requires at least three frequencies.");
    auto coefficients=decompose_GMY(x, Dnx);
    for(double value : coefficients)
        if(!std::isfinite(value))
            throw invalid_argument("G/mu/y decomposition failed for this frequency grid.");
    return coefficients;
}

void py_save_solution(const py_Solution& history, const string oname,
                      const py::array_t<int, py::array::c_style | py::array::forcecast> ids) {


    cout << "Writing solution into : " << oname << endl;

    if(ids.ndim()>1) throw invalid_argument("ids must be an integer or a one-dimensional sequence.");
    vector<int> vec_ids;
    if(ids.size()>0) vec_ids.assign(ids.data(), ids.data() + ids.size());
    //Converting negative indices to positive
    for(int i=0; i<(int)vec_ids.size(); i++)
    {
        if(vec_ids[i] < -(int)history.z.size() || vec_ids[i] > ((int)history.z.size()-1))
            throw out_of_range("One or more index out of range. Please enter a number in range -len(z) to len(z)-1.");
        if(vec_ids[i] < 0)
            vec_ids[i] = vec_ids[i] + history.z.size();
    }

    py_check_spectrum_shape(history.z, history.x, history.Dnx);
    if(!vec_ids.empty())
    {
        if(history.x.empty()) throw invalid_argument("Cannot save a spectrum with no frequencies.");
        for(const auto* values : {&history.Tz, &history.Tg, &history.Te, &history.Drho,
                                 &history.Xe, &history.XHI, &history.XHII, &history.XHeI,
                                 &history.XHeII, &history.XHeIII})
            if(values->size()!=history.z.size())
                throw invalid_argument("Cannot save: all histories must have one entry per redshift.");
    }

    ofstream ofile;
    ofile.open (oname.c_str(), ios::out | ios::trunc);
    if(!ofile) throw runtime_error("Cannot open solution file: " + oname);
    ofile.precision(8);

    ofile << setfill('#')<< setw(16*13) << "#" << endl;
    ofile << "# Output from CosmoTherm. The columns are:" << endl;
    ofile << "#" << setw(15) << setfill(' ') << "z"
          << setw(16) << setfill(' ') << "x"
          << setw(16) << setfill(' ') << "Dnx"
          << setw(16) << setfill(' ') << "Tz"
          << setw(16) << setfill(' ') << "Tg"
          << setw(16) << setfill(' ') << "Te"
          << setw(16) << setfill(' ') << "Drho"
          << setw(16) << setfill(' ') << "Xe = Ne/NH"
          << setw(16) << setfill(' ') << "XHI"
          << setw(16) << setfill(' ') << "XHII"
          << setw(16) << setfill(' ') << "XHeI"
          << setw(16) << setfill(' ') << "XHeII"
          << setw(16) << setfill(' ') << "XHeIII"
          <<endl;
    ofile << setfill('#')<< setw(16*13) << "#" << endl;
    
    for(auto idx : vec_ids)
    {
        ofile << setw(16) << setfill(' ') << history.z[idx]
              << setw(16) << setfill(' ') << history.x[0]
              << setw(16) << setfill(' ') << history.Dnx[idx][0]

              << setw(16) << setfill(' ') << history.Tz[idx]
              << setw(16) << setfill(' ') << history.Tg[idx]
              << setw(16) << setfill(' ') << history.Te[idx]
              << setw(16) << setfill(' ') << history.Drho[idx]

              << setw(16) << setfill(' ') << history.Xe[idx]
              << setw(16) << setfill(' ') << history.XHI[idx]
              << setw(16) << setfill(' ') << history.XHII[idx]
              << setw(16) << setfill(' ') << history.XHeI[idx]
              << setw(16) << setfill(' ') << history.XHeII[idx]
              << setw(16) << setfill(' ') << history.XHeIII[idx]
              << endl;
        
        for(int j=1; j<(int)history.x.size(); j++)
        {
            ofile << setw(32) << setfill(' ') << history.x[j]
                  << setw(16) << setfill(' ') << history.Dnx[idx][j]
                  << endl;
        }

    }
    
    ofile.close();
    if(!ofile) throw runtime_error("Failed to write solution file: " + oname);

}

vector<double> calc_Drho(const vector<double>& Te,const vector<double>& Tg)
{
    if(Te.size()!=Tg.size())
        throw invalid_argument("Te and Tg must have the same length.");
    vector<double> Drho;
    for(int i=0;i<(int)Te.size();i++)
    {
        if(!std::isfinite(Te[i]) || !std::isfinite(Tg[i]) || Tg[i]==0.0)
            throw invalid_argument("Te and Tg must be finite, and Tg must be nonzero.");
        double Drho_i = Te[i]/Tg[i] - 1.0;
        Drho.push_back(Drho_i);
    }
    return Drho;
}

// Present-day reference temperature for the stored x = h nu / (k Tg) grid.
vector<double> py_reference_temperatures(const py_Solution& self)
{
    if(self.Tg.size()!=self.z.size())
        throw invalid_argument("Intensity conversion requires one Tg value per redshift.");
    vector<double> temperatures;
    for(size_t i=0; i<self.z.size(); ++i)
    {
        if(!std::isfinite(self.z[i]) || self.z[i]<0.0 ||
           !std::isfinite(self.Tg[i]) || self.Tg[i]<=0.0)
            throw invalid_argument("Intensity conversion requires finite nonnegative redshifts and positive Tg.");
        temperatures.push_back(self.Tg[i]/(1.0+self.z[i]));
    }
    return temperatures;
}

py::array_t<double> calc_DIx(const py::array_t<double>& x, const py::array_t<double>& Dnx,
                            const py::array_t<double>& temperatures)
{
    py::module_ numpy = py::module_::import("numpy");
    py::function power = numpy.attr("power");
    py::function multiply = numpy.attr("multiply");
    // Same Jy/sr conversion as output_solution in Solve_PDE_outputs.cpp.
    const double factor = 2.0*const_h/const_cl/const_cl/pow(const_h_kb, 3)*1.0e23;
    py::object row_factors = multiply(power(temperatures, 3), factor).attr("reshape")(-1, 1);
    return multiply(multiply(power(x, 3.0), Dnx), row_factors);
}

py::array_t<double> py_interp_1d(const vector<double> zgrid, const vector<double> fvals, const py::array_t<double> zinterp) {

    if(zgrid.size()!=fvals.size() || zgrid.size()<2)
        throw invalid_argument("Interpolation requires at least two matching redshifts and values.");
    // Positive histories retain log-log interpolation. For histories containing
    // zeros or negative values, interpolate values linearly against log(redshift).
    bool log_values = true;
    for(size_t i=0; i<zgrid.size(); ++i)
    {
        if(!std::isfinite(zgrid[i]) || zgrid[i]<=0.0 || !std::isfinite(fvals[i]))
            throw invalid_argument("Interpolation requires finite, positive redshifts and finite values.");
        if(fvals[i]<=0.0) log_values = false;
    }
    vector<double> sorted_z=zgrid;
    std::sort(sorted_z.begin(), sorted_z.end());
    if(std::adjacent_find(sorted_z.begin(), sorted_z.end())!=sorted_z.end())
        throw invalid_argument("Interpolation redshifts must be distinct.");

    py::module_ numpy = py::module_::import("numpy");
    if(!numpy.attr("all")(numpy.attr("isfinite")(zinterp)).cast<bool>() ||
       !numpy.attr("all")(numpy.attr("greater")(zinterp, 0.0)).cast<bool>())
        throw invalid_argument("Interpolation queries must be finite, positive redshifts.");
    py::function log10 = numpy.attr("log10");
    py::function power = numpy.attr("power");

    py::module_ interp = py::module_::import("scipy.interpolate");
    py::function interp1d = interp.attr("interp1d");
    if(log_values)
    {
        py::function interp_1d_func = interp1d(log10(zgrid), log10(fvals));
        return power(10,interp_1d_func(log10(zinterp)));
    }
    py::function interp_1d_func = interp1d(log10(zgrid), py::cast(fvals));
    return interp_1d_func(log10(zinterp));
}

py::array_t<double> py_interp_2d_Dnx(const vector<double> zgrid, const vector<double> xgrid, 
                                     const vector<vector<double>> Dnx,
                                     const py::array_t<double> zinterp, py::array_t<double> xinterp) {

    py_check_spectrum_shape(zgrid, xgrid, Dnx);
    if(zgrid.size()<2 || xgrid.size()<2)
        throw invalid_argument("Spectral interpolation requires at least two redshifts and two frequencies.");
    py::module_ numpy = py::module_::import("numpy");
    py::function flip = numpy.attr("flip");
    py::function argsort = numpy.attr("argsort");
    py::function sort = numpy.attr("sort");

    py::module_ interp = py::module_::import("scipy.interpolate");
    py::function RBS = interp.attr("RectBivariateSpline");
    // Cubic splines require four samples. Use lower degree for shorter grids.
    py::function interp_2d_Dnx = RBS(flip(zgrid), xgrid, flip(Dnx,0),
                                    py::arg("kx")=std::min(3, int(zgrid.size())-1),
                                    py::arg("ky")=std::min(3, int(xgrid.size())-1));
    //performs flips here since z is in descending order and RectBivariateSpline requires ascending order

    return interp_2d_Dnx(zinterp,xinterp);
}

void bind_output_classes(py::module_ &m)
{
    py::class_<py_Solution>(m, "CTSolution",
        "Class to store solution. One-dimensional history getters interpolate in log(redshift): "
        "log(values) for strictly positive histories, otherwise values directly. "
        "Queries must be within the stored positive redshift range; at least two distinct "
        "redshifts are required. Getters without arguments return the stored samples.")

        //###############################################################
        // Member variables
        //###############################################################

        .def_readwrite("z", &Solution_History::z, "Redshift grid")
        .def_readwrite("x", &Solution_History::x, "Frequency grid")
        .def_readwrite("Dnx", &Solution_History::Dnx, "Spectral distortion grid")

        .def_readwrite("Tz", &Solution_History::Tz, "Blackbody T0*(1+z)")
        .def_readwrite("Tg", &Solution_History::Tg, "Reference blackbody Tref0*(1+z)")
        .def_readwrite("Te", &Solution_History::Te, "Electron temperature")

        // Small native histories share the existing redshift grid.
        .def_readonly("Drho", &Solution_History::Drho, "Stored native Te/Tg - 1")
        .def_readonly("Tg_N", &Solution_History::Tg_N, "Photon-number effective temperature [K]")
        .def_readonly("Tg_rho", &Solution_History::Tg_rho, "Photon-energy effective temperature [K]")
        .def_readonly("DTg_Tg_N", &Solution_History::DTg_Tg_N, "Accurate Tg_N/Tg - 1")
        .def_readonly("DTg_Tg_rho", &Solution_History::DTg_Tg_rho, "Accurate Tg_rho/Tg - 1")
        .def_readonly("ye", &Solution_History::ye, "Integrated electron Compton y")
        .def_readonly("Dye", &Solution_History::Dye, "Integrated excess electron Compton y")
        .def_readonly("yg", &Solution_History::yg, "Integrated reference-photon Compton y")
        .def_readonly("DG21_G21", &Solution_History::DG21_G21, "Fractional photon-number distortion relative to Tg")
        .def_readonly("DG31_G31", &Solution_History::DG31_G31, "Fractional photon-energy distortion relative to Tg")
        .def_readonly("DT_Tg_shift_tot", &Solution_History::DT_Tg_shift_tot, "Accumulated reference-temperature shift")
        .def_readonly("DTg_Tz_rho_in", &Solution_History::DTg_Tz_rho_in, "Initial energy-temperature shift relative to Tz")
        .def_readonly("DTg_Tz_N_in", &Solution_History::DTg_Tz_N_in, "Initial number-temperature shift relative to Tz")
        .def_readonly("drhodlnz_external", &Solution_History::drhodlnz_external, "Native Heating_rates column: (1+z)*drhodz_external")
        .def_readonly("drhodlnz_Hubble", &Solution_History::drhodlnz_Hubble, "Native Heating_rates column: (1+z)*drhodz_Hubble")
        .def_readonly("drhodlnz_CS", &Solution_History::drhodlnz_CS, "Native Heating_rates column: (1+z)*drhodz_CS")
        .def_readonly("drhodlnz_em", &Solution_History::drhodlnz_em, "Native Heating_rates column: (1+z)*drhodz_em")
        .def_readonly("drhodlnz_Lyc", &Solution_History::drhodlnz_Lyc, "Native Heating_rates column: (1+z)*drhodz_Lyc")
        .def_readonly("drhodlnz_reion", &Solution_History::drhodlnz_reion, "Native Heating_rates column: (1+z)*drhodz_reion")
        .def_readonly("drhodlnz_low", &Solution_History::drhodlnz_low, "Native Heating_rates column: (1+z)*drhodz_low")
        .def_readonly("drhodlnz_high_heat", &Solution_History::drhodlnz_high_heat, "Native Heating_rates column: (1+z)*drhodz_high_heat")
        .def_readonly("Te_bg", &Solution_History::Te_bg, "Background electron temperature [K]")
        .def_readonly("Xe_bg", &Solution_History::Xe_bg, "Background electron fraction Ne/NH")
        .def_readonly("Te_Tg_bg", &Solution_History::Te_Tg_bg, "Background electron/photon temperature ratio")
        .def_readonly("Idc", &Solution_History::Idc, "Native double-Compton emission integral")
        .def_readonly("dXHI1s_dz_phot", &Solution_History::dXHI1s_dz_phot, "Net native HI photoionization contribution per redshift; zero when disabled")
        .def_readonly("dXHeI1s_dz_phot", &Solution_History::dXHeI1s_dz_phot, "Net native HeI photoionization contribution per redshift; zero when disabled")
        .def_readonly("dXHeII1s_dz_phot", &Solution_History::dXHeII1s_dz_phot, "Net native HeII photoionization contribution per redshift; zero when disabled")

        .def_readwrite("Xe", &Solution_History::Xe, "Total electron fractions Xe = (Ne/NH)")
        .def_readwrite("XHI", &Solution_History::XHI, "Neutral hydrogen fractions XHI = (NHI/NH)")
        .def_readwrite("XHII", &Solution_History::XHII, "Ionized hydrogen fractions XHII = (NHII/NH)")
        .def_readwrite("XHeI", &Solution_History::XHeI, "Neutral helium fractions XHeI = (NHeI/NH)")
        .def_readwrite("XHeII", &Solution_History::XHeII, "Singly ionized helium fractions XHeII = (NHeII/NH)")
        .def_readwrite("XHeIII", &Solution_History::XHeIII, "Doubly ionized helium fractions XHeIII = (NHeIII/NH)")

        // Final native results. Preserve native names and normalizations.
        .def_readonly("solver_mode", &py_Solution::solver_mode, "Actual native solver mode")
        .def_readonly("Drho_rho_inj", &py_Solution::Drho_rho_inj, "Total injected fractional energy")
        .def_readonly("Drho_rho_d", &py_Solution::Drho_rho_d, "Final fractional distortion energy")
        .def_readonly("f_X", &py_Solution::f_X, "Native derived f_X for heating mode 2; zero otherwise")
        .def_readonly("Jmu", &py_Solution::Jmu, "Final mu visibility; native normalization may give nonfinite values")
        .def_readonly("Jd", &py_Solution::Jd, "Final distortion energy / injected fractional energy")
        .def_readonly("JN", &py_Solution::JN, "Final total photon-number change / initial DN_N")
        .def_readonly("Jrho", &py_Solution::Jrho, "Final total fractional energy change / injected fractional energy")
        .def_readonly("JrhoN", &py_Solution::JrhoN, "Final (energy change - 4/3 photon-number change) / injected energy")
        .def_readonly("Tg_Tz", &py_Solution::Tg_Tz, "Final reference/background temperature ratio")
        .def_readonly("Te_Tg", &py_Solution::Te_Tg, "Final electron/reference temperature ratio")
        .def_property_readonly("nu", [](const py_Solution& self) {
                return py::array(self.nu.size(), self.nu.data());
            }, "Final physical frequency grid in GHz (owning NumPy array)")
        .def_property_readonly("DI", [](const py_Solution& self) {
                return py::array(self.DI.size(), self.DI.data());
            }, "Final CMB-relative intensity in Jy/sr; corresponds to native DI_CMB, not get_DIx()")

        //###############################################################
        // Member functions
        //###############################################################

        .def(py::init())

        //###############################################################

        .def("__repr__",
            [](const py_Solution &t) {
                ostringstream str;
                str << "<cosmotherm.CTSolution object at " << &t << ">";
                return str.str();
            })
        
        .def("__str__",
            [](const py_Solution &t) {
                ostringstream str;
                str << "<cosmotherm.CTSolution object at " << &t << ">";
                return str.str();
            })

        //###############################################################

        .def("get_z",
            [](const py_Solution& self) {
                return py::array(self.z.size(),self.z.data());
            },
            "Redshift grid"
            )

        //###############################################################

        .def("get_x",
            [](const py_Solution& self) {
                return py::array(self.x.size(),self.x.data());
            },
            "Frequency grid"
            )

        //###############################################################

        .def("get_Dnx",
            [](const py_Solution& self, py::array_t<double> z, py::array_t<double> x) {
                return py_interp_2d_Dnx(self.z,self.x,self.Dnx,z,x);
            },
            py::arg("z"),
            py::arg("x"),
            "Spectral distortion at specified redshifts z and/or frequencies x"
            )

        .def("get_Dnx",
            [](const py_Solution& self, py::array_t<double> z) {
                auto x = py::array(self.x.size(),self.x.data());
                return py_interp_2d_Dnx(self.z,self.x,self.Dnx,z,x);
            },
            py::arg("z"),
            "Spectral distortion at specified redshifts z"
            )

        .def("get_Dnx",
            [](const py_Solution& self) {
            py_check_spectrum_shape(self.z, self.x, self.Dnx);
            py::array_t<double, py::array::c_style> arr({self.z.size(), self.x.size()});
            auto ra = arr.mutable_unchecked();
            for (size_t i = 0; i < self.z.size(); i++)
                for (size_t j = 0; j < self.x.size(); j++)
                    ra(i, j) = self.Dnx[i][j];
            return arr;
            },
            "Spectral distortion at all redshifts z and frequencies x"
            )

        //###############################################################
        
        .def("get_Tz",
            [](const py_Solution& self, py::array_t<double> z) {
                return py_interp_1d(self.z, self.Tz, z);
            },
            py::arg("z"),
            "Blackbody T0*(1+z) at specified redshifts z"
            )

        .def("get_Tz",
            [](const py_Solution& self) {
                return py::array(self.Tz.size(),self.Tz.data());
            },
            "Blackbody T0*(1+z) at all redshifts z"
            )

        //###############################################################
        
        .def("get_Tg",
            [](const py_Solution& self, py::array_t<double> z) {
                return py_interp_1d(self.z, self.Tg, z);
            },
            py::arg("z"),
            "Reference blackbody Tref0*(1+z) at specified redshifts z"
            )

        .def("get_Tg",
            [](const py_Solution& self) {
                return py::array(self.Tg.size(),self.Tg.data());
            },
            "Reference blackbody Tref0*(1+z) at all redshifts z"
            )

        //###############################################################

        .def("get_Te",
            [](const py_Solution& self, py::array_t<double> z) {
                return py_interp_1d(self.z, self.Te, z);
            },
            py::arg("z"),
            "Electron temperature at specified redshifts z"
            )

        .def("get_Te",
            [](const py_Solution& self) {
                return py::array(self.Te.size(),self.Te.data());
            },
            "Electron temperature at all redshifts z"
            )

        //###############################################################

        .def("get_Xe",
            [](const py_Solution& self, py::array_t<double> z) {
                return py_interp_1d(self.z, self.Xe, z);
            },
            py::arg("z"),
            "Total electron fractions Xe = (Ne/NH) at specified redshifts z"
            )

        .def("get_Xe",
            [](const py_Solution& self) {
                return py::array(self.Xe.size(),self.Xe.data());
            },
            "Total electron fractions Xe = (Ne/NH) at all redshifts z"
            )

        //###############################################################

        .def("get_XHI",
            [](const py_Solution& self, py::array_t<double> z) {
                return py_interp_1d(self.z, self.XHI, z);
            },
            py::arg("z"),
            "Neutral hydrogen fractions XHI = (NHI/NH) at specified redshifts z"
            )

        .def("get_XHI",
            [](const py_Solution& self) {
                return py::array(self.XHI.size(),self.XHI.data());
            },
            "Neutral hydrogen fractions XHI = (NHI/NH) at all redshifts z"
            )

        //###############################################################

        .def("get_XHII",
            [](const py_Solution& self, py::array_t<double> z) {
                return py_interp_1d(self.z, self.XHII, z);
            },
            py::arg("z"),
            "Ionized hydrogen fractions XHII = (NHII/NH) at specified redshifts z"
            )

        .def("get_XHII",
            [](const py_Solution& self) {
                return py::array(self.XHII.size(),self.XHII.data());
            },
            "Ionized hydrogen fractions XHII = (NHII/NH) at all redshifts z"
            )

        //###############################################################

        .def("get_XHeI",
            [](const py_Solution& self, py::array_t<double> z) {
                return py_interp_1d(self.z, self.XHeI, z);
            },
            py::arg("z"),
            "Neutral helium fractions XHeI = (NHeI/NH) at specified redshifts z"
            )

        .def("get_XHeI",
            [](const py_Solution& self) {
                return py::array(self.XHeI.size(),self.XHeI.data());
            },
            "Neutral helium fractions XHeI = (NHeI/NH) at all redshifts z"
            )

        //###############################################################

        .def("get_XHeII",
            [](const py_Solution& self, py::array_t<double> z) {
                return py_interp_1d(self.z, self.XHeII, z);
            },
            py::arg("z"),
            "Singly ionized helium fractions XHeII = (NHeII/NH) at specified redshifts z"
            )

        .def("get_XHeII",
            [](const py_Solution& self) {
                return py::array(self.XHeII.size(),self.XHeII.data());
            },
            "Singly ionized helium fractions XHeII = (NHeII/NH) at all redshifts z"
            )

        //###############################################################

        .def("get_XHeIII",
            [](const py_Solution& self, py::array_t<double> z) {
                return py_interp_1d(self.z, self.XHeIII, z);
            },
            py::arg("z"),
            "Doubly ionized helium fraction XHeIII = (NHeIII/NH) at specified redshifts z"
            )

        .def("get_XHeIII",
            [](const py_Solution& self) {
                return py::array(self.XHeIII.size(),self.XHeIII.data());
            },
            "Doubly ionized helium fraction XHeIII = (NHeIII/NH) at all redshifts z"
            )

        //###############################################################
        // Additional properties
        //###############################################################

        .def("get_Drho",
            [](const py_Solution& self, py::array_t<double> z) {
                vector<double> Drho = calc_Drho(self.Te,self.Tg);
                return py_interp_1d(self.z, Drho, z);
            },
            py::arg("z"),
            "Drho = (Te/Tg - 1) at specified redshifts z"
            )

        .def("get_Drho",
            [](const py_Solution& self) {
                vector<double> Drho = calc_Drho(self.Te,self.Tg);
                return py::array(Drho.size(),Drho.data());
            },
            "Drho = (Te/Tg - 1) at all redshifts z"
            )

        //###############################################################

        .def("get_21cm",
            [](const py_Solution& self) {
                py::dict signal;
                // Return owning NumPy arrays, without exposing the solver's internal object.
                auto numpy = py::module_::import("numpy");
                signal["z"] = numpy.attr("array")(self.Sol21cm.za);
                signal["TR"] = numpy.attr("array")(self.Sol21cm.TRa);
                signal["TM"] = numpy.attr("array")(self.Sol21cm.TMa);
                signal["TS"] = numpy.attr("array")(self.Sol21cm.TSa);
                signal["dTb"] = numpy.attr("array")(self.Sol21cm.dTba);
                return signal;
            },
            "Stored native 21cm history: z, TR/TM/TS in K and dTb in mK. "
            "Uses its own z<1000 grid; empty when disabled or no eligible steps. "
            "The native Global_21cm_modelling file contains the subset z<200.")

        .def("get_DI_N",
            [](const py_Solution& self) {
                py_check_derived_spectra(self);
                if(self.DTg_Tg_N.size()!=self.z.size())
                    throw invalid_argument("Number-temperature shifts must match the redshift history.");
                for(double shift : self.DTg_Tg_N)
                    if(!std::isfinite(shift) || shift<=-1.0)
                        throw invalid_argument("Number-temperature shifts must be finite and greater than -1.");
                auto temperatures=py_reference_temperatures(self);
                py::array_t<double> values({self.z.size(), self.x.size()});
                auto out=values.mutable_unchecked<2>();
                for(size_t i=0; i<self.z.size(); ++i)
                {
                    double factor=2.0*const_h/const_cl/const_cl
                                  /pow(const_h_kb/temperatures[i], 3)*1.0e23;
                    for(size_t j=0; j<self.x.size(); ++j)
                    {
                        double x=self.x[j];
                        out(i,j)=factor*pow(x, 3)*(self.Dnx[i][j]-temperature_shift_pre(x, self.DTg_Tg_N[i]));
                    }
                }
                return values;
            },
            "Intensity relative to the photon-number blackbody, present-day Jy/sr; shape (Nz, Nx), on stored grids."
            )

        .def("get_DI_G",
            [](const py_Solution& self) {
                py_check_derived_spectra(self);
                if(self.DTg_Tg_N.size()!=self.z.size())
                    throw invalid_argument("Number-temperature shifts must match the redshift history.");
                for(double shift : self.DTg_Tg_N)
                    if(!std::isfinite(shift) || shift<=-1.0)
                        throw invalid_argument("Number-temperature shifts must be finite and greater than -1.");
                auto temperatures=py_reference_temperatures(self);
                py::array_t<double> values({self.z.size(), self.x.size()});
                auto out=values.mutable_unchecked<2>();
                for(size_t i=0; i<self.z.size(); ++i)
                {
                    double factor=2.0*const_h/const_cl/const_cl
                                  /pow(const_h_kb/temperatures[i], 3)*1.0e23;
                    for(size_t j=0; j<self.x.size(); ++j)
                    {
                        double x=self.x[j];
                        out(i,j)=factor*pow(x, 3)*(self.Dnx[i][j]-nG_func(x)*self.DTg_Tg_N[i]);
                    }
                }
                return values;
            },
            "Intensity after subtracting the linear number-temperature shift, present-day Jy/sr; shape (Nz, Nx), on stored grids."
            )

        .def("get_DI_GD",
            [](const py_Solution& self) {
                py_check_derived_spectra(self);
                auto temperatures=py_reference_temperatures(self);
                py::array_t<double> values({self.z.size(), self.x.size()});
                auto out=values.mutable_unchecked<2>();
                for(size_t i=0; i<self.z.size(); ++i)
                {
                    auto coefficients=py_decompose_GMY(self.x, self.Dnx[i]);
                    double factor=2.0*const_h/const_cl/const_cl
                                  /pow(const_h_kb/temperatures[i], 3)*1.0e23;
                    for(size_t j=0; j<self.x.size(); ++j)
                    {
                        double x=self.x[j];
                        out(i,j)=factor*pow(x, 3)*(self.Dnx[i][j]-nG_func(x)*coefficients[0]);
                    }
                }
                return values;
            },
            "Intensity after subtracting the fitted G component, present-day Jy/sr; shape (Nz, Nx), on stored grids."
            )

        .def("get_DI_MY",
            [](const py_Solution& self) {
                py_check_derived_spectra(self);
                auto temperatures=py_reference_temperatures(self);
                py::array_t<double> values({self.z.size(), self.x.size()});
                auto out=values.mutable_unchecked<2>();
                for(size_t i=0; i<self.z.size(); ++i)
                {
                    auto coefficients=py_decompose_GMY(self.x, self.Dnx[i]);
                    double factor=2.0*const_h/const_cl/const_cl
                                  /pow(const_h_kb/temperatures[i], 3)*1.0e23;
                    for(size_t j=0; j<self.x.size(); ++j)
                    {
                        double x=self.x[j];
                        out(i,j)=factor*pow(x, 3)*(nM_func(x)*coefficients[1]+nY_func(x)*coefficients[2]);
                    }
                }
                return values;
            },
            "Fitted mu plus y intensity, present-day Jy/sr; shape (Nz, Nx), on stored grids."
            )

        .def("get_DI_GMY",
            [](const py_Solution& self) {
                py_check_derived_spectra(self);
                auto temperatures=py_reference_temperatures(self);
                py::array_t<double> values({self.z.size(), self.x.size()});
                auto out=values.mutable_unchecked<2>();
                for(size_t i=0; i<self.z.size(); ++i)
                {
                    auto coefficients=py_decompose_GMY(self.x, self.Dnx[i]);
                    double factor=2.0*const_h/const_cl/const_cl
                                  /pow(const_h_kb/temperatures[i], 3)*1.0e23;
                    for(size_t j=0; j<self.x.size(); ++j)
                    {
                        double x=self.x[j];
                        out(i,j)=factor*pow(x, 3)*(nG_func(x)*coefficients[0]+nM_func(x)*coefficients[1]+nY_func(x)*coefficients[2]);
                    }
                }
                return values;
            },
            "Fitted G plus mu plus y intensity, present-day Jy/sr; shape (Nz, Nx), on stored grids."
            )

        .def("get_GMY",
            [](const py_Solution& self) {
                py_check_derived_spectra(self);
                py::array_t<double> D_T(self.z.size()), mu(self.z.size()), y(self.z.size());
                for(size_t i=0; i<self.z.size(); ++i)
                {
                    auto coefficients=py_decompose_GMY(self.x, self.Dnx[i]);
                    D_T.mutable_data()[i]=coefficients[0];
                    mu.mutable_data()[i]=coefficients[1];
                    y.mutable_data()[i]=coefficients[2];
                }
                py::dict values;
                values["D_T"]=D_T;
                values["mu"]=mu;
                values["y"]=y;
                return values;
            },
            "Native x^6-weighted G/mu/y fit: dictionary of dimensionless D_T, mu, y arrays on z. "
            "D_T is relative to Tg; fitted y is distinct from integrated ye/Dye/yg."
            )

        .def("get_DIx",
            [](const py_Solution& self, py::array_t<double> z, py::array_t<double> x) {
                py::array_t<double> Dnx = py::cast(self).attr("get_Dnx")(z,x).cast<py::array_t<double>>();
                return calc_DIx(x, Dnx, py_interp_1d(self.z, py_reference_temperatures(self), z));
            },
            py::arg("z"),
            py::arg("x"),
            "Spectral distortion signal DIx in present-day Jy/sr using the native Tg/(1+z) reference temperature at specified redshifts z and/or frequencies x"
            )
        
        .def("get_DIx",
            [](const py_Solution& self, py::array_t<double> z) {
                py::array_t<double> x = py::cast(self).attr("get_x")().cast<py::array_t<double>>();
                py::array_t<double> Dnx = py::cast(self).attr("get_Dnx")(z).cast<py::array_t<double>>();
                return calc_DIx(x, Dnx, py_interp_1d(self.z, py_reference_temperatures(self), z));
            },
            py::arg("z"),
            "Spectral distortion signal DIx in present-day Jy/sr using the native Tg/(1+z) reference temperature at specified redshifts z"
            )

        .def("get_DIx",
            [](const py_Solution& self) {
                py::array_t<double> x = py::cast(self).attr("get_x")().cast<py::array_t<double>>();
                py::array_t<double> Dnx = py::cast(self).attr("get_Dnx")().cast<py::array_t<double>>();
                return calc_DIx(x, Dnx, py::module_::import("numpy").attr("array")(py_reference_temperatures(self)));
            },
            "Spectral distortion signal DIx in present-day Jy/sr using the native Tg/(1+z) reference temperature at all redshifts z"
            );

}
