//========================================================================================
// Minimal Python-facing thermalization results.
//========================================================================================

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
namespace py = pybind11;

#include <physical_consts.h>

// The native solver output and py_Solution intentionally have different shapes.
// Only the small scientific result selected in CT_python_bindings_eval.h is bound here.

void py_check_spectrum_shape(const vector<double>& z, const vector<double>& x,
                             const vector<vector<double>>& Dnx)
{
    if(Dnx.size()!=z.size())
        throw invalid_argument("Dnx must have one row per redshift.");
    for(const auto& row : Dnx)
        if(row.size()!=x.size())
            throw invalid_argument("Each Dnx row must have one entry per frequency.");
}

py::array_t<double> py_interp_1d(const vector<double> zgrid, const vector<double> fvals,
                                 const py::array_t<double> zinterp)
{
    if(zgrid.size()!=fvals.size() || zgrid.size()<2)
        throw invalid_argument("Interpolation requires at least two matching redshifts and values.");
    bool log_values=true;
    for(size_t i=0; i<zgrid.size(); ++i)
    {
        if(!std::isfinite(zgrid[i]) || zgrid[i]<=0.0 || !std::isfinite(fvals[i]))
            throw invalid_argument("Interpolation requires finite, positive redshifts and finite values.");
        if(fvals[i]<=0.0) log_values=false;
    }
    vector<double> sorted_z=zgrid;
    sort(sorted_z.begin(), sorted_z.end());
    if(adjacent_find(sorted_z.begin(), sorted_z.end())!=sorted_z.end())
        throw invalid_argument("Interpolation redshifts must be distinct.");

    auto numpy=py::module_::import("numpy");
    if(!numpy.attr("all")(numpy.attr("isfinite")(zinterp)).cast<bool>() ||
       !numpy.attr("all")(numpy.attr("greater")(zinterp, 0.0)).cast<bool>())
        throw invalid_argument("Interpolation queries must be finite, positive redshifts.");
    auto log10=numpy.attr("log10");
    auto interp1d=py::module_::import("scipy.interpolate").attr("interp1d");
    if(log_values)
        return numpy.attr("power")(10, interp1d(log10(zgrid), log10(fvals))(log10(zinterp)));
    return interp1d(log10(zgrid), py::cast(fvals))(log10(zinterp));
}

py::array_t<double> py_interp_2d_Dnx(const vector<double> zgrid,
                                     const vector<double> xgrid,
                                     const vector<vector<double>> Dnx,
                                     const py::array_t<double> zinterp,
                                     const py::array_t<double> xinterp)
{
    py_check_spectrum_shape(zgrid, xgrid, Dnx);
    if(zgrid.size()<2 || xgrid.size()<2)
        throw invalid_argument("Spectral interpolation requires at least two redshifts and two frequencies.");
    auto check_axis=[](const vector<double>& grid, const py::array_t<double>& query) {
        vector<double> sorted=grid;
        sort(sorted.begin(), sorted.end());
        for(double value : sorted)
            if(!std::isfinite(value))
                throw invalid_argument("Spectral interpolation grids must be finite.");
        if(adjacent_find(sorted.begin(), sorted.end())!=sorted.end())
            throw invalid_argument("Spectral interpolation grid points must be distinct.");
        if(query.ndim()!=1)
            throw invalid_argument("Spectral interpolation queries must be one-dimensional arrays.");
        auto values=query.unchecked<1>();
        for(py::ssize_t i=0; i<values.shape(0); ++i)
            if(!std::isfinite(values(i)) || values(i)<sorted.front() || values(i)>sorted.back())
                throw invalid_argument("Spectral interpolation queries must be finite and within the stored grid.");
    };
    check_axis(zgrid, zinterp);
    check_axis(xgrid, xinterp);
    for(const auto& row : Dnx)
        for(double value : row)
            if(!std::isfinite(value))
                throw invalid_argument("Spectral interpolation values must be finite.");

    auto numpy=py::module_::import("numpy");
    auto iz=numpy.attr("argsort")(zgrid);
    auto ix=numpy.attr("argsort")(xgrid);
    auto values=numpy.attr("take")(Dnx, iz, py::arg("axis")=0);
    values=numpy.attr("take")(values, ix, py::arg("axis")=1);
    auto spline=py::module_::import("scipy.interpolate").attr("RectBivariateSpline")(
        numpy.attr("take")(zgrid, iz), numpy.attr("take")(xgrid, ix), values,
        py::arg("kx")=min(3, int(zgrid.size())-1),
        py::arg("ky")=min(3, int(xgrid.size())-1));
    auto queries=numpy.attr("meshgrid")(zinterp, xinterp, py::arg("indexing")="ij");
    return spline(queries[py::int_(0)], queries[py::int_(1)], py::arg("grid")=false);
}

py::array_t<double> py_Dnx_array(const py_Solution& self)
{
    py_check_spectrum_shape(self.z, self.x, self.Dnx);
    py::array_t<double> values({self.z.size(), self.x.size()});
    auto out=values.mutable_unchecked<2>();
    for(size_t i=0; i<self.z.size(); ++i)
        for(size_t j=0; j<self.x.size(); ++j)
            out(i,j)=self.Dnx[i][j];
    return values;
}

vector<double> py_reference_temperatures(const py_Solution& self)
{
    if(self.Tg.size()!=self.z.size())
        throw invalid_argument("Intensity conversion requires one Tg value per redshift.");
    vector<double> temperatures;
    temperatures.reserve(self.z.size());
    for(size_t i=0; i<self.z.size(); ++i)
    {
        if(!std::isfinite(self.z[i]) || self.z[i]<0.0 ||
           !std::isfinite(self.Tg[i]) || self.Tg[i]<=0.0)
            throw invalid_argument("Intensity conversion requires finite nonnegative redshifts and positive Tg.");
        temperatures.push_back(self.Tg[i]/(1.0+self.z[i]));
    }
    return temperatures;
}

py::array_t<double> py_calc_DIx(const py::array_t<double>& x,
                                const py::array_t<double>& Dnx,
                                const py::array_t<double>& temperatures)
{
    auto numpy=py::module_::import("numpy");
    const double factor=2.0*const_h/const_cl/const_cl/pow(const_h_kb, 3)*1.0e23;
    auto row_factors=numpy.attr("multiply")(
        numpy.attr("power")(temperatures, 3), factor).attr("reshape")(-1, 1);
    return numpy.attr("multiply")(
        numpy.attr("multiply")(numpy.attr("power")(x, 3.0), Dnx), row_factors);
}

py::dict py_21cm_result(const py_Solution& self)
{
    auto numpy=py::module_::import("numpy");
    py::dict signal;
    signal["z"]=numpy.attr("array")(self.z_21cm);
    signal["dTb"]=numpy.attr("array")(self.dTb_21cm);
    return signal;
}

// Copy the complete, deliberately small Python result into owning NumPy arrays.
py::dict py_result_arrays(const py_Solution& self)
{
    py_check_spectrum_shape(self.z, self.x, self.Dnx);
    if(self.z.empty() || self.x.empty())
        throw invalid_argument("Cannot save a result with no spectrum.");
    for(const auto* values : {&self.Tg, &self.Te, &self.Xe})
        if(values->size()!=self.z.size())
            throw invalid_argument("Cannot save mismatched thermalization histories.");

    auto numpy=py::module_::import("numpy");
    py::dict data;
    data["z"]=numpy.attr("array")(self.z);
    data["x"]=numpy.attr("array")(self.x);
    data["Dnx"]=py_Dnx_array(self);
    data["Tg"]=numpy.attr("array")(self.Tg);
    data["Te"]=numpy.attr("array")(self.Te);
    data["Xe"]=numpy.attr("array")(self.Xe);
    data["nu"]=numpy.attr("array")(self.nu);
    data["DI"]=numpy.attr("array")(self.DI);
    data["Drho_rho_d"]=self.Drho_rho_d;
    data["Jd"]=self.Jd;
    data["run_configuration_json"]=self.run_configuration_json;
    data["21cm_z"]=numpy.attr("array")(self.z_21cm);
    data["21cm_dTb"]=numpy.attr("array")(self.dTb_21cm);
    return data;
}

py_Solution py_restore_result(const py::dict& data)
{
    py_Solution result;
    auto restore_vector=[&](const char* name, vector<double>& destination) {
        if(data.contains(name)) destination=data[name].cast<vector<double>>();
    };
    restore_vector("z", result.z);
    restore_vector("x", result.x);
    if(data.contains("Dnx")) result.Dnx=data["Dnx"].cast<vector<vector<double>>>();
    restore_vector("Tg", result.Tg);
    restore_vector("Te", result.Te);
    restore_vector("Xe", result.Xe);
    restore_vector("nu", result.nu);
    restore_vector("DI", result.DI);
    restore_vector("21cm_z", result.z_21cm);
    restore_vector("21cm_dTb", result.dTb_21cm);
    if(data.contains("Drho_rho_d")) result.Drho_rho_d=data["Drho_rho_d"].cast<double>();
    if(data.contains("Jd")) result.Jd=data["Jd"].cast<double>();
    if(data.contains("run_configuration_json"))
        result.run_configuration_json=data["run_configuration_json"].cast<string>();
    return result;
}

void py_save_solution(const py_Solution& solution, const string oname,
                      const py::array_t<int, py::array::c_style | py::array::forcecast> ids)
{
    if(ids.ndim()>1)
        throw invalid_argument("ids must be an integer or a one-dimensional sequence.");
    py_check_spectrum_shape(solution.z, solution.x, solution.Dnx);
    for(const auto* values : {&solution.Tg, &solution.Te, &solution.Xe})
        if(values->size()!=solution.z.size())
            throw invalid_argument("Cannot save mismatched thermalization histories.");

    vector<int> selected;
    if(ids.size()>0) selected.assign(ids.data(), ids.data()+ids.size());
    for(int& index : selected)
    {
        if(index<-(int)solution.z.size() || index>=(int)solution.z.size())
            throw out_of_range("One or more indices are outside the stored redshift grid.");
        if(index<0) index+=(int)solution.z.size();
    }

    cout << "Writing solution into : " << oname << endl;
    ofstream output(oname, ios::out | ios::trunc);
    if(!output) throw runtime_error("Cannot open solution file: "+oname);
    output.precision(8);
    output << "# z x Dnx Tg[K] Te[K] Xe\n";
    for(int index : selected)
        for(size_t j=0; j<solution.x.size(); ++j)
            output << setw(16) << solution.z[index]
                   << setw(16) << solution.x[j]
                   << setw(16) << solution.Dnx[index][j]
                   << setw(16) << solution.Tg[index]
                   << setw(16) << solution.Te[index]
                   << setw(16) << solution.Xe[index] << '\n';
    if(!output) throw runtime_error("Failed to write solution file: "+oname);
}

void bind_output_classes(py::module_& m)
{
    py::class_<py_Solution>(m, "CTSolution",
        "Small Python thermalization result, independent of native C++ diagnostics.")
        .def(py::init<>())
        .def_readwrite("z", &py_Solution::z, "Redshift grid")
        .def_readwrite("x", &py_Solution::x, "Dimensionless frequency grid")
        .def_readwrite("Dnx", &py_Solution::Dnx, "Spectral distortion on (z, x)")
        .def_readwrite("Tg", &py_Solution::Tg, "Reference blackbody temperature [K]")
        .def_readwrite("Te", &py_Solution::Te, "Electron temperature [K]")
        .def_readwrite("Xe", &py_Solution::Xe, "Free-electron fraction Ne/NH")
        .def_property_readonly("nu", [](const py_Solution& self) {
            return py::module_::import("numpy").attr("array")(self.nu);
        }, "Final physical frequency grid [GHz]")
        .def_property_readonly("DI", [](const py_Solution& self) {
            return py::module_::import("numpy").attr("array")(self.DI);
        }, "Final CMB-relative intensity [Jy/sr]")
        .def_readonly("Drho_rho_d", &py_Solution::Drho_rho_d,
                      "Final fractional energy in the distortion")
        .def_readonly("Jd", &py_Solution::Jd,
                      "Final distortion energy divided by injected energy")
        .def_property_readonly("run_configuration", [](const py_Solution& self) {
            return py::module_::import("json").attr("loads")(self.run_configuration_json);
        }, "Settings passed to the solver after startup")
        .def_property_readonly("signal_21cm", &py_21cm_result,
                               "Optional 21-cm result with z and dTb")
        .def("__repr__", [](const py_Solution& self) {
            ostringstream text;
            text << "<cosmotherm.CTSolution: " << self.z.size() << " redshifts, "
                 << self.x.size() << " frequencies>";
            return text.str();
        })
        .def("get_z", [](const py_Solution& self) {
            return py::module_::import("numpy").attr("array")(self.z);
        })
        .def("get_x", [](const py_Solution& self) {
            return py::module_::import("numpy").attr("array")(self.x);
        })
        .def("get_Dnx", [](const py_Solution& self) { return py_Dnx_array(self); })
        .def("get_Dnx", [](const py_Solution& self, py::array_t<double> z) {
            auto x=py::array(self.x.size(), self.x.data());
            return py_interp_2d_Dnx(self.z, self.x, self.Dnx, z, x);
        }, py::arg("z"))
        .def("get_Dnx", [](const py_Solution& self, py::array_t<double> z,
                            py::array_t<double> x) {
            return py_interp_2d_Dnx(self.z, self.x, self.Dnx, z, x);
        }, py::arg("z"), py::arg("x"))
        .def("get_Tg", [](const py_Solution& self) {
            return py::module_::import("numpy").attr("array")(self.Tg);
        })
        .def("get_Tg", [](const py_Solution& self, py::array_t<double> z) {
            return py_interp_1d(self.z, self.Tg, z);
        }, py::arg("z"))
        .def("get_Te", [](const py_Solution& self) {
            return py::module_::import("numpy").attr("array")(self.Te);
        })
        .def("get_Te", [](const py_Solution& self, py::array_t<double> z) {
            return py_interp_1d(self.z, self.Te, z);
        }, py::arg("z"))
        .def("get_Xe", [](const py_Solution& self) {
            return py::module_::import("numpy").attr("array")(self.Xe);
        })
        .def("get_Xe", [](const py_Solution& self, py::array_t<double> z) {
            return py_interp_1d(self.z, self.Xe, z);
        }, py::arg("z"))
        .def("get_DIx", [](const py_Solution& self) {
            auto numpy=py::module_::import("numpy");
            return py_calc_DIx(numpy.attr("array")(self.x), py_Dnx_array(self),
                               numpy.attr("array")(py_reference_temperatures(self)));
        }, "Intensity relative to the stored Tg blackbody [Jy/sr] on all stored redshifts and frequencies")
        .def("get_DIx", [](const py_Solution& self, py::array_t<double> z) {
            auto numpy=py::module_::import("numpy");
            z=numpy.attr("atleast_1d")(z).cast<py::array_t<double>>();
            auto x=numpy.attr("array")(self.x).cast<py::array_t<double>>();
            auto Dnx=py_interp_2d_Dnx(self.z, self.x, self.Dnx, z, x);
            auto temperatures=py_interp_1d(self.z, py_reference_temperatures(self), z);
            return py_calc_DIx(x, Dnx, temperatures);
        }, py::arg("z"),
           "Intensity relative to the stored Tg blackbody [Jy/sr] at selected redshifts")
        .def("get_DIx", [](const py_Solution& self, py::array_t<double> z,
                            py::array_t<double> x) {
            auto numpy=py::module_::import("numpy");
            z=numpy.attr("atleast_1d")(z).cast<py::array_t<double>>();
            x=numpy.attr("atleast_1d")(x).cast<py::array_t<double>>();
            auto Dnx=py_interp_2d_Dnx(self.z, self.x, self.Dnx, z, x);
            auto temperatures=py_interp_1d(self.z, py_reference_temperatures(self), z);
            return py_calc_DIx(x, Dnx, temperatures);
        }, py::arg("z"), py::arg("x"),
           "Intensity relative to the stored Tg blackbody [Jy/sr] at selected redshifts and frequencies")
        .def("get_21cm", &py_21cm_result,
             "Optional 21-cm result with z and dTb; arrays are empty when disabled");
}
