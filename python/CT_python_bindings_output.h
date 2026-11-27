//========================================================================================
// Author: Sara Evangelista
// Last edited: 2026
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

// Every way of creating a result (solve, load, by hand) ends with this check.
void py_check_solution(const py_Solution& s)
{
    if(s.z.empty() || s.x.empty())
        throw invalid_argument("A result needs at least one redshift and one frequency.");
    if(s.z_spectra.empty())
        throw invalid_argument("A result needs at least one spectrum.");
    if(s.Dnx.size()!=s.z_spectra.size()*s.x.size())
        throw invalid_argument("Dnx must have one row per spectrum redshift and one column per frequency.");
    for(const auto* values : {&s.Tg, &s.Te, &s.Xe})
        if(values->size()!=s.z.size())
            throw invalid_argument("Tg, Te and Xe must have one value per redshift.");
    // Optional histories: may be empty in results built by hand.
    for(const auto* values : {&s.Tz, &s.Drho, &s.XHI, &s.XHII, &s.XHeI, &s.XHeII, &s.XHeIII})
        if(!values->empty() && values->size()!=s.z.size())
            throw invalid_argument("Tz, Drho and the ionization fractions must have one value per redshift.");
    if(!s.DI_N.empty() && s.DI_N.size()!=s.x.size())
        throw invalid_argument("DI_N must have one value per frequency.");
    if(s.z_21cm.size()!=s.dTb_21cm.size())
        throw invalid_argument("21cm z and dTb must have the same length.");
}

// Read-only NumPy view of stored result data. The array uses the result's own
// memory (no copy) and keeps the Python result object alive while it exists.
// Stored data never changes after construction, so views always stay valid.
py::array py_view(const vector<double>& values, vector<py::ssize_t> shape, py::handle owner)
{
    py::array_t<double> view(shape, values.data(), owner);
    view.attr("flags").attr("writeable")=false;
    return view;
}

py::array py_view(const vector<double>& values, py::handle owner)
{
    return py_view(values, {(py::ssize_t)values.size()}, owner);
}

py::array py_Dnx_view(const py::object& self)
{
    const auto& s=self.cast<const py_Solution&>();
    return py_view(s.Dnx, {(py::ssize_t)s.z_spectra.size(), (py::ssize_t)s.x.size()}, self);
}

// Independent, changeable copy for the user (like CAMB and CLASS return).
py::array_t<double> py_copy(const vector<double>& values)
{
    return py::array_t<double>((py::ssize_t)values.size(), values.data());
}

// A query given as one number or a 1D array. 'single' remembers a plain number,
// so the answer can drop that axis again (as NumPy and CLASS do).
struct py_Query
{
    py::array_t<double> values;
    bool single;
};

py_Query py_query(const py::object& query, const string& name)
{
    auto numpy=py::module_::import("numpy");
    py::array values=numpy.attr("asarray")(query, py::arg("dtype")="float64");
    if(values.ndim()>1)
        throw invalid_argument(name+" must be a number or a one-dimensional array.");
    return {numpy.attr("atleast_1d")(values).cast<py::array_t<double>>(), values.ndim()==0};
}

// Remove the axes that were asked for with a single number; a single value
// comes back as a NumPy scalar.
py::object py_drop_single_axes(const py::array& values, bool single_z, bool single_x=false)
{
    py::list shape;
    for(py::ssize_t axis=0; axis<values.ndim(); ++axis)
        if(!(axis==0 && single_z) && !(axis==1 && single_x)) shape.append(values.shape(axis));
    py::object result=values.attr("reshape")(py::tuple(shape));
    if(shape.empty()) return result[py::tuple()];
    return result;
}

string py_range_text(double low, double high)
{
    ostringstream text;
    text << "[" << low << ", " << high << "]";
    return text.str();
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
    if(!numpy.attr("all")(numpy.attr("greater_equal")(zinterp, sorted_z.front())).cast<bool>() ||
       !numpy.attr("all")(numpy.attr("less_equal")(zinterp, sorted_z.back())).cast<bool>())
        throw invalid_argument("Interpolation redshifts must lie within the stored range "
                               +py_range_text(sorted_z.front(), sorted_z.back())+".");
    auto log10=numpy.attr("log10");
    auto interp1d=py::module_::import("scipy.interpolate").attr("interp1d");
    if(log_values)
        return numpy.attr("power")(10, interp1d(log10(zgrid), log10(fvals))(log10(zinterp)));
    return interp1d(log10(zgrid), py::cast(fvals))(log10(zinterp));
}

// Dnx is the (z, x) array returned by py_Dnx_view.
py::array_t<double> py_interp_2d_Dnx(const vector<double> zgrid,
                                     const vector<double> xgrid,
                                     const py::array& Dnx,
                                     const py::array_t<double> zinterp,
                                     const py::array_t<double> xinterp)
{
    if(xgrid.size()<2)
        throw invalid_argument("Spectral interpolation requires at least two frequencies.");
    auto check_axis=[](const vector<double>& grid, const py::array_t<double>& query, const string& name) {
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
                throw invalid_argument("Spectral interpolation "+name+" must be finite and within the stored range "
                                       +py_range_text(sorted.front(), sorted.back())+".");
    };
    if(zgrid.size()<2)
    {
        // Only one spectrum is stored (e.g. a file saved with spectra="final"):
        // it can be interpolated in x, but only at its own redshift.
        auto numpy=py::module_::import("numpy");
        if(!numpy.attr("all")(numpy.attr("equal")(zinterp, zgrid[0])).cast<bool>())
        {
            ostringstream text;
            text << "Only one spectrum is stored (z=" << zgrid[0]
                 << "), so it cannot be interpolated in z; leave z out to use it.";
            throw invalid_argument(text.str());
        }
        check_axis(xgrid, xinterp, "x");
        auto order=numpy.attr("argsort")(xgrid);
        auto row=numpy.attr("take")(numpy.attr("asarray")(Dnx)[py::int_(0)], order);
        auto spline=py::module_::import("scipy.interpolate").attr("CubicSpline")(
            numpy.attr("take")(xgrid, order), row);
        return numpy.attr("tile")(spline(xinterp), py::make_tuple(zinterp.size(), 1));
    }
    check_axis(zgrid, zinterp, "z");
    check_axis(xgrid, xinterp, "x");
    auto numpy=py::module_::import("numpy");
    if(!numpy.attr("all")(numpy.attr("isfinite")(Dnx)).cast<bool>())
        throw invalid_argument("Spectral interpolation values must be finite.");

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

// Reference temperature Tg/(1+z) on the history grid z.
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

// History values (e.g. Tg) at the spectrum redshifts z_spectra: taken directly
// where z_spectra is a stored step (always true for solved or saved results),
// otherwise interpolated (possible for a result built by hand).
vector<double> py_history_at_spectra(const py_Solution& s, const vector<double>& values)
{
    if(s.z_spectra==s.z) return values;
    vector<double> selected;
    for(double redshift : s.z_spectra)
    {
        auto step=std::find(s.z.begin(), s.z.end(), redshift);
        if(step==s.z.end())
            return py_interp_1d(s.z, values, py::array_t<double>(s.z_spectra.size(), s.z_spectra.data()))
                .cast<vector<double>>();
        selected.push_back(values[step-s.z.begin()]);
    }
    return selected;
}

// Reference temperature Tg/(1+z) at the spectrum redshifts z_spectra.
vector<double> py_reference_temperatures_at_spectra(const py_Solution& s)
{
    return py_history_at_spectra(s, py_reference_temperatures(s));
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

py::dict py_21cm_result(const py_Solution& s)
{
    py::dict signal;
    signal["z"]=py_copy(s.z_21cm);
    signal["dTb"]=py_copy(s.dTb_21cm);
    return signal;
}

// The complete, deliberately small Python result as named arrays for saving.
// The arrays are read-only views; NumPy writes them to the archive directly.
py::dict py_result_arrays(const py::object& self)
{
    const auto& s=self.cast<const py_Solution&>();
    py_check_solution(s);
    py::dict data;
    data["z"]=py_view(s.z, self);
    data["x"]=py_view(s.x, self);
    data["z_spectra"]=py_view(s.z_spectra, self);
    data["Dnx"]=py_Dnx_view(self);
    data["Tg"]=py_view(s.Tg, self);
    data["Te"]=py_view(s.Te, self);
    data["Xe"]=py_view(s.Xe, self);
    data["Tz"]=py_view(s.Tz, self);
    data["Drho"]=py_view(s.Drho, self);
    data["XHI"]=py_view(s.XHI, self);
    data["XHII"]=py_view(s.XHII, self);
    data["XHeI"]=py_view(s.XHeI, self);
    data["XHeII"]=py_view(s.XHeII, self);
    data["XHeIII"]=py_view(s.XHeIII, self);
    data["DI_N"]=py_view(s.DI_N, self);
    data["Drho_rho_d"]=s.Drho_rho_d;
    data["Jd"]=s.Jd;
    data["run_configuration_json"]=s.run_configuration_json;
    data["21cm_z"]=py_view(s.z_21cm, self);
    data["21cm_dTb"]=py_view(s.dTb_21cm, self);
    return data;
}

// Build a result from arrays: used by CTSolution(...) and by load_results.
py_Solution py_make_solution(vector<double> z, vector<double> x,
                             const py::array_t<double, py::array::c_style | py::array::forcecast>& Dnx,
                             vector<double> Tg, vector<double> Te, vector<double> Xe,
                             vector<double> DI_N,
                             double Drho_rho_d, double Jd, vector<double> z_spectra)
{
    // Without z_spectra, Dnx has one row per history redshift.
    if(z_spectra.empty()) z_spectra=z;
    if(Dnx.ndim()!=2 || Dnx.shape(0)!=(py::ssize_t)z_spectra.size() || Dnx.shape(1)!=(py::ssize_t)x.size())
        throw invalid_argument("Dnx must be a 2D array of shape (len(z_spectra), len(x)); z_spectra defaults to z.");
    py_Solution result;
    result.z_spectra=std::move(z_spectra);
    result.z=std::move(z);
    result.x=std::move(x);
    result.Dnx.assign(Dnx.data(), Dnx.data()+Dnx.size());
    result.Tg=std::move(Tg);
    result.Te=std::move(Te);
    result.Xe=std::move(Xe);
    result.DI_N=std::move(DI_N);
    result.Drho_rho_d=Drho_rho_d;
    result.Jd=Jd;
    py_check_solution(result);
    return result;
}

py_Solution py_restore_result(const py::dict& data)
{
    auto vector_of=[&](const char* name) {
        return data[name].cast<vector<double>>();
    };
    py_Solution result=py_make_solution(
        vector_of("z"), vector_of("x"),
        data["Dnx"].cast<py::array_t<double, py::array::c_style | py::array::forcecast>>(),
        vector_of("Tg"), vector_of("Te"), vector_of("Xe"),
        vector_of("DI_N"),
        data["Drho_rho_d"].cast<double>(), data["Jd"].cast<double>(),
        vector_of("z_spectra"));
    result.Tz=vector_of("Tz");
    result.Drho=vector_of("Drho");
    result.XHI=vector_of("XHI");
    result.XHII=vector_of("XHII");
    result.XHeI=vector_of("XHeI");
    result.XHeII=vector_of("XHeII");
    result.XHeIII=vector_of("XHeIII");
    result.z_21cm=vector_of("21cm_z");
    result.dTb_21cm=vector_of("21cm_dTb");
    result.run_configuration_json=data["run_configuration_json"].cast<string>();
    py_check_solution(result);
    return result;
}

// Plain text export from the original interface. Not available from Python at the
// moment: see the note at save_solution in CT_python_bindings.cpp.
void py_save_solution(const py_Solution& solution, const string oname,
                      const py::array_t<int, py::array::c_style | py::array::forcecast> ids)
{
    if(ids.ndim()>1)
        throw invalid_argument("ids must be an integer or a one-dimensional sequence.");
    py_check_solution(solution);

    vector<int> selected;
    if(ids.size()>0) selected.assign(ids.data(), ids.data()+ids.size());
    const int nspectra=(int)solution.z_spectra.size();
    for(int& index : selected)
    {
        if(index<-nspectra || index>=nspectra)
            throw out_of_range("One or more indices are outside the stored spectra.");
        if(index<0) index+=nspectra;
    }
    const auto Tg=py_history_at_spectra(solution, solution.Tg);
    const auto Te=py_history_at_spectra(solution, solution.Te);
    const auto Xe=py_history_at_spectra(solution, solution.Xe);

    cout << "Writing solution into : " << oname << endl;
    ofstream output(oname, ios::out | ios::trunc);
    if(!output) throw runtime_error("Cannot open solution file: "+oname);
    output.precision(8);
    output << "# z x Dnx Tg[K] Te[K] Xe\n";
    const size_t nx=solution.x.size();
    for(int index : selected)
        for(size_t j=0; j<nx; ++j)
            output << setw(16) << solution.z_spectra[index]
                   << setw(16) << solution.x[j]
                   << setw(16) << solution.Dnx[index*nx+j]
                   << setw(16) << Tg[index]
                   << setw(16) << Te[index]
                   << setw(16) << Xe[index] << '\n';
    if(!output) throw runtime_error("Failed to write solution file: "+oname);
}

// Tg, Te or Xe: the stored history when z is omitted, otherwise interpolated.
py::object py_get_history(const py_Solution& s, const vector<double>& values, const py::object& z)
{
    if(values.empty())
        throw invalid_argument("This history is not stored in this result.");
    if(z.is_none()) return py_copy(values);
    auto query=py_query(z, "z");
    return py_drop_single_axes(py_interp_1d(s.z, values, query.values), query.single);
}

// Dnx on the stored grid; an omitted z or x means "use the stored grid" on that axis.
py::object py_get_Dnx(const py::object& self, const py::object& z, const py::object& x)
{
    const auto& s=self.cast<const py_Solution&>();
    if(z.is_none() && x.is_none()) return py_copy(s.Dnx).attr("reshape")(s.z_spectra.size(), s.x.size());
    auto zq=z.is_none() ? py_Query{py_copy(s.z_spectra), false} : py_query(z, "z");
    auto xq=x.is_none() ? py_Query{py_copy(s.x), false} : py_query(x, "x");
    return py_drop_single_axes(py_interp_2d_Dnx(s.z_spectra, s.x, py_Dnx_view(self), zq.values, xq.values),
                               zq.single, xq.single);
}

// Intensity relative to the stored Tg blackbody; same z/x rules as py_get_Dnx.
py::object py_get_DI(const py::object& self, const py::object& z, const py::object& x)
{
    const auto& s=self.cast<const py_Solution&>();
    auto numpy=py::module_::import("numpy");
    auto zq=z.is_none() ? py_Query{py_copy(s.z_spectra), false} : py_query(z, "z");
    auto xq=x.is_none() ? py_Query{py_copy(s.x), false} : py_query(x, "x");
    py::array Dnx=(z.is_none() && x.is_none()) ? py_Dnx_view(self)
        : py::array(py_interp_2d_Dnx(s.z_spectra, s.x, py_Dnx_view(self), zq.values, xq.values));
    // Temperatures come from the full history, even when fewer spectra are stored.
    py::array temperatures=z.is_none() ? py::array(numpy.attr("array")(py_reference_temperatures_at_spectra(s)))
        : py::array(py_interp_1d(s.z, py_reference_temperatures(s), zq.values));
    return py_drop_single_axes(py_calc_DIx(xq.values, Dnx, temperatures), zq.single, xq.single);
}

void bind_output_classes(py::module_& m)
{
    py::class_<py_Solution>(m, "CTSolution",
        "Result of solve_thermalization_problem.\n\n"
        "Arrays come from the ``get_`` methods; each call returns a new copy.\n"
        "Leave optional z or x out to return values at the stored points.\n"
        "Supply redshifts or frequencies to interpolate within the stored range.\n"
        "A single number returns the result at one point; a list keeps the\n"
        "corresponding array dimension.\n\n"
        "Example: result.get_Te() returns the electron temperature on the stored\n"
        "grid; add z=... to interpolate.")
        .def(py::init(&py_make_solution), py::kw_only(),
             py::arg("z"), py::arg("x"), py::arg("Dnx"),
             py::arg("Tg"), py::arg("Te"), py::arg("Xe"),
             py::arg("DI_N")=vector<double>(),
             py::arg("Drho_rho_d")=0.0, py::arg("Jd")=0.0, py::arg("z_spectra")=vector<double>(),
             "Build a result from arrays, e.g. for tests. Dnx has shape (len(z_spectra), len(x)); "
             "z_spectra defaults to z.")
        // Results never change after creation, so a copy can share nothing and
        // pickling (e.g. returning results from multiprocessing workers) stores
        // the same named arrays that save_results writes.
        .def("__copy__", [](const py_Solution& self) { return py_Solution(self); })
        .def("__deepcopy__", [](const py_Solution& self, const py::dict&) { return py_Solution(self); },
             py::arg("memo"))
        .def(py::pickle(
            [](const py::object& self) { return py_result_arrays(self); },
            [](const py::dict& state) { return py_restore_result(state); }))
        .def_readonly("Drho_rho_d", &py_Solution::Drho_rho_d,
                      "Final fractional energy in the distortion")
        .def_readonly("Jd", &py_Solution::Jd,
                      "Final distortion energy divided by injected energy")
        .def_property_readonly("run_configuration", [](const py_Solution& self) {
            return py::module_::import("json").attr("loads")(self.run_configuration_json);
        }, "Settings passed to the solver after startup")
        .def("__repr__", [](const py_Solution& self) {
            ostringstream text;
            text << "<cosmotherm.CTSolution: " << self.z.size() << " redshifts, ";
            // A saved file may keep fewer spectra than history steps.
            if(self.z_spectra!=self.z)
                text << self.z_spectra.size() << (self.z_spectra.size()==1 ? " stored spectrum, " : " stored spectra, ");
            text << self.x.size() << " frequencies>";
            return text.str();
        })
        .def("get_z", [](const py_Solution& s) { return py_copy(s.z); }, "Redshift grid of the histories (Tg, Te, Xe)")
        .def("get_z_spectra", [](const py_Solution& s) { return py_copy(s.z_spectra); },
             "Redshifts of the stored spectra (rows of get_Dnx()); may differ from the history grid get_z(), for example when an archive keeps fewer spectra.")
        .def("get_x", [](const py_Solution& s) { return py_copy(s.x); }, "Dimensionless frequency grid")
        .def("get_Dnx", &py_get_Dnx, py::arg("z")=py::none(), py::arg("x")=py::none(),
             "Spectral distortion, shape (len(z), len(x)). On get_z_spectra() and get_x() by default; "
             "interpolates at supplied z and x when those axes have enough stored samples.")
        .def("get_Tg", [](const py_Solution& s, const py::object& z) { return py_get_history(s, s.Tg, z); },
             py::arg("z")=py::none(), "Reference blackbody temperature [K]. On get_z(), or interpolated at z.")
        .def("get_Te", [](const py_Solution& s, const py::object& z) { return py_get_history(s, s.Te, z); },
             py::arg("z")=py::none(), "Electron temperature [K]. On get_z(), or interpolated at z.")
        .def("get_Xe", [](const py_Solution& s, const py::object& z) { return py_get_history(s, s.Xe, z); },
             py::arg("z")=py::none(), "Free-electron fraction Ne/NH. On get_z(), or interpolated at z.")
        .def("get_Tz", [](const py_Solution& s, const py::object& z) { return py_get_history(s, s.Tz, z); },
             py::arg("z")=py::none(), "CMB temperature T0*(1+z) [K]. On get_z(), or interpolated at z.")
        .def("get_Drho", [](const py_Solution& s, const py::object& z) { return py_get_history(s, s.Drho, z); },
             py::arg("z")=py::none(),
             "Te/Tg - 1. Named as in the original interface and the C++ history; not an energy density. On get_z(), or interpolated at z.")
        .def("get_XHI", [](const py_Solution& s, const py::object& z) { return py_get_history(s, s.XHI, z); },
             py::arg("z")=py::none(), "Neutral hydrogen fraction NHI/NH. On get_z(), or interpolated at z.")
        .def("get_XHII", [](const py_Solution& s, const py::object& z) { return py_get_history(s, s.XHII, z); },
             py::arg("z")=py::none(), "Ionized hydrogen fraction NHII/NH. On get_z(), or interpolated at z.")
        .def("get_XHeI", [](const py_Solution& s, const py::object& z) { return py_get_history(s, s.XHeI, z); },
             py::arg("z")=py::none(), "Neutral helium fraction NHeI/NH. On get_z(), or interpolated at z.")
        .def("get_XHeII", [](const py_Solution& s, const py::object& z) { return py_get_history(s, s.XHeII, z); },
             py::arg("z")=py::none(), "Singly ionized helium fraction NHeII/NH. On get_z(), or interpolated at z.")
        .def("get_XHeIII", [](const py_Solution& s, const py::object& z) { return py_get_history(s, s.XHeIII, z); },
             py::arg("z")=py::none(), "Doubly ionized helium fraction NHeIII/NH. On get_z(), or interpolated at z.")
        .def("get_DI", &py_get_DI, py::arg("z")=py::none(), py::arg("x")=py::none(),
             "Intensity relative to the stored Tg blackbody [Jy/sr], shape (len(z), len(x)). "
             "On get_z_spectra() and get_x() by default; interpolates at supplied z and x "
             "when those axes have enough stored samples.")
        .def("get_DI_N", [](const py_Solution& s) {
                 if(s.DI_N.empty())
                     throw invalid_argument("DI_N is not stored in this result.");
                 return py_copy(s.DI_N); },
             "Final number-conserving intensity [Jy/sr], relative to the blackbody with the same photon number (temperature shift removed). On get_x(), without interpolation.")
        .def("get_21cm", &py_21cm_result,
             "Optional 21-cm result with z and dTb; arrays are empty when disabled");
}
