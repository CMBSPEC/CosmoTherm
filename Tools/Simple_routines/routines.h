//======================================================================================
// Author: Jens Chluba
// first implementation: Jan 2002
// last modification: Feb 2018
//
// Purpose: collection of several simple routines
//======================================================================================
// Feb 2018: added Gaussian function (why not earlier??) and tanh-switch
// Oct 2013: added Ei(x) function
// Jul 2012: fixed a memory problem with gsl-1.15 compatibility of splines.
// Jun 2012: fixed a memory issue with spline setup routines.
// Jan 2012: added simple routines to load tables of data and create splines
// Dec 2011: added routines for Gamma and incomplete Gamma functions

/**
 * @file routines.h
 * @brief Small general-purpose helpers used all over CosmoTherm.
 *
 * A collection of small, independent helpers rather than a module with one job:
 * special functions (Gaussian, error function, Gamma, Bessel), an interpolation
 * layer built on GSL splines, readers for tabulated data files, grid setup,
 * summation, directory handling, and a few OpenMP wrappers. Nearly every file in
 * the code includes it.
 */

#ifndef ROUTINES_H
#define ROUTINES_H

#include <iostream>
#include <string>
#include <vector>
#include <complex>
#include <tuple>
#include <functional>
#include <algorithm>

#include <gsl/gsl_spline.h>

#include <boost/math/interpolators/cardinal_cubic_b_spline.hpp>
//#include <boost/math/interpolators/cubic_b_spline.hpp>

using namespace std;

//======================================================================================
// Special functions
//======================================================================================

/**
 * @name Special functions
 *
 * The mathematical helpers the physics is built out of. Several are thin wrappers
 * around GSL, so the rest of the code does not name GSL directly.
 *
 * Dawson_Int(), erf_JC() and erfc_JC() are **rational approximations from
 * H. M. Antia** - polynomial ratios fitted over a few ranges of x, good to about
 * 1 part in 10^15 and far quicker than doing the integral.
 * The coefficients have not been traced to a publication.
 */
///@{

/**
 * @brief simple normalized Gaussian
 *
 * Unit area, so the peak is 1/(sqrt(2 pi) sigma).
 *
 * @note The exponent is capped at 200: past 20 sigma the result sits on a floor
 *       of about 5.5e-88/sigma rather than reaching zero.
 */
double Gaussian(double x, double x0, double sigma);

/**
 * @brief simple tanh-switch
 *
 * A smooth step down: 1 for x well below x0, 0.5 at x0, 0 well above. `sigma`
 * sets the width of the transition.
 */
double tanh_switch(double x, double x0, double sigma);

/**
 * @brief Dawson integral; Based on H. M. Antia
 *
 * F(x) = exp(-x^2) int_0^x exp(y^2) dy.
 */
double Dawson_Int(const double &x);

/**
 * @brief Error function for a real argument; from H. M. Antia
 *
 * erf(x) = 2/sqrt(pi) int_0^x exp(-t^2) dt.
 */
double erf_JC(const double &x);

/**
 * @brief complementary Error function for a real argument; from H. M. Antia
 *
 * @note Prefer this to `1.0-erf_JC(x)` for large x: above |x| = 2 it approximates
 *       x exp(x^2) erfc(x) directly rather than subtracting, so it keeps its digits.
 */
double erfc_JC(const double &x);

/**
 * @brief Gamma-function
 *
 * Gamma(n+1) = n! for whole numbers. Wraps GSL, with the argument capped at 500.
 *
 * @note The cap does not prevent an overflow - Gamma passes the largest double at
 *       about x = 171, and GSL's default error handler then ends the run.
 */
double Gamma_JC(const double &x);

// JC: fixed switching of variables [Feb 2023]
/**
 * @brief incomplete Gamma-function
 *
 * The upper one: Gamma(x, a) = int_a^inf t^(x-1) exp(-t) dt.
 *
 */
double Gamma_JC(const double &x, const double &a);

/// @brief Ei(x) = - E_1(-x) = - int_{-x}^infty e^{-t}/t dt
double Ei_JC(double x);

/**
 * @brief The scaled exponential integral, exp(-x) Ei(x).
 *
 * @warning The scaling is exp(**minus** x), not exp(+x) as the name suggests -
 *          this wraps GSL's `gsl_sf_expint_Ei_scaled`.
 */
double ex_Ei_JC(double x);

/// @brief modified Bessel function exp(x) K1(x)
///
/// Order 1, second kind. The exp(x) factor keeps the value sensible where K_n itself would underflow.
double scaled_BesselK1(double x);

/// @brief modified Bessel function exp(x) K2(x). @see scaled_BesselK1()
double scaled_BesselK2(double x);

/**
 * @brief Gauss hypergeometric function 2F1(a, b; c; x).
 * @note GSL evaluates the series directly, so it needs |x| < 1.
 */
double hyper_geom_2F1(double a, double b, double c, double x);

/**
 * @brief Larger of two doubles.
 *
 * Exists so that a comparison mixing an `int` and a `double` works: `std::max`
 * needs both arguments the same type and will not deduce one from `max(n, 500.0)`.
 */
double max(double a, double b);
/// @brief Smaller of two doubles. @see max()
double min(double a, double b);

/**
 * @brief n! returned as a double.
 *
 * Exact product below n = 20, Stirling's formula with a correction series above.
 *
 * @note Returns infinity past about n = 170; use log10factorial() beyond that.
 */
double factorial(int n);

/**
 * @brief log10(n!). Split like factorial(): exact below n = 20, Stirling above.
 *
 * Use this rather than `log10(factorial(n))` for large n - it stays finite well
 * past the point where n! itself overflows.
 */
double log10factorial(int n);

/**
 * @brief log10(n!) by the exact sum of logarithms, with no Stirling shortcut.
 * @note Recursive, so it costs a stack frame per unit of n.
 */
double log10factorial_full(int n);

/**
 * @brief The Stirling correction series on its own, without the factorial.
 */
double factorial_corrfac(int n);

/**
 * @brief == 1-exp(-x)
 *
 * A function of its own because writing it directly loses accuracy at small x,
 * where exp(-x) is close to 1 and the subtraction throws away digits. Below
 * x = 0.001 it uses a series instead.
 */
double one_minus_exp_mx(double x);

/**
 * @brief == 1/(exp(x)-1)
 *
 * The blackbody occupation number at x = h nu / k T. Built on one_minus_exp_mx()
 * so that it stays accurate at small x.
 */
double nbb_func(double x);

/**
 * @brief == 1+nbb(x)
 *
 * That is 1/(1-exp(-x)); the emission partner of nbb_func().
 */
double nbbp1_func(double x);

///@}

//======================================================================================
/// @brief Computed accurately for small del: (1+del)^alpha - 1
double special_func_photon_integrals(double del, double alpha);

//======================================================================================
// checking for nan
//======================================================================================
bool isnan_JC(double a); ///< checking for nan

/**
 * @brief simple error message
 *
 * Prints `funcname` and `message`, then exits the program with code `k`.
 */
void throw_error(string funcname, string message, int k=1);

/// @brief Same as throw_error() above, and also prints a value with the message.
void throw_error(string funcname, string message, double val, int k=1);

//======================================================================================
// routines for interpolation; based in GSL
//======================================================================================

/**
 * @name The spline memory
 *
 * A spline is not handed back to the caller. Building one stores it in a table
 * inside `routines.cpp` and returns an `int`, its *memory index*; every later
 * call passes that index back in. So a class that interpolates something keeps
 * an `int` member, not a spline object. The table is global, so an index is
 * valid anywhere, and a freed slot is reused by the next spline built.
 *
 * @see @ref interp_1d and the classes under it, which hold the index for you and
 *      free the spline when they go out of scope. Prefer those in new code.
 */
///@{

/**
 * @brief Lowest x value the spline was built from.
 *
 * Use these to check a value is in range before evaluating, since going outside
 * the data stops the program rather than extrapolating. If the spline was built
 * in log x, this is a log too. `mess` is unused, kept for debugging.
 */
double Get_xmin_spline(int memindex, string mess = "");

/// @brief Highest x value the spline was built from. @see Get_xmin_spline()
double Get_xmax_spline(int memindex, string mess = "");

/// @brief Both ends at once, as `{xmin, xmax}`. @see Get_xmin_spline()
vector<double> Get_xmin_max_spline(int memindex, string mess = "");

/**
 * @brief Build a cubic spline through a set of points and keep it in memory.
 *
 * `za` must be sorted smallest first - GSL stops the program otherwise. The
 * arrays are copied. `variable` is only a label, printed by show_spline_memory(),
 * but it is what tells you which spline a slot belongs to when something breaks.
 * With `preserve_shape`, use Steffen interpolation to avoid overshooting the
 * supplied values between adjacent points; otherwise use a natural cubic spline.
 *
 * @return The memory index to pass to every later call for this spline.
 */
int calc_spline_coeffies_JC(int nxi, const double *za, const double *ya,
                            string variable="", bool preserve_shape=false);

/**
 * @brief Claim a spline slot now and fill it in later.
 *
 * Builds a placeholder spline of the straight line y = x on [0, 2], so the slot
 * is valid before there is real data in it. For objects that need an index the
 * moment they are constructed; call update_spline_coeffies_JC() afterwards.
 */
int set_trivial_spline(string variable="");

/**
 * @brief Replace the points of an existing spline, keeping its memory index.
 *
 * Use this rather than freeing and rebuilding when a spline is refitted during a
 * run: everything holding the index carries on working. The number of points may
 * change, and an empty `variable` keeps the old name.
 * `preserve_shape` selects the same interpolation method as at construction.
 *
 * @note Stops the program if the slot has been freed or was never set.
 */
void update_spline_coeffies_JC(int memindex, int nxi,
                               const double *za, const double *ya,
                               string variable="", bool preserve_shape=false);

/**
 * @brief Evaluate a spline at x.
 *
 * No extrapolation: x must lie inside the range the spline was built from, and
 * outside it GSL stops the program. A value a hair beyond either end is nudged
 * back in.
 *
 * @note Nothing here knows how the spline was built, so if it was built from
 *       logs, x must be a log and the answer is a log. The @ref interp_1d
 *       classes below take care of that.
 */
double calc_spline_JC(double x, int memindex, string mess="");

/**
 * @brief Slope dy/dx of the spline at x.
 *
 * Same rules as calc_spline_JC(), except that x is not nudged at the ends, so a
 * value even slightly outside the range stops the program.
 */
double calc_spline_deriv_JC(double x, int memindex, string mess="");

/**
 * @brief Free one spline and mark its slot for reuse.
 *
 * An index past the end of the table is ignored. `mess` is kept in the table, so
 * show_spline_memory() can say who deleted the spline.
 */
// #todo freeing the same index twice puts that slot on the free list twice, so
// the next two splines built are handed the same index and quietly share one
// spline. The bookkeeping should only run if the slot was actually allocated.
void free_spline_JC(int memindex, string mess="");

/**
 * @brief Free every spline and empty the table.
 *
 * Called at native program shutdown. Every memory index handed out so far becomes
 * invalid. The current implementation clears the table but retains its free-slot
 * list, so this is not a reset for building new splines in the same process.
 * Prints a message when `verbosity` is 3 or more.
 */
void free_all_splines_JC(int verbosity=0);

/**
 * @brief Print every slot in the table with the name it was built under.
 *
 * The debugging tool for the spline memory: what is still held, and which spline
 * an index belongs to.
 */
void show_spline_memory();

///@}


//======================================================================================
// load tables of data (added Jan 2012)
//======================================================================================

/**
 * @brief Read a table of numbers out of a text file.
 *
 * The file should hold `cols` numbers per row, separated by spaces, and nothing
 * else. Returns one inner vector per row. Stops the program if the file will not
 * open.
 *
 * @warning Line breaks are not used at all: the numbers are read one after
 *          another and cut into rows every `cols` values. A row with an extra or
 *          a missing number therefore shifts everything after it into the wrong
 *          column instead of raising an error. There is no comment character.
 */
vector<vector<double> > load_data_from_file(string fname, int cols, bool showmess=0);

/**
 * @brief Read a table of numbers and build a spline through each column.
 *
 * The first column is x and every other is a y read against it, so `cols` columns
 * give `cols-1` splines. This is how a tabulated rate or spectrum becomes
 * something evaluable at any x during a run.
 *
 * `logx` and `logy` take the log of the data before fitting, which is worth doing
 * over many orders of magnitude - but then you must pass `log(x)` to
 * calc_spline_JC(), and what comes back is `log(y)`.
 *
 * `spline_mem_indices` is the output: resized to `cols` and filled with each y
 * column's memory index, with the last entry left as -1.
 *
 * @note Rows may run either way: descending x is turned round before fitting.
 *       The file is read as in the plain load_data_from_file() above, with the
 *       same trap about rows of the wrong length.
 */
void load_data_from_file(string fname, int cols,
                         vector<int> &spline_mem_indices,
                         bool logx, bool logy, bool showmess=0);

/// @brief load_data_from_file() with log x and linear y, and no messages printed.
void load_data_from_file_loglin(string fname, int cols, vector<int> &spline_mem_indices);
/// @brief load_data_from_file() with log x and log y, and no messages printed.
void load_data_from_file_loglog(string fname, int cols, vector<int> &spline_mem_indices);


//======================================================================================
/**
 * @brief One-shot local polynomial interpolation. `xa`/`ya` are plain arrays,
 * not a spline - nothing is created or stored, and no memory index comes out.
 *
 * Each call takes the `npol` points of `xa` nearest to `x`, fits a polynomial of
 * degree `npol-1` through just those points, evaluates it at `x`, then throws the
 * polynomial away - the next call builds a fresh one. `dy` is that fit's own
 * estimate of how much its last correction step changed the answer: a rough
 * sense of the error, not a guarantee.
 *
 * @warning Asking for an `x` outside the range of `xa` is not refused: the fit
 *          is done on the nearest points available and the polynomial is
 *          followed out beyond the data, with no warning and no limit on how
 *          far. Check the range yourself first - see check_xrange().
 */
void polint_JC(const double *xa, const double *ya, int na, const double x, int npol,
               double *y, double *dy);

/**
 * @brief Same as polint_JC(), but told where in `xa` to start looking for `x`.
 *
 * `istart` is read, then set to where `x` was found. Walking through increasing
 * `x` and passing the same variable back in each call saves searching the whole
 * array from the start every time. Just an index into `xa`, with no spline or
 * accelerator involved - the other overload is this one always started at 0.
 */
void polint_JC(const double *xa, const double *ya, int na, const double x, int &istart,
               int npol, double *y, double *dy);

//======================================================================================
// simple grid setup
//======================================================================================

/**
 * @brief Fill an array with a grid of points running from x0 to xm.
 *
 * The workhorse behind every frequency and redshift grid in the code. `xarr` must
 * already hold `npts` elements. `method_flag` picks the spacing: 0 linear,
 * 1 logarithmic (needs x0 and xm positive), 2 log-linear.
 *
 * @warning Any other `method_flag` makes the program ask for one on standard
 *          input and wait, so a scripted run simply hangs.
 */
void init_xarr(double x0, double xm, double *xarr, int npts, int method_flag, int mess_flg);
/**
 * @brief Same as init_xarr() above, with mess_flag = 1 (always prints the message).
 */
void init_xarr(double x0, double xm, double *xarr, int npts, int method_flag);

/**
 * @brief Same as init_xarr() above, but resizes the vector for you.
 * @return `npts`, the number of points written.
 */
int init_xarr(double x0, double xm, vector<double> &xarr,
              int npts, int method_flag, bool mess);

/**
 * @brief Log-spaced grid whose number of points is set by the range it covers.
 *
 * You give `logdens` points per decade rather than a total, so the resolution
 * stays the same whatever range you ask for. Returns the number of points, never
 * fewer than 5.
 */
int init_xarr_dens(double x0, double xm, vector<double> &xarr, int logdens, bool mess=0);

//======================================================================================
/**
 * @brief Pause and wait for the user to press return.
 *
 * A debugging pause: it prints " To go on press return! " and stops there.
 *
 * @warning The run does not carry on until someone actually presses return. If
 *          nobody is at the keyboard - a batch job, a queued cluster run,
 *          anything started from a script - it waits for ever rather than
 *          stopping with an error, so the job looks busy while doing nothing.
 *          Take these out before leaving code to run on its own.
 */
void wait_f_r();

/// @brief Same as wait_f_r(), printing `mess` above the prompt.
void wait_f_r(string mess);

/// @brief Same as wait_f_r(), printing `num` above the prompt.
void wait_f_r(int num);

/// @brief Same as wait_f_r(), printing `num` above the prompt.
void wait_f_r(double num);

//======================================================================================
/**
 * @brief Binary search: sets `j` to the index with `xx[j] <= x`.
 *
 * Works on ascending or descending `xx`, and returns the first or last index
 * rather than failing when `x` is outside the table. Indices run 0 to n-1.
 */
void locate_JC(const double xx[], unsigned long n, double x, unsigned long *j);

/**
 * @brief Search that starts from the guess in `jlo` and widens out from there.
 *
 * Meant for a sequence of nearby `x`, where the previous answer is a good
 * starting point.
 *
 * @warning Indices run 1 to n here, not 0 to n-1 as in locate_JC(): it reads
 *          `xx[1]` and `xx[n]`, so an ordinary n-element array is read one past
 *          the end. Nothing calls it at present.
 */
void hunt(const double xx[], unsigned long n, double x, unsigned long *jlo);

//======================================================================================
// i/o modules
//======================================================================================
/// @brief Turn an integer into a string: 42 becomes "42".
string int_to_string(int i);

/// @brief Same, zero-padded to at least `ni` characters: (7, 3) gives "007".
/// Used for numbered output filenames, so they sort in order.
string int_to_string(int i, int ni);

//======================================================================================
// root-finding methods
//======================================================================================
/**
 * @name Root finding
 *
 * All of these look for a point between `x1` and `x2` where `func` crosses
 * zero, to a relative accuracy `xacc`. The crossing must be bracketed: `func`
 * has to have opposite signs at the two ends.
 *
 * @warning They never stop the run on failure. If the root is not bracketed, or
 *          the iteration limit is reached, they print a line to stderr and
 *          **return `x2`** - a number that looks like an answer and cannot be
 *          told apart from one. Check the result if it matters.
 */
///@{

/// @brief Root by bisection: halve the interval, keep the half that still
/// brackets the crossing. Gives up after 40 halvings.
/// @note Nothing in CosmoTherm calls this; the Brent versions are used instead.
double find_root(double (* func)(double *), double x1, double x2, double xacc);

/// @brief Root by Brent's method: bisection combined with interpolation, so it
/// closes in on the answer faster while staying as safe. Gives up after 100 steps.
double find_root_brent(double (* func)(double *), double x1, double x2, double xacc);

/**
 * @brief Brent's method where the function has fixed parameters besides `x`.
 *
 * The solver varies one number, `x`. Anything else the function needs but that
 * stays fixed during the search - a target value, another object to ask - is
 * passed through `p`. Put those parameters in a struct, hand over its address
 * as `p`, and cast `p` back to that struct inside `func`. The solver carries
 * `p` along untouched and never looks inside it, which is what lets one solver
 * serve functions with completely different parameters.
 *
 * @note `p` is written twice in the signature: once as the second argument of
 *       `func`, once as the argument of this function. It is the same pointer -
 *       what you pass here is handed to `func` on every call. (The name inside
 *       the function-pointer type is decorative; the compiler ignores it, and
 *       the definition in `routines.cpp` calls the outer one `para`.)
 *
 * `call` names the caller in the error message.
 */
double find_root_brent(double (* func)(double *, void *p), void *p,
                       double x1, double x2, double xacc, string call="");

///@}

//======================================================================================
// for xmgrace output
//======================================================================================
/**
 * @brief Plot y against x with xmgrace, on linear, log-y or log-log axes.
 *
 * @warning Only works in a build with Grace. Without it these print an error
 *          and end the run, so do not leave one in code that must survive on a
 *          machine without Grace.
 */
void plot_xy_function_linear(const vector<double> &xarr, const vector<double> &yarr);

/// @brief Same as plot_xy_function_linear(), with a logarithmic y axis.
void plot_xy_function_log   (const vector<double> &xarr, const vector<double> &yarr);

/// @brief Same as plot_xy_function_linear(), with both axes logarithmic.
void plot_xy_function_loglog(const vector<double> &xarr, const vector<double> &yarr);

//======================================================================================
// Wigner 3J symbol (added 17.05.2011)
//======================================================================================
double Wigner_3J_Symbol(int j1, int j2, int j3, int m1, int m2, int m3);

//======================================================================================
// divide and conquer sum
//======================================================================================
/**
 * @brief Sum of an array, added in halves rather than straight through.
 *
 * "Divide and conquer": it splits the array in two and recurses down to blocks
 * of four. This is about accuracy, not speed - adding a long list left to right
 * lets rounding error build up, and halving keeps the partial sums closer in
 * size, which loses far fewer digits.
 */
double DC_sum(const double *yarr, int M);

/// @brief Same as DC_sum() above, taking a vector instead of a pointer and length.
double DC_sum(const vector<double> &yarr);

//======================================================================================
// divide and conquer sum of product
//======================================================================================
/// @brief Sum of `yarr[i]*zarr[i]`, halved the same way as DC_sum().
double DC_sumprod(const double *yarr, const double *zarr, int M);

/// @brief Same as DC_sumprod() above, taking vectors instead of pointers and a length.
double DC_sumprod(const vector<double> &yarr, const vector<double> &zarr);


//======================================================================================
// for checking, creating and deleting directories
//======================================================================================
bool check_if_dir_exists(string dir);
void create_directory_if_it_does_not_exist(string dir, bool message=1);
/**
 * @brief Mark a file as runnable, as `chmod +x` does on the command line.
 *
 * A file that has just been written cannot be run until this is done.
 * CosmoTherm uses it on the shell scripts it writes for batch runs, so that
 * they can then be launched. Prints a line as it goes.
 *
 * Sets the permissions to 0754: the owner may read, write and run it, their
 * group may read and run it, everyone else may only read it.
 */
void change_to_executable(string fname);

//======================================================================================
/**
 * @brief log of the Gamma function for a complex argument z.
 *
 * Stirling's series for |z| > 10, a power series for |z| < 0.01.
 *
 * @note Nothing in CosmoTherm calls this or the three below.
 */
complex<double> LnGamma_func(complex<double> z);

/**
 * @brief log of Lambda, where Lambda == Gamma(a) Gamma(b) / Gamma(c) Gamma(d)
 */
complex<double> LnLambda_func(complex<double> a, complex<double> b,
                              complex<double> c, complex<double> d);

/// @brief Re[H(i x)] is computed, x>0
/// H is the harmonic number, 1 + 1/2 + 1/3 + ... + 1/n.
double Harmonic_number_Re(double x);

/// @brief Im[H(i x)] is computed, x>0. @see Harmonic_number_Re()
double Harmonic_number_Im(double x);


//======================================================================================
// Check variable range
//======================================================================================
/**
 * @brief Is `x` inside the range covered by `xa`? Returns true if so.
 *
 * Only looks at the two ends of `xa`, either way round, so the table may
 * ascend or descend. With `show` set it also prints the range and `mess` to
 * stderr when `x` falls outside. Checking only - it stops nothing by itself.
 */
bool check_xrange  (double x  , const vector<double> &xa  , bool show=1, string mess="x");
/// @brief Same for a table already in logs. @see check_xrange()
bool check_lgxrange(double lgx, const vector<double> &lgxa, bool show=1, string mess="x");

//======================================================================================
/// @brief Where an interpolation window of `npol` points around `x` should
/// start - not the index of `x` itself.
/// @note Only right on an evenly spaced, ascending grid: the step is read from
///       `xa[1]-xa[0]` alone.
unsigned int get_start_index_interpol(double x, const vector<double> &xa, int npol);

// ========================================================================== //
// ============================== TK Functions ============================== //
// ========================================================================== //

/**
 * @brief Evaluate a polynomial at `x`.
 *
 * @warning `coeffs` runs from the **lowest** power up: `coeffs[0]` is the
 *          constant term, `coeffs[1]` multiplies x, and so on. This is the
 *          reverse of MATLAB's and numpy's `polyval`.
 */
double polyval(double x, vector<double> coeffs);

/// @brief Fit a parabola through three points and return its turning point as
/// (x, y). Works for a peak or a trough; the three x must be distinct.
tuple<double, double> find_parabolic_peak(double x1, double y1, double x2, double y2, double x3, double y3);

/// @brief Same as find_parabolic_peak() above, taking the points as (x, y) pairs.
tuple<double, double> find_parabolic_peak(tuple<double, double> p1, tuple<double, double> p2, tuple<double, double> p3);

/**
 * @brief Indices of the local turning points in `y_vals`.
 *
 * Maxima **and** minima together, in the order they occur; compare each point
 * with its two neighbours. The first and last points are never returned, since
 * they have no neighbour on one side.
 */
vector<size_t> arg_local_extrema(vector<double> x_vals, vector<double> y_vals);

/// @brief The same turning points as arg_local_extrema(), returned as (x, y) values rather than indices.
tuple<vector<double>, vector<double>> find_local_extrema(vector<double> x_vals, vector<double> y_vals);

/// @brief Apply a function to every entry, returning a new array.
/// Takes a lambda, so the function can be written at the call.
vector<double> apply_func(const vector<double>&, function<double(double)>);

/// @brief log of every entry, returned as a new array. Negative entries give NaN.
vector<double> log_arr(vector<double> my_arr);

/// @brief log of the absolute value of every entry, for data that changes sign.
/// A zero entry gives -infinity.
vector<double> log_abs_arr(vector<double> my_arr);

/// @brief exp of every entry, returned as a new array. Undoes log_arr().
vector<double> exp_arr(vector<double> my_arr);

/// @brief A reversed copy of the array.
/// @note Not `std::reverse`, which reverses in place and returns nothing. This
///       leaves the original alone and hands back a new array.
vector<double> reverse(const vector<double>& my_arr);

bool does_file_exist(string fname);

/**
 * @brief Write two arrays to a file, in this module's own layout.
 *
 * Three lines: the two array lengths, then all the x values on one line, then
 * all the y values on the next. Written to 16 digits.
 *
 * @note This is not a two-column table, so load_data_from_file() cannot read it
 *       and neither can gnuplot or numpy's loadtxt. Only read_1d_data() can.
 */
void output_1d_data(vector<double> xvals, vector<double> yvals, string fname);

/// @brief Read back a file written by output_1d_data(), as (xvals, yvals).
tuple<vector<double>, vector<double>> read_1d_data(string fname);

/**
 * @brief Write a 2D grid and its axes to a file, in this module's own layout.
 *
 * Line 1 is the two axis lengths, `nx` and `ny`. Line 2 is the x values, line 3
 * the y values. After that come `ny` lines of `nx` numbers each: one line per y
 * value, giving the grid along x at that y.
 *
 * @warning `data` is indexed `data[iy][ix]` - row is y, column is x. That is the
 *          opposite of @ref bspline_2D, which wants `vals[ix][iy]`, so a grid
 *          read back here needs transpose_matrix() before it can be splined.
 */
void output_grid(vector<vector<double>> data, vector<double> xvals, vector<double> yvals, string fname);

/// @brief Read back a file written by output_grid(), as (xvals, yvals, data).
/// `data` comes back indexed `data[iy][ix]`, as written. @see output_grid()
tuple<vector<double>, vector<double>, vector<vector<double>>> read_grid(string fname);

/**
 * @brief Integrate `ys` over `zs` by the trapezium rule.
 *
 * With `zs` descending, as a redshift grid usually is, the result comes out
 * negative - callers negate it.
 *
 * @warning `zmin`/`zmax` do not work properly. On an ascending `zs` a `zmin`
 *          stops the sum at the first point below it and returns 0; on a
 *          descending one it overshoots the limit by a step. They also only
 *          apply when positive, so a negative range cannot be cut at all.
 *          Every caller today leaves both unset, which is the safe way to use
 *          it.
 */
double simple_integrate(vector<double> zs, vector<double> ys, double zmin=-1.0, double zmax=-1.0);

vector<double> get_col(vector<vector<double>> matrix, int col);

vector<vector<double>> transpose_matrix(vector<vector<double>> mat);

/// @brief Chebyshev-spaced points across an interval: (a, b, number of points).
/// Bunched towards the two ends rather than evenly spread.
vector<double> get_chebyshev_spacing(double, double, int);

/**
 * @brief Integrate `fptr` from a to b by splitting the range into `nregs` pieces.
 *
 * Each piece is integrated separately and the results added. Splitting helps
 * where one adaptive pass over the whole range would step over narrow
 * structure. `p` is handed back to `fptr` untouched, the usual way of giving a
 * plain function pointer access to its own data. `nregs` below 2 just
 * integrates the whole range in one go.
 *
 * `mode` sets how the split points are spaced, as in init_xarr(): 0 even,
 * 1 logarithmic, 2 log-linear.
 *
 * @warning Any other `mode` reaches init_xarr(), which asks for one on standard
 *          input and waits.
 */
double patterson_in_regs(double a, double b, double epsrel, double epsabs,
                         double (*fptr)(double, void *p), void *p, int nregs, int mode);

/// @brief patterson_in_regs() with the pieces done on separate threads.
double patterson_in_regs_parallel(double a, double b, double epsrel, double epsabs,
                                  double (*fptr)(double, void *p), void *p, int nregs, int mode);

/**
 * @brief Integrate `fptr` from a to b with a Chebyshev rule, over `nregs` pieces.
 *
 * Same splitting idea and same `mode` spacing as patterson_in_regs(); `power`
 * sets the order of the Chebyshev rule instead of a tolerance.
 */
double chebyshev_in_regs(double a, double b, int power,
                       double (*fptr)(double, void *p), void *p, int nregs, int mode);

/// @brief chebyshev_in_regs() with the pieces done on separate threads.
double chebyshev_in_regs_parallel(double a, double b, int power,
                                double (*fptr)(double, void *p), void *p, int nregs, int mode);

// ========================================================================== //
// ============================== Interp Proxy ============================== //
// ========================================================================== //

/**
 * @brief Interface for a one-dimensional interpolation that owns its spline.
 *
 * Wraps the spline memory: the object holds the index, frees the spline when it
 * goes out of scope, and applies the log scaling itself, so calling code passes
 * plain x and gets plain y. The two implementations below differ only in that
 * scaling, so a function taking an @ref interp_1d reference works with either.
 */
class interp_1d
{
public:
    virtual ~interp_1d() {};

    virtual double evaluate(const double&) = 0;        ///< Value at x.
    virtual double evaluate_deriv(const double&) = 0;  ///< Slope dy/dx at x.

    /// @brief Refit to a new set of points (x values, then y values), keeping the same spline slot.
    virtual void update(const vector<double>&, const vector<double>&) = 0;
};

/**
 * @brief Interpolation done in log(x) and log(y), for data positive in both.
 *
 * You pass x and get y in ordinary units; the logs are taken and undone inside.
 * Wrong for anything that can be zero or negative - use
 * @ref gsl_loglin_interp_1d there.
 *
 * The three constructors say where the points come from: two vectors; a vector of
 * x with a function to evaluate at each; or a range and a number of points, which
 * builds a log-spaced grid. The `update()` calls are the same three.
 *
 * @note The default constructor holds a placeholder spline (see
 *       set_trivial_spline()), so evaluating before the first update() returns a
 *       meaningless number rather than failing. Always update() first.
 */
class gsl_loglog_interp_1d: public interp_1d
{
private:
    int mem_index;   ///< Slot in the spline memory this object owns.

public:
    gsl_loglog_interp_1d(): mem_index{set_trivial_spline("gsl_loglog_interp_1d")} {};
    gsl_loglog_interp_1d(const vector<double>&, const vector<double>&);
    gsl_loglog_interp_1d(const vector<double>&, function<double(double)>);
    gsl_loglog_interp_1d(double, double, int, function<double(double)>);
    ~gsl_loglog_interp_1d() { free_spline_JC(mem_index); }

    double evaluate(const double&);
    double evaluate_deriv(const double&);

    void update(const vector<double>&, const vector<double>&);
    void update(const vector<double>&, function<double(double)>);
    void update(double, double, int, function<double(double)>);
};

/**
 * @brief Interpolation done in log(x) but linear in y.
 *
 * The same as @ref gsl_loglog_interp_1d in every way except that y is left
 * alone, so y may be zero or negative. Use it where x spans many orders of
 * magnitude but y does not, or changes sign.
 */
class gsl_loglin_interp_1d: public interp_1d
{
private:
    int mem_index;   ///< Slot in the spline memory this object owns.

public:
    gsl_loglin_interp_1d(): mem_index{set_trivial_spline("gsl_loglin_interp_1d")} {};
    gsl_loglin_interp_1d(const vector<double>&, const vector<double>&);
    gsl_loglin_interp_1d(const vector<double>&, function<double(double)>);
    gsl_loglin_interp_1d(double, double, int, function<double(double)>);
    ~gsl_loglin_interp_1d() { free_spline_JC(mem_index); }

    double evaluate(const double&);
    double evaluate_deriv(const double&);

    void update(const vector<double>&, const vector<double>&);
    void update(const vector<double>&, function<double(double)>);
    void update(double, double, int, function<double(double)>);

};

// ========================================================================== //
// =============================== Dict output ============================== //
// ========================================================================== //

/**
 * @brief Builds a text file of `name : value` lines, one entry at a time.
 *
 * Entries are added in order and written out at the end. Vectors come out as
 * `[a, b, c, ]`, and a nested dict_creator as a `{ }` block, so the result
 * reads a little like a Python dict. The separator defaults to `" : "`.
 *
 * @note write_file() appends the extension `.tkdict` itself, so passing
 *       "output" writes `output.tkdict`.
 */
class dict_creator
{
private:
    string separator;
    stringstream ss;
public:
    dict_creator(): separator{" : "}, ss{} {}
    dict_creator(const string& sep): separator{sep}, ss{} {}
    ~dict_creator() { ss.clear(); };

    void add_entry(const string& name, const double& value);
    void add_entry(const string& name, const string& value);
    void add_entry(const string& name, const vector<double>& value);
    void add_entry(const string& name, const dict_creator& dict);

    void write_file(const string& fname);
};

// ========================================================================== //
// =========================== 2D bspline Routine =========================== //
// ========================================================================== //

/**
 * @brief Cubic b-spline over a 2D grid, evaluated with `operator()(x, y)`.
 *
 * Built on Boost's cardinal b-spline, which needs evenly spaced points: the
 * constructor takes the values plus the first x, the x step, the first y and
 * the y step, in that order, rather than the coordinates themselves.
 *
 * @note The values are indexed `vals[ix][iy]` - the outer index runs over x,
 *       the inner over y. Transposed input gives no error, only wrong numbers.
 */
class bspline_2D
{
private:
    vector<boost::math::interpolators::cardinal_cubic_b_spline<double>> _splines;
    double _xmin, _xstep, _ymin, _ystep;
    int _nx, _ny;
public:
    bspline_2D(vector<vector<double>>&, double, double, double, double);
    ~bspline_2D(){ _splines.clear(); }

    double operator()(double, double);

    boost::math::interpolators::cardinal_cubic_b_spline<double> get_spline_at_x(double);
    boost::math::interpolators::cardinal_cubic_b_spline<double> get_spline_at_y(double);
};

//======================================================================================
// omp functionality
//======================================================================================
int get_thread_num();
int get_max_threads();
int get_num_procs();
void set_num_threads(int numthreads);

//======================================================================================
// searches of vectors etc
//======================================================================================
vector<double> sort_vector_ascending(vector<double> vec);
int get_index_of_min(vector<double> &vec);
int get_index_of_max(vector<double> &vec);
double get_min_value(vector<double> &vec);
double get_max_value(vector<double> &vec);

#endif
//======================================================================================
//======================================================================================
