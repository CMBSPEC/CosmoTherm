//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: Dec 2025
// University of Manchester
// All rights reserved.
//============================================================================//
// Dec 2026: merged Wayne Hu's small x cases and also added enum for evals [JC]
// Dec 2025: introduced storage of bessel functions at first run [JC]

#include <iomanip>
#include <algorithm>
#include <utility>
#include <unordered_set>
#include <unordered_map>
#include <stdlib.h>
#include <fstream>
#include <string>
#include <stdexcept>

#include <boost/math/special_functions/bessel.hpp>
#include <boost/math/interpolators/cardinal_cubic_b_spline.hpp>
#include <boost/random/mersenne_twister.hpp>
#include <boost/random/uniform_int_distribution.hpp>

#include "freq_hierarchy.hpp"
#include "FH_bessel_small_x.hpp"

//============================================================================//
// Bessel ell spacing
//============================================================================//
vector<int> FH_bessel::ell_generator()
{
    vector<int> rval;
    int val = 2;
    while (val<ellmax)
    {
        rval.push_back(val);
        val += 1 + min(Dl_high, (int)(val/10));
    }

    rval.push_back(ellmax);
    return rval;
}

//============================================================================//
// setup
//============================================================================//
string bessel_cache::generate_filename()
{ return path+filename+"_lmax_"+int_to_string(FH_bessel::ellmax)+"_Dl_high_"+int_to_string(FH_bessel::Dl_high)+filename_add; }

int bessel_cache::check_for_file()
{
    // first check if directory is there
    bool dir_ok=check_if_dir_exists(path);
    if(!dir_ok)
    {
        create_directory_if_it_does_not_exist(path);
        return 1;
    }
    
    // check file
    string file=generate_filename();
    ifstream ifile;
    ifile.open(file);
    if(!ifile) return 2;
    
    // check settings
    string sdum;
    int idum;
    double dum;

    ifile >> sdum;  // skip '#'
    ifile >> idum;
    if(FH_bessel::ellmax!=idum) return 3;
    ifile >> idum;
    if(FH_bessel::Dl_high!=idum) return 3;
    
    ifile >> dum;
    if(keta_min!=dum) return 3;
    ifile >> dum;
    if(keta_max!=dum) return 3;
    ifile >> idum;
    if(steps!=idum) return 3;

    return 0;
}

//============================================================================//
int bessel_cache::create_file(vector<vector<double>> &ketavec)
{
    cout << " bessel_cache:: creating bessel database. This is done only once unless settings change." << endl;
    
    // open file for output
    string file=generate_filename();
    ofstream ofile;
    ofile.open(file);
    ofile.precision(16);
    
    // save settings
    ofile << "# ";
    ofile << FH_bessel::ellmax << " ";
    ofile << FH_bessel::Dl_high << " ";
    ofile << keta_min << " ";
    ofile << keta_max << " ";
    ofile << steps << endl;
    
    // memory for storing all the results; some will not be used
    ketavec.clear();
    ketavec.resize(FH_bessel::ellmax+4);
    vector<int> ellvec = FH_bessel::ell_generator();
    
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), shared(ellvec), shared(ketavec)
#endif
    for(int i=0; i<(int)ellvec.size(); i++)
    {
        vector<int> do_ells;
        do_ells.push_back(ellvec[i]);
        // need to make sure to have pairs ell, ell+1 for each ell in request
        if(i==(int)ellvec.size()-1) do_ells.push_back(ellvec[i]+1);
        else if(ellvec[i+1]!=ellvec[i]+1) do_ells.push_back(ellvec[i]+1);
        
        for(int ell : do_ells)
        {
            for (int i=0; i<steps; ++i)
            {
                double x = keta_min + (double)i*stepsize;
                ketavec[ell].push_back(boost::math::sph_bessel(ell, x));
            }
        }
    }
#ifdef OPENMP_ACTIVATED
#pragma omp barrier
#endif
    
    // output database in serial
    for(int ell=0; ell<(int)ketavec.size(); ell++)
    {
        // check if data set
        if(ketavec[ell].size()==0) continue;
        // output data that is set
        else
        {
            ofile << ell << " ";
            
            for(int i=0; i<steps; ++i)
                ofile << scientific << ketavec[ell][i] << " ";
            
            ofile << endl;
        }
    }
    
    return 0;
}

//============================================================================//
int bessel_cache::read_file(vector<vector<double>> &ketavec)
{
    cout << " bessel_cache:: reading bessel database..." << endl;
    
    // open file for output
    string file=generate_filename(), line;
    ifstream ifile;
    ifile.open(file);

    getline(ifile, line); // skip header
    
    // memory for storing all the results; some will not be used
    ketavec.clear();
    ketavec.resize(FH_bessel::ellmax+4);
    
    // read database in serial
    double dum;
    int ell;
    do{
        getline(ifile, line);
        istringstream ss(line);

        if(ss >> ell)
            while(ss >> dum) ketavec[ell].push_back(dum);
    }
    while(ifile.eof()==0);
    
    return 0;
}

//============================================================================//
// initialize using database setup
//============================================================================//
void bessel_cache::initialise_database()
{
    int flag=check_for_file();
    
    vector<vector<double>> ketavec;
    if(flag!=0) create_file(ketavec);
    else read_file(ketavec);
    
    unordered_set<int> ells;
    vector<int> ellvec;
    
    for (int ell : FH_bessel::ell_generator())
    {
        ells.insert(ell);
        ells.insert(ell+1);
    }
    
    for (int ell : ells) ellvec.push_back(ell);
    ells.clear();
    
    cout << " bessel_cache:: setting up splines..." << endl;

    for (int ell : ellvec)
    {
        if (is_in(ell, cache)) continue;
        
        boost::math::interpolators::cardinal_cubic_b_spline<double> spl(ketavec[ell].begin(), ketavec[ell].end(), keta_min, stepsize);

        cache[ell] = spl;
    }
}

//============================================================================//
// full setup every time
//============================================================================//
void bessel_cache::initialise_explicit()
{
    unordered_set<int> ells;
    vector<int> ellvec;
    
    for (int ell : FH_bessel::ell_generator())
    {
        ells.insert(ell);
        ells.insert(ell+1);
    }
    
    for (int ell : ells) ellvec.push_back(ell);
    ells.clear();

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), shared(ellvec)
#endif
    for (int ell : ellvec)
    {
        if (is_in(ell, cache)) continue;

        vector<double> ketavec;
        for (int i=0; i<steps; ++i)
        {
            double x = keta_min + (double)i*stepsize;
            ketavec.push_back(boost::math::sph_bessel(ell, x));
        }
        
        boost::math::interpolators::cardinal_cubic_b_spline<double> spl(ketavec.begin(), ketavec.end(), keta_min, stepsize);

#ifdef OPENMP_ACTIVATED
#pragma omp critical
#endif
        cache[ell] = spl;
    }
}

//============================================================================//
// initialize with chosen setup
//============================================================================//
void bessel_cache::initialise()
{
    initialise_database();
    //initialise_explicit();
}

//============================================================================//
// verify setup
//============================================================================//
void bessel_cache::verify()
{
    boost::random::mt19937 gen;
    boost::random::uniform_int_distribution<> dist(0, 100'000);
    for (auto k_v : cache)
    {
        for (int i=0; i<20; ++i)
        {
            double x = keta_min + dist(gen)/100'000.0*(keta_max-keta_min);
            cout << k_v.second(x) << ",\t" << boost::math::sph_bessel(k_v.first, x) << endl;
        }
    }
}

namespace
{
const FH_bessel_detail::SmallXSeries& small_x_series(int ell)
{
    static thread_local std::unordered_map<int, FH_bessel_detail::SmallXSeries> series;
    return series.try_emplace(ell, ell).first->second;
}

//----- The order matches the six results returned by SmallXSeries::eval. -----//
enum class RadialKernel { J00, J10, J20, J22, E2, B2 };

double evaluate_bessel(int ell, double x)
{
    //return boost::math::sph_bessel(ell, x); // [JC: uncomment to have full evaluations for x>=4.0]
    return bessel_cache::get_instance()[ell](x);
}

double evaluate_radial_kernel(int ell, double x, RadialKernel kernel)
{
    const double dell = 1.0*ell;
    switch(kernel)
    {
        case RadialKernel::J00:
            return evaluate_bessel(ell, x);
        case RadialKernel::J10:
            return -evaluate_bessel(ell+1, x) + dell/x*evaluate_bessel(ell, x);
        case RadialKernel::J20:
            return (3.0*dell*(dell-1.0)/2.0/x/x-1.0)*evaluate_bessel(ell, x) + 3.0/x*evaluate_bessel(ell+1, x);
        case RadialKernel::J22:
        {
            double fac = (dell+2.0)*(dell+1.0)*dell*(dell-1.0);
            return pow(3.0/8.0*fac, 0.5)/x/x*evaluate_bessel(ell, x);
        }
        case RadialKernel::E2:
            return 0.25*( ((dell+2.0)*(dell+1.0)/x/x-2.0)*evaluate_bessel(ell, x) - 2.0/x*evaluate_bessel(ell+1, x) );
        case RadialKernel::B2:
            return 0.5*( (dell+2.0)/x*evaluate_bessel(ell, x) - evaluate_bessel(ell+1, x) );
    }
    throw logic_error("Unknown radial kernel");
}

double radial_kernel(int ell, double x, RadialKernel kernel)
{
    if (ell<2 || !(x>=0.0 && x<4.0)) return evaluate_radial_kernel(ell, x, kernel);

    const double regular=small_x_series(ell).eval(x)[static_cast<size_t>(kernel)];
    if (x<=2.0) return regular;

    // The quintic blend has zero first and second derivatives at both ends.
    const double t=(x-2.0)/2.0;
    const double weight=t*t*t*(10.0+t*(-15.0+6.0*t));
    return (1.0-weight)*regular+weight*evaluate_radial_kernel(ell, x, kernel);
}
}

//============================================================================//
// Bessel functions
//============================================================================//
double FH_bessel::j_ell(int ell, double x)
{
    return radial_kernel(ell, x, RadialKernel::J00);
}

double FH_bessel::j_ell_00(int ell, double x)
{
    return j_ell(ell, x);
}

double FH_bessel::j_ell_10(int ell, double x) // == d_x j_ell(x)
{
    return radial_kernel(ell, x, RadialKernel::J10);
}

double FH_bessel::j_ell_20(int ell, double x) // == (3 d^2_x j_ell(x) + j_ell(x))/2
{
    return radial_kernel(ell, x, RadialKernel::J20);
}

double FH_bessel::j_ell_22(int ell, double x) // see Hu & White, 1997
{
    return radial_kernel(ell, x, RadialKernel::J22);
}

// for tensor modes
double FH_bessel::e_ell_2(int ell, double x)
{
    return radial_kernel(ell, x, RadialKernel::E2);
}

double FH_bessel::b_ell_2(int ell, double x)
{
    return radial_kernel(ell, x, RadialKernel::B2);
}

//============================================================================//
//============================================================================//
