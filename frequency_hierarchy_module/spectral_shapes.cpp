//============================================================================//
// Author: Tom Kite (May 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//


#include<vector>
#include<functional>
#include<unordered_map>

#include "spectral_shapes.hpp"
#include "global_variables.h"
#include "freq_hierarchy.hpp"

// select default configuration for PCA setup
//string PCA_DIR="frequency_hierarchy_module/PCA-database/PCA_data_30_1000_15/";
string PCA_DIR="frequency_hierarchy_module/PCA-database/PCA_data_30_1000_1/";
//string PCA_DIR="frequency_hierarchy_module/PCA-database/PCA_data_5_1000_5/";

//string PCA_DIR="frequency_hierarchy_module/PCA-database/PCA_data_30_1000_15_PIXIE/";
//string PCA_DIR="frequency_hierarchy_module/PCA-database/PCA_data_30_1000_1_PIXIE/";

//============================================================================//
// Combinatorics
//============================================================================//
// ONLY USE THESE FOR N<=20. COULD OVERFLOW
long int combinatorics::nCr(long int n, long int r)
{
    pair<long int, long int> p{n, r};
    static unordered_map<pair<long int, long int>, long int, pair_hash> cache;
    if (cache.find(p) != cache.end()) return cache[p];

    long int rval = (n == r || r==0) ? 1 : nCr(n - 1, r - 1) + nCr(n - 1, r);
    cache[p] = rval;
    return rval;

    //return (n == r || r==0) ? 1 : nCr(n - 1, r - 1) + nCr(n - 1, r);
}

// ONLY USE THESE FOR N<=20. COULD OVERFLOW
long int combinatorics::stirlingS2(long int n, long int k)
{
    pair<long int, long int> p{n, k};
    static unordered_map<pair<long int, long int>, long int, pair_hash> cache;
    if (cache.find(p) != cache.end()) return cache[p];

    if (k == n)
        return 1;
    if (k == 0 || k > n)
        return 0;

    long int rval = k * stirlingS2(n - 1, k) + stirlingS2(n - 1, k - 1);
    cache[p] = rval;
    return rval;

    //return k * stirlingS2(n - 1, k) + stirlingS2(n - 1, k - 1);
}

// ONLY USE THESE FOR N<=20. COULD OVERFLOW
long int combinatorics::eulerian(long int n, long int m)
{
    pair<long int, long int> p{n, m};
    static unordered_map<pair<long int, long int>, long int, pair_hash> cache;
    if (cache.find(p) != cache.end()) return cache[p];

    if (m >= n || n == 0)
        return 0;
    if (m == 0)
        return 1;

    long int rval = ( ( (n - m) * eulerian(n - 1, m - 1) ) + ( (m + 1) * eulerian(n - 1, m) ) );
    cache[p] = rval;
    return rval;

    //return ( ( (n - m) * eulerian(n - 1, m - 1) ) + ( (m + 1) * eulerian(n - 1, m) ) );
}

//============================================================================//
// Spectra
//============================================================================//
double spectra::bb_moment(double x, int k)
{
    return pow(-x, (double)k)*exp(-x)/pow(1.0-exp(-x), (double)k+1.0);
}

double spectra::xm_dxm_nbb(double x, int k)
{
    if (k == 0)
        return bb(x);

    double rval{0.0};
    for (int m{k-1}; m>=0; m--)
        rval += (double)combinatorics::eulerian(k, m)*exp(-(double)m*x);
    return bb_moment(x, k)*rval;
}

double spectra::diff_N_boost_M_bb(double x, int N, int M)
{
    double rval{0.0};
    for (int k{0}; k<=N; k++)
    {
        double temp{0.0};
        for (int ell{2*N+M-k}; ell>=1; ell--)
            temp += (double)combinatorics::stirlingS2(2*N-k+M, ell)*xm_dxm_nbb(x, ell);
        rval += (double)combinatorics::nCr(N, k)*pow(3.0, (double)k)*temp;
    }
    return rval;
}

double spectra::OM(double x)
{
    return exp(x)*x*(PI*PI * (1.0 + exp(x)*(-1.0+x) + x) - 18.0*(1.0+exp(x))*FH_constants::Zeta3)/18.0/pow(exp(x)-1.0, 3.0)/FH_constants::Zeta3;
}

//============================================================================//
//============================================================================//

vector<double> yspectrum_builder::get_spectrum(const vector<double> &yi)
{
    vector<double> rval(npts, 0.0);

    for (int i=0; i<npts; ++i)
    {
        rval[i] += yi[0]*pow(xvals[i], 3.0)*spectra::G(xvals[i]);
        rval[i] += yi[1]*pow(xvals[i], 3.0)*spectra::Ysz(xvals[i]);
        for (size_t j=2; j<yi.size()-1; ++j)
            rval[i] += yi[j]*pow(xvals[i], 3.0)*spectra::Yn(xvals[i], j-1);
        rval[i] += yi.back()*pow(xvals[i], 3.0)*spectra::M(xvals[i]);
    }

    return rval;
}

vector<double> yspectrum_builder::get_spectrum_no_G(const vector<double> &yi)
{
    vector<double> rval(npts, 0.0);

    for (int i=0; i<npts; ++i)
    {
        rval[i] += yi[1]*pow(xvals[i], 3.0)*spectra::Ysz(xvals[i]);
        for (size_t j=2; j<yi.size()-1; ++j)
            rval[i] += yi[j]*pow(xvals[i], 3.0)*spectra::Yn(xvals[i], j-1);
        rval[i] += yi.back()*pow(xvals[i], 3.0)*spectra::M(xvals[i]);
    }

    return rval;
}

//============================================================================//
//
// Functionality of PCA projections [JC, 08.08.2022]
//
//============================================================================//

//============================================================================//
// Class to read PCA info
//============================================================================//
PCA_basis::PCA_basis(string config_dir)
{ init(config_dir); }

PCA_basis::~PCA_basis()
{
    Enorm.clear();
    nuConf.clear();
    PCA_vectors.clear();
    nuGHz.clear(); G.clear(); Y.clear(); M.clear();
}

void PCA_basis::init(string config_dir)
{
    datadir=config_dir;
    
    ifstream ifile((config_dir+"./PCA_Info.dat").c_str());
    string str;
    double dum;
    
    ifile >> str;
    ifile >> dum; nuConf.push_back(dum);
    ifile >> dum; nuConf.push_back(dum);
    ifile >> dum; nuConf.push_back(dum);

    ifile >> str;
    ifile >> rmax;
    ifile >> nx;

    ifile >> str;
    for(int r=0; r<rmax+3; r++){ ifile >> dum; Enorm.push_back(dum); }

    ifile >> str;
    for(int ix=0; ix<nx; ix++)
    {
        ifile >> dum; nuGHz.push_back(dum);
        ifile >> dum; G.push_back(dum);
        ifile >> dum; Y.push_back(dum);

        vector<double> vdum;
        for(int r=0; r<rmax; r++){ ifile >> dum; vdum.push_back(dum); }
        PCA_vectors.push_back(vdum);
        
        ifile >> dum; M.push_back(dum);
    }
}

//============================================================================//
// Class functions
//============================================================================//
double PCA_basis::Get_Ei(int i)
{
    if(i>rmax || i<0) throw_error("PCA_basis::Get_Ei()", "mode not present", 1);
    return Enorm[i];
}

double PCA_basis::Get_ESi(int i)
{
    if(i>rmax || i<1) throw_error("PCA_basis::Get_ESi()", "mode not present", 1);
    return Enorm[1+i];
}

double PCA_basis::Get_Si(int i, int ix)
{
    if(i>rmax || i <1) throw_error("PCA_basis::Get_Si()", "mode not present", 1);
    if(ix>=nx || ix<0) throw_error("PCA_basis::Get_Si()", "frequency out of range", 1);
    
    // all Si vectors are normalized to 4.0 in Drho/rho
    return PCA_vectors[i][ix] * 4.0/Get_ESi(i);
}

//============================================================================//
// convert computational variables (Theta, y0, y1, ..., yN, mu) to
// residual distortion parameters up to rmax [JC, 20.07.2022]
//============================================================================//
rdistortion_converter::rdistortion_converter()
: rdistortion_converter(PCA_DIR)
{}

rdistortion_converter::rdistortion_converter(string config_dir)
{
    PCA_basis::init(config_dir);
    
    Nmax=15;
    yi2ri_matrix=FH_read_matrix((config_dir+"./Rotation.dat").c_str());
}

//============================================================================//
// member functions
//============================================================================//
vector<double> rdistortion_converter::convert(const vector<double> &yi)
{
    vector<double> Tyimu(3+Nmax, 0.0);

    // copy all entries of T, y0, y1, ..., yN, mu to full vector
    for(int k=0; k<(int)yi.size()-1; k++) Tyimu[k]=yi[k];
    Tyimu.back()=yi.back();

    // T, y, r1, r2, ..., r5, mu
    vector<double> Tyrimu=M_dot_V(yi2ri_matrix, Tyimu);
    
    // all Si vectors are re-normalized to 4.0 in Drho/rho
    for(int ir=1; ir<=Get_rmax(); ir++) Tyimu[1+ir]*=Get_ESi(ir)/4.0;
    
    return Tyrimu;
}

//============================================================================//
// get representation of distortion in terms of residual distortions. Function
// returns array [x, DI_x] based on input T, y0, y1, …, yN, mu
// [JC, 20.07.2022]
//============================================================================//
rspectrum_builder::rspectrum_builder(int rmax_in)
: rspectrum_builder(PCA_DIR)
{ rmax=rmax_in; }

rspectrum_builder::rspectrum_builder(string config_dir, int rmax_in)
: rdistortion_converter(config_dir)
{ rmax=rmax_in; }

//============================================================================//
// member functions
//============================================================================//
vector<double> rspectrum_builder::get_Tyrimu(const vector<double> &yi)
{
    return convert(yi);
}

vector<double> rspectrum_builder::get_xvals()
{
    vector<double> rval;
    for(int k=0; k<Get_nx(); k++)
        rval.push_back( nuGHz2x(nuGHz[k]) );
    
    return rval;
}

vector<double> rspectrum_builder::calc_spectrum(const vector<double> &yi, bool add_G)
{
    if(rmax>Get_rmax()) throw_error("rspectrum_builder::calc_spectrum",
                                    "choose rmax<="+int_to_string(Get_rmax()), 1);

    vector<double> Tyrimu=convert(yi);

    vector<double> xDI(Get_nx(), 0.0);

    for(int ix=0; ix<Get_nx(); ix++)
    {
        if(add_G) xDI[ix]+=G[ix]*Tyrimu[0];
        xDI[ix]+=Y[ix]*Tyrimu[1];

        for(int r=1; r<=rmax; r++) xDI[ix]+=Get_Si(r, ix)*Tyrimu[1+r];

        xDI[ix]+=M[ix]*Tyrimu.back();

        xDI[ix]/=Get_I0(); // to remove units of the PCA vectors
    }

    return xDI;
}

//============================================================================//
//============================================================================//
