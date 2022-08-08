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

#define PCAFILE "./PCA-data/Rotation_yi2ri_30_1000_1GHz.dat"
#include "./PCA-data/Si_vectors.cpp"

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
// convert computational variables (Theta, y0, y1, ..., yN, mu) to
// residual distortion parameters (rmax=5) [JC, 20.07.2022]
//============================================================================//
rdistortion_converter::rdistortion_converter()
{
    Nmax=15;
    //yi2ri_matrix=FH_read_matrix(PCAFILE);
    yi2ri_matrix=FH_read_matrix("frequency_hierarchy_module/PCA-data/Rotation_yi2ri_30_1000_1GHz.dat"s);
}

vector<double> rdistortion_converter::convert(const vector<double> &yi)
{
    vector<double> Tyimu(3+Nmax, 0.0);

    // copy all entries of T, y0, y1, ..., yN, mu to full vector
    for(size_t k=0; k<yi.size()-1; ++k)
        Tyimu[k] = yi[k];
    Tyimu.back() = yi.back();

    return M_dot_V(yi2ri_matrix, Tyimu); // T, y, r1, r2, ..., r5, mu
}

vector<double> rdistortion_converter::E_norm_convert(const vector<double> &yi)
{
    vector<double> Tyimu(3+Nmax, 0.0);

    // copy all entries of T, y0, y1, ..., yN, mu to full vector
    for(size_t k=0; k<yi.size()-1; ++k)
        Tyimu[k] = yi[k];
    Tyimu.back() = yi.back();

    vector<double> rval = M_dot_V(yi2ri_matrix, Tyimu); // T, y, r1, r2, ..., r5, mu
    rval[0] *= PCA::Enorm[0];
    rval[1] *= PCA::Enorm[1];
    rval[2] *= PCA::Enorm[2];
    rval[3] *= PCA::Enorm[3];
    rval[4] *= PCA::Enorm[4];
    rval[5] *= PCA::Enorm[5];
    rval[6] *= PCA::Enorm[6];
    rval[7] *= PCA::Enorm[7];
    return rval;
}


//============================================================================//
// get representation of distortion in terms of residual distortions. Function
// returns array [x, DI_x] based on input T, y0, y1, …, yN, mu
// [JC, 20.07.2022]
//============================================================================//
vector<double> rspectrum_builder::get_Tyrimu(const vector<double> &yi)
{
    return yi2ri.convert(yi);
}

vector<double> rspectrum_builder::get_xvals()
{
    vector<double> rval;
    for(int k=0; k<PCA::nx; k++)
        rval.push_back( PCA::nuGHz2x(PCA::nuGHz[k]) );
    return rval;
}

vector<double> rspectrum_builder::get_spectrum(const vector<double> &yi)
{
    if(rmax>5) throw_error("rspectrum_builder::get_spectrum", "choose rmax<=5", 1);

    vector<double> Tyrimu = yi2ri.convert(yi);

    vector<double> xDI(PCA::nx, 0.0);

    for(int k=0; k<PCA::nx; k++)
    {
        xDI[k] += PCA::G[k]*Tyrimu[0];
        xDI[k] += PCA::Y[k]*Tyrimu[1];

        if(rmax>=1) xDI[k] += PCA::S1[k]*Tyrimu[1+1];
        if(rmax>=2) xDI[k] += PCA::S2[k]*Tyrimu[1+2];
        if(rmax>=3) xDI[k] += PCA::S3[k]*Tyrimu[1+3];
        if(rmax>=4) xDI[k] += PCA::S4[k]*Tyrimu[1+4];
        if(rmax>=5) xDI[k] += PCA::S5[k]*Tyrimu[1+5];

        xDI[k] += PCA::M[k]*Tyrimu.back();

        xDI[k] /= PCA::I0; // to remove units of the PCA vectors
    }

    return xDI;
}

vector<double> rspectrum_builder::get_spectrum_no_G(const vector<double> &yi)
{
    if(rmax>5) throw_error("rspectrum_builder::get_spectrum_no_G", "choose rmax<=5", 1);

    vector<double> Tyrimu = yi2ri.convert(yi);

    vector<double> xDI(PCA::nx, 0.0);

    for(int k=0; k<PCA::nx; k++)
    {
        xDI[k] += PCA::Y[k]*Tyrimu[1];

        if(rmax>=1) xDI[k] += PCA::S1[k]*Tyrimu[2];
        if(rmax>=2) xDI[k] += PCA::S2[k]*Tyrimu[3];
        if(rmax>=3) xDI[k] += PCA::S3[k]*Tyrimu[4];
        if(rmax>=4) xDI[k] += PCA::S4[k]*Tyrimu[5];
        if(rmax>=5) xDI[k] += PCA::S5[k]*Tyrimu[6];

        xDI[k] += PCA::M[k]*Tyrimu.back();

        xDI[k] /= PCA::I0; // to remove units of the PCA vectors
    }

    return xDI;
}


//============================================================================//
void new_rspectrum_builder::init(string folder_name)
{
    ifstream ifile{ (folder_name + "PCA_info.dat"s).c_str() };
    if(!ifile) throw_error("new_rspectrum_builder::init", "Unable to open input file " + folder_name + "PCA_info.dat"s, 1);

    string line;

    getline(ifile, line);   // Discard header
    ifile >> numin >> numax >> dnu;
    getline(ifile, line);   // Discard header
    ifile >> rmax >> n_nu;
    getline(ifile, line);   // Discard header
    for (int i=0; i<rmax+3; ++i)
    {
        double temp;
        ifile >> temp;
        energy_norms.push_back(temp);
    }
    getline(ifile, line);   // Discard header
    for (int i=0; i<n_nu ++i)
    {
        SED_vec.emplace_back();
        for (int i=0; i<rmax+3; ++i)
        {

        }
        double temp;
        ifile >> temp;
        energy_norms.push_back(temp);
    }

    ifile.close();

    ifstream ifile{ (folder_name + "rotation.dat"s).c_str() };
    if(!ifile) throw_error("new_rspectrum_builder::init", "Unable to open input file " + folder_name + "rotation.dat"s, 1);
    ifile.close();

}

vector<double> new_rspectrum_builder::get_Tyrimu(const vector<double> &yi)
{
    return yi2ri.convert(yi);
}

vector<double> new_rspectrum_builder::get_xvals()
{
    vector<double> rval;
    for(int k=0; k<PCA::nx; k++)
        rval.push_back( PCA::nuGHz2x(PCA::nuGHz[k]) );
    return rval;
}

vector<double> new_rspectrum_builder::get_spectrum(const vector<double> &yi)
{
    if(rmax>5) throw_error("new_rspectrum_builder::get_spectrum", "choose rmax<=5", 1);

    vector<double> Tyrimu = yi2ri.convert(yi);

    vector<double> xDI(PCA::nx, 0.0);

    for(int k=0; k<PCA::nx; k++)
    {
        xDI[k] += PCA::G[k]*Tyrimu[0];
        xDI[k] += PCA::Y[k]*Tyrimu[1];

        if(rmax>=1) xDI[k] += PCA::S1[k]*Tyrimu[1+1];
        if(rmax>=2) xDI[k] += PCA::S2[k]*Tyrimu[1+2];
        if(rmax>=3) xDI[k] += PCA::S3[k]*Tyrimu[1+3];
        if(rmax>=4) xDI[k] += PCA::S4[k]*Tyrimu[1+4];
        if(rmax>=5) xDI[k] += PCA::S5[k]*Tyrimu[1+5];

        xDI[k] += PCA::M[k]*Tyrimu.back();

        xDI[k] /= PCA::I0; // to remove units of the PCA vectors
    }

    return xDI;
}

vector<double> new_rspectrum_builder::get_spectrum_no_G(const vector<double> &yi)
{
    if(rmax>5) throw_error("new_rspectrum_builder::get_spectrum_no_G", "choose rmax<=5", 1);

    vector<double> Tyrimu = yi2ri.convert(yi);

    vector<double> xDI(PCA::nx, 0.0);

    for(int k=0; k<PCA::nx; k++)
    {
        xDI[k] += PCA::Y[k]*Tyrimu[1];

        if(rmax>=1) xDI[k] += PCA::S1[k]*Tyrimu[2];
        if(rmax>=2) xDI[k] += PCA::S2[k]*Tyrimu[3];
        if(rmax>=3) xDI[k] += PCA::S3[k]*Tyrimu[4];
        if(rmax>=4) xDI[k] += PCA::S4[k]*Tyrimu[5];
        if(rmax>=5) xDI[k] += PCA::S5[k]*Tyrimu[6];

        xDI[k] += PCA::M[k]*Tyrimu.back();

        xDI[k] /= PCA::I0; // to remove units of the PCA vectors
    }

    return xDI;
}

//============================================================================//
