//============================================================================//
// Author: Tom Kite (May 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//


#include<vector>
#include<functional>
#include<unordered_map>
#include <iostream>

#include "ODE_solver_LA.h"
#include "routines.h"

#include "spectral_shapes.hpp"
#include "global_variables.h"
#include "freq_hierarchy.hpp"

//============================================================================//
// select default configuration for PCA setup
//============================================================================//
// Observer basis configs
//------------------------------------------------------------------------------
//string PCA_DIR_OBS="frequency_hierarchy_module/PCA-database/PCA_data_30_1000_15/";
//string PCA_DIR_OBS="frequency_hierarchy_module/PCA-database/PCA_data_5_1000_5/";
string PCA_DIR_OBS=string(THERMALIZEPATH)+"frequency_hierarchy_module/PCA-database/PCA_data_30_1000_1/";
//string PCA_DIR_OBS="frequency_hierarchy_module/PCA-database/PCA_data_30_1000_15_PIXIE/";
//string PCA_DIR_OBS="frequency_hierarchy_module/PCA-database/PCA_data_30_1000_1_PIXIE/";

//------------------------------------------------------------------------------
// Scattering basis configs
//------------------------------------------------------------------------------
string PCA_DIR_SC=string(THERMALIZEPATH)+"frequency_hierarchy_module/PCA-database/PCA_data_30_1000_1_G/";
//string PCA_DIR_SC="frequency_hierarchy_module/PCA-database/PCA_data_30_1000_1_YnG/";

using namespace std;
using namespace ODE_solver_LA;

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
    return pow(-x, k)*exp(-x)/pow(one_minus_exp_mx(x), k+1);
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
    vector<double> xmdxmnbb(2*N+M+1, 0.0);
    for(int ell=2*N+M; ell>=1; ell--) xmdxmnbb[ell]=xm_dxm_nbb(x, ell);
    
    for (int k{0}; k<=N; k++)
    {
        double temp{0.0};
        for (int ell{2*N+M-k}; ell>=1; ell--)
            temp += (double)combinatorics::stirlingS2(2*N-k+M, ell)*xmdxmnbb[ell];
        rval += (double)combinatorics::nCr(N, k)*pow(3.0, k)*temp;
    }
    return rval;
}

double spectra::OM(double x)
{
    double betaM=18.0*FH_constants::Zeta3/(PI*PI);
    double Gv=G(x), OG=3.0*G(x)+Ysz(x);
    return OG*(1.0/betaM-1.0/x)-Gv/x;
}

//============================================================================//
const vector<double> spectrum_builder_epsilon_S=
{4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0,
 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0,
 4.0, 0.7139505015007930};

double spectrum_builder::get_Drho_rho_T(const vector<double> &yi)
{ return spectrum_builder_epsilon_S[0]*yi[0]; }

double spectrum_builder::get_Drho_rho_d(const vector<double> &yi)
{
//    return 4.0*yi[1] + 0.71395*yi.back();
    
    double delta_g=0.0;
    for (int n=1; n<(int)yi.size()-1; ++n)
        delta_g+= spectrum_builder_epsilon_S[n]*yi[n];
    
    // contribution from mu_bg
    delta_g+= spectrum_builder_epsilon_S.back()*yi.back();
    
    return delta_g;
}

double spectrum_builder::get_Drho_rho_tot(const vector<double> &yi)
{ return get_Drho_rho_T(yi)+get_Drho_rho_d(yi); }

//============================================================================//
//============================================================================//
yspectrum_builder::yspectrum_builder(string M_treatment)
{

    string M_filename=string(THERMALIZEPATH)+"frequency_hierarchy_module/matrices-v2.0/newM.dat";

    // import data and initialise the M spline if requested
    if(M_treatment=="numerical")
    {
        vector<int> spline_temp;
        load_data_from_file(M_filename, 2, spline_temp,0,0);
        spline_mem_M=spline_temp[0]; //because the routine requires a vector
    }

    init_xarr(xmin, xmax, xvals, npts, 1, 0);
    
    Gx.resize(npts); Mx.resize(npts);
    Ykx.resize(16, vector<double>(npts));

    for(int ix=0; ix<npts; ix++)
    {
        double x3=pow(xvals[ix], 3.0);
        
        Gx[ix]=x3*spectra::G(xvals[ix]);

        if(M_treatment=="analytical") Mx[ix]=x3*spectra::M(xvals[ix]);
        if(M_treatment=="numerical") Mx[ix]=x3*calc_spline_JC(xvals[ix], spline_mem_M);
        
        for(int ik=0; ik<=15; ik++)
            Ykx[ik][ix]=x3*spectra::Yn(xvals[ix], ik);
    }
}

yspectrum_builder::~yspectrum_builder()
{
    if(spline_mem_M>=0) free_spline_JC(spline_mem_M, "yspectrum_builder::~yspectrum_builder");
    xvals.clear();
    Gx.clear(); Mx.clear();
    Ykx.clear();
}

vector<double> yspectrum_builder::calc_spectrum(const vector<double> &yi, bool add_G)
{
    int ymax=yi.size()-3;
    if(ymax>15 || ymax<0)
        throw_error("yspectrum_builder::get_spectrum", "ymax>15 || ymax<0", 1);

    vector<double> rval(npts, 0.0);
    
    for (int i=0; i<npts; ++i)
    {
        if(add_G) rval[i] += yi[0]*Gx[i];

        for (int j=0; j<=ymax; ++j)
           rval[i] += yi[1+j]*Ykx[j][i];

        rval[i] += yi.back()*Mx[i];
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
    nuGHz.clear(); xvals.clear();
    G.clear(); Y.clear(); M.clear();
}

void PCA_basis::init(string config_dir)
{
    datadir=config_dir;
    
    ifstream ifile((config_dir+"./PCA_Info.dat").c_str());
    string line;

    getline(ifile, line); // info about basis type
    if(line=="# Observer basis"  ) basis_type="observer-basis";
    else if(line=="# Scattering basis") basis_type="scattering-basis";
    else throw_error("PCA_basis::init", "unknown basis type", 2);

    getline(ifile, line); // header info
    nuConf.resize(3);
    for(int k=0; k<3; k++) ifile >> nuConf[k];
    getline(ifile, line); // to reach end of line [for whatever reason...]
    
    getline(ifile, line); // header info
    ifile >> rmax;
    ifile >> nx;
    getline(ifile, line); // to reach end of line [for whatever reason...]

    getline(ifile, line); // header info
    Enorm.resize(rmax+3);
    for(int k=0; k<rmax+3; k++){ ifile >> Enorm[k]; }
    getline(ifile, line); // to reach end of line [for whatever reason...]

    getline(ifile, line); // header info
    nuGHz.resize(nx, 0.0); G=nuGHz; Y=nuGHz; M=nuGHz;
    PCA_vectors.resize(rmax+1, nuGHz);
    for(int ix=0; ix<nx; ix++)
    {
        ifile >> nuGHz[ix];
        ifile >> G[ix];
        ifile >> Y[ix];

        for(int r=1; r<=rmax; r++) // r=0 is just null-vector
            ifile >> PCA_vectors[r][ix];
        
        ifile >> M[ix];
    }
    
    // check orthogonality
    for(int ir=1; ir<=rmax; ir++)
    {
        double a=dot(Get_Si(ir), G), b=dot(Get_Si(ir), Y), c=dot(Get_Si(ir), M);
        if(basis_type=="scattering-basis") a=0.0; // G was canceled and should not be tested
        
        if(sqrt(a*a+b*b+c*c)>1.0e-10)
        {
            cout << " PCA_basis::init: PCA orthogonality bad " << sqrt(a*a+b*b+c*c) << endl;
            exit(1);
        }
    }
    
    // store x-values
    xvals=nuGHz;
    for(int ix=0; ix<Get_nx(); ix++) xvals[ix]=nuGHz2x(xvals[ix]);
    
    // renormalize all PCA spectra
    Normfac.resize(rmax+1);
    for(int ir=1; ir<=rmax; ir++)
    {
        Normfac[ir]=4.0/Get_ESi(ir);
        
        for(int ix=0; ix<Get_nx(); ix++) PCA_vectors[ir][ix]*=Normfac[ir];
        
        Enorm[1+ir]*=Normfac[ir];
    }
    
    //output_spectra("./PCA_spectra.dat");
}

//============================================================================//
// Class functions
//============================================================================//
double PCA_basis::Get_Ei(int i)
{
    if(i>rmax+2 || i<0) throw_error("PCA_basis::Get_Ei()", "norm not present", 1);
    return Enorm[i];
}

double PCA_basis::Get_ESi(int ir)
{
    if(ir>rmax || ir<1) throw_error("PCA_basis::Get_ESi()", "norm not present", 1);
    return Enorm[1+ir];
}

vector<double> PCA_basis::Get_Si(int ir)
{
    if(ir>rmax || ir<1) throw_error("PCA_basis::Get_Si()", "mode not present", 1);
    
    return PCA_vectors[ir];
}

double PCA_basis::Get_Si(int ix, int ir)
{
    if(ix>=nx || ix<0) throw_error("PCA_basis::Get_Si()", "frequency out of range", 1);
    
    return Get_Si(ir)[ix];
}

double PCA_basis::Get_Normfac(int ir)
{
    if(ir>rmax || ir<1) throw_error("PCA_basis::Get_Normfac()", "norm not present", 1);
    return Normfac[ir];
}

//============================================================================//
// to check all SEDs as needed.
//============================================================================//
void PCA_basis::output_spectra(string fname)
{
    ofstream ofile(fname.c_str());
    ofile.precision(16);
    
    double fac=270.216413/1.0e+3 *pow(2.726/2.726, 3.0) / Get_I0(); // to convert to GJy/sr
    
    for(int ix=0; ix<nx; ix++)
    {
        ofile << xvals[ix] << " " << nuGHz[ix] << " "
              << fac*G[ix] << " " << fac*Y[ix] << " " << fac*M[ix] << " ";
        
        for(int ir=1; ir<=rmax; ir++)
            ofile << fac*Get_Si(ix, ir) << " ";
        
        ofile << endl;
    }
    
    ofile.close();
}

//============================================================================//
// convert computational variables (Theta, y0, y1, ..., yN, mu) to
// residual distortion parameters up to rmax [JC, 20.07.2022]
//============================================================================//
rdistortion_converter::rdistortion_converter(const basis_request &b)
{
    string config_dir="";
    if(b==observer_basis) config_dir=PCA_DIR_OBS;
    if(b==scattering_basis) config_dir=PCA_DIR_SC;
    
    PCA_basis::init(config_dir);
    
    if(b==observer_basis && Get_basis_type()!="observer-basis")
        throw_error("rdistortion_converter", "basis not consistent", 2);
    else if(b==scattering_basis && Get_basis_type()!="scattering-basis")
        throw_error("rdistortion_converter", "basis not consistent", 3);

    Nmax=15;
    yi2ri_matrix=FH_read_matrix((config_dir+"./Rotation.dat").c_str());
}

//============================================================================//
// member functions
//============================================================================//
vector<double> rdistortion_converter::convert(const vector<double> &yi)
{
    bool show_result=0;
    
    vector<double> Tyimu(3+Nmax, 0.0);

    // copy all entries of T, y0, y1, ..., yN, mu to full vector
    for(int k=0; k<(int)yi.size()-1; k++) Tyimu[k]=yi[k];
    Tyimu.back()=yi.back();
    
    // set incoming Theta==0 [this is the temperature term that we already are dealing with]
    Tyimu[0]=0.0;

    // T, y, r1, r2, ..., rmax, mu
    vector<double> Tyrimu=M_dot_V(yi2ri_matrix, Tyimu);
    
    // all Si vectors are re-normalized to 4.0 in Drho/rho
    for(int ir=1; ir<=Get_rmax(); ir++) Tyrimu[1+ir]/=Get_Normfac(ir);
    
    if(show_result)
    {
        cout << " rdistortion_converter outputs" << endl;
        cout << " Yn-basis with Nmax== " << yi.size()-3 << ": ";
        for(int k=0; k<(int)yi.size(); k++) cout << yi[k] << " ";
        cout << endl;

        cout << " " << Get_basis_type() << " with rmax= " << Get_rmax() << ": ";
        for(int k=0; k<(int)Tyrimu.size(); k++) cout << Tyrimu[k] << " ";
        cout << endl;
        
        cout << " Theta: " << yi[0] << " <--> DTheta: " << Tyrimu[0] << endl;
        cout << " y    : " << yi[1] << " <--> " << Tyrimu[1] << endl;
        cout << " mu   : " << yi.back() << " <--> " << Tyrimu.back() << endl;
    }
    
    return Tyrimu;
}

vector<double> rdistortion_converter::convert_w_theta(const vector<double> &yi)
{
    double theta_val=yi[0];
    vector<double> Tyrimu = convert(yi);
    Tyrimu[0]+= theta_val;
    
    return Tyrimu;
}

//============================================================================//
// get representation of distortion in terms of residual distortions. Function
// returns array [x, DI_x] based on input T, y0, y1, …, yN, mu
// [JC, 20.07.2022]
//============================================================================//
rspectrum_builder::rspectrum_builder(const basis_request &b, int rmax_in)
: rdistortion_converter(b)
{ rmax_eval=rmax_in; }

//============================================================================//
// member functions
//============================================================================//
vector<double> rspectrum_builder::get_Tyrimu(const vector<double> &yi)
{
    return convert(yi);
}

vector<double> rspectrum_builder::get_xvals()
{
    return xvals;
}

vector<double> rspectrum_builder::calc_spectrum(const vector<double> &yi, bool add_G)
{
    if(rmax_eval>Get_rmax()) throw_error("rspectrum_builder::calc_spectrum",
                                         "choose rmax_eval<="+int_to_string(Get_rmax()), 1);

    // converter will generate DTheta from the distortion part (if in observer basis).
    vector<double> Tyrimu=convert(yi);

    // If the full spectrum is requested, then one has to add back the initial Theta value.
    if(add_G) Tyrimu[0]+=yi[0];

    vector<double> xDI(Get_nx(), 0.0);

    for(int ix=0; ix<Get_nx(); ix++)
    {
        xDI[ix]+=G[ix]*Tyrimu[0];
        xDI[ix]+=Y[ix]*Tyrimu[1];

        for(int r=1; r<=rmax_eval; r++) xDI[ix]+=Get_Si(ix, r)*Tyrimu[1+r];

        xDI[ix]+=M[ix]*Tyrimu.back();

        xDI[ix]/=Get_I0(); // to remove units of the PCA vectors
    }

    return xDI;
}

//============================================================================//
// convert distortion into Observer basis results for T, y and mu
//============================================================================//
vector<double> rspectrum_builder::get_Tymu(const vector<double> &DIx)
{
    // compute projections onto G, Y and M
    double A11=dot(G, G), A12=dot(G, Y), A13=dot(G, M);
    double A22=dot(Y, Y), A23=dot(Y, M);
    double A33=dot(M, M);
    
    ODE_solver_matrix Mat;
    vector<double> b{dot(G, DIx), dot(Y, DIx), dot(M, DIx)};
    
    if(Get_basis_type()=="observer-basis")
    {
        Mat.save_info(3, 0, 0, A11); Mat.save_info(3, 1, 0, A12); Mat.save_info(3, 2, 0, A13);
        Mat.save_info(3, 0, 1, A12); Mat.save_info(3, 1, 1, A22); Mat.save_info(3, 2, 1, A23);
        Mat.save_info(3, 0, 2, A13); Mat.save_info(3, 1, 2, A23); Mat.save_info(3, 2, 2, A33);
    }
    else if(Get_basis_type()=="scattering-basis")
    {
        Mat.save_info(3, 0, 0, 1.0); Mat.save_info(3, 1, 0, 0.0); Mat.save_info(3, 2, 0, 0.0);
        Mat.save_info(3, 0, 1, 0.0); Mat.save_info(3, 1, 1, A22); Mat.save_info(3, 2, 1, A23);
        Mat.save_info(3, 0, 2, 0.0); Mat.save_info(3, 1, 2, A23); Mat.save_info(3, 2, 2, A33);
        b[0]=0.0;
    }
    else throw_error("rspectrum_builder::get_Tymu", "unknown basis type", 2);
    
    //Mat.show_whole_matrix();
    
    vector<double> sol(3);
    
    ODE_Solver_Solve_LA_system_Gaussian(Mat, b, sol);
    
    return sol;
}

//============================================================================//
// compute representation of the distortion in chosen basis.
// This assumes that NO G term is present ininput distortion spectrum.
//============================================================================//
vector<double> rspectrum_builder::get_distortion_representation(const vector<double> &xv,
                                                                const vector<double> &DIx)
{
    bool show_projections=1;

    vector<double> xvals=get_xvals();
    
    if(xv[0]>xvals[0] || xv.back()<xvals.back())
        throw_error("rspectrum_builder::get_distortion_representation", "not in x-range", 1);
    
    // interpolate solution onto basis frequencies
    vector<double> DIxvals=xvals;
    int istart=0, npol=5;
    double y, dy;
    
    for(int ix=0; ix<(int)xvals.size(); ix++)
    {
        polint_JC(&xv[0], &DIx[0], (int)DIx.size(), xvals[ix], istart, npol, &y, &dy);
        DIxvals[ix]=Get_I0()*y; // convert to same units as G, Y, M and Si
    }
    
    vector<double> sol=get_Tymu(DIxvals);
        
    if(show_projections)
        cout << " rspectrum_builder::get_distortion_representation: "
             << sol[0] << " " << sol[1] << " ";
    
    // compute ri projections
    vector<double> r(rmax_eval+1);
    for(int ir=1; ir<=rmax_eval; ir++)
    {
        r[ir]=dot(Get_Si(ir), DIxvals)/dot(Get_Si(ir), Get_Si(ir));
        if(show_projections) cout << r[ir] << " ";
    }
    
    if(show_projections) cout << sol[2] << endl << endl;
    
    // compute spectrum for output
    vector<double> DIx_out(Get_nx(), 0.0);

    for(int ix=0; ix<Get_nx(); ix++)
    {
        DIx_out[ix]+=G[ix]*sol[0];
        DIx_out[ix]+=Y[ix]*sol[1];

        for(int ir=1; ir<=rmax_eval; ir++) DIx_out[ix]+=Get_Si(ix, ir)*r[ir];

        DIx_out[ix]+=M[ix]*sol[2];

        DIx_out[ix]/=Get_I0(); // to remove units of the PCA vectors
    }

    return DIx_out;
}

//============================================================================//
//============================================================================//
