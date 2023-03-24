//============================================================================//
// Author: Sandeep Acharya and JC (Jan 2023)
// Last modification: Jan 2023
// University of Manchester
// All rights reserved.
//============================================================================//
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <functional>

#include "routines.h"
#include "Cosmos.h"

//============================================================================//
// Class to read Xe-PCA info
//============================================================================//
class Xe_PCA_basis
{
private:
    string datadir;

    int verbosity{1};
    
    int nz, mumax;
    vector<double> Normfac;
    vector<double> zConf;
    
    // PCA info
    vector<vector<double>> PCA_vectors;

    // covariance and mean info for 1, 2 and 3 mode setup
    vector<vector<double>> mui_means;
    vector<vector<vector<double>>> Covi;

public:

    Xe_PCA_basis();
    Xe_PCA_basis(string config_dir);
    ~Xe_PCA_basis();
    void init(string config_dir);
    void Set_verbosity(int verb){ verbosity=verb; }

    string Get_dir(){ return datadir; }
    
    int Get_nz(){ return nz; }
    int Get_zmin(){ return zConf[0]; }
    int Get_zmax(){ return zConf[1]; }
    int Get_mumax(){ return mumax; }

    // access info
    vector<double> zvals;
    double Get_Normfac(int imu);
    vector<double> Get_Ei(int imu);
    double Get_Ei(int iz, int imu);
    
    void output_Ei(string fname);

    // convert Xe history to mui of Xe-PCAs [JC, 29.01.2023]
    vector<double> convert(const vector<double> &za,
                           const vector<double> &DXe_Xe);
    
    vector<double> convert(const vector<double> &za,
                           const vector<double> &Xe,
                           const vector<double> &zaref,
                           const vector<double> &Xe_ref);
    
    vector<double> lnLike    (const vector<double> &mui);
    
    // optical depth analysis
    double tau_func(const vector<double> &za,
                    const vector<double> &Xe,
                    Cosmos &cosm);

    double lnLike_tau(double tau, double tau_ref=0.054);

    vector<double> lnLike_tau(const vector<double> &za,
                              const vector<double> &Xe,
                              Cosmos &cosm);

    vector<double> lnLike_tau(const vector<double> &za,
                              const vector<double> &Xe,
                              const vector<double> &zaref,
                              const vector<double> &Xe_ref,
                              Cosmos &cosm);
};

//============================================================================//
//============================================================================//
