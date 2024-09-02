//============================================================================//
// Author: JC (Feb 2023)
// Last modification: Feb 2023
// University of Manchester
// All rights reserved.
//============================================================================//
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <functional>

#include "routines.h"

//============================================================================//
// Class for using distortion data
//============================================================================//
class Distortion_Data
{
private:

protected:
    string datafile;
    double fac_DT2DI; // conversion of T [K] to DI [Jy/sr]
    
    vector<double> nu;
    vector<double> DI;
    vector<double> DI_G;   // temperature shift spectrum in Jy/sr
    vector<double> DI_Y;   // y-distortion in Jy/sr
    vector<double> DI_gal; // galactic template in Jy/sr
    vector<vector<double>> iCov;
    double lnL0;

public:

    Distortion_Data();
    ~Distortion_Data();
    
    void output_DI_and_error(string fname);
    
    vector<double> interpolate_on_data(const vector<double> &nu_m,
                                       const vector<double> &DI_m);

    // for CMB spectrometer analysis only
    void init_DI_G_Y(double T0);
    double avec_Cinv_bvec(vector<double> &avec, vector<double> &bvec);
    
    // deprojections of DT, y & galaxy
    vector<double> deproject_DTygal(vector<double> &DI_m,
                                    bool deproject_T,
                                    bool deproject_y,
                                    bool deproject_gal);

    double eval_lnLike      (const vector<double> &DI_m);
    double eval_lnLike_uplim(const vector<double> &DI_m);
};

//============================================================================//
// Class to use FIRAS data
//============================================================================//
class FIRAS_Data : Distortion_Data
{
private:
    
public:
    
    FIRAS_Data(double T0=2.7255);
    ~FIRAS_Data();
    
    vector<double> lnLike(const vector<double> &nu_m,
                          const vector<double> &DI_m,
                          bool deproject_T,   // == 1 deproject T
                          bool deproject_y,   // == 1 deproject y
                          bool deproject_gal, // == 1 deproject gal
                          bool show=1);
    
    void Save_Deprojected_DI(string path, string end,
                             const vector<double> &nu_m,
                             const vector<double> &DI_m,
                             bool deproject_T,   // == 1 deproject T
                             bool deproject_y,   // == 1 deproject y
                             bool deproject_gal);
};

//============================================================================//
// Class to use PIXIE data
//----------------------------------------------------------------------------//
// Comment: DI_err == 2 Jy/sr should give roughly 2 sigma for mu = 10^-8
//============================================================================//
class PIXIE_Data : Distortion_Data
{
private:

public:

    PIXIE_Data(double T0=2.7255, double DI_err=2.0); // constant DI_err [Jy/sr]
    ~PIXIE_Data();
    
    vector<double> lnLike(const vector<double> &nu_m,
                          const vector<double> &DI_m,
                          bool deproject_T,   // == 1 deproject T
                          bool deproject_y,   // == 1 deproject y
                          bool show=1);

    void Save_Deprojected_DI(string path, string end,
                             const vector<double> &nu_m,
                             const vector<double> &DI_m,
                             bool deproject_T,   // == 1 deproject T
                             bool deproject_y);  // == 1 deproject y
};

//============================================================================//
// Class to use ARCADE data
//============================================================================//
class ARCADE_Data : Distortion_Data
{
private:
    bool upper_limit;
    
public:

    ARCADE_Data(bool upper_limit=1);
    ~ARCADE_Data();
    
    double lnLike(const vector<double> &nu_m,
                  const vector<double> &DI_m,
                  bool show=1);
};

//============================================================================//
// Class to use LLFSS data
//============================================================================//
class LLFSS_Data : Distortion_Data
{
private:
    bool upper_limit;

public:

    LLFSS_Data(bool upper_limit=1);
    ~LLFSS_Data();
    
    double lnLike(const vector<double> &nu_m,
                  const vector<double> &DI_m,
                  bool show=1);
};

//============================================================================//
// Class to use EDGES data
//============================================================================//
class EDGES_Data : Distortion_Data
{
private:
    bool upper_limit;
    
public:

    EDGES_Data(bool upper_limit=1);
    ~EDGES_Data(){};
    
    double lnLike(vector<double> z_m,
                  vector<double> DTs_m,
                  bool show=1);
};

//============================================================================//
//============================================================================//
