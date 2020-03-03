//==================================================================================================
//
// To compute corrections to main evolution due to Ly-c and Ly-n
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: Jan 2020
// last modification: Feb 2020
//
//==================================================================================================

//==================================================================================================
// structures to safe information
//==================================================================================================
struct Saved_Solution_Info
{
    int nz;
    vector<double> za;
    vector<double> dXHI1s_dz, dXHeI1s_dz, dXHeII1s_dz; // corrections to rates from Lyc
    
    Saved_Solution_Info() { nz=0; }
};

Saved_Solution_Info SSI_Lyc;

//==================================================================================================
// photo-ionization cross-sections
//==================================================================================================
namespace add_Lyc_Rates
{
}

using namespace add_Lyc_Rates;

//==================================================================================================
void compute_Ly_c_rates(const vector<double> &x, const vector<double> &Dn,
                        const vector<double> &Int_li,
                        double Drho, double Xe, double XHI1s, double XHeI1s, double XHeII1s,
                        Cosmos &cosm)
{
    
}

//==================================================================================================
//==================================================================================================
