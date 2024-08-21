//==================================================================================================
//
// Handing of solutions between various parts of the code
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: May 2021
// last modification   : May 2021
//
//==================================================================================================

#ifndef Solution_handling_H
#define Solution_handling_H

#include <sstream>
#include <iomanip>
#include <vector>

//==================================================================================================
//
// data for handling the outputs
//
//==================================================================================================
struct Data_handling
{
    string tag;
    string print_sel;  // "DIx" or "Ix" or "mu"

    bool rescale;
    bool remove_DT;
    bool auto_scale_full;

    Data_handling()
    {
        tag="please name dataset";
        print_sel="DIx";
        rescale=0;
        remove_DT=0;
        auto_scale_full=0;
    }

    void init(string tag, string print_sel, bool remove_DT, bool auto_scale_full=0)
    {
        this->tag=tag;
        this->print_sel=print_sel;
        this->remove_DT=remove_DT;
        this->auto_scale_full=auto_scale_full;
        return;
    }

    void show()
    {
        cout << " Data_handling::" << endl;
        cout << " tag= " << tag << endl;
        cout << " print_sel = " << print_sel << endl;
        cout << " rescale = " << rescale << endl;
        cout << " remove_DT= " << remove_DT << " auto_scale_full= " << auto_scale_full << endl;
        return;
    }
};

//==================================================================================================
//
// structure to communicate solution
//
//==================================================================================================
struct Solution_Data
{
    int nx;                  // number of frequency points
    double z;                // current redshift
    vector<double> x;        // x == hnu/kTg, where Tg scales as (1+z) but need not be == TCMB(z)
    vector<double> Dnx;      // Dnx  == nx-npl(x, Tg) is the distortion

    double Drho;             // Drho == Te/Tg - 1
    double XHI, XHeI, XHeII; // free particle fractions

    // info about frequency grid
    int index_x10, index_x5;        // index at which xarr[i]== 10 and 5

    // data for handling the outputs
    Data_handling DH;

    void init(int nx);
    void init(const vector<double> &xa);
    
    void find_frequency_indices_i10_i5();
    double x5(){ return x[index_x5]; }
    double x10(){ return x[index_x10]; }
    double Dnx5(){ return Dnx[index_x5]; }
    double Dnx10(){ return Dnx[index_x10]; }

    void update_Solution(double z, const double *y, int neq);

    // general info that is also used by Grace
    double Grace_DT_Tg_shift_tot;
    double Grace_DTg_Tg_eff_N;
    double Grace_Tg_Tz, Grace_Tg_Tin;
    double Grace_Teq_fac;

    Solution_Data()
    {
        nx=0;
        index_x10=index_x5=0;
        Drho=0.0;             // Drho is expected to be always used
        XHI=XHeI=XHeII=-1.0;  // values when solution is not using this
        Grace_Teq_fac=Grace_Tg_Tz=Grace_Tg_Tin=1.0;
        Grace_DT_Tg_shift_tot=Grace_DTg_Tg_eff_N=0.0;
    }
};

#endif

//==================================================================================================
//==================================================================================================
