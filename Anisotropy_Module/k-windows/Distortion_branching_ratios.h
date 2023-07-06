//==================================================================================================
//
// Computation of various distortion energy branching ratios. This is based on
// http://arxiv.org/abs/1603.02496 and http://arxiv.org/abs/1306.5751
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: July 2023
// last modification   : July 2023
//
//==================================================================================================
#ifndef DISTORTION_BRANCHING_RATIOS_H
#define DISTORTION_BRANCHING_RATIOS_H

#include <string>
#include <vector>

using namespace std;

//==================================================================================================
// classes for energy branching ratios
//==================================================================================================
class JX_functions_base
{
protected:
    
    double z_yl, z_yu;
    double z_ml, z_mu;
    double z_Tl, z_Tu;
    double z_dc;
    
public:
    
    JX_functions_base(){ z_dc=1.98e+6; };
    ~JX_functions_base(){};
    
    double J_bb(double z){ return exp(-pow(z/z_dc, 2.5)); };
    double Get_z_bb(){ return z_dc; }         // thermalization redshift
    
    vector<double> Get_y_range (){ return {z_yl, z_yu}; }  // integration range for y-era
    vector<double> Get_mu_range(){ return {z_ml, z_mu}; }  // integration range for mu-era
    vector<double> Get_T_range (){ return {z_Tl, z_Tu}; }  // integration range for T-era
};

//==================================================================================================
class JX_functions_Method_A : public JX_functions_base
{
private:
    
public:
    
    JX_functions_Method_A() : JX_functions_base()
    {
        z_yl=1.0e+3; z_yu=5.0e+4;
        z_ml=z_yu; z_mu=z_dc;
        z_Tl=z_dc; z_Tu=1.0e+12;
    }
    
    ~JX_functions_Method_A(){};
    
    // simple step functions
    double Jy_func (double z){ return ((z>=z_yl && z<=z_yu) ? 1.0 : 0.0); };
    double Jmu_func(double z){ return ((z>=z_ml && z<=z_mu) ? 1.0 : 0.0); };
    double JT_func (double z){ return ( z>=z_Tl             ? 1.0 : 0.0); };
    
    void output_JX(string fname, int nz=100);
};

//==================================================================================================
class JX_functions_Method_B : public JX_functions_base
{
private:
    
public:
    
    JX_functions_Method_B() : JX_functions_base()
    {
        z_yl=1.0e+3; z_yu=5.0e+4;
        z_ml=z_yu; z_mu=1.0e+8;
        z_Tl=z_yu; z_Tu=1.0e+12;
    }
    
    ~JX_functions_Method_B(){};
    
    // simple step functions + smooth transition between mu - T era
    double Jy_func (double z){ return ((z>=z_yl && z<=z_yu) ? 1.0 : 0.0); };
    double Jmu_func(double z){ return  (z>=z_ml ? J_bb(z) : 0.0); };
    double JT_func (double z){ return  (z>=z_ml ? 1.0-J_bb(z) : 0.0); };
    
    void output_JX(string fname, int nz=100);
};

//==================================================================================================
class JX_functions_Method_C : public JX_functions_base
{
private:
    
public:
    
    JX_functions_Method_C() : JX_functions_base()
    {
        z_yl=1.0e+3; z_yu=1.0e+6;
        z_ml=1.0e+3; z_mu=1.0e+8;
        z_Tl=5.0e+4; z_Tu=1.0e+12;
    }
    
    ~JX_functions_Method_C(){};
    
    double Jy_func (double z);
    double Jmu_func(double z);
    double JT_func (double z);
    
    void output_JX(string fname, int nz=100);
};

//==================================================================================================
class JX_functions_Method_D : public JX_functions_base
{
private:
    
public:
    
    JX_functions_Method_D() : JX_functions_base()
    {
        z_yl=1.0e+3; z_yu=1.0e+6;
        z_ml=1.0e+3; z_mu=1.0e+8;
        z_Tl=5.0e+4; z_Tu=1.0e+12;
    }
    
    ~JX_functions_Method_D(){};
    
    double Jy_func (double z);
    double Jmu_func(double z);
    double JT_func (double z);
    
    void output_JX(string fname, int nz=100);
};

//==================================================================================================
class JX_functions_Method_PCA : public JX_functions_base
{
private:
    
    int nz, npol, istart;
    vector<double> za, Jya, Jmua, JTa;
    
public:
    
    JX_functions_Method_PCA();
    ~JX_functions_Method_PCA();
    
    double Jy_func (double z);
    double Jmu_func(double z);
    double JT_func (double z);
    
    void output_JX(string fname, int nz=100);
};

#endif
//==================================================================================================
//==================================================================================================
