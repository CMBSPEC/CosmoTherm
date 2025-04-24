//====================================================================================================================
//
// Author: Jens Chluba
// Johns Hopkins University && JBCA
// Date:     Aug-2014
// modified: Jan-2018
//
//====================================================================================================================
// 26.01.2018: Bug-fix: Lyc escape has to be dealt with outside of this when setting R1sc and S1s
// 08.01.2018: added escape probabilies and setup for pre-computed N1s solution
// 19.10.2017: Quadrupole lines removed; control of collisions added [JC]

//====================================================================================================================
// Standards
//====================================================================================================================
#include <stdio.h>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <ctime>
#include <iomanip>
#include <cmath>
#include <vector>

//====================================================================================================================
// Relevant external lib files
//====================================================================================================================
#include "Atom.h"
#include "Definitions.h"
#include "physical_consts.h"
#include "routines.h"
#include "Transition_matrix_setup_Thermalization.h"
#include "Collisional_cross_sections.h"

//====================================================================================================================
// Sparse-Matrix
//====================================================================================================================
#include "LA_solver.h"

using namespace std;

//====================================================================================================================
// control collisional rates
//====================================================================================================================
bool add_collisions_l=0;
bool add_collisions_n=0;
bool add_collisions_i=0;
double fac_l=1.0, fac_n=1.0, fac_i=1.0;

void l_changing_cols_off(){ add_collisions_l=0; return; }
void n_changing_cols_off(){ add_collisions_n=0; return; }
void i_changing_cols_off(){ add_collisions_i=0; return; }

void Set_l_changing_cols(double fac){ fac_l=fac; add_collisions_l=1; return; }
void Set_n_changing_cols(double fac){ fac_n=fac; add_collisions_n=1; return; }
void Set_i_changing_cols(double fac){ fac_i=fac; add_collisions_i=1; return; }

bool add_A2gamma=1;
int Lyn_max_level=10;

//====================================================================================================================
// collisional ionization
//====================================================================================================================
void add_Cic_ci(double Te, double Ne, Gas_of_Atoms &HIA, vector<double> &Ric)
{
    if(!add_collisions_i) return;
    
    for(int i=0; i<(int)HIA.Get_total_number_of_Levels(); i++)
    {
        double nuic=HIA.Level(i).Get_nu_ionization();
        
        if(const_h_kb*nuic/Te>=300.0) Ric[i]=0.0;
        else Ric[i]=fac_i*Cic_Mihalas_HI_HeI(Ne, nuic, Te, HIA.Level(i).sig_phot_ion_nuc());
    }
    
    return;
}
//====================================================================================================================
double one_minus_exp_mx_T_Mat(double x)
{
    //==============================================================================================
    // for small x use series expansion for 1-exp(-x)
    //==============================================================================================
    if(x<=0.001) return x*(1.0+(-0.5+(1.0/6+(-1.0/24+(1.0/120-1.0/720*x)*x)*x)*x)*x);
    else return 1.0-exp(-x);
}

//====================================================================================================================
// Function to compute the row of the transition matrix. This is basically all ways to leave level i==row to
// other levels (corresponding to cols). By summing over all entries in each row, one can get the lifetime of
// level i==row. Thus, row_K[row] == Gamma at the end and all entries row_K[j!=row] are negatives of the partial
// rates from level i==row to j. The final transition matrix equation then is M * b = S (in vector form).
//====================================================================================================================
void Get_row_nl(int row, int neq, bool Lyn_esc,
                const all_z_dep_vars &D, Gas_of_Atoms &HIA,
                double (*Dn_n_f)(double), // pointer to the distortion model
                vector<double> &row_K, const vector<double> &Ric)
{
    //============================================================================
	// reset vector
    //============================================================================
	for(int i=0; i<neq;i++) row_K[i]=0.0;
    
    //============================================================================
	// Get the n, l & statistical weights for row
    //============================================================================
    Transition_Data_A T;
    int n = HIA.Get_n_of_Level(row); int l = HIA.Get_l_of_Level(row), iH;
	double gw=2.0*l+1, gwp, x21, fac, Dn_n;
    // temperatures and densities
    double Tg=D.Tg, Te=D.Te, Hz=D.Hz, N1s=D.N1s;
    double Ne=D.Ne, Np=D.Np, NHeII=D.NHeII, NHeIII=D.NHeIII;
    
    //============================================================================
    // Calculate the Gamma_K for this row
    //============================================================================
    double Gamma_K = Ric[row];

    //============================================================================
    // dipole and collisional transitions to lower level np < n
    //============================================================================
    // lp=l-1
	for(int m=0; m<HIA.Level(row).Get_n_down_lm1(); m++)
	{
        T=HIA.Level(row).Get_Data_A_lm1(m); iH=HIA.Get_Level_index(T.np, T.lp);
        x21=const_h_kb*T.Dnu/Tg;
        Dn_n=Dn_n_f(x21);

        // add correction due to Ly-n escape
        fac=(Lyn_esc && T.np==1 ? TM_Pesc_Lyn(n, Hz, N1s, HIA) : 1.0);

        fac*=T.A21/one_minus_exp_mx_T_Mat(x21); // == Aij * (1+n_bb(Tg))
        Gamma_K  +=fac*(1.0+Dn_n*exp(-x21));    // == Aij * (1+nij)
        row_K[iH]-=fac*(1.0+Dn_n);              // == Aij * nij * exp(xij)

        if(add_collisions_n)
        {
            fac=fac_n*Cul_Regemorter_HI_HeI(Ne, T.Dnu, Te, T.A21);
            Gamma_K  +=fac;
            row_K[iH]-=fac;
        }
	}
	// lp=l+1
	for(int m=0; m<HIA.Level(row).Get_n_down_lp1(); m++)
	{
		T=HIA.Level(row).Get_Data_A_lp1(m);  iH=HIA.Get_Level_index(T.np, T.lp);
        x21=const_h_kb*T.Dnu/Tg;
        Dn_n=Dn_n_f(x21);

        fac=T.A21/one_minus_exp_mx_T_Mat(x21);  // == Aij * (1+n_bb(Tg))
        Gamma_K  +=fac*(1.0+Dn_n*exp(-x21));    // == Aij * (1+nij)
        row_K[iH]-=fac*(1.0+Dn_n);              // == Aij * nij * exp(xij)

        if(add_collisions_n)
        {
            fac=fac_n*Cul_Regemorter_HI_HeI(Ne, T.Dnu, Te, T.A21);
            Gamma_K  +=fac;
            row_K[iH]-=fac;
        }
	}
    //============================================================================
    // dipole and collisional transitions from (np>n, lp) --> (n, l)
    //============================================================================
    for(int np=n+1; np<=HIA.Get_nShells(); np++)
        for(int lp=l-1; lp<=l+1; lp+=2)   // dipole selection rules
            if(lp>=0 && lp<np)
            {
                T=HIA.Level(np, lp).Get_Data_A(n, l);
                x21=const_h_kb*T.Dnu/Tg;
                Dn_n=Dn_n_f(x21);
                gwp=2.0*lp+1; iH=HIA.Get_Level_index(np, lp);
                
                // add correction due to Ly-n escape
                fac=(Lyn_esc && n==1 ? TM_Pesc_Lyn(np, Hz, N1s, HIA) : 1.0);

                fac*=T.A21*gwp/gw*exp(-x21)/one_minus_exp_mx_T_Mat(x21); // == wji * Aji * npl
                Gamma_K  +=fac*(1.0+Dn_n);             // == wji * Aji * nij
                row_K[iH]-=fac*(1.0+Dn_n*exp(-x21));   // == wji * Aji * exp(-xji) * (1+nji)

                if(add_collisions_n)
                {
                    fac=fac_n*Cul_Regemorter_HI_HeI(Ne, T.Dnu, Te, T.A21)*gwp/gw*exp(-x21);
                    Gamma_K  +=fac;
                    row_K[iH]-=fac;
                }
            }

    //============================================================================
	// add collisions between l-states
    //============================================================================
    if(add_collisions_l)
    {
        //========================================================================
        // l-changing transitions out of level (n, l) [include |Dl|=3]
        //========================================================================
        for(int lp=max(l-3, 0); lp<=min(n-1, l+3); lp++)
        {
            if(lp==l) continue;
            
            double CNp=Cnl_nlp(const_mp_gr, 1, Np,
                               const_mp_gr, 1, Te, n, l, lp);
            
            double CNHeII=Cnl_nlp(const_malpha_mp*const_mp_gr, 1, NHeII,
                                  const_mp_gr, 1, Te, n, l, lp);
            
            double CNHeIII=Cnl_nlp(const_malpha_mp*const_mp_gr, 2, NHeIII,
                                   const_mp_gr, 1, Te, n, l, lp);
            
            fac=fac_l*(CNp+CNHeII+CNHeIII);
            Gamma_K  +=fac;
            row_K[HIA.Get_Level_index(n, lp)]-=fac;
        }
    }
    
    //============================================================================
    // add A2s1 transition (assuming vacuum values)
    //============================================================================
    if(add_A2gamma && (row==0 || row==1))
    {
        double A2s1s=pow(HIA.Get_Z(), 6)*const_HI_A2s_1s_0;
        double x2s1s=const_h_kb*HIA.Level(2, 0).Get_Dnu_1s()/Tg;
        if(row==0) // 1s
        {
            // DR2gamma_1s ~ X_1s^eq * exp(-x21) * A2s1s [ b1s - b2s ]
            Gamma_K +=A2s1s*exp(-x2s1s);
            row_K[1]-=A2s1s*exp(-x2s1s);
        }
        if(row==1) // 2s
        {
            // DR2gamma_2s ~ X_2s^eq           * A2s1s [ b2s - b1s ]
            Gamma_K +=A2s1s;
            row_K[0]-=A2s1s;
        }
    }

    // diagonal element (should be ==0 before adding Gamma)
    row_K[row]=Gamma_K;

    return;
}

//====================================================================================================================
// Matrix setup (depends on Tg, Te, Ne, Np, NHeII, NeHeIII)
//--------------------------------------------------------------------------------------------------------------------
// N1s_mode == 0: b1s is computed internally
//          == 1: b1s is set to provided solution
// Lyn_esc  == 0: set Pesc = 1.0, 1: use Sobolev for Lyn
//====================================================================================================================
void compute_transition_matrix(int neq,
                               int N1s_mode, bool Lyn_esc,
                               const all_z_dep_vars &D, Gas_of_Atoms &HIA,
                               double (*Dn_n_f)(double), // pointer to the distortion model
                               const vector<double> &Ric_vec, Sparse_Matrix &Mat)
{
    // for filling up the matrix elements row-by-row
    vector<double> nlrow_K(neq);
    
    // reset memory if needed
    if(Mat.A.size()==0)
    {
        Mat.A.clear();
        Mat.row.clear();
        Mat.col.clear();
        Mat.diags.clear();
        Mat.row_start_index.push_back(0);
    }

    //===============================================================================================
    // main matrix setup (row by row!)
    //===============================================================================================
    unsigned int i=0;
    if(Mat.A.size()==0) for(int row=0; row<neq; row++)
    {
        // Setting the row
        Get_row_nl(row, neq, Lyn_esc, D, HIA, Dn_n_f, nlrow_K, Ric_vec);

        for(int col=0; col<neq; col++)
            if(nlrow_K[col]!=0.0)
            {
                Mat.A.push_back(nlrow_K[col]);
                Mat.col.push_back(col);
                Mat.row.push_back(row);
                i++;
                if(row==col) Mat.diags.push_back((int)(Mat.A.size()-1));
            }
        
        Mat.row_start_index.push_back(i);
    }
    //===============================================================================================
    // assuming same structure as before
    //===============================================================================================
    else for(int row=0; row<neq; row++)
    {
        // Setting the row
        Get_row_nl(row, neq, Lyn_esc, D, HIA, Dn_n_f, nlrow_K, Ric_vec);

        for(i=Mat.row_start_index[row]; i<Mat.row_start_index[row+1]; i++)
            Mat.A[i]=nlrow_K[Mat.col[i]];
    }

    //============================================================================
    // set ground state to provided solution when N1s_mode==1
    // this should make row = 0 be == delta_0j
    //============================================================================
    if(N1s_mode==1)
    {
        for(i=Mat.row_start_index[0]; i<Mat.row_start_index[0+1]; i++) Mat.A[i]=0.0;
        Mat.A[0]=1.0;
    }

    return;
}

//====================================================================================================================
// escape probabilities and optical depths
//====================================================================================================================
double TM_tau_Lyn(int n, double Hz, double N1s, Gas_of_Atoms &HIA)
{
    if(n>Lyn_max_level) return 1.0e+30;
    
    return 3.0*N1s/(2.0*FOURPI*Hz)*HIA.Level(n, 1).Get_A21(1, 0)
              *pow(HIA.Level(n, 1).Get_lambda21(1, 0), 3);
}

double TM_tau_Lyc(double Hz, double N1s, double Te, Gas_of_Atoms &HIA)
{
    double xc=const_h_kb*HIA.Level(1, 0).Get_nu_ion()/Te;
    return const_cl*N1s*HIA.Level(1, 0).sig_phot_ion_nuc()/Hz/xc;
}

double TM_Pesc_Lyn(double tauS){ return one_minus_exp_mx_T_Mat(tauS)/tauS; }
double TM_Pesc_Lyc(double tauC){ return 1.0/(1.0+tauC); }

//====================================================================================================================
// escape probability setup at z<50000 only [there is a small effect for HI if not done right...]
//====================================================================================================================
double TM_Pesc_Lyn(int n, double Hz, double N1s, Gas_of_Atoms &HIA)
{
    double zest=sqrt(Hz*4.63e+19);
    return (zest<5.0e+4 ? TM_Pesc_Lyn(TM_tau_Lyn(n, Hz, N1s, HIA)) : 1.0);
}

double TM_Pesc_Lyc(double Hz, double N1s, double Te, Gas_of_Atoms &HIA)
{
    double zest=sqrt(Hz*4.63e+19);
    return (zest<5.0e+4 ? TM_Pesc_Lyc(TM_tau_Lyc(Hz, N1s, Te, HIA)) : 1.0);
}

//====================================================================================================================
//====================================================================================================================
