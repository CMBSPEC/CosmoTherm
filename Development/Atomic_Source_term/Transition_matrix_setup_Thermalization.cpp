//====================================================================================================================
//
// Author: Jens Chluba
// Johns Hopkins University
// Date: Aug-2014
// modified: Oct-2017
//
//====================================================================================================================
// 19.10.2017: restructured for unresolved levels only; Quadrupole lines removed; control of collisions added [JC]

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

//====================================================================================================================
// collisional ionization
//====================================================================================================================
void add_Cic_ci(double Te, double Ne, Gas_of_Atoms &HIAtom, vector<double> &Ric)
{
    if(!add_collisions_i) return;
    
    for(int i=0; i<(int)HIAtom.Get_total_number_of_Levels(); i++)
    {
        double nuic=HIAtom.Level(i).Get_nu_ionization();
        
        if(const_h_kb*nuic/Te>=300.0) Ric[i]=0.0;
        else Ric[i]=fac_i*Cic_Mihalas_HI_HeI(Ne, nuic, Te, HIAtom.Level(i).sig_phot_ion_nuc());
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
// Function to compute the rows of the transition matrix
//====================================================================================================================
void Get_row_nl(int row, int neq, const all_z_dep_vars &D, Gas_of_Atoms &HIAtom,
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
    int n = HIAtom.Get_n_of_Level(row); int l = HIAtom.Get_l_of_Level(row), iH;
	double gw=2.0*l+1, gwp, x21;
    // temperatures and densities
    double Tg=D.Tg, Te=D.Te, Ne=D.Ne, Np=D.Np, NHeII=D.NHeII, NHeIII=D.NHeIII;
    
    //============================================================================
    // dipole transitions
    //============================================================================
    // lp=l-1
	for(int m=0; m<HIAtom.Level(row).Get_n_down_lm1(); m++)
	{
        T=HIAtom.Level(row).Get_Data_A_lm1(m); iH=HIAtom.Get_Level_index(T.np, T.lp);
		row_K[iH]+=T.A21/one_minus_exp_mx_T_Mat(const_h_kb*T.Dnu/Tg);

        if(add_collisions_n) row_K[iH]+=fac_n*Cul_Regemorter_HI_HeI(Ne, T.Dnu, Te, T.A21);
	}
	// lp=l+1
	for(int m=0; m<HIAtom.Level(row).Get_n_down_lp1(); m++)
	{
		T=HIAtom.Level(row).Get_Data_A_lp1(m);  iH=HIAtom.Get_Level_index(T.np, T.lp);
		row_K[iH]+=T.A21/one_minus_exp_mx_T_Mat(const_h_kb*T.Dnu/Tg);

        if(add_collisions_n) row_K[iH]+=fac_n*Cul_Regemorter_HI_HeI(Ne, T.Dnu, Te, T.A21);
	}
    // (np>n, lp) --> (n, l)
    for(int np=n+1; np<=HIAtom.Get_nShells(); np++)
        for(int lp=l-1; lp<=l+1; lp+=2)   // dipole selection rules
            if(lp>=0 && lp<np)
            {
                T=HIAtom.Level(np, lp).Get_Data_A(n, l);
                x21=const_h_kb*T.Dnu/Tg;
                gwp=2.0*lp+1; iH=HIAtom.Get_Level_index(np, lp);
                row_K[iH]+=T.A21*gwp/gw*exp(-x21)/one_minus_exp_mx_T_Mat(x21);
                
                if(add_collisions_n)
                    row_K[iH]+=fac_n*Cul_Regemorter_HI_HeI(Ne, T.Dnu, Te, T.A21)*gwp/gw*exp(-x21);
            }

    //============================================================================
	// add collisions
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
            
            row_K[HIAtom.Get_Level_index(n, lp)]+=fac_l*(CNp+CNHeII+CNHeIII);
        }
    }
    
    //============================================================================
	// Calculate the Gamma_K for this row
    //============================================================================
	double Gamma_K = Ric[row];
    
    for (int i=0; i<neq; i++)
    {
        Gamma_K += row_K[i];
        row_K[i]*=-1.0;
    }
    // diagonal element (should be ==0 before adding Gamma)
    row_K[row]=Gamma_K;

	return;
}

//====================================================================================================================
// Matrix setup (depends on Tg, Te, Ne, Np, NHeII, NeHeIII)
//====================================================================================================================
void compute_transition_matrix(int neq, const all_z_dep_vars &D, Gas_of_Atoms &HIAtom,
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
    // main matrix setup
    //===============================================================================================
    unsigned int i=0;
    if(Mat.A.size()==0) for(int row=0; row<neq; row++)
    {
        // Setting the row
        Get_row_nl(row, neq, D, HIAtom, nlrow_K, Ric_vec);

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
    else for(int row=0; row<neq; row++)  // assume same structure as before
    {
        // Setting the row
        Get_row_nl(row, neq, D, HIAtom, nlrow_K, Ric_vec);

        for(i=Mat.row_start_index[row]; i<Mat.row_start_index[row+1]; i++)
            Mat.A[i]=nlrow_K[Mat.col[i]];
    }

    return;
}

//====================================================================================================================
//====================================================================================================================
