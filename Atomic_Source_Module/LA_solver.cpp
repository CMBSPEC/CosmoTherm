//===================================================================================
// Standards
//===================================================================================
#include <stdio.h>
#include <iostream>
#include <fstream>
#include <string>
#include <ctime>
#include <iomanip>
#include <cmath>

//===================================================================================
// Sparse-Matrix routines
//===================================================================================
#include "LA_solver.h"
#include <gsl/gsl_linalg.h>

using namespace std;

int verbosity_LA_solver=0;

namespace LA_solver
{
    void set_verbosity(int verb){ verbosity_LA_solver=verb; return; }
    
    //===================================================================================
    void wait_f_r(string mess)
    {
        char c;
        if(mess!="") cout << " " << mess << endl;
        cout << " To go on press return! " << endl;
        cin.get(c);
        return;
    }
    
    void wait_f_r()
    {
        wait_f_r("");
        return;
    }
    
    bool isnan_loc(double a)
    {
#if defined(__APPLE__)
        return !(a==a);
#else
        return isnan(a);
#endif
    }

//===================================================================================
//
// Linear-Algebra part
//
//===================================================================================

//===================================================================================
// All these routines are for simple linear algebra operations assuming that the
// dimension of the problem is small (i.e. comparable to a few like in RECFAST)
//===================================================================================

//===================================================================================
// scalar product c=a*b
//===================================================================================
double dot(const vector<double> &a, const vector<double> &b)
{
    double scalar=0.0;
    for(unsigned int i=0; i<a.size(); i++) scalar+=a[i]*b[i];
    return scalar;
}

//===================================================================================
// norm of vector a
//===================================================================================
double norm(const vector<double> &a){ return sqrt(dot(a, a)); }

//===================================================================================
// compute c=A*b (i.e. matrix times vector)
//===================================================================================
void A_times_b_is_c(const Sparse_Matrix &Jac,
                    const vector<double> &b,
                    vector<double> &c)
{
    //------------------------------------------------------
    // here it is assumed that A is symmetric with dimension
    // equal to b & c; c is overwritten
    //------------------------------------------------------
//    for(unsigned int j=0; j<c.size(); j++) c[j]=0.0;
//
//    for(unsigned int i=0; i<Jac.A.size(); i++)
//        c[Jac.row[i]]+= Jac.A[i] * b[Jac.col[i]];

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(shared) schedule(dynamic)
#endif
    for(int row=0; row<(int)b.size(); row++)
    {
        register double r=0.0;
        for(unsigned int i=Jac.row_start_index[row]; i<Jac.row_start_index[row+1]; i++)
            r+= Jac.A[i] * b[Jac.col[i]];

        c[row]=r;
    }

    return;
}

//===================================================================================
// get inverse diagonal elements of matrix A
//===================================================================================
void Get_inverse_diags(int dim, const Sparse_Matrix &Jac, vector<double> &d)
{
    //-----------------------------------------------------------
    // here it is assumed that A is symmetric with dimension dim
    //-----------------------------------------------------------
    for(int i=0; i<dim; i++)
    {
        d[i]=Jac.A[Jac.diags[i]];
        
        if(d[i]==0)
        {
            cerr << " error in preconditioner for element: " << i << endl;
            exit(0);
        }
        else d[i]=1.0/d[i];
    }
    
    return;
}

//===================================================================================
// access to elements; time-consuming and just for debugging;
//===================================================================================
void show_col_entries(int cl, const Sparse_Matrix &Jac, const vector<double > &b)
{
    //return;
    cout.precision(16);
    cout << endl;
    for(unsigned int i=0; i<Jac.A.size(); i++)
    {
        if(cl==Jac.col[i])
        {
            cout << Jac.col[i]
                 << " " << Jac.row[i]
                 << " || " << Jac.A[i]
                 << " b= " << b[Jac.col[i]]<< endl;
        }
    }
    
    wait_f_r();
    return;
}

double Get_element(int c, int r, const Sparse_Matrix &Jac)
{
    for(unsigned int i=0; i<Jac.A.size(); i++)
    {
        if(c==Jac.col[i] && r==Jac.row[i]) return Jac.A[i];
    }
    
    return 0.0;
}

void show_whole_matrix(const Sparse_Matrix &Jac, const vector<double > &b)
{
    //return;
    cout.precision(3);
    cout << endl;
    for(int r=0; r<(int)Jac.diags.size(); r++)
    {
        for(int c=0; c<(int)Jac.diags.size(); c++)
        {
            cout.width(4);
            cout << left << scientific << Get_element(c, r, Jac) << "  ";
        }
        
        cout << "  ||  " << b[r] << endl << endl;
    }
    
    wait_f_r();
    return;
}

//===================================================================================
// Iterative biconjugate gradiant routine -- BiCGSTAB
//
// BiCGSTAB solves the unsymmetric linear system Ax = b
// using the Preconditioned BiConjugate Gradient Stabilized method
//
// BiCGSTAB follows the algorithm described on p. 27 of the
// SIAM Templates book.
//
// The return value indicates convergence within max_iter (input)
// iterations (0), or no convergence within max_iter iterations (1).
//
// Upon successful return, output arguments have the following values:
//
//        x  --  approximate solution to Ax = b
// max_iter  --  the number of iterations performed before the
//               tolerance was reached
//      tol  --  the residual after the final iteration
//
// This routine was adapted from the IML++ http://math.nist.gov/iml++/
//===================================================================================
int BiCGSTAB_JC(const Sparse_Matrix &Jac, const vector<double> &b,
                vector<double> &x, int &max_iter, double &tol)
{
    int neq=b.size();
    double resid;
    double rho_1=1.0, rho_2=1.0, alpha=1.0, beta=1.0, omega=1.0;
    //
    vector<double> p(neq), phat(neq), s(neq), shat(neq);
    vector<double> t(neq), v(neq), r(neq), rtilde(neq);
    vector<double> invdiag(neq);
    
    //------------------------------------------------------
    // this is to precondition the Matrix (i.e. A=M*Atilde)
    // here simply the inverse diagonal elements are used
    //------------------------------------------------------
    Get_inverse_diags(neq, Jac, invdiag);
    
    double normb = norm(b);
    
    //------------------------------------------------------
    // r = b - A*x
    //------------------------------------------------------
    A_times_b_is_c(Jac, x, r);
    for(int i=0; i<neq; i++) r[i]=b[i]-r[i];
    //
    rtilde = r;
    
    if (normb == 0.0) normb = 1;
    
    if ((resid = norm(r) / normb) <= tol)
    {
        tol = resid;
        max_iter = 0;
        return 0;
    }
    
    for (int k = 1; k <= max_iter; k++)
    {
        rho_1 = dot(rtilde, r);
        if (rho_1 == 0) { tol = norm(r) / normb; return 2; }
        
        if (k == 1) p = r;
        else
        {
            beta = (rho_1/rho_2) * (alpha/omega);
            for(int i=0; i<neq; i++) p[i] = r[i] + beta * (p[i] - omega * v[i]);
        }
        //------------------------------------------------------
        // preconditioning phat
        //------------------------------------------------------
        for(int i=0; i<neq; i++) phat[i]=invdiag[i]*p[i];
        
        //------------------------------------------------------
        // v = A * phat;
        //------------------------------------------------------
        A_times_b_is_c(Jac, phat, v);
        
        alpha = rho_1 / dot(rtilde, v);
        for(int i=0; i<neq; i++) s[i] = r[i] - alpha * v[i];
        
        if ((resid = norm(s)/normb) < tol)
        {
            for(int i=0; i<neq; i++) x[i] += alpha * phat[i];
            tol = resid;
            return 0;
        }
        //------------------------------------------------------
        // preconditioning shat
        //------------------------------------------------------
        for(int i=0; i<neq; i++) shat[i]=invdiag[i]*s[i];
        
        //------------------------------------------------------
        // t = A * shat;
        //------------------------------------------------------
        A_times_b_is_c(Jac, shat, t);
        
        omega = dot(t,s) / dot(t,t);
        for(int i=0; i<neq; i++) x[i] += alpha * phat[i] + omega * shat[i];
        for(int i=0; i<neq; i++) r[i] = s[i] - omega * t[i];
        
        rho_2 = rho_1;
        if ((resid = norm(r) / normb) < tol)
        {
            tol = resid;
            max_iter = k;
            return 0;
        }
        
        if (omega == 0){ tol = norm(r) / normb; return 3; }
    }
    
    tol = resid;
    return 1;
}

//===================================================================================
// improved version with better error check
//===================================================================================
int BiCGSTAB_JC_II(const Sparse_Matrix &Jac, const vector<double> &b,
                   vector<double> &x, int &max_iter, double &tol)
{
    int neq=b.size();
    double resid;
    double rho_1=1.0, rho_2=1.0, alpha=1.0, beta=1.0, omega=1.0;
    //
    vector<double> p(neq), phat(neq), s(neq), shat(neq);
    vector<double> t(neq), v(neq), r(neq), rtilde(neq);
    vector<double> invdiag(neq), xold;
    
    //------------------------------------------------------
    // this is to precondition the Matrix (i.e. A=M*Atilde)
    // here simply the inverse diagonal elements are used
    //------------------------------------------------------
    Get_inverse_diags(neq, Jac, invdiag);
    
    double normb = norm(b);
    // trivial equation A * x = 0
    if(normb==0.0){ for(int i=0; i<neq; i++) x[i]=0.0; return 5; }

    //------------------------------------------------------
    // r = b - A*x
    //------------------------------------------------------
    A_times_b_is_c(Jac, x, r);
    for(int i=0; i<neq; i++) r[i]=b[i]-r[i];
    rtilde = r;
    xold = x;
    
    if ((resid = norm(r) / normb) <= tol)
    {
        tol = resid;
        max_iter = 0;
        return 0;
    }
    
    for (int k = 1; k <= max_iter; k++)
    {
        rho_1 = dot(rtilde, r);
        if (rho_1 == 0) { tol = norm(r) / normb; return 2; }
        
        if (k == 1) p = r;
        else
        {
            beta = (rho_1/rho_2) * (alpha/omega);
            for(int i=0; i<neq; i++) p[i] = r[i] + beta * (p[i] - omega * v[i]);
        }
        //------------------------------------------------------
        // preconditioning phat
        //------------------------------------------------------
        for(int i=0; i<neq; i++) phat[i]=invdiag[i]*p[i];
        
        //------------------------------------------------------
        // v = A * phat;
        //------------------------------------------------------
        A_times_b_is_c(Jac, phat, v);
        
        alpha = rho_1 / dot(rtilde, v);
        for(int i=0; i<neq; i++) s[i] = r[i] - alpha * v[i];

        //------------------------------------------------------
        // check if solution is already good...
        //------------------------------------------------------
        if ((resid = norm(s)/normb) < tol)
        {
            for(int i=0; i<neq; i++) x[i] += alpha * phat[i];
            tol = resid;
            return 0;
        }

        //------------------------------------------------------
        // preconditioning shat
        //------------------------------------------------------
        for(int i=0; i<neq; i++) shat[i]=invdiag[i]*s[i];
        
        //------------------------------------------------------
        // t = A * shat;
        //------------------------------------------------------
        A_times_b_is_c(Jac, shat, t);
        
        omega = dot(t,s) / dot(t,t);
        //
        for(int i=0; i<neq; i++) x[i] += alpha * phat[i] + omega * shat[i];
        for(int i=0; i<neq; i++) r[i] = s[i] - omega * t[i];
        
        rho_2 = rho_1;

        //------------------------------------------------------
        // check result
        //------------------------------------------------------
        bool iterate_again=0;
        resid=0.0;
        for(int i=0; i<neq; i++)
        {
            double dx=abs((x[i]-xold[i])/(1.0e-300+x[i]));
            resid+=dx*dx;
            if(dx>tol){ iterate_again=1; break; }
        }
        resid=sqrt(resid)/neq;
        
        //------------------------------------------------------
        // return result if converged
        //------------------------------------------------------
        if(!iterate_again)
        {
            tol = resid;
            max_iter = k;
            return 0;
        }
        
        if (omega == 0) { tol = norm(r) / normb; return 3; }
        
        xold = x;
    }
    
    tol = resid;
    return 1;
}
    
//===================================================================================
// Solving the Matrix Equation A*x == b for x using GSL
//===================================================================================
int Solver_Solve_LA_system_GSL(const Sparse_Matrix &M,
                               const vector<double > &bi,
                               vector<double > &x,
                               double tol, int verbose=0)
{
    //cout << " Entering GSL " << endl;
    
    int npxi=bi.size();
    
    vector<double> a_data(npxi*npxi, 0.0), bicopy(npxi);
    
    for(unsigned long int i=0; i<M.A.size(); i++) // go through all entries
    {
        int ind=M.col[i]+npxi*M.row[i];
        a_data[ind]=M.A[i];
    }

    for(int r=0; r<(int)bi.size(); r++) bicopy[r]=bi[r];

    gsl_matrix_view m=gsl_matrix_view_array (&a_data[0], npxi, npxi);
    gsl_vector_view b=gsl_vector_view_array (&bicopy[0], npxi);
    gsl_vector *x_GSL = gsl_vector_alloc (npxi);
    
    int s;
    gsl_permutation * p = gsl_permutation_alloc (npxi);
    //cout << " LU decomposition " << endl;
    gsl_linalg_LU_decomp (&m.matrix, p, &s);
    //cout << " LU solve " << endl;
    gsl_linalg_LU_solve (&m.matrix, p, &b.vector, x_GSL);
    
    for(int k=0; k<npxi; k++) x[k]=x_GSL->data[k];
    
    gsl_permutation_free (p);
    gsl_vector_free (x_GSL);
    a_data.clear();
    
    return 0;
}

//===================================================================================
// Solving the Matrix Equation A*x == b for x
//===================================================================================
int Solver_Solve_LA_system_BCG(const Sparse_Matrix &Jac,
                               const vector<double > &b,
                               vector<double > &x,
                               double tol, int verbose=0)
{
    int ifail=0, maxit = 5000;                       // Maximum iterations
    
    //for(unsigned int i=0; i<x.size(); i++) x[i]=1.0; // reset x-vector
    
    ifail = BiCGSTAB_JC_II(Jac, b, x, maxit, tol);      // Solve linear system
    //ifail = BiCGSTAB_JC(Jac, b, x, maxit, tol);      // Solve linear system

    if(verbose>0 && ifail!=0)
    {
        cout << endl << endl;
        cout << " BiCG flag = " << ifail << endl;
        cout << " iterations performed: " << maxit << endl;
        cout << " tolerance achieved  : " << tol << endl;
        cout << " Something bad happened to the ODE system. Restarting solver. "
             << endl;
        
        if(isnan_loc(tol)) ifail=10;
    }
//    cout << maxit << endl;
    
    return ifail;
}
}

//===================================================================================
// Solving the Matrix Equation A*x == b for x
//===================================================================================
int Solve_LA_system(const Sparse_Matrix &Jac,
                    const vector<double > &b,
                    vector<double > &x,
                    double tol, int verbose)
{
    //LA_solver::show_col_entries(0, Jac, b);
    //LA_solver::show_whole_matrix(Jac, b);
    
    //return LA_solver::Solver_Solve_LA_system_GSL(Jac, b, x, tol, verbose);
    return LA_solver::Solver_Solve_LA_system_BCG(Jac, b, x, tol, verbose);
}

//===================================================================================
//===================================================================================
