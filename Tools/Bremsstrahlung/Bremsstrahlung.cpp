//==================================================================================================
//
// Routines to compute e-p Bremsstrahlung Gaunt-factors. These routines contrain different 
// approximations. Precise Gaunt-factors are based on Itoh et al. (2001) 
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: November 2002
// last modification: June 2011
//
//==================================================================================================

#include <iostream>
#include <iomanip>
#include <string>
#include <cmath>

#include "Bremsstrahlung.h"
#include "Definitions.h"
#include "routines.h"

using namespace std;

//==================================================================================================
static double Bremsstrahlung_Theta_e;
static int Bremsstrahlung_Zmax=2;
static double Bremsstrahlung_Gval[4][11];
static double *Bremsstrahlung_Uvals=new double[11];

static const double Bremsstrahlung_aij[11][11]=
{ 
  {2.31448e+0, -2.39863e+0, 9.79187e-1, 4.53690e-1, -1.69366e-1, 
   -4.30246e-1, -3.84721e-1,  1.07579e-1, 3.78713e-1, 2.73831e-2, -1.06087e-1},
  {-5.82308e-1,  9.45299e-1, 7.50594e-1, 8.33913e-2, 3.69950e-1,  
   8.54940e-1, -2.53707e-1,-1.46431e+0,-6.03851e-1, 5.60237e-1, 3.61029e-1},
  {-7.69314e-1, 1.90311e-1, -3.88671e-1, -1.26175e+0, -1.79261e+0,
   2.11206e+0, 6.98574e+0, 5.64434e-1, -6.05501e+0, -1.02473e+0, 1.64915e+0},
  { 2.09120e-1,-6.34270e-2, -2.13061e-1, -2.26219e-1, -2.86365e+0, 
    -7.69346e+0, -2.28229e+0, 1.13788e+1, 8.47077e+0, -4.33454e+0,-4.10317e+0}, 
  { 8.47001e-1, 1.82172e-1, 3.96012e-1, 4.08453e+0, 1.01333e+1,
    -6.40153e+0, -3.14652e+1, -3.86629e+0, 2.72361e+1, 4.91736e+0,-7.45031e+0}, 
  {-1.21671e-1, -1.87775e-1, -5.42449e-1, -1.32846e+0, 4.46956e+0,
   2.03609e+1, 1.11697e+1, -2.88967e+1, -2.60411e+1,  1.11268e+1, 1.20846e+1}, 
  {-7.67073e-1, -4.70394e-2, 9.76439e-2, -7.60194e+0, -2.17329e+1, 
   1.11517e+1, 6.35508e+1, 7.89505e+0, -5.56577e+1, -9.73728e+0, 1.54684e+1}, 
  { 3.01370e-2, 2.44838e-1, 7.36601e-1, 2.14229e+0, -3.24693e+0,
    -2.18736e+1,-1.45136e+1, 3.07839e+1, 3.00594e+1, -1.19819e+1, -1.37950e+1}, 
  { 4.40477e-1, -1.41621e-1, -5.24374e-1, 6.73369e+0, 2.06793e+1, 
    -9.63661e+0, -5.90074e+1, -7.06822e+0, 5.22275e+1, 8.78611e+0, -1.47207e+1}, 
  { 5.12129e-3, -9.59773e-2, -2.95736e-1,-9.46625e-1, 9.39673e-1,
    8.37046e+0, 6.04020e+0, -1.17635e+1, -1.19353e+1, 4.61643e+0, 5.46132e+0}, 
  { -1.12455e-1, 8.39735e-2, 2.64128e-1, -2.26435e+0, -7.24494e+0,
    3.22187e+0, 2.04415e+1, 2.34034e+0, -1.82417e+1, -2.96404e+0, 5.19706e+0}
};

//==================================================================================================
//
// simple approximations according to Burigana and Hu
//
//==================================================================================================
double Gaunt_nr(int Z, double xe, double Theta_e)
{
    //==============================================================================================
    // definitions according to Burigana, De Zotti et al 1991 
    //==============================================================================================
    double r=0.0, xc=4.0*exp(-sqrt(PI))/ZETA;
    
    if(Theta_e >= Z*Z*ALP_RY)
    {
        if( xe >= 1 ) r=sqrt(3.0/(PI*xe));
        else if( xc < xe && xe < 1)  r=sqrt(3.0/PI);
        else if( xe <= xc ) r=sqrt(3.0)/PI*log(4.0/(ZETA*xe));
        else ;
    }
    else
    {
        if( xe < min( sqrt(Theta_e/(Z*Z*ALP_RY)), 4.0/ZETA*exp(-PI/sqrt(3.0))) ) 
            r=0.585-0.413*log(xe);
        else r=1.0;
    }
    
    return r;
}

//==================================================================================================
double Gaunt_nr_app_Hu(double xe)
{
    if( xe <= 0.37 ) return sqrt(3.0)/PI*log(4.0/(ZETA*xe));
    else return 1.0;
}


//==================================================================================================
//
// Gaunt factors according to Itoh et al. (2001)
//
//==================================================================================================
double Gamma_Itoh(int Z, double Theta_e){ return (log10(ALP_RY*Z*Z/Theta_e)+0.5)/2.5;}
double U_Itoh(double xe){ return (log10(xe)+1.5)/2.5; }
void Set_Zmax(int Zm){ Bremsstrahlung_Zmax=Zm; return; }

//==================================================================================================
void update_Gvals(double Theta_e)
{
    int i, j;
    Bremsstrahlung_Theta_e=Theta_e;
    
    for(i=1; i<=Bremsstrahlung_Zmax; i++) Bremsstrahlung_Gval[i][0]=1.0;
    for(i=1; i<=Bremsstrahlung_Zmax; i++) Bremsstrahlung_Gval[i][1]=Gamma_Itoh(i, Theta_e);
    
    //==============================================================================================
    // calculate powers of Gval
    //==============================================================================================
    for(i=1; i<=Bremsstrahlung_Zmax; i++)     
        for(j=2; j<=10; j++) 
            Bremsstrahlung_Gval[i][j]=Bremsstrahlung_Gval[i][j-1]*Bremsstrahlung_Gval[i][1];
    
    return;
}

//==================================================================================================
double Gaunt_nr_Itoh(int Z, double xe, double Theta_e)
{
    if(Bremsstrahlung_Theta_e!=Theta_e) update_Gvals(Theta_e); 

    //==============================================================================================
    // Gval[*][11] is updated when the temperature is set
    //==============================================================================================
    double r=0.0;

    Bremsstrahlung_Uvals[0]=1.0;
    Bremsstrahlung_Uvals[1]=U_Itoh(xe);
    
    //==============================================================================================
    // to avoid calling pow 100 times each time function is called
    //==============================================================================================
    for(int i=2; i<=10; i++)
        Bremsstrahlung_Uvals[i]=Bremsstrahlung_Uvals[i-1]*Bremsstrahlung_Uvals[1];
    
    for(int i=0; i<=10; i++)
        for(int j=0; j<=10; j++)
            r+=Bremsstrahlung_aij[i][j]*Bremsstrahlung_Gval[Z][i]*Bremsstrahlung_Uvals[j];
    
    return r;
}

/*
//==================================================================================================
//
// derivative of Gaunt factors according to Itoh et al. (2001)
//
//==================================================================================================
double dGamma_Itoh_dTheta(int Z, double Theta_e){ return -1.0/(LOG10*Theta_e*2.5); }
double dU_Itoh_dTheta(double xe)(double xe, double Theta_e){ return -xe/(LOG10*xe*2.5)/Theta_e; }
void Set_Zmax(int Zm){ Bremsstrahlung_Zmax=Zm; return; }

double Gamma_Itoh_dTheta_e(double Theta_e){ return -1.0/(LOG10*Theta_e*2.5);}
double U_Itoh_dTheta_e

//==================================================================================================
void update_Gvals(double Theta_e)
{
    int i, j;
    Bremsstrahlung_Theta_e=Theta_e;
    
    for(i=1; i<=Bremsstrahlung_Zmax; i++) Bremsstrahlung_Gval[i][0]=1.0;
    for(i=1; i<=Bremsstrahlung_Zmax; i++) Bremsstrahlung_Gval[i][1]=Gamma_Itoh(i, Theta_e);
    
    //==============================================================================================
    // calculate powers of Gval
    //==============================================================================================
    for(i=1; i<=Bremsstrahlung_Zmax; i++)     
        for(j=2; j<=10; j++) 
            Bremsstrahlung_Gval[i][j]=Bremsstrahlung_Gval[i][j-1]*Bremsstrahlung_Gval[i][1];
    
    return;
}

//==================================================================================================
double Gaunt_nr_Itoh(int Z, double xe, double Theta_e)
{
    if(Bremsstrahlung_Theta_e!=Theta_e) update_Gvals(Theta_e); 
    
    //==============================================================================================
    // Gval[*][11] is updated when the temperature is set
    //==============================================================================================
    double r=0.0;
    
    Bremsstrahlung_Uvals[0]=1.0;
    Bremsstrahlung_Uvals[1]=U_Itoh(xe);
    
    //==============================================================================================
    // to avoid calling pow 100 times each time function is called
    //==============================================================================================
    for(int i=2; i<=10; i++)
        Bremsstrahlung_Uvals[i]=Bremsstrahlung_Uvals[i-1]*Bremsstrahlung_Uvals[1];
    
    for(int i=0; i<=10; i++)
        for(int j=0; j<=10; j++)
            r+=Bremsstrahlung_aij[i][j]*Bremsstrahlung_Gval[Z][i]*Bremsstrahlung_Uvals[j];
    
    return r;
}
*/
//==================================================================================================
//==================================================================================================




//==================================================================================================
//
// Bremsstrahlung class. This class avoids time-consuming evaluation of sums
//
//==================================================================================================
void Bremsstrahlung :: init(int Zm, double Th)
{
    if(Zm>3)
    {
	cout << " Bremsstrahlung :: init: Only values Z=1, 2, 3 are allowed! " << endl;
	exit(0);
    }

    Zmax=Zm;
    Zact=1;
    Theact=Th;

    x=new double[np];

    g=new double*[4];
    dg_dx=new double*[4];
    dg_dTh=new double*[4];
    ddg_dxdTh=new double*[4];
    ddg_ddx=new double*[4];
    ddg_ddTh=new double*[4];

    for(i=0; i<4; i++)
    {
	g[i]=new double[np];
	dg_dx[i]=new double[np];
	dg_dTh[i]=new double[np];
	ddg_dxdTh[i]=new double[np];
	ddg_ddx[i]=new double[np];
	ddg_ddTh[i]=new double[np];
    }

    if(Taylor_order==3)
    {
	
	dddg_dddx=new double*[4];
	dddg_dddTh=new double*[4];
	dddg_ddxdTh=new double*[4];
	dddg_dxddTh=new double*[4];

	for(i=0; i<4; i++)
	{
	    dddg_dddx[i]=new double[np];
	    dddg_dddTh[i]=new double[np];
	    dddg_ddxdTh[i]=new double[np];
	    dddg_dxddTh[i]=new double[np];
	}
    }

    for(x[0]=xlow, l=1; l<np; l++) x[l] = x[l-1]*xfac; 

    for(i=1; i<=Zmax; i++) Gval[i][0]=1.0;
    Uval[0]=1.0;

    update_Gvals(Theact);
    update_g_arrays(Theact);

    return;
}

void Bremsstrahlung :: reinit(int Zm, double Th)
{
    init(Zm, Th);
    return;
}

//Konstructors and Destructors
Bremsstrahlung :: Bremsstrahlung(){}
Bremsstrahlung :: Bremsstrahlung(int Zm, double Th, int npts, double xmin, double xmax, double relerr, 
				 int order, int messflag)
{ 
    np=npts;
    iloc=1;
    nupp=0;    
    xlow=xmin;
    xupp=xmax;
    xfac=pow(xmax/xmin, 1.0/(double)(np-1));
    Taylor_order=(int)min(3, max(order,2));
    mflag=messflag;
    rerr=relerr;

    init(Zm, Th);
}
Bremsstrahlung :: ~Bremsstrahlung()
{
   delete[] x;
   
   for(i=0; i<4; i++)
   {
       delete[] g[i];
       delete[] dg_dx[i];
       delete[] dg_dTh[i];
       delete[] ddg_dxdTh[i];
       delete[] ddg_ddx[i];
       delete[] ddg_ddTh[i];
   }

   delete[] g;
   delete[] dg_dx;
   delete[] dg_dTh;
   delete[] ddg_dxdTh;
   delete[] ddg_ddx;
   delete[] ddg_ddTh;

   if(Taylor_order==3)
   {
       for(i=0; i<4; i++)
       {
	   delete[] dddg_dddx[i];
	   delete[] dddg_dddTh[i];
	   delete[] dddg_ddxdTh[i];
	   delete[] dddg_dxddTh[i];
       }
       
       delete[] dddg_dddx;
       delete[] dddg_dddTh;
       delete[] dddg_ddxdTh;
       delete[] dddg_dxddTh;
   }
}
   
void Bremsstrahlung :: locate(double xx[], unsigned long n, double x, unsigned long *jlo)
{
	unsigned long jm,jhi,inc;
	int ascnd;

	ascnd=(xx[n] > xx[1]);
	if (*jlo <= 0 || *jlo > n) {
		*jlo=0;
		jhi=n+1;
	} else {
		inc=1;
		if ( (x >= xx[*jlo]) == ascnd ) {
			if (*jlo == n) return;
			jhi=(*jlo)+1;
			while ( (x >= xx[jhi]) == ascnd ) {
				*jlo=jhi;
				inc += inc;
				jhi=(*jlo)+inc;
				if (jhi > n) {
					jhi=n+1;
					break;
				}
			}
		} else {
			if (*jlo == 1) {
				*jlo=0;
				return;
			}
			jhi=(*jlo)--;
			while ( (x < xx[*jlo]) == ascnd ) {
				jhi=(*jlo);
				inc <<= 1;
				if (inc >= jhi) {
					*jlo=0;
					break;
				}
				else *jlo=jhi-inc;
			}
		}
	}
	if (x == xx[1]) {*jlo=1;  return;}
	while (jhi-(*jlo) != 1) {
		jm=(jhi+(*jlo)) >> 1;
		if ( (x > xx[jm]) == ascnd )
			*jlo=jm;
		else
			jhi=jm;
	}
}

//--------------------------------------------------------------

void Bremsstrahlung :: update_Gvals(double Theta_e)
{
    Theact=Theta_e;
    // calculate powers of Gval
    for(i=1; i<=Zmax; i++)
	for(Gval[i][1]=Gamma_Itoh(i, Theact), j=2; j<=10; j++) Gval[i][j]=Gval[i][j-1]*Gval[i][1];

    return;
}

void Bremsstrahlung :: update_Uvals(double xe)
{
    xeact=xe;
    // to avoid calling pow 100 times each time function is called
    for(Uval[1]=U_Itoh(xe), i=2; i<=10; i++) {Uval[i]=Uval[i-1]*Uval[1];}

    return;
}

void Bremsstrahlung :: update_g_arrays(double Theta_e)
{
    Theact_arr=Theta_e;
    update_Gvals(Theact_arr);
    dGval=Gamma_Itoh_dTheta_e(Theact_arr);
    ddGval=Gamma_Itoh_ddTheta_e(Theact_arr);
    if(Taylor_order==3) dddGval=Gamma_Itoh_dddTheta_e(Theact_arr);
    else dddGval=0.0;

    for(int k=1; k<=Zmax; k++)     
	for(l=0; l<np; l++) calc_g_derivs(k, l);
    // count number of updates update
    nupp++;
    return;
}

void Bremsstrahlung :: calc_g_derivs(int Z, int l)
{
    // Gvals were updated when the temperature was set
    if(x[l]!=xeact) update_Uvals(x[l]);
    dUval=U_Itoh_dxe(x[l]);
    ddUval=U_Itoh_ddxe(x[l]);
    if(Taylor_order==3) dddUval=U_Itoh_dddxe(x[l]);
    else dddUval=0.0;

    // set all to zero !!!
    g[Z][l]=dg_dx[Z][l]=dg_dTh[Z][l]=ddg_ddx[Z][l]=ddg_ddTh[Z][l]=ddg_dxdTh[Z][l]=0.0;
    dddg_dddx[Z][l]=dddg_dddTh[Z][l]=dddg_ddxdTh[Z][l]=dddg_dxddTh[Z][l]=0.0;

    // calc g
    for(i=0; i<=10; i++)
	for(j=0; j<=10; j++)
	    g[Z][l]+=Bremsstrahlung_aij[i][j]*Gval[Z][i]*Uval[j];

    // calc dg_dx
    for(i=0; i<=10; i++)
	for(j=1; j<=10; j++)
	    dg_dx[Z][l]+=Bremsstrahlung_aij[i][j]*Gval[Z][i]*j*Uval[j-1];

    // calc dg_dTh
    for(i=1; i<=10; i++)
	for(j=0; j<=10; j++)
	    dg_dTh[Z][l]+=Bremsstrahlung_aij[i][j]*i*Gval[Z][i-1]*Uval[j];

    // calc ddg_ddx
    for(i=0; i<=10; i++)
	for(j=2; j<=10; j++)
	    ddg_ddx[Z][l]+=Bremsstrahlung_aij[i][j]*Gval[Z][i]*j*(j-1)*Uval[j-2];

    // calc ddg_ddTh
    for(i=2; i<=10; i++)
	for(j=0; j<=10; j++)
	    ddg_ddTh[Z][l]+=Bremsstrahlung_aij[i][j]*i*(i-1)*Gval[Z][i-2]*Uval[j];

    // calc ddg_dxdTh
    for(i=1; i<=10; i++)
	for(j=1; j<=10; j++)
	    ddg_dxdTh[Z][l]+=Bremsstrahlung_aij[i][j]*i*Gval[Z][i-1]*j*Uval[j-1];

    if(Taylor_order==3)
    {
	// calc dddg_dddx
	for(i=0; i<=10; i++)
	    for(j=3; j<=10; j++)
		dddg_dddx[Z][l]+=Bremsstrahlung_aij[i][j]*Gval[Z][i]*j*(j-1)*(j-2)*Uval[j-3];

	// calc ddg_dddTh
	for(i=3; i<=10; i++)
	    for(j=0; j<=10; j++)
		dddg_dddTh[Z][l]+=Bremsstrahlung_aij[i][j]*i*(i-1)*(i-2)*Gval[Z][i-3]*Uval[j];

	// calc dddg_ddxdTh
	for(i=1; i<=10; i++)
	    for(j=2; j<=10; j++)
		dddg_ddxdTh[Z][l]+=Bremsstrahlung_aij[i][j]*i*Gval[Z][i-1]*j*(j-1)*Uval[j-2];

	// calc dddg_dxddTh
	for(i=2; i<=10; i++)
	    for(j=1; j<=10; j++)
		dddg_dxddTh[Z][l]+=Bremsstrahlung_aij[i][j]*i*(i-1)*Gval[Z][i-2]*j*Uval[j-1];

	dddg_dddx[Z][l] =(dddg_dddx [Z][l]*dUval*dUval + 3.0*ddUval*ddg_ddx [Z][l])*dUval + dg_dx [Z][l]*dddUval;
	dddg_dddTh[Z][l]=(dddg_dddTh[Z][l]*dGval*dGval + 3.0*ddGval*ddg_ddTh[Z][l])*dGval + dg_dTh[Z][l]*dddGval;
	dddg_ddxdTh[Z][l]=dGval*(ddUval*ddg_dxdTh[Z][l]+dUval*dUval*dddg_ddxdTh[Z][l]);
	dddg_dxddTh[Z][l]=dUval*(ddGval*ddg_dxdTh[Z][l]+dGval*dGval*dddg_dxddTh[Z][l]);
    }
	
    ddg_dxdTh[Z][l]*=dGval*dUval;
    ddg_ddx[Z][l]=ddg_ddx[Z][l]*dUval*dUval + dg_dx[Z][l]*ddUval;
    ddg_ddTh[Z][l]=ddg_ddTh[Z][l]*dGval*dGval+dg_dTh[Z][l]*ddGval;

    dg_dx[Z][l]*=dUval;
    dg_dTh[Z][l]*=dGval;

    return;
}

void Bremsstrahlung :: Set_Z(int Z)
{
    if(Z>Zmax)
    {
	cout << " Bremsstrahlung :: Set_Z : Z is bigger than " << Zmax << "!" << endl;
	exit(0);
    }
    Zact=Z;
    return;
}

double Bremsstrahlung :: Gaunt_nr_Itoh_interpol(int Z, double xe, double Theta_e)
{
    Set_Z(Z); 
    double dr; 

    r=Gaunt_nr_Itoh_interpol(xe, Theta_e, &dr);
    
    if(fabs(dr/r) >= rerr)
    {
	if(mflag==1)
	    cout << "\n Bremsstrahlung :: Gaunt_nr_Itoh_interpol: Have to update Taylor-series...\n" << endl;

	update_g_arrays(Theta_e);
	r=Gaunt_nr_Itoh_interpol(xe, Theta_e, &dr);    
	
	if(fabs(dr/r) >= rerr)	
	{
	    cout << "\n  Bremsstrahlung :: Gaunt_nr_Itoh_interpol: Update of Taylor-series didn't help!" 
		 << " Use more frequency points!" << endl;
	    cout << " xe: " <<  xe << "  Theta_e: " <<  Theta_e << endl << endl;
	    exit(0);
	}
    }

    return r;
}

double Bremsstrahlung :: Gaunt_nr_Itoh_interpol(double xe, double Theta_e, double *dr)
{
    r=*dr=0.0;
    iloc=(int)min(np-1, max(iloc, 1));

    // first find index i with x[i-1]<=xe<=x[i+1]
    locate(&x[-1], np, xe, &iloc);
    iloc--;
    
    // which is the point closer to xe
    iloc = xe > (x[iloc+1]+x[iloc])/2.0 ? iloc+1 : iloc; 

    double dx=(xe-x[iloc]), dTh=(Theta_e-Theact_arr);

    *dr=ddg_dxdTh[Zact][iloc]*dx*dTh + 0.5*(ddg_ddx[Zact][iloc]*dx*dx+ddg_ddTh[Zact][iloc]*dTh*dTh);
    r =g[Zact][iloc] + dg_dx[Zact][iloc]*dx + dg_dTh[Zact][iloc]*dTh + *dr;

    if(Taylor_order==3) *dr=(dddg_dddx[Zact][iloc]*dx*dx*dx + dddg_dddTh[Zact][iloc]*dTh*dTh*dTh)/6.0
			 + 0.5*(dddg_ddxdTh[Zact][iloc]*dx*dx*dTh+dddg_dxddTh[Zact][iloc]*dx*dTh*dTh);
    r+=*dr;

    return r;
}

double Bremsstrahlung :: Gaunt_nr_Itoh(double xe, double Theta_e)
{
    if(Theta_e!=Theact) update_Gvals(Theta_e);
    if(xe!=xeact) update_Uvals(xe);
    
    for(r=0.0, i=0; i<=10; i++)
	for(j=0; j<=10; j++)
	    r+=Bremsstrahlung_aij[i][j]*Gval[Zact][i]*Uval[j];
    
    return r;
}

double Bremsstrahlung :: Gaunt_nr_app(double xe, double Theta_e)
{
    // definitions according to Burigana, De Zotti et al 1991 
    double r=0.0, xc=4.0*exp(-sqrt(PI))/ZETA;
    int Z=Zact;

    if(Theta_e >= Z*Z*ALP_RY)
    {
	if( xe >= 1 ) r=sqrt(3.0/(PI*xe));
	else if( xc < xe && xe < 1)  r=sqrt(3.0/PI);
	else if( xe <= xc )  r=sqrt(3.0)/PI*log(4.0/(ZETA*xe));
	else ;
    }
    else
    {
	if( xe < min( sqrt(Theta_e/(Z*Z*ALP_RY)), 4.0/ZETA*exp(-PI/sqrt(3.0))) ) r=0.585-0.413*log(xe);
	else r=1.0;
    }
    
    return r;
}

double Bremsstrahlung :: Gaunt_nr_app_Hu(double xe, double Theta_e)
{
    if( xe <= 0.37 ) return sqrt(3.0)/PI*log(4.0/(ZETA*xe));
    else return 1.0;
}
