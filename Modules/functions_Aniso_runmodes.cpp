//==================================================================================================
//
// These are functions relevant to the versus anisotropy runmodes of CosmoTherm
//
//==================================================================================================
#include "gsl/gsl_multimin.h"

struct minimizer_Data
{
    vector<double> Sol, cosv, sinv;
};

double f_chisq(const gsl_vector *v, void *params)
{
    double A1=gsl_vector_get(v, 0);
    double A2=gsl_vector_get(v, 1);
    
    minimizer_Data *p = (minimizer_Data *)params;
    
    double residual=0.0;
    for(int k=0; k<(int)p->Sol.size(); k++)
        residual+=pow( p->Sol[k] - A1*p->cosv[k] - A2*p->sinv[k], 2);
    
    return residual;
}

//==================================================================================================
int find_best_fit(vector<double> &av, vector<double> &bv, vector<double> &cv, double &Ac, double &As)
{
    minimizer_Data MinData;
    
    MinData.Sol=av;
    MinData.cosv=bv;
    MinData.sinv=cv;
    
    const gsl_multimin_fminimizer_type *T = gsl_multimin_fminimizer_nmsimplex2;
    gsl_multimin_fminimizer *s = NULL;
    gsl_vector *ss, *x;
    gsl_multimin_function minex_func;
    
    size_t iter = 0;
    int status;
    double size;
    
    /* estimate total amplitude */
    double residual=0.0;
    for(int k=0; k<(int)MinData.Sol.size(); k++)
        residual+=pow(MinData.Sol[k], 2);
    
    residual=sqrt(residual/MinData.Sol.size());
    
    /* Starting point */
    x = gsl_vector_alloc (2);
    gsl_vector_set (x, 0, residual);
    gsl_vector_set (x, 1, residual);
    
    /* Set initial step sizes to 1 */
    ss = gsl_vector_alloc (2);
    gsl_vector_set (ss, 0, 0.002);
    gsl_vector_set (ss, 1, 0.002);
    
    /* Initialize method and iterate */
    minex_func.n = 2;
    minex_func.f = f_chisq;
    minex_func.params = (void *) &MinData;
    
    s = gsl_multimin_fminimizer_alloc (T, minex_func.n);
    gsl_multimin_fminimizer_set (s, &minex_func, x, ss);
    
    do
    {
        iter++;
        status = gsl_multimin_fminimizer_iterate(s);
        
        if(status) break;
        
        size = gsl_multimin_fminimizer_size (s);
        status = gsl_multimin_test_size (size, residual*1.0e-3);
        
        if (status == GSL_SUCCESS)
        {
            printf (" converged to minimum\n");
        }
    }
    while (status == GSL_CONTINUE && iter < 10000);
    
    Ac=gsl_vector_get (s->x, 0);
    As=gsl_vector_get (s->x, 1);
    
    gsl_vector_free(x);
    gsl_vector_free(ss);
    gsl_multimin_fminimizer_free (s);
    
    return status;
}

//==================================================================================================
//==================================================================================================
