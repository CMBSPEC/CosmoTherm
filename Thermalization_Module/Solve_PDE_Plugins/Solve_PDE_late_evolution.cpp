//==================================================================================================
//
// late evolution
//
//==================================================================================================
ODE_solver_Solution Sz_late;
ODE_solver_accuracies tols_late;
ODE_Solver_data ODE_Solver_info_late;
Distortion_solution DS_in, DS_out;

//==================================================================================================
void fcn_jac_late(int *neq, double *z, double *y, double *f, int col, void *p)
{
    vars_PDE_def *DEF=(vars_PDE_def *)p;

    int ind_Te=0;
    double Drho=y[ind_Te];
    double XHI  =(ind_Te+1<*neq ? y[ind_Te+1] : -1.0);
    double XHeI =(ind_Te+1<*neq ? y[ind_Te+2] : -1.0);
    double XHeII=(ind_Te+1<*neq ? y[ind_Te+3] : -1.0);

    PDE_CODE_def_late(*neq, *z, DS_in, DS_out, *DEF, Drho, XHI, XHeI, XHeII, y, f, col);

    return;
}

//==================================================================================================
void Solve_History_late(double zin, double zout,
                        double Dz_in, double Dz_max,
                        const vector<double> &xi,
                        vars_PDE_def &DEF,
                        ODE_solver_Solution &Sz_full)
{
    int nx=xi.size(), iTe=nx;

    //==============================================================================================
    // initial setup
    //==============================================================================================
    if(Sz_late.y.size()==0)
    {
        Sz_late.allocate_memory(4);
        tols_late.allocate_memory(4);
        tols_late.rel.resize(4, 1.0e-6);
        tols_late.abs.resize(4, 1.0e-40);

        Sz_late.z=zin;
        Sz_late.y[0]=Sz_full.y[iTe];
        Sz_late.y[1]=Sz_full.y[iTe+1];
        Sz_late.y[2]=Sz_full.y[iTe+2];
        Sz_late.y[3]=Sz_full.y[iTe+3];

        ODE_Solver_set_up_solution_and_memory(Sz_late, tols_late, ODE_Solver_info_late, fcn_jac_late, 1);

        DS_in.z=DS_out.z=zin;
        DS_in.init(nx);
        DS_out.init(nx);

        for(int i=0; i<nx; i++)
        {
            DS_in .x [i]=xi[i];
            DS_out.x [i]=xi[i];
            DS_in .Dn[i]=Sz_full.y[i];
            DS_out.Dn[i]=Sz_full.y[i];
        }
    }

    //==============================================================================================
    // evolve solution for rho, XHI, XHeI, XHeII
    //==============================================================================================
    double Dlnztot=log(zout)-log(zin);
    //double Dlnz=0.001;
    //int nlnz=(int)max(5, abs(Dlnztot)/Dlnz);
    int nlnz=4;
    double zs=zin, ze;
    vector<double> DDn(nx);

    for(int k=0; k<nlnz; k++)
    {
        ze=zs*exp(Dlnztot/nlnz);

        ODE_Solver_Solve_history(zs, ze, abs(ze-zs), abs(ze-zs), Sz_late, ODE_Solver_info_late);

        //for(int i=0; i<nx; i++) DDn[i]=DS_out.Dn[i]-DS_in.Dn[i];
        //output_Grace(zs, 0, settings, DS_in.x, DS_in.Dn, DDn, DS_in.x, DDn, DDn, "", 1, 1, "");
        //wait_f_r();

        zs=ze;
        DS_in.z=DS_out.z;
        for(int i=0; i<nx; i++) DS_in.Dn[i]=DS_out.Dn[i];
    }

    //==============================================================================================
    // copy solution back
    //==============================================================================================
    for(int i=0  ; i<nx   ; i++) Sz_full.y[i]=DS_out.Dn[i];
    for(int i=iTe; i<iTe+4; i++) Sz_full.y[i]=Sz_late.y[i-iTe];

    return;
}

//==================================================================================================
//==================================================================================================
