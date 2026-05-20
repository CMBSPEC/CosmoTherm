//==================================================================================================
// computation of approximate limits using FIRAS and PIXIE likelihoods
//==================================================================================================
void compute_likelihoods(ofstream &ofile,
                         FIRAS_Data &FIRAS, PIXIE_Data &PIXIE,
                         double m_X, double eps_X,
                         vector<double> &nu_GHz, vector<double> &DI)
{
    //=======================================================================
    // evaluate likelihoods
    //=======================================================================
    bool show=0;
    vector<double> lnLFIRAS     =FIRAS.lnLike(nu_GHz, DI, 0, 0, 0, show);
    vector<double> lnLFIRAS_T   =FIRAS.lnLike(nu_GHz, DI, 1, 0, 0, show);
    vector<double> lnLFIRAS_Tgal=FIRAS.lnLike(nu_GHz, DI, 1, 0, 1, show);
    vector<double> lnLFIRAS_Tygal=FIRAS.lnLike(nu_GHz, DI, 1, 1, 1, show);

    vector<double> lnLPIXIE   =PIXIE.lnLike(nu_GHz, DI, 0, 0, show);
    vector<double> lnLPIXIE_T =PIXIE.lnLike(nu_GHz, DI, 1, 0, show);
    vector<double> lnLPIXIE_Ty=PIXIE.lnLike(nu_GHz, DI, 1, 1, show);

    //=======================================================================
    // output of likelihoods
    //=======================================================================
    ofile << scientific << m_X << " " << eps_X << " "
          << lnLFIRAS[0] << " " << lnLFIRAS_T[0] << " " << lnLFIRAS_Tgal[0] << " " << lnLFIRAS_Tygal[0] << " "
          << lnLPIXIE[0] << " " << lnLPIXIE_T[0] << " " << lnLPIXIE_Ty  [0] << " "
          // y-values from deprojection
          << lnLFIRAS[2] << " " << lnLFIRAS_T[2] << " " << lnLFIRAS_Tgal[2] << " " << lnLFIRAS_Tygal[2] << " "
          << lnLPIXIE[2] << " " << lnLPIXIE_T[2] << " " << lnLPIXIE_Ty  [2] << " "
          << endl;

    return;
}

//==================================================================================================
void output_approximate_limits(string path, double T0, string con_case, Cosmos &cosm)
{
    ofstream ofilel(path+"./approximate_limits_low_"+con_case+".dat");
    ofilel.precision(8);

    ofstream ofilem(path+"./approximate_limits_multiple_"+con_case+".dat");
    ofilem.precision(8);

    //==============================================================================================
    // file headers
    //==============================================================================================
    std::ostringstream head;
    head << "# Limits on " << con_case << " scenario using " << CosmoThermVersion << endl;
    head << "# m_X | epsilon_X |"
         << " FIRAS | FIRAS-T | FIRAS-Tgal | FIRAS-Tygal |"
         << " PIXIE | PIXIE-T | PIXIE-Ty |"
         << " y_FIRAS | y_FIRAS-T | y_FIRAS-Tgal | y_FIRAS-Tygal |"
         << " y_PIXIE | y_PIXIE-T | y_PIXIE-Ty "
         << endl;
    
    ofilel << head.str();
    ofilem << head.str();

    //==============================================================================================
    // likelihoods to be computed
    //==============================================================================================
    FIRAS_Data FIRAS(T0);
    PIXIE_Data PIXIE(T0, 5.0);

    //==============================================================================================
    // x-array
    //==============================================================================================
    int nx=1000;
    vector<double> xa;
    init_xarr(1.0e-2, 200.0, xa, nx, 1, 0);

    //==============================================================================================
    // mass range
    //==============================================================================================
    int np_m=500;
    vector<double> m_X_arr;
    init_xarr(5.0e-14, 1.0e-9, m_X_arr, np_m, 1, 0);

    //==============================================================================================
    // eps_X/m_X range
    //==============================================================================================
    int np_r=300;
    vector<double> r_X_arr;
    double rmin=(con_case=="axion" ? 1.0e-6 : 5.0e-10);
    double rmax=(con_case=="axion" ? 1.0e-1 : 1.0e-5 );

    init_xarr(rmin, rmax, r_X_arr, np_r, 1, 0);

    //==============================================================================================
    // evaluate models
    //==============================================================================================
    vector<double> nu_GHz, DI_l, DI_m;

    for(int im=0; im<np_m; im++)
    {
        double m_X=m_X_arr[im];
     
        Photon_Conversion_pars_multiple PC;
        PC.con_case=con_case;
        PC.m_X=m_X;
        PC.eps_X=1.0e-5;    // this value is not important for the conversion redshifts
        PC.set_params(xa, cosm);
        
        cout << " computing case m_X = " << m_X << endl;
        
        for(int ir=0; ir<np_r; ir++)
        {
            double eps_X=r_X_arr[ir];
            
            PC.set_gammas(eps_X, cosm);
            PC.approx_solutions(T0, nu_GHz, DI_l, DI_m);
            //PC.output_approx_solution(path, T0);
            //wait_f_r();
            
            compute_likelihoods(ofilel, FIRAS, PIXIE, m_X, eps_X, nu_GHz, DI_l);
            compute_likelihoods(ofilem, FIRAS, PIXIE, m_X, eps_X, nu_GHz, DI_m);
        }
    }

    ofilel.close();
    ofilem.close();

    return;
}

//==================================================================================================
// conversion function gamma --> epsilon
//==================================================================================================
void output_conversion_function(double Drho_rho_d, Cosmos &cosm)
{
    string fname="./gamma_con_eps.dat";
    ofstream ofile(fname.c_str());
    ofile.precision(16);
    cout << fname << endl;

    int np=1000;
    vector<double> zarr(np);
    init_xarr(5e+2, 5e+6, zarr, np, 1, 0);
    
    for(int k=0; k<np; k++)
    {
        double zcon=zarr[k];
        double m_pd = sqrt(cosm.m2_gamma_eV(zcon, 0.0));
        double gamma_dp=-Drho_rho_d/(G21_Int_pl/G31_Int_pl-4.0/3.0*G11_Int_pl/G21_Int_pl);
        double eps_dp=convert_gamma_to_eps(gamma_dp, zcon, m_pd, cosm, "dark-photon");
        
        ofile << zcon << " " << m_pd << " " << gamma_dp << " " << eps_dp << " " << eps_dp*eps_dp << endl;
    }
    
    ofile.close();
    
    return;
}

//==================================================================================================
//==================================================================================================
