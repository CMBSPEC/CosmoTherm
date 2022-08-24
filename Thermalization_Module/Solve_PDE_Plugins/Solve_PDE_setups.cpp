//==================================================================================================
//
// defines various setups for comparative runs
//
//==================================================================================================
struct Comparisons
{
    double nx_fac;
    string mode;

    Comparisons()
    {
        nx_fac=1.0;
        mode="PDE";
    }
};

//==================================================================================================
int compare_settings(vector<All_Runtime_Data> &ARD,
                     vector<Comparisons> &choices,
                     string psel="DIx",
                     bool shifted=0)
{
    int nSols=choices.size();
    ARD.clear();
    ARD.resize(nSols);

    for(int i=0; i<nSols; i++)
    {
        ARD[i].ASD.mode=choices[i].mode; ARD[i].nx_fac=choices[i].nx_fac;

        if(!shifted) ARD[i].ASD.V.DH.init("Total Signal ("+ARD[i].ASD.mode+")", psel, 0);
        else ARD[i].ASD.V.DH.init("Total Signal ("+ARD[i].ASD.mode+", shifted)", psel, 1);
    }

    return (int)ARD.size();
}

//==================================================================================================
// standard comparisons of PDE and kernel
//==================================================================================================
int compare_PDE_kernel(vector<All_Runtime_Data> &ARD,
                       string psel="DIx",
                       bool shifted=0)
{
    vector<Comparisons> choices(2);
    //choices[0].mode="PDE"; choices[0].nx_fac=8.0;
    choices[1].mode="PDE-non-linear"; choices[1].nx_fac=8.0;
//    choices[1].mode="exact"; choices[1].nx_fac=1.0;
    //choices[2].mode="PDE"; choices[2].nx_fac=8.0;
    //choices[1].mode="SS_C"; choices[1].nx_fac=1.0;
    choices[0].mode="exact-Msc"; choices[0].nx_fac=1.0;

//    choices[0].mode="exact"; choices[0].nx_fac=1.0;
//    choices[1].mode="exact-Msc"; choices[1].nx_fac=1.0;

    return compare_settings(ARD, choices, psel, shifted);
}

//==================================================================================================
int compare_PDE_treatments(vector<All_Runtime_Data> &ARD,
                           string psel="DIx",
                           bool shifted=0)
{
    vector<Comparisons> choices(2);
    choices[0].mode="PDE"; choices[0].nx_fac=4.0;
    choices[1].mode="PDE-non-linear"; choices[1].nx_fac=4.0;
    //choices[2].mode="PDE-old"; choices[2].nx_fac=4.0;
    //choices[3].mode="PDE-corr"; choices[3].nx_fac=4.0;

    return compare_settings(ARD, choices, psel, shifted);
}

//==================================================================================================
int compare_PDE_linear_nonlinear(vector<All_Runtime_Data> &ARD,
                                 string psel="DIx",
                                 bool shifted=0)
{
    vector<Comparisons> choices(2);
    choices[0].mode="PDE-non-linear"; choices[0].nx_fac=1.0;
    choices[1].mode="PDE"; choices[1].nx_fac=1.0;
    //choices[2].mode="PDE-old"; choices[2].nx_fac=1.0;

    return compare_settings(ARD, choices, psel, shifted);
}

//==================================================================================================
// convergence study for # of x points
//==================================================================================================
int convergence_npoints(vector<All_Runtime_Data> &ARD,
                        string sel_mode="PDE",
                        string psel="DIx",
                        bool shifted=0)
{
    int nSols=3;
    ARD.clear();
    ARD.resize(nSols);

    ARD[0].ASD.mode=sel_mode; ARD[0].nx_fac=1.0;
    ARD[0].ASD.V.DH.init("Total Signal ("+sel_mode+", nfac=1, shifted)", psel, shifted);

    ARD[1].ASD.mode=sel_mode; ARD[1].nx_fac=2.0;
    ARD[1].ASD.V.DH.init("Total Signal ("+sel_mode+", nfac=2, shifted)", psel, shifted);

    ARD[2].ASD.mode=sel_mode; ARD[2].nx_fac=4.0;
    ARD[2].ASD.V.DH.init("Total Signal ("+sel_mode+", nfac=4, shifted)", psel, shifted);

    return (int)ARD.size();
}

//==================================================================================================
int single_case(vector<All_Runtime_Data> &ARD,
                string sel_mode="PDE",
                string psel="DIx",
                bool shifted=0)
{
    vector<Comparisons> choices(1);
    choices[0].mode=sel_mode; choices[0].nx_fac=1.0;

    return compare_settings(ARD, choices, psel, shifted);
}

//==================================================================================================
//==================================================================================================
