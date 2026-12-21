// Author: Jens Chluba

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
    choices[0].mode="PDE"; choices[0].nx_fac=8.0;
    //choices[1].mode="PDE-non-linear"; choices[1].nx_fac=8.0;
    //choices[1].mode="exact"; choices[1].nx_fac=1.0;
    //choices[2].mode="PDE"; choices[2].nx_fac=8.0;
    //choices[1].mode="SS_C"; choices[1].nx_fac=1.0;
    choices[1].mode="exact-Msc"; choices[0].nx_fac=1.0;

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
    //choices[3].mode="PDE-corr"; choices[3].nx_fac=4.0;

    return compare_settings(ARD, choices, psel, shifted);
}

//==================================================================================================
int compare_PDE_lin_nonlin(vector<All_Runtime_Data> &ARD,
                           string psel="DIx",
                                bool shifted=0)
{
    vector<Comparisons> choices(2);
    choices[0].mode="PDE-non-linear"; choices[0].nx_fac=1.0;
    choices[1].mode="PDE"; choices[1].nx_fac=1.0;

    return compare_settings(ARD, choices, psel, shifted);
}

//==================================================================================================
// convergence study for # of x points
//==================================================================================================
int convergence(vector<All_Runtime_Data> &ARD,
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
// Compare double Compton prescriptions at the same resolution with the same Compton solver.
//==================================================================================================
int compare_DC(vector<All_Runtime_Data> &ARD, const inputs_Solve_PDE &inp, string psel, bool shifted)
{
    const auto &rates=inp.def_PDE_vars;
    if(!rates.DC_enabled()) throw_error("DC_comparison", "Select an active DC treatment.", 1);

    // Compare the selected treatment with the default from the other family.
    ARD.clear();
    ARD.resize(2);
    ARD[0].DC_treatment=rates.uses_DCpack() ? "G0_rel+H_rel" : rates.DC_treatment;
    ARD[1].DC_treatment=rates.uses_DCpack() ? rates.DC_treatment : "DCpack:emissivity_Y";
    for(auto &run : ARD)
    {
        run.ASD.mode=inp.solver;
        string label=run.DC_treatment;
        if(rates.BR_enabled()) label+=" + "+rates.BR_treatment;
        run.ASD.V.DH.init(label, psel, shifted);
    }
    return (int)ARD.size();
}

//==================================================================================================
// Select a single solution or a comparison setup
//==================================================================================================
int choose_setup(const inputs_Solve_PDE &inp, vector<All_Runtime_Data> &ARD,
                 string print_sel, bool T_shift)
{
    const string &sel=inp.setup, &sol_mode=inp.solver;
    int nSols=0;

    //----------------------------------------------------------------------------------------------
    // comparison of PDE treatments
    //----------------------------------------------------------------------------------------------
    if(sel=="PDE_treatments") nSols=compare_PDE_treatments(ARD, print_sel, T_shift);
    else if(sel=="PDE_lin_nonlin") nSols=compare_PDE_lin_nonlin(ARD, print_sel, T_shift);

    //----------------------------------------------------------------------------------------------
    // standard comparisons of PDE and kernel
    //----------------------------------------------------------------------------------------------
    else if(sel=="PDE_kernel") nSols=compare_PDE_kernel(ARD, print_sel, T_shift);

    //----------------------------------------------------------------------------------------------
    // convergence study for # of x points
    //----------------------------------------------------------------------------------------------
    else if(sel=="convergence") nSols=convergence(ARD, sol_mode, print_sel, T_shift);
    else if(sel=="DC_comparison") nSols=compare_DC(ARD, inp, print_sel, T_shift);

    //----------------------------------------------------------------------------------------------
    // setup single case run
    //----------------------------------------------------------------------------------------------
    else if(sel=="single") nSols=single_case(ARD, sol_mode, print_sel, T_shift);

    else throw_error("choose_setup", "solver setup not defined", 4);

    return nSols;
}

//==================================================================================================
//==================================================================================================
