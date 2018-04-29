//==================================================================================================
//
// global functions that are part of the main CosmoTherm setup and runmodes
//
//==================================================================================================
void print_message(string mess)
{
    if(parameters.verbosity>=0)
    {
        cout << "\n ====================================================="
        << "===================================================== " << endl;
        cout << " || " << mess << endl;
        cout << " ====================================================="
        << "===================================================== " << endl << endl;   
    }
    
    return;
}

//==================================================================================================
void write_info(Parameters_form_initfile &p, Cosmos &cosmos,
                double mu, double y, double Drho_rho,
                double nS, double n_run)
{
    string filename=p.path+"info"+p.addname;
    
    cosmos.dump_cosmology(filename);
    
    ofstream ofile(filename.c_str(), ios_base::app);
    ofile.precision(6);
    
    ofile << endl;
    
    ofile << " mu= " << mu << "\n y= " << y << "\n Drho/rho= " << Drho_rho << endl;
    ofile << " nS= " << nS << "\n nrun= " << n_run << endl;
    
    ofile.close();
    
    return;
}

//==================================================================================================
//==================================================================================================
