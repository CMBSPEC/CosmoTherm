//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#include <tuple>

#include "freq_hierarchy.hpp"
#include "spectral_shapes.hpp"

//============================================================================//
// Helper functions for observers
vector<double> get_y_vec(const vector<double>& vec,
                         const unordered_map<string, int>& index_map,
                         string addon, int z_offset)
{
    vector<double> rval;

    int n{-1};
    if(is_in("theta"s + addon, index_map))
        rval.push_back( vec[index_map.at("theta"s + addon) + z_offset] );
    
    while (is_in("y_"s + to_string(++n) + addon, index_map))
        rval.push_back( vec[index_map.at("y_"s + to_string(n) + addon) + z_offset] );
    
    if(is_in("mu"s + addon, index_map))
        rval.push_back( vec[index_map.at("mu"s + addon) + z_offset] );

    return rval;
}

/* void output_Imu_SE(string fname, const vector<double>& z, vector<double>& Imu, vector<double>& xc ){
    ofstream ofile;
    ofile.open(fname);
    if(!ofile) throw_error("output_Imu", "Unable to open output file " + fname, 1);
    ofile.precision(16);
     
    ofile<<"redshit    Imu    xc";
    ofile<<endl;

    for (int ix=0; ix<(int)z.size(); ix++)
    {
        ofile << z[ix] << " ";

       
        ofile << Imu[ix] << " ";
        ofile << xc[ix] << " ";
        
        ofile << endl;
    }

    
} */

void output_spec_file_TK(string fname, const vector<double>& xs,
                         const vector<double>& sup_vals,
                         const vector<vector<double>>& data)
{
    ofstream ofile;
    ofile.open(fname);
    if(!ofile) throw_error("output_spec_file_TK", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    ofile << "#";
    for (const double& val : xs)
        ofile << left << setw(12) << setprecision(6) << val << " ";
    ofile << endl;

    ofile << "#";
    for (const double& val : sup_vals)
        ofile << left << setw(12) << setprecision(6) << val << " ";
    ofile << endl;

    // Write out data
    for (const vector<double>& row : data)
    {
        for (const double& val : row )
            ofile << left << setw(12) << setprecision(6) << val << " ";
        ofile << endl;
    }

    ofile.close();
}

void output_spec_file(string fname,
                      const vector<double>& xs,
                      const vector<double>& sup_vals,
                      const vector<vector<double>>& data)
{
    ofstream ofile;
    ofile.open(fname);
    if(!ofile) throw_error("output_spec_file", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    ofile << "# redshifts ";
    for (const double& val : sup_vals)
        ofile << val << " ";
    ofile << endl;

    // Write out data //TODO: communicate parameters for runfile
    double T0=2.726, I0=2.70216413*pow(T0/2.726, 3.0)*1.0e+8; // Jy/sr
    //double I0=1.0;
    
    for (int ix=0; ix<(int)xs.size(); ix++)
    {
        ofile << xs[ix] << " ";

        for(int id=0; id<(int)data.size(); id++)
            ofile << I0*data[id][ix] << " ";
        
        ofile << endl;
    }

    ofile.close();
}

void output_state_file(string fname, const vector<string>& header, const vector<vector<double>>& data)
{
    ofstream ofile;
    ofile.open(fname);
    if(!ofile) throw_error("output_state_file", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    ofile << "#";
    for (const string& val : header)
        ofile << left << setw(12) << setprecision(6) << val << " ";
    ofile << endl;

    // Write out data
    for (const vector<double>& row : data)
    {
        for (const double& val : row )
            ofile << left << setw(12) << setprecision(6) << val << " ";
        ofile << endl;
    }

    ofile.close();
}

void output_state_file(string fname, const vector<string>& header, const vector<vector<double>>& data, const vector<double>& col)
{
    ofstream ofile;
    ofile.open(fname);
    if(!ofile) throw_error("output_state_file", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    ofile << "#";
    for (const string& val : header)
        ofile << left << setw(12) << setprecision(6) << val << " ";
    ofile << endl;

    // Write out data
    int counter = 0;
    for (const vector<double>& row : data)
    {
        ofile << left << setw(12) << setprecision(6) << col[counter++] << " ";
        for (const double& val : row )
            ofile << left << setw(12) << setprecision(6) << val << " ";
        ofile << endl;
    }

    ofile.close();
}


//============================================================================//
// FH_custom_output class [added JC]
//============================================================================//
FH_custom_output::FH_custom_output(FH_solver* fs, const string& fname) :
subject{fs}, connected{true}
{
    subject->add_observer(this);

    ofile.open(fname);
    if(!ofile) throw_error("FH_custom_output::FH_custom_output",
                           "Unable to open output file " + fname, 1);

    ofile.precision(16);

    unordered_map<string, int> index_map=subject->get_index_map();

    selected_vars.push_back(index_map.at("y_0_bg")+1);
    selected_vars.push_back(index_map.at("mu_bg")+1);
    selected_vars.push_back(index_map.at("theta_bg")+1);

    selected_vars.push_back(index_map.at("y_0_0")+1);
    selected_vars.push_back(index_map.at("y_0_1")+1);
    selected_vars.push_back(index_map.at("y_0_2")+1);

    selected_vars.push_back(index_map.at("mu_0")+1);
    selected_vars.push_back(index_map.at("mu_1")+1);
    selected_vars.push_back(index_map.at("mu_2")+1);

    selected_vars.push_back(index_map.at("theta_0")+1);
    selected_vars.push_back(index_map.at("theta_1")+1);
    selected_vars.push_back(index_map.at("theta_2")+1);

    ofile << "# a" << left << setw(14) << setprecision(5) << " ";
    for(int i=0; i<(int)selected_vars.size(); i++)
      ofile << left << setw(14) << setprecision(5) << subject->get_state_header()[selected_vars[i]] << " ";
    ofile << endl;
}

FH_custom_output::~FH_custom_output()
{
    if (connected) subject->remove_observer(this);

    write_file();
    ofile.close();
}

void FH_custom_output::update(size_t, const FH_events& event)
{
    if (event == solver_step || event == solver_start)
    {
        vector<double> selected_outputs;
        vector<double> state_vals=subject->get_state();

        selected_outputs.push_back(1.0/state_vals[0]);

        for(int i=0; i<(int)selected_vars.size(); i++)
            selected_outputs.push_back(state_vals[selected_vars[i]]);

        data.push_back(selected_outputs);
    }

    else if (event == solver_destroyed)
    {
        subject = nullptr;
        connected = false;
    }
}

void FH_custom_output::write_file()
{
    vector<vector<double>>::iterator data_it{ data.begin() };
    for (; data_it<data.end(); ++data_it)
    {
        for (auto& val : *(data_it))
            ofile << left << setw(14) << setprecision(5) << val << " ";
        ofile << endl;
    }
}

//============================================================================//
// FH_transfer_dump class
//============================================================================//
FH_transfer_dump::FH_transfer_dump(const string& fname):
fname{fname}
{}

FH_transfer_dump::~FH_transfer_dump()
{
    for (const auto& ID_subject : subjects)
        (ID_subject.second)->remove_observer(this);

    write_files();
}

void FH_transfer_dump::add_subject(FH_solver* fs, const double& val)
{
    if (subjects.size() == 0)
        index_map = fs->get_index_map();

    subjects[fs->get_ID()] = fs;
    k_vals[fs->get_ID()] = val;
    data[fs->get_ID()] = vector<vector<double>>();

    fs->add_observer(this);
}

vector<double> FH_transfer_dump::extract_data(const vector<double>& state)
{
    // add theta_1 - vb/3
    constexpr int z_offset = 1;
    vector<double> rval{ state[0], };
    for (int n=0; is_in("theta_"s + to_string(n), index_map) && n<=ell_max; ++n)
        rval.push_back( state[n + z_offset] );
    return rval;
}

void FH_transfer_dump::update(size_t subject_id, const FH_events& event)
{
    // Check if solver is in map
    if (subjects.find(subject_id) == subjects.end())
        return;

    else if (event == solver_step || event == solver_start)
        data[subject_id].push_back(extract_data(subjects[subject_id]->get_state()));

    else if (event == solver_destroyed)
        subjects.erase(subject_id);
}

void FH_transfer_dump::write_files()
{
    // Get solver order
    vector<size_t> solver_order;
    for (const auto& ID_k : k_vals)
        solver_order.push_back(ID_k.first);
    sort(solver_order.begin(), solver_order.end(), [&](const size_t& a, const size_t& b){return k_vals[a] < k_vals[b];} );

    vector<vector<double>>& example_data = data[solver_order[0]];

    vector<double> zvector, kvector;
    // Get z and k vectors
    for (const vector<double>& row : example_data)
        zvector.push_back(row[0]);
    for (const size_t& i : solver_order)
        kvector.push_back(k_vals[i]);

    // Loop through variables
    for (size_t var=1; var<example_data[0].size()-1; ++var)
    {
        ofstream ofile;
        ofile.open(fname + "_theta_"s + to_string(var-1) + ".dat"s);
        if(!ofile) throw_error("FH_transfer_dump::FH_transfer_dump"s, "Unable to open output file "s + fname + "_theta_"s + to_string(var-1) + ".dat"s, 1);
        ofile.precision(16);

        // Output k values
        ofile << "#";
        for (const double& k : kvector)
            ofile << left << setw(14) << setprecision(5) << k << " ";
        ofile << endl;

        // Output z values
        ofile << "#";
        for (const double& z : zvector)
            ofile << left << setw(14) << setprecision(5) << z << " ";
        ofile << endl;

        // Output data
        for (size_t i=0; i<example_data.size(); ++i)
        {
            for (const size_t& j : solver_order)
                ofile << left << setw(14) << setprecision(5) << data[j][i][var] << " ";
            ofile << endl;
        }

        ofile.close();
    }
}

//============================================================================//
// FH_screen_update class
//============================================================================//
FH_screen_update::FH_screen_update(FH_solver* fs):
subject{fs}, connected{true}
{
    subject->add_observer(this);
}

FH_screen_update::~FH_screen_update()
{
    if (connected)
        subject->remove_observer(this);
}

void FH_screen_update::update(size_t, const FH_events& event)
{
    if (event == solver_finished)
        cout << " Solver finished!" << endl;

    else if (event == solver_start)
    {
        cout << " Solver started!" << endl;
        for (string str : subject->get_state_header())
            cout << left << setw(14) << setprecision(5) << str;
        cout << endl;

        for (auto& val : subject->get_state())
            cout << left << setw(14) << setprecision(5) << val;
        cout << endl;
    }

    else if (event == solver_step)
    {
        for (auto& val : subject->get_state())
            cout << left << setw(14) << setprecision(5) << val;
        cout << endl;
    }

    else if (event == solver_destroyed)
    {
        subject = nullptr;
        connected = false;
    }
}

//============================================================================//
// FH_full_state_observer class
//============================================================================//
FH_full_state_observer::FH_full_state_observer(FH_solver* fs, const string& fname):
subject{fs}, connected{true}, fname{fname}
{    
    subject->add_observer(this);
    header = subject->get_state_header();
    index_map = subject->get_index_map();
}

FH_full_state_observer::~FH_full_state_observer()
{
    if (connected)
        subject->remove_observer(this);

    write_file();
}

void FH_full_state_observer::update(size_t, const FH_events& event)
{
    if (event == solver_step || event == solver_start)
    {
        data.push_back(subject->get_state());
    }

    else if (event == solver_destroyed)
    {
        subject = nullptr;
        connected = false;
    }
}

void FH_full_state_observer::write_file()
{
    output_state_file(fname + "_full.state", header, data);

    vector<double> zvals;
    for (const vector<double>& row : data)
        zvals.push_back(row[0]);

    rdistortion_converter converter;
    for (string addon : {"_bg", "_0", "_1", "_2", "_3", "_4", "_5"})
    {
        if (!is_in("theta"s + addon, index_map)) continue;

        vector<vector<double>> y_vecs;
        vector<vector<double>> r_vecs;

        for (vector<double>& row : data)
        {
            y_vecs.push_back(get_y_vec(row, index_map, addon, 1));
            
            if (is_in("mu"s + addon, index_map))
                r_vecs.push_back(converter.convert(y_vecs.back()));
        }

        vector<string> y_header = {"z", "theta", "y"};
        for (size_t i=2; i<y_vecs[0].size()-1; ++i) y_header.push_back("y"s + to_string(i-1));
        y_header.push_back("mu"s);

        vector<string> r_header = {"z", "theta"s, "y"s, "r1"s, "r2"s, "r3"s, "r4"s, "r5"s, "mu"s};

        output_state_file(fname + "_y"s + addon + ".state"s, y_header, y_vecs, zvals);
        output_state_file(fname + "_r"s + addon + ".state"s, r_header, r_vecs, zvals);
    }
}

//============================================================================//
// FH_custom_state_observer class
//============================================================================//
FH_custom_state_observer::FH_custom_state_observer(FH_solver* fs,
                                                   string path, string label, string addname,
                                                   vector<string> &requested_variables):
subject{fs}, connected{true}, path{path}, label{label}, addname{addname}
{
    subject->add_observer(this);

    unordered_map<string, int> index_map=subject->get_index_map();

    // get requested indices in index_map
    for(int v=0; v<(int)requested_variables.size(); v++)
    {
        string var=requested_variables[v];
        
        if(!is_in(var, index_map)) continue;
        
        selected_vars.push_back(index_map.at(var)+1); // +1 because z is i=0
    }

    // save header entries
    header.push_back("z");
    for(int i=0; i<(int)selected_vars.size(); i++) header.push_back(subject->get_state_header()[selected_vars[i]]);
    header.push_back("a=1/(1+z)");
}

//============================================================================//
FH_custom_state_observer::~FH_custom_state_observer()
{
    if (connected) subject->remove_observer(this);

    write_file();
}

//============================================================================//
void FH_custom_state_observer::update(size_t, const FH_events& event)
{
    if (event == solver_step || event == solver_start)
    {
        vector<double> selected_outputs;
        vector<double> state_vals=subject->get_state();

        // redshift
        selected_outputs.push_back(state_vals[0]);

        for(int i=0; i<(int)selected_vars.size(); i++)
            selected_outputs.push_back(state_vals[selected_vars[i]]);

        // a=1/(1+z)
        selected_outputs.push_back(1.0/(1.0+state_vals[0]));

        data.push_back(selected_outputs);
    }

    else if (event == solver_destroyed)
    {
        subject = nullptr;
        connected = false;
    }
}

//============================================================================//
void FH_custom_state_observer::write_file()
{
    fname=path+"custom_state"+label+addname+".dat";
    
    output_state_file(fname, header, data);
}

//============================================================================//
// FH_final_state_observer class
//============================================================================//
FH_final_state_observer::FH_final_state_observer(const string& fname):
fname{fname}
{}

FH_final_state_observer::~FH_final_state_observer()
{
    for (const auto& ID_subject : subjects)
        (ID_subject.second)->remove_observer(this);

    write_file();
}

void FH_final_state_observer::add_subject(FH_solver* fs, const double& val)
{
    if (subjects.size() == 0)
        index_map = fs->get_index_map();

    subjects[fs->get_ID()] = fs;
    solver_vals[fs->get_ID()] = val;
    final_states[fs->get_ID()] = vector<double>();

    if (file_header.empty())
    {
        file_header.push_back("zh");
        for (auto val : fs->get_state_header())
            file_header.push_back(val);
    }

    fs->add_observer(this);
}

void FH_final_state_observer::update(size_t subject_id, const FH_events& event)
{
    // Check if solver is in map
    if (subjects.find(subject_id) == subjects.end())
        return;

    else if (event == solver_destroyed)
    {
        final_states[subject_id] = subjects[subject_id]->get_state();
        subjects.erase(subject_id);
    }
}

void FH_final_state_observer::write_file()
{
    vector<size_t> IDs;
    for (const auto& ID_v : solver_vals)
        IDs.push_back(ID_v.first);
    sort(IDs.begin(), IDs.end(), [this](const size_t& a, const size_t& b){ return solver_vals[a] < solver_vals[b]; } );

    // Extract and sort data
    vector<double> vals;
    vector<vector<double>> data;
    for (const size_t& id : IDs)
    {
        vals.push_back(solver_vals[id]);
        data.push_back(final_states[id]);
    }

    output_state_file(fname + "_full.state", file_header, data, vals);

    rdistortion_converter converter;
    for (string addon : {"_bg", "_0", "_1", "_2", "_3", "_4", "_5"})
    {
        if (!is_in("theta"s + addon, index_map)) continue;

        vector<vector<double>> y_vecs;
        vector<vector<double>> r_vecs;

        for (vector<double>& row : data)
        {
            y_vecs.push_back(get_y_vec(row, index_map, addon, 1));
            r_vecs.push_back(converter.convert(y_vecs.back()));
        }

        vector<string> y_header = {"zh", "theta", "y"};
        for (size_t i=2; i<y_vecs[0].size()-1; ++i) y_header.push_back("y"s + to_string(i-1));
        y_header.push_back("mu"s);
        
        vector<string> r_header = {"zh", "theta"s, "y"s, "r1"s, "r2"s, "r3"s, "r4"s, "r5"s, "mu"s};

        output_state_file(fname + "_y"s + addon + ".state"s, y_header, y_vecs, vals);
        output_state_file(fname + "_r"s + addon + ".state"s, r_header, r_vecs, vals);
    }
}

//============================================================================//
// FH_full_spectrum_observer class
//============================================================================//
FH_full_spectrum_observer::FH_full_spectrum_observer(FH_solver* fs, const string& fname,
                                                    const string& M_treatment):
subject{fs}, connected{true}, fname{fname}, M_treatment{M_treatment}
{
    subject->add_observer(this);
    index_map = subject->get_index_map();
}

FH_full_spectrum_observer::~FH_full_spectrum_observer()
{
    if (connected)
        subject->remove_observer(this);

    write_files();
}

void FH_full_spectrum_observer::update(size_t subject_id, const FH_events& event)
{
    if (event == solver_step || event == solver_start)
    {
        data.push_back(subject->get_state());
    }

    else if (event == solver_destroyed)
    {
        subject = nullptr;
        connected = false;
    }
}

void FH_full_spectrum_observer::write_files()
{
    // Extract and sort data
    //vector<double> zvals;
    //for (const vector<double>& row : data) zvals.push_back(row[0]);
    
    vector<double> zvals(data.back()[0]); // only save last observation

    yspectrum_builder y_builder(M_treatment);
    //rspectrum_builder r0_builder(0);
    //rspectrum_builder r1_builder(1);
    //rspectrum_builder r2_builder(2);
    //rspectrum_builder r3_builder(3);
    //rspectrum_builder r5_builder(5);
    rspectrum_builder r_builder("frequency_hierarchy_module/PCA-database/PCA_data_30_1000_1/", 6);
    rspectrum_builder rG_builder("frequency_hierarchy_module/PCA-database/PCA_data_30_1000_1_G/", 6);
    //rspectrum_builder rY_builder("frequency_hierarchy_module/PCA-database/PCA_data_30_1000_1_YnG/", 6);

    //vector<spectrum_builder*> builders = {&y_builder, &r_builder, &rG_builder, &rY_builder};
    vector<spectrum_builder*> builders = {&y_builder, &rG_builder};
    //vector<spectrum_builder*> builders = {&y_builder, &r0_builder,
    //                                      &r1_builder, &r2_builder,
    //                                      &r3_builder, &r5_builder};

    //for (string addon : {"_bg", "_0", "_1", "_2", "_3", "_4", "_5"})
    for (string addon : {"_bg", "_0", "_1"})
    {
        if (!is_in("theta"s + addon, index_map))
            continue;

        for (spectrum_builder* b : builders)
        {
            string full_name = fname + "_"s + b->get_spectrum_label() + addon + ".spec"s;
            string full_name_R = fname + "_"s + b->get_spectrum_label() + addon + "_representation.spec"s;

            vector<double> xs = b->get_xvals(), DIx;
            vector<vector<double>> spectra;
            vector<vector<double>> representations;
            
            vector<double> row=data.back(); // only save last observation
            //for (vector<double>& row : data)
            {
                vector<double> yvec=get_y_vec(row, index_map, addon, 1);
                
                if (addon=="_bg")
                    DIx=b->get_distortion(yvec);   //SE correction to get the full spectrum with temperature shift
                else
                    DIx=b->get_distortion(yvec);   //SE correction to get the full spectrum with temperature shift
                
                spectra.push_back(DIx);
                
                cout << "\n Representation computations:\n " << endl;
                // check residual representation
                r_builder.convert(yvec);
                representations.push_back(r_builder.get_distortion_representation(xs, DIx));

                rG_builder.convert(yvec);
                representations.push_back(rG_builder.get_distortion_representation(xs, DIx));

                //rY_builder.convert(yvec);
                //representations.push_back(rY_builder.get_distortion_representation(xs, DIx));
            }
            
            output_spec_file(full_name, xs, zvals, spectra);
            output_spec_file(full_name_R, r_builder.xvals, zvals, representations);
        }
    }
}

//============================================================================//
// FH_final_spectrum_observer class
//============================================================================//
FH_final_spectrum_observer::FH_final_spectrum_observer(const string& fname,
                                                        const string& M_treatment):
fname{fname}, M_treatment{M_treatment}
{}

FH_final_spectrum_observer::~FH_final_spectrum_observer()
{
    for (const auto& ID_subject : subjects)
        (ID_subject.second)->remove_observer(this);

    write_files();
}

void FH_final_spectrum_observer::add_subject(FH_solver* fs, const double& val)
{
    if (subjects.size() == 0)
        index_map = fs->get_index_map();

    subjects[fs->get_ID()] = fs;
    solver_vals[fs->get_ID()] = val;
    final_states[fs->get_ID()] = vector<double>();

    fs->add_observer(this);
}

void FH_final_spectrum_observer::update(size_t subject_id, const FH_events& event)
{
    // Check if solver is in map
    if (subjects.find(subject_id) == subjects.end())
        return;

    else if (event == solver_destroyed)
    {
        final_states[subject_id] = subjects[subject_id]->get_state();
        subjects.erase(subject_id);
    }
}

void FH_final_spectrum_observer::write_files()
{
    vector<size_t> IDs;
    for (const auto& ID_v : solver_vals)
        IDs.push_back(ID_v.first);
    
    sort(IDs.begin(), IDs.end(),
         [this](const size_t& a, const size_t& b){ return solver_vals[a] < solver_vals[b]; });

    // Extract and sort data
    vector<double> vals;
    vector<vector<double>> data;
    for (const size_t& id : IDs)
    {
        vals.push_back(solver_vals[id]);
        data.push_back(final_states[id]);
    }

    rspectrum_builder r1_builder(1);
    rspectrum_builder r2_builder(2);
    rspectrum_builder r3_builder(3);
    rspectrum_builder r4_builder(4);
    rspectrum_builder r5_builder(5);
    yspectrum_builder y_builder(M_treatment);
    vector<spectrum_builder*> builders = {&r1_builder, &r2_builder,
                                          &r3_builder, &r4_builder,
                                          &r5_builder, &y_builder};

    for (string addon : {"_bg", "_0", "_1", "_2", "_3", "_4", "_5"})
    {
        if (!is_in("theta"s + addon, index_map))
            continue;

        cout << " here " << endl;

        for (spectrum_builder* b : builders)
        {
            string full_name = fname + "_"s + b->get_spectrum_label() + addon + ".spec"s;
            
            cout << full_name << endl;
            
            vector<double> xs = b->get_xvals();
            vector<vector<double>> spectra;
            for (vector<double>& row : data)
            {
                if (addon=="_bg")
                    spectra.push_back(b->get_spectrum(get_y_vec(row, index_map, addon, 1)));
                else
                    //spectra.push_back(b->get_spectrum_no_G(get_y_vec(row, index_map, addon, 1)));
                    spectra.push_back(b->get_spectrum(get_y_vec(row, index_map, addon, 1)));
            }
            
            output_spec_file(full_name, xs, vals, spectra);
        }
    }
}

//============================================================================//
// FH_LOS_observer class
//============================================================================//
FH_LOS_mediator::FH_LOS_mediator(Cosmos* cosm_in, double kmpc, FH_solver* fs):
cosm{cosm_in}, subject{fs}, connected{true}, k_Mpc{kmpc}, kv{kmpc/const_Mpc}
{
    subject->add_observer(this);

    splines = &(spline_cache::get_instance());
    if (!splines->check_initialised())
        splines->initialise(*cosm);

    //vector<double> z_vec(400);
    //init_xarr(FH_bessel::zmax, FH_bessel::zmin, &z_vec[0], z_vec.size(), 1, 0);
    //vector<double> eta_vec, tau_C, dtau_C_deta;
    //for (const double& z : z_vec)
    //{
    //    eta_vec.push_back(cosm->eta(z)/const_Mpc);
    //    tau_C.push_back(cosm->tau_C(z));
    //    dtau_C_deta.push_back(-cosm->dtau_deta(z)*const_Mpc);
    //}
//
    //eta_interp.update(reverse(z_vec), reverse(eta_vec));
    //tau_interp.update(eta_vec, tau_C);
    //dtau_deta_interp.update(eta_vec, dtau_C_deta);
}

FH_LOS_mediator::~FH_LOS_mediator()
{
    if (connected)
        subject->remove_observer(this);
}

double FH_LOS_mediator::g_visi(const double& eta)
{
    double z = splines->eta_to_z(eta);
    return splines->dtau_deta(z)*exp(-splines->tau(z));
    //return -dtau_deta_interp.evaluate(eta)*exp(-tau_interp.evaluate(eta));
}

void FH_LOS_mediator::establish_request()
{
    unordered_map<string, int> ind_map = subject->get_index_map();
    if (is_in("theta_0"s, ind_map)) variable_request.push_back(T);
    if (is_in("mu_0"s, ind_map)) variable_request.push_back(mu);
    if (is_in("y_0_0"s, ind_map)) variable_request.push_back(y);
    if (is_in("y_1_0"s, ind_map)) variable_request.push_back(r1);
    if (is_in("y_1_0"s, ind_map)) variable_request.push_back(r2);
    if (is_in("y_1_0"s, ind_map)) variable_request.push_back(r3);
    if (is_in("y_1_0"s, ind_map)) variable_request.push_back(r4);
    if (is_in("y_1_0"s, ind_map)) variable_request.push_back(r5);
    if (is_in("thetaP_0"s, ind_map)) variable_request.push_back(E);

    j00_store.resize(variable_request.size());
    j10_store.resize(variable_request.size());
    j20_store.resize(variable_request.size());
    j22_store.resize(variable_request.size());
}

void FH_LOS_mediator::update(size_t, const FH_events& event)
{
    if (event == solver_start)
    {
        establish_request();
    }

    else if (event == solver_step)
    {
        double z = subject->get_state()[0];
        if (FH_bessel::zmax > z && z > FH_bessel::zmin)
        {
            eta_store.push_back(splines->eta(z));
            for (size_t i=0; i<variable_request.size(); ++i)
            {
                j00_store[i].push_back(subject->get_j_00_source(variable_request[i]));
                j10_store[i].push_back(subject->get_j_10_source(variable_request[i]));
                j20_store[i].push_back(subject->get_j_20_source(variable_request[i]));
                j22_store[i].push_back(subject->get_j_22_source(variable_request[i]));
            }
        }
    }

    else if (event == solver_destroyed)
    {
        subject = nullptr;
        connected = false;
    }
}

bool FH_LOS_mediator::has_variable(PS_request req)
{
    for (size_t i=0; i<variable_request.size(); ++i)
        if (variable_request[i] == req) return true;
    return false;
}

void FH_LOS_mediator::build_interps(PS_request req)
{
    for (size_t i=0; i<variable_request.size(); ++i)
    {
        if (variable_request[i] != req) continue;

        j00_interp.update(eta_store, j00_store[i]);
        j10_interp.update(eta_store, j10_store[i]);
        j20_interp.update(eta_store, j20_store[i]);
        j22_interp.update(eta_store, j22_store[i]);
        return;
    }

    throw_error("FH_LOS_mediator::build_interps", "Could not find variable: " + PS_request_to_string(req));
}

double FH_LOS_mediator::get_j00_source(const double& eta)
{
    if (eta < get_eta_min() || eta > get_eta_max())
        return 0.0;

    return g_visi(eta)*j00_interp.evaluate(eta);
}

double FH_LOS_mediator::get_j10_source(const double& eta)
{
    if (eta < get_eta_min() || eta > get_eta_max())
        return 0.0;

    return g_visi(eta)*j10_interp.evaluate(eta);
}

double FH_LOS_mediator::get_j20_source(const double& eta)
{
    if (eta < get_eta_min() || eta > get_eta_max())
        return 0.0;

    return g_visi(eta)*j20_interp.evaluate(eta);
}

double FH_LOS_mediator::get_j22_source(const double& eta)
{
    if (eta < get_eta_min() || eta > get_eta_max())
        return 0.0;

    return g_visi(eta)*j22_interp.evaluate(eta);
}
