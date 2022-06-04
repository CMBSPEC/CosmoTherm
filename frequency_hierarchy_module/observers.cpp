//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#include "freq_hierarchy.hpp"
#include "spectral_shapes.hpp"


//============================================================================//
// FH_screen_update class
//============================================================================//
FH_screen_update::FH_screen_update(Freq_solver* fs):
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
        cout << "Solver finished!" << endl;

    else if (event == solver_start)
    {
        cout << "Solver Started!" << endl;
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
// FH_state_file class
//============================================================================//
FH_state_file::FH_state_file(Freq_solver* fs, const string& fname):
subject{fs}, connected{true}
{
    subject->add_observer(this);

    ofile.open(fname.c_str());
    if(!ofile) throw_error("FH_state_file::FH_state_file", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    ofile << "#";
    for (string str : subject->get_state_header())
        ofile << left << setw(14) << setprecision(5) << str << " ";
    ofile << endl;
}

FH_state_file::~FH_state_file()
{
    if (connected)
        subject->remove_observer(this);

    write_file();
    ofile.close();
}

void FH_state_file::update(size_t, const FH_events& event)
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

void FH_state_file::write_file()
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
// FH_sing_spectrum class
//============================================================================//
FH_sing_spectrum::FH_sing_spectrum(Freq_solver* fs, const string& fname):
subject{fs}, connected{true}
{
    subject->add_observer(this);

    ofile.open(fname.c_str());
    if(!ofile) throw_error("FH_sing_spectrum::FH_sing_spectrum", "Unable to open output file " + fname, 1);
    ofile.precision(16);
}

FH_sing_spectrum::~FH_sing_spectrum()
{
    if (connected)
        subject->remove_observer(this);

    write_file();

    ofile.close();
}

void FH_sing_spectrum::update(size_t subject_id, const FH_events& event)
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

void FH_sing_spectrum::write_file()
{
    frequency_builder builder{1.0e-2, 5.0e1, 500};

    ofile << "#";
    for (auto& val : builder.get_xvals())
        ofile << left << setw(12) << setprecision(6) << val << " ";
    ofile << endl;

    ofile << "#";
    vector<vector<double>>::iterator data_it{ data.begin() };
    for (; data_it<data.end(); ++data_it)
        ofile << left << setw(12) << setprecision(6) << (*data_it)[0] << " ";
    ofile << endl;

    // Write out data
    data_it = data.begin();
    for (; data_it<data.end(); ++data_it)
    {
        // z, y0, y1, ...
        vector<double> yvec{};
        for (size_t i{1}; i<data_it->size(); ++i)
            yvec.push_back( (*data_it)[i] );
        builder.add_yvec(yvec);

        for (auto& val : builder.get_spectrum())
            ofile << left << setw(12) << setprecision(6) << val << " ";
        ofile << endl;

        builder.reset_output();
    }
}

//============================================================================//
// FH_finalstate_file class
//============================================================================//
FH_finalstate_file::FH_finalstate_file(const string& fname):
fname{fname}
{
    ofile.open(fname.c_str());
    if(!ofile) throw_error("FH_finalstate_file::FH_finalstate_file", "Unable to open output file " + fname, 1);
    ofile.precision(16);
}

FH_finalstate_file::~FH_finalstate_file()
{
    for (const auto& ID_subject : subjects)
        (ID_subject.second)->remove_observer(this);

    write_file();

    ofile.close();
}

void FH_finalstate_file::add_subject(Freq_solver* fs, const double& val)
{
    subjects[fs->get_ID()] = fs;
    final_states[fs->get_ID()] = vector<double>{val,};

    if (file_header.empty())
    {
        file_header.push_back("zh");
        for (auto val : fs->get_state_header())
            file_header.push_back(val);
    }

    fs->add_observer(this);
}

void FH_finalstate_file::update(size_t subject_id, const FH_events& event)
{
    // Check if solver is in map
    if (subjects.find(subject_id) == subjects.end())
        return;

    else if (event == solver_destroyed)
    {
        for (auto val : subjects[subject_id]->get_state())
            final_states[subject_id].push_back(val);
        subjects.erase(subject_id);
    }
}

void FH_finalstate_file::write_file()
{
    vector<vector<double>> data{};

    // Extract data
    unordered_map<size_t, vector<double>>::iterator it { final_states.begin() };
    for (; it != final_states.end(); ++it)
        data.push_back(it->second);

    // Sort data
    sort(data.begin(), data.end(), [](vector<double> v1, vector<double> v2){ return v1[0] < v2[0]; });

    ofile << "#";
    for (auto& val : file_header)
        ofile << left << setw(12) << setprecision(6) << val << " ";
    ofile << endl;

    // Write out data
    vector<vector<double>>::iterator data_it{ data.begin() };
    for (; data_it<data.end(); ++data_it)
    {
        for (auto& val : (*data_it))
            ofile << left << setw(12) << setprecision(6) << val << " ";
        ofile << endl;
    }
}

//============================================================================//
// FH_finalstate_spectrum class
//============================================================================//
FH_finalstate_spectrum::FH_finalstate_spectrum(const string& fname):
fname{fname}
{
    ofile.open(fname.c_str());
    if(!ofile) throw_error("FH_finalstate_spectrum::FH_finalstate_spectrum", "Unable to open output file " + fname, 1);
    ofile.precision(16);
}

FH_finalstate_spectrum::~FH_finalstate_spectrum()
{
    for (const auto& ID_subject : subjects)
        (ID_subject.second)->remove_observer(this);

    write_file();

    ofile.close();
}

void FH_finalstate_spectrum::add_subject(Freq_solver* fs, const double& val)
{
    subjects[fs->get_ID()] = fs;
    final_states[fs->get_ID()] = vector<double>{val,};

    fs->add_observer(this);
}

void FH_finalstate_spectrum::update(size_t subject_id, const FH_events& event)
{
    // Check if solver is in map
    if (subjects.find(subject_id) == subjects.end())
        return;

    else if (event == solver_destroyed)
    {
        for (auto val : subjects[subject_id]->get_state())
            final_states[subject_id].push_back(val);
        subjects.erase(subject_id);
    }
}

void FH_finalstate_spectrum::write_file()
{
    vector<vector<double>> data{};

    // Extract data
    unordered_map<size_t, vector<double>>::iterator it { final_states.begin() };
    for (; it != final_states.end(); ++it)
        data.push_back(it->second);

    // Sort data
    sort(data.begin(), data.end(), [](vector<double> v1, vector<double> v2){ return v1[0] > v2[0]; });

    frequency_builder builder{1.0e-2, 5.0e1, 500};

    ofile << "#";
    for (auto& val : builder.get_xvals())
        ofile << left << setw(12) << setprecision(6) << val << " ";
    ofile << endl;

    ofile << "#";
    vector<vector<double>>::iterator data_it{ data.begin() };
    for (; data_it<data.end(); ++data_it)
        ofile << left << setw(12) << setprecision(6) << (*data_it)[0] << " ";
    ofile << endl;

    // Write out data
    data_it = data.begin();
    for (; data_it<data.end(); ++data_it)
    {
        // z_h, z_f, y0, y1, ...
        vector<double> yvec{};
        for (size_t i{2}; i<data_it->size(); ++i)
            yvec.push_back( (*data_it)[i] );
        builder.add_yvec(yvec);

        for (auto& val : builder.get_spectrum())
            ofile << left << setw(12) << setprecision(6) << val << " ";
        ofile << endl;

        builder.reset_output();
    }
}
