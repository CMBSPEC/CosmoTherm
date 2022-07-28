//============================================================================//
// Author: Jens Chluba (July 2022)
// Last modification: July 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#include "freq_hierarchy.hpp"
#include "PCA-converter.hpp"

#define PCAFILE "./PCA-data/Rotation_yi2ri_30_1000_1GHz.dat"
#include "./PCA-data/Si_vectors.cpp"

//============================================================================//
// convert computational variables (Theta, y0, y1, ..., yN, mu) to
// residual distortion parameters (rmax=5) [JC, 20.07.2022]
//============================================================================//
rdistortion_converter::rdistortion_converter()
{
    Nmax=15;
    //yi2ri_matrix=FH_read_matrix(PCAFILE);
    yi2ri_matrix=FH_read_matrix("frequency_hierarchy_module/PCA-data/Rotation_yi2ri_30_1000_1GHz.dat"s);
}

vector<double> rdistortion_converter::convert(const vector<double> &yi)
{
    vector<double> Tyimu(3+Nmax, 0.0);

    // copy all entries of T, y0, y1, ..., yN, mu to full vector
    for(size_t k=0; k<yi.size()-1; ++k)
        Tyimu[k] = yi[k];
    Tyimu.back() = yi.back();

    return M_dot_V(yi2ri_matrix, Tyimu); // T, y, r1, r2, ..., r5, mu
}

vector<double> rdistortion_converter::E_norm_convert(const vector<double> &yi)
{
    vector<double> Tyimu(3+Nmax, 0.0);

    // copy all entries of T, y0, y1, ..., yN, mu to full vector
    for(size_t k=0; k<yi.size()-1; ++k)
        Tyimu[k] = yi[k];
    Tyimu.back() = yi.back();

    vector<double> rval = M_dot_V(yi2ri_matrix, Tyimu); // T, y, r1, r2, ..., r5, mu
    rval[0] *= PCA::Enorm[0];
    rval[1] *= PCA::Enorm[1];
    rval[2] *= PCA::Enorm[2];
    rval[3] *= PCA::Enorm[3];
    rval[4] *= PCA::Enorm[4];
    rval[5] *= PCA::Enorm[5];
    rval[6] *= PCA::Enorm[6];
    rval[7] *= PCA::Enorm[7];
    return rval;
}

//============================================================================//
// get representation of distortion in terms of residual distortions. Function
// returns array [x, DI_x] based on input T, y0, y1, …, yN, mu
// [JC, 20.07.2022]
//============================================================================//
vector<double> rspectrum_builder::get_Tyrimu(const vector<double> &yi)
{
    return yi2ri.convert(yi);
}

vector<double> rspectrum_builder::get_xvals()
{
    vector<double> rval;
    for(int k=0; k<PCA::nx; k++)
        rval.push_back( PCA::nuGHz2x(PCA::nuGHz[k]) );
    return rval;
}

vector<vector<double>> rspectrum_builder::get_spectrum(const vector<double> &yi, int rmax)
{
    if(rmax>5) throw_error("rspectrum_builder::get_spectrum_ri", "choose rmax<=5", 1);

    vector<double> Tyrimu = yi2ri.convert(yi);

    vector<vector<double>> xDI(2, vector<double>(PCA::nx, 0.0));

    for(int k=0; k<PCA::nx; k++)
    {
        xDI[0][k] = PCA::nuGHz2x(PCA::nuGHz[k]);

        xDI[1][k] += PCA::G[k]*Tyrimu[0];
        xDI[1][k] += PCA::Y[k]*Tyrimu[1];

        if(rmax>=1) xDI[1][k] += PCA::S1[k]*Tyrimu[1+1];
        if(rmax>=2) xDI[1][k] += PCA::S2[k]*Tyrimu[1+2];
        if(rmax>=3) xDI[1][k] += PCA::S3[k]*Tyrimu[1+3];
        if(rmax>=4) xDI[1][k] += PCA::S4[k]*Tyrimu[1+4];
        if(rmax>=5) xDI[1][k] += PCA::S5[k]*Tyrimu[1+5];

        xDI[1][k] += PCA::M[k]*Tyrimu.back();

        xDI[1][k] /= PCA::I0; // to remove units of the PCA vectors
    }

    return xDI;
}

//============================================================================//
//============================================================================//
