//============================================================================//
// Author: Jens Chluba (July 2022)
// Last modification: July 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#pragma once

//============================================================================//
// Includes
//============================================================================//
#include <stdio.h>
#include <iostream>
#include <fstream>
#include <string>
#include <sstream>
#include <ctime>
#include <iomanip>
#include <cmath>
#include <limits.h>
#include <vector>

//============================================================================//
// convert computational variables (Theta, y0, y1, ..., yN, mu) to
// residual distortion parameters (rmax=5) [JC, 20.07.2022]
//============================================================================//
class rdistortion_converter
{
private:
    int Nmax;
    vector<vector<double>> yi2ri_matrix;

public:

    rdistortion_converter();
    ~rdistortion_converter(){ yi2ri_matrix.clear(); }

    vector<double> convert(const vector<double>&);
    vector<double> E_norm_convert(const vector<double>&);

};

//============================================================================//
// get representation of distortion in terms of residual distortions. Function
// returns array [x, DI_x] based on input T, y0, y1, …, yN, mu
// [JC, 20.07.2022]
//============================================================================//
class rspectrum_builder
{
private:
    rdistortion_converter yi2ri;

public:
    rspectrum_builder(){};
    ~rspectrum_builder(){}

    vector<double> get_Tyrimu(const vector<double> &yi);
    vector<double> get_xvals();
    vector<vector<double>> get_spectrum(const vector<double> &yi, int rmax);
};

//============================================================================//
//============================================================================//
