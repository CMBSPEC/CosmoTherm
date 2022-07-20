//============================================================================//
// Author: Jens Chluba (July 2022)
// Last modification: July 2022
// University of Manchester
// All rights reserved.
//============================================================================//

//============================================================================//
// Includes
//============================================================================//
#include <list>
#include <fstream>
#include <utility>
#include <unordered_map>
#include <functional>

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

    vector<double> convert(const vector<double> &yi);
};

class spectrum_builder
{
private:
    double xmin, xmax;
    int npts;

    vector<double> xvals{};
    vector<double> output{};
    rdistortion_converter yi2ri;

public:
    spectrum_builder(double, double, int);
    ~spectrum_builder(){ xvals.clear(); output.clear(); }

    void add_spectrum(double, function<double(double)>);

    void add_bb(double amp){ add_spectrum(amp, spectra::bb); }
    void add_G(double amp){ add_spectrum(amp, spectra::G); }
    void add_Ysz(double amp){ add_spectrum(amp, spectra::Ysz); }
    void add_Yn(double amp, int n){ add_spectrum(amp, [&](double x){return spectra::Yn(x, n);}); }
    void add_Y1(double amp){ add_spectrum(amp, spectra::Y1); }
    void add_Y2(double amp){ add_spectrum(amp, spectra::Y2); }
    void add_Y3(double amp){ add_spectrum(amp, spectra::Y3); }
    void add_Y4(double amp){ add_spectrum(amp, spectra::Y4); }
    void add_Y5(double amp){ add_spectrum(amp, spectra::Y5); }
    void add_Y6(double amp){ add_spectrum(amp, spectra::Y6); }
    void add_Y7(double amp){ add_spectrum(amp, spectra::Y7); }
    void add_Y8(double amp){ add_spectrum(amp, spectra::Y8); }
    void add_Y9(double amp){ add_spectrum(amp, spectra::Y9); }
    void add_Y10(double amp){ add_spectrum(amp, spectra::Y10); }
    void add_Y11(double amp){ add_spectrum(amp, spectra::Y11); }
    void add_Y12(double amp){ add_spectrum(amp, spectra::Y12); }
    void add_Y13(double amp){ add_spectrum(amp, spectra::Y13); }
    void add_Y14(double amp){ add_spectrum(amp, spectra::Y14); }
    void add_Y15(double amp){ add_spectrum(amp, spectra::Y15); }
    void add_M(double amp){ add_spectrum(amp, spectra::M); }
    void add_OM(double amp){ add_spectrum(amp, spectra::OM); }

    void add_yvec(vector<double>);
    void add_yvec_no_theta(vector<double>);

    void reset_output();
    vector<double> get_spectrum(){ return output; }
    vector<double> get_xvals(){ return xvals; }

    //============================================================================//
    // get representation in terms of residual distortions [JC, 20.07.2022]
    // Function returns array [x, DI_x] based on input T, y0, y1, …, yN, mu
    //============================================================================//
    vector<vector<double>> get_spectrum_ri(const vector<double> &yi, int rmax);
};

//============================================================================//
//============================================================================//
