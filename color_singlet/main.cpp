#include "amplitudelib.hpp"
#include "def.hpp"
#include <string>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <gsl/gsl_errno.h>
#include "tools.hpp"
#include "cuba.h"


using namespace std;


// Usage: ./jpsi_singlet pt calls [-data file] [-sqrts GeV] [-y rapidity] [-kappa k] [-mc GeV]
//                       [-quadrupole full|largeNc] [-integrator vegas|suave]
// Defaults: proton mve, 8160 GeV, y=3.25, kappa=1 (3S1), mc=1.5, finite-Nc quadrupole, Vegas.
// calls = number of integrand evaluations. Vegas memory use is independent of calls;
// Suave stores every sample (~370 MB per 1e6 calls, maxeval = 5*calls).
// kappa: 1=3S1, 2=3P0, 3=3P1, 4=3P2, 5=1S0. Run from the repository root (default data path).

int main(int argc, char* argv[])
{
    if (argc < 3)
    {
        cerr << "Usage: " << argv[0] << " pt calls [-data file] [-sqrts GeV] [-y rapidity] [-kappa k] [-mc GeV] [-quadrupole full|largeNc] [-integrator vegas|suave]" << endl;
        return 1;
    }

    string datafile="./BK_dipole/proton/mve.dat";
    double ss = 8160.0; // sqrt(s) energy in GeV
    double y = 3.25;     //rapidity
    int kappa = 1;       //meson in specific quantum state
    double mc = 1.5;     //mass c quark in GeV
    bool largeNc = false; //quadrupole: finite Nc (default) or large-Nc approximation
    bool useSuave = false; //integrator: Vegas (default) or Suave

    for (int i = 3; i < argc; i++)
    {
        string opt = argv[i];
        if (i + 1 >= argc) { cerr << "Missing value for option " << opt << endl; return 1; }
        string val = argv[++i];
        if (opt == "-data") datafile = val;
        else if (opt == "-sqrts") ss = StrToReal(val);
        else if (opt == "-y") y = StrToReal(val);
        else if (opt == "-kappa") kappa = StrToInt(val);
        else if (opt == "-mc") mc = StrToReal(val);
        else if (opt == "-quadrupole")
        {
            if (val == "full") largeNc = false;
            else if (val == "largeNc") largeNc = true;
            else { cerr << "Unknown quadrupole " << val << " (use full or largeNc)" << endl; return 1; }
        }
        else if (opt == "-integrator")
        {
            if (val == "vegas") useSuave = false;
            else if (val == "suave") useSuave = true;
            else { cerr << "Unknown integrator " << val << " (use vegas or suave)" << endl; return 1; }
        }
        else { cerr << "Unknown option " << opt << endl; return 1; }
    }

    // Read data
    AmplitudeLib inst(datafile);
    inst.SetOutOfRangeErrors(false);

    gsl_set_error_handler_off();

    double pt = StrToReal(argv[1]);

    double mjpsi = 3.097; // mass vector mesonGeV
    double mt = std::sqrt(pt*pt + mjpsi*mjpsi); //transverse mass
    double xbj = (mt /ss)*std::exp(-y);     //Bjorken-x target


    parameters param;
    param.xbj= xbj;
    param.dipole = &inst;
    param.Nc = 3.;
    param.mc = mc;
    param.kappa = kappa;
    param.pt = pt;
    param.largeNc = largeNc;

    inst.InitializeInterpolation(param.xbj);

    long long int calls = StrToReal(argv[2]);

    double res, err;

    const int VERBOSE=0;
    int neval, fail;
    double prob[6];
    if (useSuave)
    {
        int nnew=calls/2, nmin=200; // nnew=10e3
        double flatness=21; //25;
        int nregions;
        Suave(6, 1, integrand_cuba, &param, 1, 1e-4, 0, VERBOSE, 0, calls/2, calls*5,
                    nnew, nmin, flatness, "", NULL, &nregions, &neval, &fail, &res, &err, prob  );
    }
    else
    {
        // Vegas: grid adapted over iterations; only the grid is kept in memory
        int nstart = std::max(1000LL, calls/20);   // evaluations in first iteration
        int nincrease = std::max(500LL, calls/20); // increase per iteration
        int nbatch = 1000, gridno = 0;
        Vegas(6, 1, integrand_cuba, &param, 1, 1e-4, 0, VERBOSE, 0, calls/2, calls,
                    nstart, nincrease, nbatch, gridno, "", NULL, &neval, &fail, &res, &err, prob);
    }

    cout << param.pt << " " << res << " " << err << endl;

    return 0;
}

