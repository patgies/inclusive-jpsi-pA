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
//                       [-quadrupole full|largeNc] [-integrator vegas|suave] [-nshift n] [-maxshift GeV^-1]
//                       [-sext 0|1] [-maxdelta GeV^-1]
// Defaults (settings of arXiv:2409.01791): proton mve, 8160 GeV, y=3.25, kappa=1 (3S1), mc=1.5, large-Nc quadrupole, Vegas,
// nshift=14, maxshift=5, sext=1, maxdelta=30.
// nshift: shifted copies cancelling the cos(pT Delta_x) oscillation (see integrand.cpp); 0 = plain integrand.
// maxshift: largest Delta shift allowed; nshift is lowered at small pT to respect it.
// sext: continue S(r) smoothly beyond S = 1e-4 (see Sdip in integrand.cpp). maxdelta: upper limit of |Delta|.
// calls = number of integrand evaluations. Vegas memory use is independent of calls;
// Suave stores every sample (~370 MB per 1e6 calls, maxeval = 5*calls).
// kappa: 1=3S1, 2=3P0, 3=3P1, 4=3P2, 5=1S0. Run from the repository root (default data path).

int main(int argc, char* argv[])
{
    if (argc < 3)
    {
        cerr << "Usage: " << argv[0] << " pt calls [-data file] [-sqrts GeV] [-y rapidity] [-kappa k] [-mc GeV] [-quadrupole full|largeNc] [-integrator vegas|suave] [-nshift n] [-maxshift GeV^-1] [-sext 0|1] [-maxdelta GeV^-1]" << endl;
        return 1;
    }

    string datafile="./BK_dipole/proton/mve.dat";
    double ss = 8160.0; // sqrt(s) energy in GeV
    double y = 3.25;     //rapidity
    int kappa = 1;       //meson in specific quantum state
    double mc = 1.5;     //mass c quark in GeV
    bool largeNc = true;  //quadrupole: large-Nc approximation (default) or finite Nc
    bool useSuave = false; //integrator: Vegas (default) or Suave
    int nshift = 14;       //oscillation cancellation order
    double maxshift = 5.0; //largest allowed Delta shift [GeV^-1]
    bool sext = true;      //large-r continuation of S(r)
    double maxdelta = 30;  //upper limit of |Delta| [GeV^-1]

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
        else if (opt == "-nshift") nshift = StrToInt(val);
        else if (opt == "-maxshift") maxshift = StrToReal(val);
        else if (opt == "-sext") sext = (StrToInt(val) != 0);
        else if (opt == "-maxdelta") maxdelta = StrToReal(val);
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
    // Largest shift is ceil(n/2)*pi/pt: lower n until it fits within maxshift
    while (nshift > 0 && (pt <= 0 || ((nshift+1)/2) * M_PI / pt > maxshift)) nshift--;
    param.nshift = nshift;

    inst.InitializeInterpolation(param.xbj);

    // Large-r continuation of S(r): match exp(-L0 (r/r_match)^alpha) to the data at S = 1e-4 (value and slope)
    param.sext = sext;
    param.maxdelta = maxdelta;
    if (sext)
    {
        const double SMATCH = 1e-4;
        double r = 0.5;
        while (r < 100 && inst.S(r, param.xbj) > SMATCH) r *= 1.001;
        double r0 = r / 1.1;
        param.r_match = r;
        param.L0 = -std::log(inst.S(r, param.xbj));
        param.alpha = std::log(param.L0 / -std::log(inst.S(r0, param.xbj))) / std::log(r / r0);
        cerr << "# S(r) continued beyond r_match=" << param.r_match << " GeV^-1 with exp(-" << param.L0
             << " (r/r_match)^" << param.alpha << ")" << endl;
    }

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

