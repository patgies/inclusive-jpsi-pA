// Color-singlet J/psi: dsigma/d^2pT dy without the prefactor alpha_s x g(x) / (4 (2pi)^3 (Nc^2-1)) and the LDME.
// Usage: ./jpsi_singlet pt calls [-data file] [-sqrts GeV] [-y rapidity] [-kappa k] [-mc GeV]
//          [-quadrupole full|largeNc|approx] [-integrator vegas|suave] [-nshift n] [-maxshift GeV^-1] [-sext 0|1] [-maxdelta GeV^-1]
// Defaults = settings of arXiv:2409.01791. Output: pt result error.
//   kappa: 1 = 3S1, 2 = 3P0, 3 = 3P1, 4 = 3P2, 5 = 1S0
//   nshift: high-pT finite difference (see integrand.cpp), lowered at small pT so that the largest shift <= maxshift
//   sext: continue S(r) smoothly beyond S = 1e-4 (see Sdip in integrand.cpp)
//   suave stores every sample (~370 MB per 1e6 calls); vegas does not
#include "def.hpp"
#include "tools.hpp"
#include "cuba.h"
#include <cmath>
#include <iostream>
#include <algorithm>
#include <gsl/gsl_errno.h>
using namespace std;

int main(int argc, char* argv[])
{
    if (argc < 3 || argc % 2 == 0) { cerr << "Usage: " << argv[0] << " pt calls [-option value ...], see main.cpp" << endl; return 1; }

    string datafile = "./BK_dipole/proton/mve.dat";
    double sqrts = 8160, y = 3.25, mc = 1.5, maxshift = 5.0, maxdelta = 30;
    int kappa = 1, quadrupole = 1, nshift = 14;
    bool sext = true, suave = false;

    for (int i = 3; i + 1 < argc; i += 2)
    {
        string opt = argv[i], val = argv[i + 1];
        if (opt == "-data") datafile = val;
        else if (opt == "-sqrts") sqrts = StrToReal(val);
        else if (opt == "-y") y = StrToReal(val);
        else if (opt == "-kappa") kappa = StrToInt(val);
        else if (opt == "-mc") mc = StrToReal(val);
        else if (opt == "-quadrupole" && (val == "full" || val == "largeNc" || val == "approx"))
            quadrupole = (val == "full") ? 0 : (val == "largeNc") ? 1 : 2;
        else if (opt == "-integrator" && (val == "vegas" || val == "suave")) suave = (val == "suave");
        else if (opt == "-nshift") nshift = StrToInt(val);
        else if (opt == "-maxshift") maxshift = StrToReal(val);
        else if (opt == "-sext") sext = (StrToInt(val) != 0);
        else if (opt == "-maxdelta") maxdelta = StrToReal(val);
        else { cerr << "Unknown option " << opt << " " << val << endl; return 1; }
    }

    double pt = StrToReal(argv[1]);
    long long calls = StrToReal(argv[2]);
    double mt = std::sqrt(pt*pt + 3.097*3.097);    // J/psi transverse mass

    AmplitudeLib dipole(datafile);
    dipole.SetOutOfRangeErrors(false);
    gsl_set_error_handler_off();

    parameters par;
    par.dipole = &dipole;
    par.xbj = (mt / sqrts) * std::exp(-y);
    par.mc = mc;
    par.kappa = kappa;
    par.pt = pt;
    par.quadrupole = quadrupole;
    par.maxdelta = maxdelta;
    par.sext = sext;
    while (nshift > 0 && (pt <= 0 || ((nshift+1)/2) * M_PI / pt > maxshift)) nshift--;   // largest shift ceil(n/2) pi/pt
    par.nshift = nshift;
    dipole.InitializeInterpolation(par.xbj);

    // Large-r continuation: match exp(-L0 (r/r_match)^alpha) to the data at S = 1e-4 (value and slope)
    if (sext)
    {
        double r = 0.5;
        while (r < 100 && dipole.S(r, par.xbj) > 1e-4) r *= 1.001;
        par.r_match = r;
        par.L0 = -std::log(dipole.S(r, par.xbj));
        par.alpha = std::log(par.L0 / -std::log(dipole.S(r / 1.1, par.xbj))) / std::log(r / (r / 1.1));
        cerr << "# S(r) continued beyond r_match=" << par.r_match << " GeV^-1 with exp(-" << par.L0
             << " (r/r_match)^" << par.alpha << ")" << endl;
    }

    double res, err, prob;
    int neval, fail, nregions;
    if (suave)
        Suave(6, 1, integrand, &par, 1, 1e-4, 0, 0, 0, calls/2, calls*5,
              calls/2, 200, 21, "", NULL, &nregions, &neval, &fail, &res, &err, &prob);
    else
        Vegas(6, 1, integrand, &par, 1, 1e-4, 0, 0, 0, calls/2, calls,
              std::max(1000LL, calls/20), std::max(500LL, calls/20), 1000, 0, "", NULL, &neval, &fail, &res, &err, &prob);

    cout << pt << " " << res << " " << err << endl;
    return 0;
}
