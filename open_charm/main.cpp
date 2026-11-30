// Open charm (all masses and colours, large Nc), as in Fujii & Watanabe arXiv:1304.2221, 1308.1258:
//   pair (default):  dsigma/d^2b dY d^2P [GeV^-2], c cbar pair of rapidity Y and transverse momentum P
//   -single 1:       dsigma/d^2b dy d^2q [GeV^-2], one charm quark of rapidity y and transverse momentum q
// Proton: multiply by sigma0/2, as for J/psi. No LDME.
// Usage: ./ccbar_open P1,P2,... [-data file] [-sqrts GeV] [-y Y] [-mc GeV] [-calls n] [-mmax GeV] [-single 0|1]
// Several momenta (comma separated) share the S(k) table, which takes most of the time.
// Output: one line per momentum: P result rel_error chi2/dof
#include "def.hpp"
#include "tools.hpp"
#include <cmath>
#include <iostream>
#include <sstream>
#include <vector>
#include <gsl/gsl_monte_vegas.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_errno.h>
using namespace std;

int main(int argc, char* argv[])
{
    if (argc < 2 || argc % 2 == 1) { cerr << "Usage: " << argv[0] << " P [-option value ...], see main.cpp" << endl; return 1; }

    string datafile = "./BK_dipole/proton/mve.dat";
    double sqrts = 8160, y = 3.25, mc = 1.5, mmax = 0;
    size_t calls = 1e6;
    bool single = false;

    for (int i = 2; i + 1 < argc; i += 2)
    {
        string opt = argv[i], val = argv[i + 1];
        if (opt == "-data") datafile = val;
        else if (opt == "-sqrts") sqrts = StrToReal(val);
        else if (opt == "-y") y = StrToReal(val);
        else if (opt == "-mc") mc = StrToReal(val);
        else if (opt == "-calls") calls = (size_t) StrToReal(val);
        else if (opt == "-mmax") mmax = StrToReal(val);
        else if (opt == "-single") single = (StrToInt(val) == 1);
        else { cerr << "Unknown option " << opt << " " << val << endl; return 1; }
    }

    vector<double> pts;
    stringstream list(argv[1]);
    for (string s; getline(list, s, ','); ) pts.push_back(StrToReal(s));

    AmplitudeLib dipole(datafile);
    dipole.SetOutOfRangeErrors(false);
    gsl_set_error_handler_off();

    parameters par;
    par.dipole = &dipole;
    par.sqrts = sqrts;
    par.y = y;
    par.mc = mc;
    par.mmax = mmax;
    par.single = single;
    // S(k) down to the smallest x2: the lightest pair (M = 2 mc), or for a single quark mc e^{-y}/sqrt(s)
    BuildSkTable(&par, std::log(0.01 / ((single ? 1. : 2.)*mc / sqrts * std::exp(-y))));
    ReadXg(&par, "./data/xg_MSHT20lo_grid.dat");

    // pair: kappa in a box of 40 GeV, z in (0,1); single: antiquark p in a box of 40 GeV, y_p within 8 of y;
    // k in a box of 60 GeV
    double low[] = {-40, -40, 0, -60, -60}, up[] = {40, 40, 1, 60, 60};
    if (single) { low[2] = y - 8; up[2] = y + 8; }

    gsl_rng_env_setup();
    gsl_rng *rng = gsl_rng_alloc(gsl_rng_default);
    gsl_monte_function F = {&integrand, 5, &par};
    for (double pt : pts)
    {
        par.pt = pt;
        double res, err;
        gsl_monte_vegas_state *s = gsl_monte_vegas_alloc(5);
        gsl_monte_vegas_integrate(&F, low, up, 5, calls/10, rng, s, &res, &err);    // warm-up
        int iter = 0;
        do
        {
            gsl_monte_vegas_integrate(&F, low, up, 5, calls, rng, s, &res, &err);
            iter++;
        }
        while (abs(gsl_monte_vegas_chisq(s) - 1.0) > 0.5 and iter < 5);
        cout << pt << " " << res << " " << err/res << " " << gsl_monte_vegas_chisq(s) << endl;
        gsl_monte_vegas_free(s);
    }
    gsl_rng_free(rng);
    return 0;
}
