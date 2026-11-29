// Open c cbar pairs (all masses and colours, large Nc): dsigma/d^2b dY d^2P [GeV^-2] for a pair of rapidity Y and
// transverse momentum P. Proton: multiply by sigma0/2, as for J/psi. No LDME.
// Usage: ./ccbar_open P [-data file] [-sqrts GeV] [-y Y] [-mc GeV] [-calls n] [-mmax GeV]
// Output: P result rel_error chi2/dof
#include "def.hpp"
#include "tools.hpp"
#include <cmath>
#include <iostream>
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

    for (int i = 2; i + 1 < argc; i += 2)
    {
        string opt = argv[i], val = argv[i + 1];
        if (opt == "-data") datafile = val;
        else if (opt == "-sqrts") sqrts = StrToReal(val);
        else if (opt == "-y") y = StrToReal(val);
        else if (opt == "-mc") mc = StrToReal(val);
        else if (opt == "-calls") calls = (size_t) StrToReal(val);
        else if (opt == "-mmax") mmax = StrToReal(val);
        else { cerr << "Unknown option " << opt << " " << val << endl; return 1; }
    }

    AmplitudeLib dipole(datafile);
    dipole.SetOutOfRangeErrors(false);
    gsl_set_error_handler_off();

    parameters par;
    par.dipole = &dipole;
    par.sqrts = sqrts;
    par.y = y;
    par.mc = mc;
    par.pt = StrToReal(argv[1]);
    par.mmax = mmax;
    BuildSkTable(&par, std::log(0.01 / (2.*mc / sqrts * std::exp(-y))));    // down to x2 of the lightest pair, M = 2 mc
    ReadXg(&par, "./data/xg_MSHT20lo_grid.dat");

    // kappa in a box of 40 GeV, z in (0,1), k in a box of 60 GeV
    gsl_rng_env_setup();
    gsl_rng *rng = gsl_rng_alloc(gsl_rng_default);
    gsl_monte_function F = {&integrand, 5, &par};
    double low[] = {-40, -40, 0, -60, -60}, up[] = {40, 40, 1, 60, 60};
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

    cout << par.pt << " " << res << " " << err/res << " " << gsl_monte_vegas_chisq(s) << endl;

    gsl_monte_vegas_free(s);
    gsl_rng_free(rng);
    return 0;
}
