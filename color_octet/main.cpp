// Color-octet J/psi: dsigma/d^2pT dy without the prefactor alpha_s x g(x) / (4 (2pi)^3 (Nc^2-1)) and the LDME.
// Usage: ./jpsi_octet pt [-data file] [-sqrts GeV] [-y rapidity] [-kappa k] [-mc GeV] [-calls n]
// Defaults = settings of arXiv:2409.01791. Output: pt result "re. uncert." rel_error "chi^2/dof" chi2 ...
//   kappa: 1 = 3S1, 2 = 3P0, 3 = 3P1, 4 = 3P2, 5 = 3PJ, 6 = 1S0, 7 = 1P1;  calls: Vegas calls per iteration
#include "def.hpp"
#include "tools.hpp"
#include "fourier.h"
#include <cmath>
#include <iostream>
#include <gsl/gsl_monte_vegas.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_errno.h>
using namespace std;

int main(int argc, char* argv[])
{
    if (argc < 2 || argc % 2 == 1) { cerr << "Usage: " << argv[0] << " pt [-option value ...], see main.cpp" << endl; return 1; }

    string datafile = "./BK_dipole/proton/mve.dat";
    double sqrts = 8160, y = 3.25, mc = 1.5;
    int kappa = 1;
    size_t calls = 1e4;

    for (int i = 2; i + 1 < argc; i += 2)
    {
        string opt = argv[i], val = argv[i + 1];
        if (opt == "-data") datafile = val;
        else if (opt == "-sqrts") sqrts = StrToReal(val);
        else if (opt == "-y") y = StrToReal(val);
        else if (opt == "-kappa") kappa = StrToInt(val);
        else if (opt == "-mc") mc = StrToReal(val);
        else if (opt == "-calls") calls = (size_t) StrToReal(val);
        else { cerr << "Unknown option " << opt << " " << val << endl; return 1; }
    }

    double pt = StrToReal(argv[1]);
    double mt = std::sqrt(pt*pt + 3.097*3.097);    // J/psi transverse mass

    AmplitudeLib dipole(datafile);
    dipole.SetOutOfRangeErrors(false);
    gsl_set_error_handler_off();
    init_workspace_fourier(1000);                  // for S(k) above the table
    set_fourier_precision(1e-12, 1e-12);

    parameters par;
    par.dipole = &dipole;
    par.xbj = (mt / sqrts) * std::exp(-y);
    par.mc = mc;
    par.kappa = kappa;
    par.pt = pt;
    dipole.InitializeInterpolation(par.xbj);
    dipole.SetFTMethod(ACC_SERIES);
    BuildSkTable(&par, 400, 1e-3, 200.0);          // integration box |kx|, |ky| < 99: |k|, |p-k| < ~150 GeV

    gsl_rng_env_setup();
    gsl_rng *rng = gsl_rng_alloc(gsl_rng_default);
    gsl_monte_function F = {&integrand, 2, &par};
    double low[] = {-99, -99}, up[] = {99, 99};
    double res, err;
    gsl_monte_vegas_state *s = gsl_monte_vegas_alloc(2);

    gsl_monte_vegas_integrate(&F, low, up, 2, calls/10, rng, s, &res, &err);    // warm-up
    int iter = 0;
    do
    {
        gsl_monte_vegas_integrate(&F, low, up, 2, calls, rng, s, &res, &err);
        iter++;
    }
    while (abs(gsl_monte_vegas_chisq(s) - 1.0) > 0.5 and iter < 5);

    cout << pt << " " << res << " re. uncert. " << err/res << " chi^2/dof " << gsl_monte_vegas_chisq(s)
         << " k: " << kappa << " E: " << sqrts << " y: " << y << endl;

    gsl_monte_vegas_free(s);
    gsl_rng_free(rng);
    FreeSkTable(&par);
    return 0;
}
