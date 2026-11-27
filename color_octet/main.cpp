
#include "amplitudelib.hpp"
#include "def.hpp"
#include "tools.hpp"
#include "fourier.h"
#include <string>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <cmath>
#include <gsl/gsl_monte_vegas.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_errno.h>
#include <sstream>


using namespace std;


// Usage: ./jpsi_octet pt [-data file] [-sqrts GeV] [-y rapidity] [-kappa k] [-mc GeV] [-calls n]
//                    [-skpoints n] [-skkmax GeV] [-skzerotail 0|1] [-checksk 0|1] [-ftprec eps]
// Defaults reproduce the previous hardcoded setup (proton mve, 8160 GeV, y=2.25, kappa=6, mc=1.5, 1e4 calls).

int main(int argc, char* argv[])
{
    if (argc < 2)
    {
        cerr << "Usage: " << argv[0] << " pt [-data file] [-sqrts GeV] [-y rapidity] [-kappa k] [-mc GeV] [-calls n]" << endl;
        return 1;
    }

    string datafile="./BK_dipole/proton/mve.dat";
    double ss = 8160.0; //GeV
    double y = 2.25;
    int kappa = 6;
    double mc = 1.5;   //mass c quark in GeV
    size_t calls = 1e4; // Number of function calls per iteration
    int sk_points = 400; // Points in the S_k(k) table
    bool check_sk = false; // Print table-vs-direct S_k comparison to stderr
    double ft_prec = 1.0e-12; // Precision of the Fourier-Bessel transform
    double sk_kmax = 200.0; // Upper k of the S_k table; above it S_k is computed directly
    bool sk_zero_tail = false; // Test option: set S_k = 0 above sk_kmax instead

    for (int i = 2; i < argc; i++)
    {
        string opt = argv[i];
        if (i + 1 >= argc) { cerr << "Missing value for option " << opt << endl; return 1; }
        string val = argv[++i];
        if (opt == "-data") datafile = val;
        else if (opt == "-sqrts") ss = StrToReal(val);
        else if (opt == "-y") y = StrToReal(val);
        else if (opt == "-kappa") kappa = StrToInt(val);
        else if (opt == "-mc") mc = StrToReal(val);
        else if (opt == "-calls") calls = (size_t) StrToReal(val);
        else if (opt == "-skpoints") sk_points = StrToInt(val);
        else if (opt == "-checksk") check_sk = (StrToInt(val) != 0);
        else if (opt == "-ftprec") ft_prec = StrToReal(val);
        else if (opt == "-skkmax") sk_kmax = StrToReal(val);
        else if (opt == "-skzerotail") sk_zero_tail = (StrToInt(val) != 0);
        else { cerr << "Unknown option " << opt << endl; return 1; }
    }

    // Read data
    AmplitudeLib inst(datafile);
    inst.SetOutOfRangeErrors(false);

    // Compute the J0 transfer
     gsl_set_error_handler_off();
     init_workspace_fourier(1000);
     set_fourier_precision(ft_prec, ft_prec);

    double pt = StrToReal(argv[1]);

    double mjpsi = 3.097; //GeV
    double mt = std::sqrt(pt*pt + mjpsi*mjpsi);
    double xbj =(mt /ss)*std::exp(-y);

    parameters param;
    param.xbj= xbj;
    param.dipole = &inst;
    param.Nc = 3.;
    param.mc = mc;
    param.kappa = kappa;
    param.pt = pt;
    param.sk_zero_tail = sk_zero_tail;

    inst.InitializeInterpolation(param.xbj);

    inst.SetFTMethod(ACC_SERIES);

    // Tabulate S_k once (it only depends on |k| at fixed xbj).
    // The integration box below is |kx|,|ky| < 99, so |k|, |p-k| < ~150 GeV.
    BuildSkTable(&param, sk_points, 1e-3, sk_kmax);
    if (check_sk)
    {
        // Compare table against direct S_k at points between grid nodes
        double maxrel = 0;
        for (double k = 1.3e-3; k < 0.95 * sk_kmax; k *= 1.37)
        {
            double direct = inst.S_k(k, xbj, FUNDAMENTAL, 1.0);
            double table = Sk(&param, k);
            double rel = std::abs(table - direct) / std::max(std::abs(direct), 1e-300);
            cerr << "# S_k check k=" << k << " direct=" << direct << " table=" << table << " rel=" << rel << endl;
            maxrel = std::max(maxrel, rel);
        }
        cerr << "# S_k table max rel. deviation: " << maxrel << endl;
    }

    // Setup random number generator
    const gsl_rng_type *T;
    gsl_rng *r;
    gsl_rng_env_setup ();
    T = gsl_rng_default;
    r = gsl_rng_alloc (T);


    // Function to be integrated for GSL
    gsl_monte_function F;
    F.f = &integrand;
    F.dim = 2;
    F.params = &param;


    double max = 99;
    double low[] = {-max,-max};
    double up[] = {max,max};

    double res, err;

    gsl_monte_vegas_state *s = gsl_monte_vegas_alloc (F.dim);

    // Quick warmup
    gsl_monte_vegas_integrate (&F, low, up, F.dim, calls/10, r, s, &res, &err);

   int iter=0;

    do
      {
        gsl_monte_vegas_integrate (&F, low, up, F.dim, calls, r, s, &res, &err);
        iter=iter+1;
      }
    while (abs (gsl_monte_vegas_chisq (s) - 1.0) > 0.5 and iter < 5);

    cout << param.pt << " " << res <<  " re. uncert. " << err/res << " chi^2/dof " <<  gsl_monte_vegas_chisq (s) << " k: " << param.kappa << " E: " << ss << " y: " << y << endl;

    gsl_monte_vegas_free (s);
    gsl_rng_free (r);
    FreeSkTable(&param);

    return 0;
}

