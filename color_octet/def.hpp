#ifndef def_hpp
#define def_hpp
#include "amplitudelib.hpp"
#include <gsl/gsl_spline.h>

struct parameters
{
    AmplitudeLib *dipole;
    double xbj;              // x of the target
    double mc;               // charm mass [GeV]
    int kappa;               // state: 1 = 3S1, 2 = 3P0, 3 = 3P1, 4 = 3P2, 5 = 3PJ, 6 = 1S0, 7 = 1P1
    double pt;               // J/psi transverse momentum [GeV]
    gsl_spline *sk_spline = nullptr;    // S(k) table, cubic spline in ln k
    gsl_interp_accel *sk_acc = nullptr;
    double sk_lnkmin = 0, sk_lnkmax = 0;
};

double integrand(double* vec, size_t dim, void* p);
void BuildSkTable(parameters *par, int npoints, double kmin, double kmax);
void FreeSkTable(parameters *par);
double Sk(parameters *par, double k);

#endif
