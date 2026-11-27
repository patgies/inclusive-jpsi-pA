#ifndef def_hpp 
#define def_hpp
#include "amplitudelib.hpp"
#include <gsl/gsl_spline.h>



struct parameters
{
    AmplitudeLib *dipole;
    double xbj;
    double Nc;
    double mc;
    int kappa;
    double pt;

    // Tabulated S_k(k) at fixed xbj (spline in ln k); NULL -> compute S_k directly
    gsl_spline *sk_spline = nullptr;
    gsl_interp_accel *sk_acc = nullptr;
    double sk_lnkmin = 0, sk_lnkmax = 0;
    bool sk_zero_tail = false; // true -> S_k = 0 above the table (to test tail sensitivity)
};


double integrand(double* vec, size_t dim, void* p);

// Tabulate S_k(k) = \int d^2r e^{ik.r} S(r) at par->xbj on npoints log-spaced
// k values in [kmin, kmax]; used by integrand() instead of S_k
void BuildSkTable(parameters *par, int npoints, double kmin, double kmax);
void FreeSkTable(parameters *par);

// S_k from the table (or direct computation if no table)
double Sk(parameters *par, double k);


#endif
