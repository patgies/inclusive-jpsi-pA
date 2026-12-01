#ifndef def_hpp
#define def_hpp
#include "amplitudelib.hpp"

struct parameters
{
    AmplitudeLib *dipole;
    double xbj;              // x of the target
    double mc;               // charm mass [GeV]
    int kappa;               // state: 1 = 3S1, 2 = 3P0, 3 = 3P1, 4 = 3P2, 5 = 1S0
    double pt;               // J/psi transverse momentum [GeV]
    int quadrupole;          // 0 = full (finite Nc), 1 = large Nc, 2 = approximation of arXiv:1408.4075
    int nshift;              // order of the high-pT finite difference (0 = plain integrand)
    double maxdelta;         // upper limit of |Delta| [GeV^-1]
    bool sext;               // continue S(r) beyond r_match as exp(-L0 (r/r_match)^alpha)
    double r_match = 1e99, L0 = 0, alpha = 2;
};

double Sdip(double r, const parameters* par);
double besselK(double nu, double x);
double QuadrupoleFull(double Dr, double Drp, double D1, double D2, double D3, double D4);
double QuadrupoleLargeNc(double Dr, double Drp, double D1, double D2, double D3, double D4);
double QuadrupoleApprox(double Dr, double Drp, double D1, double D2, double D3, double D4);
int integrand(const int *ndim, const double x[], const int *ncomp, double f[], void *userdata);

#endif
