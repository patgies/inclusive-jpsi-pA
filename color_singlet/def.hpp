#ifndef def_hpp 
#define def_hpp
#include "amplitudelib.hpp"

//Parameters used in the quadrupole

struct parameters          
{
    AmplitudeLib *dipole;    
    double xbj; 
    double Nc; 
    double mc;
    int kappa;
    double pt;
    bool largeNc = false;   // true -> large-Nc approximation of the quadrupole
    int nshift = 6;         // shifted copies for the cos(p Delta_x) cancellation (0 = plain integrand)
    double maxdelta = 20;   // upper limit of |Delta| [GeV^-1]
    // Large-r continuation of S(r): data used for r <= r_match, exp(-L0 (r/r_match)^alpha) beyond
    bool sext = true;
    double r_match = 1e99, L0 = 0, alpha = 2;
};

// Dipole S(r) with the large-r continuation (see main.cpp)
double Sdip(double r, const parameters* par);

// Quadrupole in terms of the dipoles S(r), S(r'), S(l1..l4) (see integrand.cpp)
double QuadrupoleFull(double Dr, double Drp, double D1, double D2, double D3, double D4);
double QuadrupoleLargeNc(double Dr, double Drp, double D1, double D2, double D3, double D4);

int integrand_cuba(const int *ndim, const double x[],
  const int *ncomp, double f[], void *userdata);


double integrand(double* vec, size_t dim, void* p);


#endif
