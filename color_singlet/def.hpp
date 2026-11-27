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
};

// Quadrupole in terms of the dipoles S(r), S(r'), S(l1..l4) (see integrand.cpp)
double QuadrupoleFull(double Dr, double Drp, double D1, double D2, double D3, double D4);
double QuadrupoleLargeNc(double Dr, double Drp, double D1, double D2, double D3, double D4);

int integrand_cuba(const int *ndim, const double x[],
  const int *ncomp, double f[], void *userdata);


double integrand(double* vec, size_t dim, void* p);


#endif
