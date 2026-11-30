#ifndef def_hpp
#define def_hpp
#include "amplitudelib.hpp"
#include <vector>
#include <string>

struct parameters
{
    AmplitudeLib *dipole;
    double sqrts;            // [GeV]
    double y;                // rapidity of the c cbar pair
    double mc;               // charm mass [GeV]
    double pt;               // transverse momentum of the pair [GeV]
    double mmax;             // keep only pairs with mass below mmax (0 = all)
    bool single;             // true: single charm quark at (pt, y), integrated over the antiquark

    // S(k) table: sk[i][j] at evolution rapidity Y[i] = ln(x0/x) and ln k = lnk[j]
    std::vector<double> Y, lnk;
    std::vector<std::vector<double>> sk;

    // gluon table: xgtab[i][j] = x g(x, Q^2) at ln x = lnx[i] and ln Q^2 = lnq2[j]
    std::vector<double> lnx, lnq2;
    std::vector<std::vector<double>> xgtab;
};

double integrand(double* vec, size_t dim, void* p);
void BuildSkTable(parameters *par, double Ymax);
double Sk(parameters *par, double k, double Y);
void ReadXg(parameters *par, std::string file);
double xg(parameters *par, double x, double q2);

#endif
