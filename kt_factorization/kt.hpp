// Common code of the k_T-factorized programs: Fourier tables of the dipole, the UGD of the projectile, the x g table
#ifndef kt_hpp
#define kt_hpp
#include "amplitudelib.hpp"
#include "cuba.h"
#include <string>
#include <vector>

const double X0 = 0.01;          // initial x of the BK evolution (dipole frozen above)
const double NC = 3.;
const double ALPHAS = 0.24;      // fixed coupling, in the UGD (cancels in the ratios) and in the c cbar prefactor

// 2 pi int dr r J0(k r) S(r)^power at the rapidities Y[i] and ln k = lnk[j], k from 1e-3 to 200 GeV
struct Table
{
    std::vector<double> Y, lnk;
    std::vector<std::vector<double>> v;
};

// x g(x, Q^2) at ln x = lnx[i] and ln Q^2 = lnq2[j] (data/xg_MSHT20lo_grid.dat, made with open_charm/xg_grid.py)
struct XgTable
{
    std::vector<double> lnx, lnq2;
    std::vector<std::vector<double>> v;
};

double EvolutionRapidity(double x);                                         // ln(x0/x), 0 for x > x0
void BuildTable(Table &t, std::string file, int power, double Ymin, double Ymax);   // steps of 0.25 in Y
double FT(const Table &t, double k, double Y);                              // 0 above k = 200 GeV
void ReadXg(XgTable &xg, std::string file);
double xg(const XgTable &xg, double x, double q2);

// UGD of the projectile per unit area, f = phi/(4 pi^4 area) with phi of arXiv:1309.7337 Eq. (3.16):
//   f(x, k) = Nc k^2 / (16 pi^4 alpha_s) int d^2r e^{ik.r} S(r)^2,   so that int d^2k f ~ x g / area
// For x > x0: times xg(x)/xg(x0) (fw = false, Ma-Venugopalan), or ((1-x)/(1-x0))^4 (x0/x)^0.15 (fw = true, Fujii-Watanabe)
double UGD(const Table &adj, double k, double x, double q2, bool fw, const XgTable *xgt);

std::vector<std::string> SplitComma(std::string s);

// Cuba Vegas with one component per projectile; prints "pt  result_1 rel_error_1  result_2 rel_error_2 ..."
void RunVegas(int ndim, integrand_t integrand, void *par, int ncomp, double calls, double pt);

#endif
