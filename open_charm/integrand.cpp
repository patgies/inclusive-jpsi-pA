// Open c cbar pairs, Eq. (14) of Fujii & Watanabe arXiv:1304.2221 with Eq. (3) of arXiv:1308.1258 (large Nc)
#include "def.hpp"
#include <cmath>
#include <fstream>
#include <iostream>
#include <algorithm>
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_integration.h>

double SQR(double x) { return x*x; }

// Pair cross section at total momentum (Px, Py), relative momentum kappa (quark p = zP + kappa, antiquark
// q = (1-z)P - kappa), z = p+/P+, target momentum k, and x1, x2. Returns Xi/(z(1-z)) S S xg, with d^2k/(2pi)^2.
double PairIntegrand(parameters *par, double Px, double Py, double kapx, double kapy, double z, double kx, double ky,
                     double x1, double x2, double mt2)
{
    double m = par->mc;
    if (x1 >= 1) return 0;
    double Y = std::max(0., std::log(0.01 / x2));   // evolution rapidity, x0 = 0.01 (frozen for x2 > x0)

    // Hard function Xi/(z(1-z)): sum of Eqs. (15)-(16) of arXiv:1304.2221, with a = q - k, Delta = -kappa
    double D2 = SQR(kapx) + SQR(kapy) + m*m;
    double ax = (1. - z)*Px - kapx - kx, ay = (1. - z)*Py - kapy - ky;
    double A2 = SQR(ax) + SQR(ay) + m*m;
    double c = z*z + SQR(1. - z);
    double vx = ax/A2 + kapx/D2, vy = ay/A2 + kapy/D2, w = 1./A2 - 1./D2;
    double Xi = 8. * (c*(vx*vx + vy*vy) + m*m*w*w);

    double S1 = Sk(par, std::sqrt(kx*kx + ky*ky), Y);
    double S2 = Sk(par, std::sqrt(SQR(Px - kx) + SQR(Py - ky)), Y);

    // alpha_s Nc^2 / (32 pi^2 (Nc^2-1) (2pi)^2), and 1/(2pi)^2 from d^2k
    const double alphas = 0.24, Nc = 3.;
    double pref = alphas*Nc*Nc / (32.*M_PI*M_PI*(Nc*Nc - 1.)*SQR(2.*M_PI)) / SQR(2.*M_PI);
    return pref * Xi * S1 * S2 * xg(par, x1, mt2);
}

// Integrand. Pair (default): vec = (kappa_x, kappa_y, z, k_x, k_y) at pair momentum P = (pt, 0) and rapidity y.
// Single quark (par->single): vec = (p_x, p_y, y_p, k_x, k_y), the antiquark momentum and rapidity, with the quark
// at q = (pt, 0) and rapidity y: dsigma/d^2q dy_q = int d^2p dy_p dsigma/d^2p d^2q dy_p dy_q (arXiv:1308.1258 Eq. 5)
double integrand(double* vec, size_t dim, void* p)
{
    parameters *par = (parameters*) p;
    double m = par->mc;
    if (!par->single)
    {
        double kapx = vec[0], kapy = vec[1], z = vec[2], P = par->pt;
        if (z <= 0 or z >= 1) return 0;
        double M2 = (SQR(kapx) + SQR(kapy) + m*m) / (z*(1. - z));    // invariant mass^2 of the pair
        if (par->mmax > 0 and M2 > SQR(par->mmax)) return 0;
        double mt = std::sqrt(M2 + P*P);
        double x1 = mt / par->sqrts * std::exp(par->y), x2 = mt / par->sqrts * std::exp(-par->y);
        return PairIntegrand(par, P, 0, kapx, kapy, z, vec[3], vec[4], x1, x2, mt*mt);
    }

    // Single quark: + and - momenta of the antiquark p and the quark q give x1, x2 and z = p+/P+
    double px = vec[0], py = vec[1], yp = vec[2];
    double mtp = std::sqrt(px*px + py*py + m*m), mtq = std::sqrt(SQR(par->pt) + m*m);
    double plus = mtp*std::exp(yp) + mtq*std::exp(par->y), minus = mtp*std::exp(-yp) + mtq*std::exp(-par->y);
    double x1 = plus / par->sqrts, x2 = minus / par->sqrts;
    double z = mtp*std::exp(yp) / plus;
    double Px = px + par->pt, Py = py;
    double kapx = px - z*Px, kapy = py - z*Py;
    double M2 = (SQR(kapx) + SQR(kapy) + m*m) / (z*(1. - z));
    return z*(1. - z) * PairIntegrand(par, Px, Py, kapx, kapy, z, vec[3], vec[4], x1, x2, M2 + Px*Px + Py*Py);
}

// Position of v in the grid g: index i and fraction t between g[i] and g[i+1] (constant outside the grid)
void Find(const std::vector<double> &g, double v, int &i, double &t)
{
    if (v <= g.front()) { i = 0; t = 0; return; }
    if (v >= g.back()) { i = g.size() - 2; t = 1; return; }
    i = std::upper_bound(g.begin(), g.end(), v) - g.begin() - 1;
    t = (v - g[i]) / (g[i+1] - g[i]);
}

// S(k) = 2 pi int dr r J0(k r) S(r), split into pieces of 4 periods of J0 (as in color_octet)
struct sk_par { AmplitudeLib *dipole; double x; double k; };

double sk_integrand(double r, void *p)
{
    sk_par *q = (sk_par*) p;
    return r * q->dipole->S(r, q->x) * gsl_sf_bessel_J0(q->k * r);
}

double SkQuadrature(AmplitudeLib *dipole, double x, double k, double rcut, gsl_integration_workspace *ws)
{
    sk_par q = {dipole, x, k};
    gsl_function f; f.function = sk_integrand; f.params = &q;
    double rmin = dipole->MinR();
    int pieces = std::max(1, (int) std::ceil(k * rcut / (2.*M_PI) / 4.));
    double result = 0, res, err;
    for (int i = 0; i < pieces; i++)
    {
        double a = rmin + (rcut - rmin) * i / pieces, b = rmin + (rcut - rmin) * (i + 1) / pieces;
        gsl_integration_qag(&f, a, b, 1e-14, 1e-9, 2000, GSL_INTEG_GAUSS41, ws, &res, &err);
        result += res;
    }
    return 2.*M_PI * result;
}

// S(k) table: 300 values of k from 1e-3 to 200 GeV, Y from 0 to Ymax in steps of about 0.25
void BuildSkTable(parameters *par, double Ymax)
{
    int nk = 300, nY = std::max(2, (int) std::ceil(Ymax / 0.25) + 1);
    par->lnk.resize(nk); par->Y.resize(nY); par->sk.assign(nY, std::vector<double>(nk));
    for (int j = 0; j < nk; j++) par->lnk[j] = std::log(1e-3) + (std::log(200.) - std::log(1e-3)) * j / (nk - 1.);

    gsl_integration_workspace *ws = gsl_integration_workspace_alloc(2000);
    for (int i = 0; i < nY; i++)
    {
        par->Y[i] = Ymax * i / (nY - 1.);
        double x = 0.01 * std::exp(-par->Y[i]);
        par->dipole->InitializeInterpolation(x);
        double rcut = par->dipole->MaxR();          // first r with S(r) < 1e-12
        for (double r = 0.01; r < par->dipole->MaxR(); r *= 1.02)
            if (par->dipole->S(r, x) < 1e-12) { rcut = r; break; }
        for (int j = 0; j < nk; j++)
            par->sk[i][j] = SkQuadrature(par->dipole, x, std::exp(par->lnk[j]), rcut, ws);
    }
    gsl_integration_workspace_free(ws);
}

// S(k) at evolution rapidity Y, linear interpolation in ln k and Y; 0 above k = 200 GeV
double Sk(parameters *par, double k, double Y)
{
    double l = std::log(std::max(k, 1e-300));
    if (l > par->lnk.back()) return 0;
    int i, j; double u, t;
    Find(par->Y, Y, i, u);
    Find(par->lnk, l, j, t);
    return (1-u)*((1-t)*par->sk[i][j] + t*par->sk[i][j+1]) + u*((1-t)*par->sk[i+1][j] + t*par->sk[i+1][j+1]);
}

// Gluon table from open_charm/xg_grid.py: nx nq, ln x values, ln Q^2 values, then nx rows of nq values
void ReadXg(parameters *par, std::string file)
{
    std::ifstream in(file);
    int nx, nq;
    in >> nx >> nq;
    par->lnx.resize(nx); par->lnq2.resize(nq); par->xgtab.assign(nx, std::vector<double>(nq));
    for (auto &a : par->lnx) in >> a;
    for (auto &a : par->lnq2) in >> a;
    for (auto &row : par->xgtab) for (auto &a : row) in >> a;
    if (!in) { std::cerr << "Cannot read " << file << " (run open_charm/xg_grid.py)" << std::endl; exit(1); }
}

// x g(x, Q^2), bilinear interpolation in ln x and ln Q^2; Q^2 frozen below 1 GeV^2
double xg(parameters *par, double x, double q2)
{
    int i, j; double t, u;
    Find(par->lnx, std::log(x), i, t);
    Find(par->lnq2, std::log(std::max(q2, 1.)), j, u);
    auto &v = par->xgtab;
    return (1-t)*((1-u)*v[i][j] + u*v[i][j+1]) + t*((1-u)*v[i+1][j] + u*v[i+1][j+1]);
}
