#include "kt.hpp"
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <algorithm>
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_integration.h>
using namespace std;

double EvolutionRapidity(double x) { return max(0., log(X0 / x)); }

// Index i and fraction t of v in the grid g (constant outside)
static void Find(const vector<double> &g, double v, int &i, double &t)
{
    i = 0; t = 0;
    if (g.size() == 1 or v <= g.front()) return;
    if (v >= g.back()) { i = g.size() - 2; t = 1; return; }
    i = upper_bound(g.begin(), g.end(), v) - g.begin() - 1;
    t = (v - g[i]) / (g[i+1] - g[i]);
}

// 2 pi int dr r J0(k r) S(r)^power, in pieces of 4 periods of J0 (as color_octet/dipoles.cpp)
struct ft_par { AmplitudeLib *dipole; double x, k; int power; };

static double ft_integrand(double r, void *p)
{
    ft_par *q = (ft_par*) p;
    return r * pow(q->dipole->S(r, q->x), q->power) * gsl_sf_bessel_J0(q->k * r);
}

static double FTQuadrature(ft_par q, double rcut, gsl_integration_workspace *ws)
{
    gsl_function f; f.function = ft_integrand; f.params = &q;
    double rmin = q.dipole->MinR();
    int pieces = max(1, (int) ceil(q.k * rcut / (2.*M_PI) / 4.));
    double result = 0, res, err;
    for (int i = 0; i < pieces; i++)
    {
        double a = rmin + (rcut - rmin) * i / pieces, b = rmin + (rcut - rmin) * (i + 1) / pieces;
        gsl_integration_qag(&f, a, b, 1e-14, 1e-9, 2000, GSL_INTEG_GAUSS41, ws, &res, &err);
        result += res;
    }
    return 2.*M_PI * result;
}

void BuildTable(Table &t, string file, int power, double Ymin, double Ymax)
{
    AmplitudeLib dipole(file);
    dipole.SetOutOfRangeErrors(false);

    // rapidities: one value if the range is small, otherwise steps of about 0.25
    t.Y.clear();
    if (Ymax - Ymin < 0.125) t.Y.push_back(0.5*(Ymin + Ymax));
    else
    {
        int n = (int) ceil((Ymax - Ymin) / 0.25) + 1;
        for (int i = 0; i < n; i++) t.Y.push_back(Ymin + (Ymax - Ymin) * i / (n - 1.));
    }
    const int nk = 300;
    t.lnk.resize(nk);
    for (int j = 0; j < nk; j++) t.lnk[j] = log(1e-3) + (log(200.) - log(1e-3)) * j / (nk - 1.);

    t.v.assign(t.Y.size(), vector<double>(nk));
    gsl_integration_workspace *ws = gsl_integration_workspace_alloc(2000);
    for (size_t i = 0; i < t.Y.size(); i++)
    {
        double x = X0 * exp(-t.Y[i]);
        dipole.InitializeInterpolation(x);
        double rcut = dipole.MaxR();                    // first r with S(r)^power < 1e-12
        for (double r = 0.01; r < dipole.MaxR(); r *= 1.02)
            if (pow(dipole.S(r, x), power) < 1e-12) { rcut = r; break; }
        for (int j = 0; j < nk; j++)
            t.v[i][j] = FTQuadrature({&dipole, x, exp(t.lnk[j]), power}, rcut, ws);
    }
    gsl_integration_workspace_free(ws);
}

// Linear in ln k and Y; constant below k = 1e-3 GeV
double FT(const Table &t, double k, double Y)
{
    double l = log(max(k, 1e-300));
    if (l > t.lnk.back()) return 0;
    int i, j; double u, s;
    Find(t.Y, Y, i, u);
    Find(t.lnk, l, j, s);
    if (t.Y.size() == 1) return (1-s)*t.v[0][j] + s*t.v[0][j+1];
    return (1-u)*((1-s)*t.v[i][j] + s*t.v[i][j+1]) + u*((1-s)*t.v[i+1][j] + s*t.v[i+1][j+1]);
}

void ReadXg(XgTable &xg, string file)
{
    ifstream in(file);
    int nx, nq;
    in >> nx >> nq;
    xg.lnx.resize(nx); xg.lnq2.resize(nq); xg.v.assign(nx, vector<double>(nq));
    for (auto &a : xg.lnx) in >> a;
    for (auto &a : xg.lnq2) in >> a;
    for (auto &row : xg.v) for (auto &a : row) in >> a;
    if (!in) { cerr << "Cannot read " << file << " (run open_charm/xg_grid.py)" << endl; exit(1); }
}

// Bilinear in ln x and ln Q^2, Q^2 frozen below 1 GeV^2
double xg(const XgTable &xg, double x, double q2)
{
    int i, j; double t, u;
    Find(xg.lnx, log(x), i, t);
    Find(xg.lnq2, log(max(q2, 1.)), j, u);
    return (1-t)*((1-u)*xg.v[i][j] + u*xg.v[i][j+1]) + t*((1-u)*xg.v[i+1][j] + u*xg.v[i+1][j+1]);
}

double UGD(const Table &adj, double k, double x, double q2, bool fw, const XgTable *xgt)
{
    if (x >= 1) return 0;
    double f = NC * k*k / (16. * pow(M_PI, 4) * ALPHAS) * FT(adj, k, EvolutionRapidity(x));
    if (x > X0)
    {
        if (fw) f *= pow((1 - x) / (1 - X0), 4) * pow(X0 / x, 0.15);
        else f *= xg(*xgt, x, q2) / xg(*xgt, X0, q2);
    }
    return f;
}

vector<string> SplitComma(string s)
{
    vector<string> out;
    stringstream ss(s);
    for (string a; getline(ss, a, ','); ) if (!a.empty()) out.push_back(a);
    return out;
}

void RunVegas(int ndim, integrand_t integrand, void *par, int ncomp, double calls, double pt)
{
    vector<double> res(ncomp), err(ncomp), prob(ncomp);
    int neval, fail;
    long long c = (long long) calls;
    Vegas(ndim, ncomp, integrand, par, 1, 1e-4, 0, 0, 0, c/2, c, max(1000LL, c/20), max(500LL, c/20), 1000, 0,
          "", NULL, &neval, &fail, res.data(), err.data(), prob.data());
    cout << pt;
    for (int i = 0; i < ncomp; i++) cout << " " << res[i] << " " << (res[i] != 0 ? err[i]/res[i] : 0);
    cout << endl;
}
