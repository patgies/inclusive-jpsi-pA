// Color-octet integrand, Eq. (3) of arXiv:2409.01791: Gamma_kappa(k) S(k) S(p - k)
#include "def.hpp"
#include <cmath>
#include <vector>
#include <algorithm>
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_integration.h>

double SQR(double x) { return x*x; }

// Hard functions Gamma_kappa, arXiv:1309.7337 App. B.2.2 (collinear limit), p along x
double Gamma(int kappa, double m, double p, double kx, double ky)
{
    double ls = SQR(kx- p/2.) + SQR(ky);
    double x = ls  + m*m;

    if (kappa == 1)   // 3S1
      return (2./(3.*m*m*m))*SQR(1. - (m*m/x));
    if (kappa == 2)   // 3P0
      return (ls/(3.*m*m*m*x*x)) * SQR(1. + ((2.*m*m)/x));
    if (kappa == 3)   // 3P1
      return (2.*ls/(3.*m*m*m*x*x)) * (SQR(1. - ((m*m)/x)) + (m*m* SQR(p*(kx-p/2.))/ (2.*ls*x*x)));
    if (kappa == 4)   // 3P2
      return (2.*ls/(15.*m*m*m*x*x)) * (1. - (2.*m*m)/x + ((m*m/2.)* ((14.*m*m + (3.*SQR(p*(kx-p/2.)))/ls)/ (x*x))));
    if (kappa == 5)   // 3PJ: 9 Gamma(3PJ) = Gamma(3P0) + 3 Gamma(3P1) + 5 Gamma(3P2)
      return (ls/(3.*m*m*m*x*x)) * (1. - (4.*m*m)/(3.*x) + ((2.*m*m/3.)* ((4.*m*m + (SQR(p*(kx-p/2.)))/ls)/ (x*x))));
    if (kappa == 6)   // 1S0
      return ls/(m*x*x);
    if (kappa == 7)   // 1P1
      return -(1./(12.*m*m*m*x*x)) * (p*p - (4.*SQR(p*(kx-p/2.)))/x + (4.*ls*ls* (4.*m*m + (SQR(p*(kx-p/2.)))/ls)/ (x*x)));
    return 0;
}

// GSL Vegas integrand over (kx, ky)
double integrand(double* vec, size_t dim, void* p)
{
    parameters *par = (parameters*) p;
    double kx = vec[0], ky = vec[1];
    double G = Gamma(par->kappa, par->mc, par->pt, kx, ky);
    return G * Sk(par, sqrt(SQR(kx) + SQR(ky))) * Sk(par, sqrt(SQR(par->pt - kx) + SQR(-ky)));
}

// S(k) = 2 pi int_0^rcut dr r J0(k r) S(r), split into pieces of 4 periods of J0
struct sk_quad_par { AmplitudeLib *dipole; double xbj; double k; };

static double sk_quad_integrand(double r, void *p)
{
    sk_quad_par *q = (sk_quad_par*) p;
    return r * q->dipole->S(r, q->xbj) * gsl_sf_bessel_J0(q->k * r);
}

static double SkQuadrature(AmplitudeLib *dipole, double xbj, double k, double rcut,
                           gsl_integration_workspace *ws, size_t wslimit)
{
    sk_quad_par q = {dipole, xbj, k};
    gsl_function f; f.function = sk_quad_integrand; f.params = &q;
    double rmin = dipole->MinR();
    int pieces = std::max(1, (int) std::ceil(k * rcut / (2.0 * M_PI) / 4.0));
    double result = 0;
    for (int i = 0; i < pieces; i++)
    {
        double a = rmin + (rcut - rmin) * i / pieces;
        double b = rmin + (rcut - rmin) * (i + 1) / pieces;
        double res, err;
        gsl_integration_qag(&f, a, b, 1e-14, 1e-9, wslimit, GSL_INTEG_GAUSS41, ws, &res, &err);
        result += res;
    }
    return 2.0 * M_PI * result;
}

// Tabulate S(k) on npoints log-spaced k in [kmin, kmax]; rcut = first r with S(r) < 1e-12
void BuildSkTable(parameters *par, int npoints, double kmin, double kmax)
{
    FreeSkTable(par);
    std::vector<double> lnk(npoints), sk(npoints);
    par->sk_lnkmin = std::log(kmin);
    par->sk_lnkmax = std::log(kmax);

    double rcut = par->dipole->MaxR();
    for (double r = 0.01; r < par->dipole->MaxR(); r *= 1.02)
        if (par->dipole->S(r, par->xbj) < 1e-12) { rcut = r; break; }

    const size_t wslimit = 2000;
    gsl_integration_workspace *ws = gsl_integration_workspace_alloc(wslimit);
    for (int i = 0; i < npoints; i++)
    {
        lnk[i] = par->sk_lnkmin + (par->sk_lnkmax - par->sk_lnkmin) * i / (npoints - 1.0);
        sk[i] = SkQuadrature(par->dipole, par->xbj, std::exp(lnk[i]), rcut, ws, wslimit);
    }
    gsl_integration_workspace_free(ws);
    par->sk_spline = gsl_spline_alloc(gsl_interp_cspline, npoints);
    par->sk_acc = gsl_interp_accel_alloc();
    gsl_spline_init(par->sk_spline, lnk.data(), sk.data(), npoints);
}

void FreeSkTable(parameters *par)
{
    if (par->sk_spline) gsl_spline_free(par->sk_spline);
    if (par->sk_acc) gsl_interp_accel_free(par->sk_acc);
    par->sk_spline = nullptr;
    par->sk_acc = nullptr;
}

// S(k) from the table: constant below kmin, computed directly above kmax
double Sk(parameters *par, double k)
{
    double lnk = std::log(std::max(k, 1e-300));
    if (lnk <= par->sk_lnkmin) lnk = par->sk_lnkmin;
    if (lnk >= par->sk_lnkmax) return par->dipole->S_k(k, par->xbj, FUNDAMENTAL, 1.0);
    return gsl_spline_eval(par->sk_spline, lnk, par->sk_acc);
}
