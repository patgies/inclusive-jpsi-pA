#include "def.hpp"
#include "amplitudelib.hpp"
#include "fourier.h"
#include <cmath>
#include <gsl/gsl_sf_result.h>
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_integration.h>
#include <fstream>
#include <iostream>
#include <vector>
#include <algorithm>

using namespace std;


double SQR(double x) 
{ 
    return x*x;  
}


// Gamma functions collinear limit in appendix B.2.2 of arXiv:1309.7337v2

double Gamma(int kappa, double m, double p, double kx, double ky)
{ 
    double ls = SQR(kx- p/2.) + SQR(ky);  //considering py=0!
    double x = ls  + m*m;                 //energy denominator
    
    if (kappa == 1)
    {
      return (2./(3.*m*m*m))*SQR(1. - (m*m/x)); 
    }
    if (kappa == 2)
    {
      return (ls/(3.*m*m*m*x*x)) * SQR(1. + ((2.*m*m)/x));
    }
    if (kappa == 3)
    {
      return (2.*ls/(3.*m*m*m*x*x)) * (SQR(1. - ((m*m)/x)) + (m*m* SQR(p*(kx-p/2.))/ (2.*ls*x*x)));
    }
    if (kappa == 4)
    {
      return (2.*ls/(15.*m*m*m*x*x)) * (1. - (2.*m*m)/x + ((m*m/2.)* ((14.*m*m + (3.*SQR(p*(kx-p/2.)))/ls)/ (x*x))));      
    }
        
    if (kappa == 5)
    {
      return (ls/(3.*m*m*m*x*x)) * (1. - (4.*m*m)/(3.*x) + ((2.*m*m/3.)* ((4.*m*m + (SQR(p*(kx-p/2.)))/ls)/ (x*x))));
    }
    if (kappa == 6)
    {
      return ls/(m*x*x);
    }
    if (kappa == 7)
    {
      return -(1./(12.*m*m*m*x*x)) * (p*p - (4.*SQR(p*(kx-p/2.)))/x + (4.*ls*ls* (4.*m*m + (SQR(p*(kx-p/2.)))/ls)/ (x*x)));
    }
    return 0;
}


double integrand(double* vec, size_t dim, void* p)
{
    parameters *par = ((parameters*)p);   

    double kx =  vec[0];
    double ky =  vec[1];
    

    double G = Gamma(par->kappa, par -> mc , par -> pt, kx, ky);
    
    //Dipole amplitudes
    double F1 = Sk(par, sqrt(SQR(kx) + SQR(ky)));
    double F2 = Sk(par, sqrt(SQR((par -> pt)- kx) + SQR(-ky)));


    return G*F1*F2;

}


// Fourier-Bessel transform S_k(k) = 2 pi \int_0^rcut dr r J0(k r) S(r) by adaptive
// quadrature. S(r) is negligible beyond rcut, so the integral has finite range and
// this is much faster than the generic series-acceleration method in AmplitudeLib::S_k.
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
    // Split [rmin, rcut] at a fixed number of J0 periods so each piece is smooth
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

void BuildSkTable(parameters *par, int npoints, double kmin, double kmax)
{
    FreeSkTable(par);
    std::vector<double> lnk(npoints), sk(npoints);
    par->sk_lnkmin = std::log(kmin);
    par->sk_lnkmax = std::log(kmax);

    // rcut: first r where S(r) < 1e-12 (S decreases with r)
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

double Sk(parameters *par, double k)
{
    if (!par->sk_spline)
        return par->dipole->S_k(k, par->xbj, FUNDAMENTAL, 1.0);
    double lnk = std::log(std::max(k, 1e-300));
    if (lnk <= par->sk_lnkmin) lnk = par->sk_lnkmin;   // S_k is flat for k -> 0
    if (lnk >= par->sk_lnkmax)                          // outside table: compute directly
        return par->sk_zero_tail ? 0.0 : par->dipole->S_k(k, par->xbj, FUNDAMENTAL, 1.0);
    return gsl_spline_eval(par->sk_spline, lnk, par->sk_acc);
}



