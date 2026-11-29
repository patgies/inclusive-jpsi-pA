// Color-singlet integrand, Eq. (4) of arXiv:2409.01791 (Eq. (3.37) of arXiv:1309.7337)
#include "def.hpp"
#include <cmath>
#include <iostream>
#include <gsl/gsl_sf_bessel.h>

double SQR(double x) { return x*x; }

// Modified Bessel function K_nu(x); 0 if GSL fails (huge x)
double besselK(double nu, double x)
{
    gsl_sf_result result;
    if (gsl_sf_bessel_Knu_e(nu, x, &result) != GSL_SUCCESS) return 0.0;
    return result.val;
}

// State functions W_kappa(r, r'), arXiv:1309.7337 App. B.1.2 (collinear limit), p along x
double W(int kappa, double m, double p, double lr, double lrp, double rx, double rpx, double ry, double rpy)
{
    double den1 = (-m*2./(2.*lr))*besselK(1,lr*m);
    double den2 = (-m*2./(2.*lrp))*besselK(1,lrp*m);
    double den3 = (1. / m )*(  besselK(1,lr*m)/(2.*lr) + (m/4.)*(-besselK(0,m*lr)-besselK(2,m*lr)) );
    double den4 = (1. / m )*(  besselK(1,lrp*m)/(2.*lrp) + (m/4.)*(-besselK(0,m*lrp)-besselK(2,m*lrp)) );
    double fact = ((rx*rpx)+(ry*rpy));   // r.r'

    if (kappa == 1)   // 3S1
        return (2./3.) * m * besselK(0,lr*m) * besselK(0,lrp*m);
    if (kappa == 2)   // 3P0
        return (fact/(3.*m*m*m)) *( ( den1*den2) + ( 2.*m*m * den3*den2) + ( 2.*m*m * den1*den4 ) + ( 4.*m*m*m*m * den3*den4));
    if (kappa == 3)   // 3P1
        return (2./(3.*m*m*m))*( fact*( den1*den2 - m*m*( den1*den4 + den2*den3) + m*m*m*m*den3*den4 )
                                 + 0.5*m*m*p*p*rx*rpx*den3*den4 );
    if (kappa == 4)   // 3P2
        return (2./(15.*m*m*m))*( fact*( den1*den2 - m*m*( den1*den4 + den2*den3) + 7.*m*m*m*m*den3*den4 )
                                  + 1.5*m*m*p*p*rx*rpx*den3*den4 );
    if (kappa == 5)   // 1S0
        return (fact/m) * den1*den2;
    return 0;
}

// Dipole S(r), continued as exp(-L0 (r/r_match)^alpha) beyond r_match (S = 1e-4): below ~1e-5 the BK data are
// numerical noise (plateau, negative values, exact zeros), see notes/singlet_numerics.tex
double Sdip(double r, const parameters* par)
{
    if (par->sext && r > par->r_match)
        return std::exp(-par->L0 * std::pow(r / par->r_match, par->alpha));
    return par->dipole->S(r, par->xbj);
}

// Quadrupoles from the six dipoles Dr = S(r), Drp = S(r'), D1..D4 = S(l1..l4). With x = r/2, x' = Delta + r'/2,
// y' = Delta - r'/2, y = -r/2: D1 = D(x-y'), D2 = D(x'-y), D3 = D(x-x'), D4 = D(y'-y)

// Gaussian, finite Nc (CF = 4/3)
double QuadrupoleFull(double Dr, double Drp, double D1, double D2, double D3, double D4)
{
    double fm = std::log( Dr*Drp / (D3*D4));
    double fl = std::log( D1*D2 / (D3*D4));
    double delta = std::sqrt( fm*fm + (4./9.)*  fl * std::log( D1*D2 / (Dr*Drp)) );
    double e1 = std::exp((9./16.) * delta);
    double e2 = std::exp( (-9./16.) * delta);
    double e3 = std::exp( ((-9./16.) * fm) + ((1./8.) * fl) );
    return (Dr * Drp) *  ( ( (delta + fm)/(2.*delta) - (fl/delta))*e1 + ((delta-fm)/(2.*delta) + fl/delta)*e2 ) * e3;
}

// Gaussian, large Nc
double QuadrupoleLargeNc(double Dr, double Drp, double D1, double D2, double D3, double D4)
{
    double fm = std::log( Dr*Drp / (D3*D4));
    double fl = std::log( D1*D2 / (D3*D4));
    return Dr*Drp + (fl/fm) * (D3*D4 - Dr*Drp);
}

// Approximation of Ma & Venugopalan, arXiv:1408.4075, Eq. (5) (Fig. 2 of arXiv:2409.01791)
double QuadrupoleApprox(double Dr, double Drp, double D1, double D2, double D3, double D4)
{
    return D3*D4 - D1*D2 + Dr*Drp + 0.5 * (D1*D2 - Dr*Drp) * (D1 + D2 - D3 - D4);
}

// Cuba integrand: x[0..5] in [0,1] -> polar coordinates of r, r', Delta
int integrand(const int *ndim, const double x[], const int *ncomp, double f[], void *userdata)
{
    parameters *par = (parameters*) userdata;
    const double MAXR = 20, MAXD = par->maxdelta;
    double r = MAXR*x[0], rp = MAXR*x[2], d = MAXD*x[4];
    double rx = r*std::cos(2.*M_PI*x[1]),  ry = r*std::sin(2.*M_PI*x[1]);
    double rpx = rp*std::cos(2.*M_PI*x[3]), rpy = rp*std::sin(2.*M_PI*x[3]);
    double Deltax = d*std::cos(2.*M_PI*x[5]), Deltay = d*std::sin(2.*M_PI*x[5]);
    double jacobian = r*rp*d*MAXR*MAXR*MAXD*std::pow(2.*M_PI,3);
    double lr = std::sqrt(SQR(rx) + SQR(ry)), lrp = std::sqrt(SQR(rpx) + SQR(rpy));

    double Dr = Sdip(lr, par);
    double Drp = Sdip(lrp, par);
    double state = W(par->kappa, par->mc, par->pt, lr, lrp, rx, rpx, ry, rpy);

    // High pT: cos(p Dx) flips sign under Dx -> Dx + pi/p, so F = Q - S(r)S(r') can be replaced by its n-th
    // finite difference over shifts k*pi/p (centred), and the oscillations cancel inside each sample
    int n = par->nshift;
    double h = (n > 0) ? M_PI / par->pt : 0;
    double sum = 0, binom = 1;
    for (int j = 0; j <= n; j++)
    {
        int k = j - n/2;
        double Dx = Deltax + k*h;
        double D1 = Sdip((0.5) * std::sqrt(SQR(rx + rpx - 2.0*Dx) + SQR(ry + rpy - 2.0*Deltay)), par);
        double D2 = Sdip((0.5) * std::sqrt(SQR(rx + rpx + 2.0*Dx) + SQR(ry + rpy + 2.0*Deltay)), par);
        double D3 = Sdip((0.5) * std::sqrt(SQR(rx - rpx - 2.0*Dx) + SQR(ry - rpy - 2.0*Deltay)), par);
        double D4 = Sdip((0.5) * std::sqrt(SQR(rx - rpx + 2.0*Dx) + SQR(ry - rpy + 2.0*Deltay)), par);
        double Q = (par->quadrupole == 1) ? QuadrupoleLargeNc(Dr, Drp, D1, D2, D3, D4)
                 : (par->quadrupole == 2) ? QuadrupoleApprox(Dr, Drp, D1, D2, D3, D4)
                                          : QuadrupoleFull(Dr, Drp, D1, D2, D3, D4);
        if (!(std::isnan(Q) or std::isinf(Q)))
            sum += ((k % 2) ? -binom : binom) * (Q - Dr*Drp);
        binom = binom * (n - j) / (j + 1);
    }
    sum /= std::pow(2., n);

    f[0] = std::cos(par->pt * Deltax) * sum * state * jacobian;
    return 0;
}
