#include "def.hpp"
#include <cmath>
#include "amplitudelib.hpp"
#include <gsl/gsl_sf_result.h>
#include <gsl/gsl_sf_bessel.h>
#include <fstream>
#include <iostream>


// Integrand of the cross section in eq. (3.37) in arXiv:1309.7337v2
//
//

double SQR(double x) 
{ 
    return x*x;  
}

//Bessel functions in appendix (B.13)

double besselFunction(double nu, double x)
{   
    gsl_sf_result result;

    int gsl_status1 = gsl_sf_bessel_Knu_e(nu, x, &result);
    
    if (gsl_status1 != GSL_SUCCESS) 
    {
        return 0.0; 
    }
  
    return result.val;

}

// Functions for specific quantum state in appendix (B.1.2) of arXiv:1309.7337v2:
// collinear W~^kappa (eq. B79) with X~^-1 -> 2 dZ~0/dr^2 = den1, X~^-2 -> 2 dZ~1/dr^2 = den3
// (primed: den2, den4), l.l' -> r.r' = fact, p.l -> p rx (p along x). For 3S1, X~^-1 -> Z~0 = K0(mr).
     
double W(int kappa, double m, double p,  double lr, double lrp, double rx, double rpx, double ry, double rpy)    // p=px!
{ 
    double den1 = (-m*2./(2.*lr))*besselFunction(1,lr*m);
    double den2 = (-m*2./(2.*lrp))*besselFunction(1,lrp*m);
    double den3 = (1. / m )*(  besselFunction(1,lr*m)/(2.*lr) + (m/4.)*(-besselFunction(0,m*lr)-besselFunction(2,m*lr)) );
    double den4 = (1. / m )*(  besselFunction(1,lrp*m)/(2.*lrp) + (m/4.)*(-besselFunction(0,m*lrp)-besselFunction(2,m*lrp)) );
    double fact = ((rx*rpx)+(ry*rpy));
    
    if (kappa == 1)  //3S1
    {
     return (2./3.) * m * besselFunction(0,lr*m) * besselFunction(0,lrp*m); 
    }
    if (kappa == 2)   //3P0
    {
        return (fact/(3.*m*m*m)) *( ( den1*den2) + ( 2.*m*m * den3*den2) + ( 2.*m*m * den1*den4 ) + ( 4.*m*m*m*m * den3*den4));
    }
    if (kappa == 3)   //3P1
    {
       // fact multiplied through: the p-term has (p.r)(p.r')/(r.r'), which gives inf*0 = NaN at r.r'=0
       return (2./(3.*m*m*m))*( fact*( den1*den2 - m*m*( den1*den4 + den2*den3) + m*m*m*m*den3*den4 )
                                + 0.5*m*m*p*p*rx*rpx*den3*den4 );
    }
    if (kappa == 4)   //3P2
    {
       return (2./(15.*m*m*m))*( fact*( den1*den2 - m*m*( den1*den4 + den2*den3) + 7.*m*m*m*m*den3*den4 )
                                 + 1.5*m*m*p*p*rx*rpx*den3*den4 );
    }
    
    if (kappa == 5)  //1S0
    {
       return (fact/m) * den1*den2;
    }
    
    return 0;
}


// Dipole S(r). The BK data store N = 1 - S, and S is unreliable below ~1e-5 at large r, for two reasons:
//  - the solver's accuracy on N is ~1e-6, so S stops falling: plateau at ~3e-6 (proton, evolution rapidity >~ 6),
//    or small negative values ~ -4e-7 (Pb);
//  - where the initial condition is below the precision of N (proton ~1e-16, Pb ~1e-12), N is stored as exactly 1
//    and stays 1 during the evolution: S = 0 exactly from r ~ 26 GeV^-1 (proton) and r ~ 14 (Pb, b = 0).
// Beyond r_match (S = 1e-4) S is continued smoothly with exp(-L0 (r/r_match)^alpha), matching value and slope. This matters for the P-wave and 1S0 states:
// Q - S(r)S(r') has a (r.r')/Delta^2 tail at large Delta that a hard cut in S would truncate.
double Sdip(double r, const parameters* par)
{
    if (par->sext && r > par->r_match)
        return std::exp(-par->L0 * std::pow(r / par->r_match, par->alpha));
    return par->dipole->S(r, par->xbj);
}


// Gaussian quadrupole at finite Nc (CF=4/3)
double QuadrupoleFull(double Dr, double Drp, double D1, double D2, double D3, double D4)
{
    double fm = std::log( Dr*Drp / (D3*D4));
    double fl = std::log( D1*D2 / (D3*D4));
    double delta = std::sqrt( fm*fm + (4./9.)*  fl * std::log( D1*D2 / (Dr*Drp)) );
    double e1 = std::exp((9./16.) * delta);
    double e2 = std::exp( (-9./16.) * delta);
    double e3 = std::exp( ((-9./16.) * fm) + ((1./8.) * fl) );            //CF=4/3

    return (Dr * Drp) *  ( ( (delta + fm)/(2.*delta) - (fl/delta))*e1 + ((delta-fm)/(2.*delta) + fl/delta)*e2 ) * e3;
}


int integrand_cuba(const int *ndim, const double x[],
  const int *ncomp, double f[], void *userdata)
{
    

    if (*ndim != 6) {
        cerr << "Unknown dimension! " << endl;
        exit(1);
    };

   // Polar coordinates
   // Params: r, theta_r, rp, theta_rp, delta, theta_delta
   const double MAXR=20;
   const double MAXD=((parameters*)userdata)->maxdelta;
   double vec[6];
   vec[0] = MAXR*x[0];
   vec[2] = MAXR*x[2];
    vec[4] = MAXD*x[4];

    vec[1]=2.*M_PI*x[1];
    vec[3]=2.*M_PI*x[3];
    vec[5]=2.*M_PI*x[5];

    double jacobian = vec[0]*vec[2]*vec[4]*MAXR*MAXR*MAXD*std::pow(2.*M_PI,3);

    f[0]=integrand(vec, 6, userdata)* jacobian;
    //delete[] vec;
    return 0;
   
}
double integrand(double* vec, size_t dim, void* p)
{
    parameters *par = ((parameters*)p);   //typecast

    //Integration variables in coordinate space
    double rx = vec[0]*std::cos(vec[1]);
    double rpx = vec[2]*std::cos(vec[3]);
    double Deltax = vec[4]*std::cos(vec[5]);
    double ry = vec[0]*std::sin(vec[1]);
    double rpy = vec[2]*std::sin(vec[3]);
    double Deltay = vec[4]*std::sin(vec[5]);

    double lr =   std::sqrt ( SQR(rx) + SQR(ry));
    double lrp =  std::sqrt ( SQR(rpx) + SQR(rpy));
    double Dr = Sdip(lr, par);
    double Drp = Sdip(lrp, par);
    double state = W(par->kappa, par -> mc , par -> pt, lr , lrp, rx,rpx, ry,rpy);

    // Oscillation cancellation: cos(p Dx) flips sign under Dx -> Dx + pi/p, so over the whole Delta plane
    //   int d^2Delta cos(p Dx) F(Delta) = int d^2Delta cos(p Dx) 2^-n sum_j (-1)^k C(n,j) F(Delta + k*pi/p x^),
    // with shifts k = j - n/2 centred on Delta. The bracket is an n-th finite difference of F = Q - S(r)S(r'),
    // much smaller than F at large p, so the cancellation happens inside each sample instead of across samples.
    // Exact only if F ~ 0 beyond (MAXR - largest shift): main.cpp lowers n so that the shift stays <= maxshift.
    int n = par->nshift;
    double h = (n > 0) ? M_PI / par->pt : 0;
    double sum = 0, binom = 1;
    for (int j = 0; j <= n; j++)
    {
        int k = j - n/2;
        double Dx = Deltax + k*h;
        double l1 = (0.5) * std::sqrt ( SQR(rx + rpx - 2.0*Dx) + SQR(ry + rpy - 2.0*Deltay));
        double l2 = (0.5) * std::sqrt ( SQR(rx + rpx + 2.0*Dx) + SQR(ry + rpy + 2.0*Deltay));
        double l3 = (0.5) * std::sqrt ( SQR(rx - rpx - 2.0*Dx) + SQR(ry - rpy - 2.0*Deltay));
        double l4 = (0.5) * std::sqrt ( SQR(rx - rpx + 2.0*Dx) + SQR(ry - rpy + 2.0*Deltay));
        double D1 = Sdip(l1, par);
        double D2 = Sdip(l2, par);
        double D3 = Sdip(l3, par);
        double D4 = Sdip(l4, par);
        double Q = par->largeNc ? QuadrupoleLargeNc(Dr, Drp, D1, D2, D3, D4)
                                : QuadrupoleFull(Dr, Drp, D1, D2, D3, D4);
        if (!(std::isnan(Q) or std::isinf(Q)))
            sum += ((k % 2) ? -binom : binom) * (Q - Dr*Drp);
        binom = binom * (n - j) / (j + 1);
    }
    sum /= std::pow(2., n);

    return std::cos(par->pt * Deltax) * sum * state;

    
}



