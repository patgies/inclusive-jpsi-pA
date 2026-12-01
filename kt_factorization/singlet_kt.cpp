// Color-singlet 3S1 J/psi in k_T factorization, Eqs. (3.25)-(3.26) of arXiv:1309.7337 (large Nc):
//   int d^2k1 f(x1, k1) int_{Delta, r, r'} e^{-i(p - k1).Delta} [Q(r/2, Delta + r'/2, Delta - r'/2, -r/2) - D(r) D(r')] Gamma_1/k1^2
//   Gamma_1/k1^2 = (k1^2 + 4m^2)/(6m) K0(mu r) K0(mu r'),  mu^2 = m^2 + k1^2/4        (Eqs. (B2a), (B5a), (B7))
// without the prefactor alpha_s / (4 (2pi)^3 (Nc^2-1)) and the LDME, as color_singlet/. For k1 -> 0 it is
// x g(x1) times the integral of color_singlet/, with W = (2m/3) K0(m r) K0(m r'). f = UGD per unit area (kt.hpp).
// The quadrupole, the large-r continuation of S(r) and the high-pT finite difference are those of color_singlet/;
// the finite difference is along p - k1, with fewer shifts when the largest shift would exceed maxshift.
// Usage: ./jpsi_singlet_kt pt calls -target file -proj file1,file2,... [-sqrts GeV] [-y Y] [-mc GeV]
//          [-quadrupole full|largeNc|approx] [-nshift n] [-maxshift GeV^-1] [-sext 0|1] [-maxdelta GeV^-1] [-k1max GeV]
// Output: pt  result_1 rel_error_1  result_2 rel_error_2 ...  (one pair per projectile)
#include "def.hpp"
#include "kt.hpp"
#include "tools.hpp"
#include <cmath>
#include <iostream>
#include <gsl/gsl_errno.h>
using namespace std;

struct ktparameters
{
    parameters target;           // color_singlet/ parameters: target dipole, mc, pt, quadrupole, nshift, maxdelta, sext
    double maxshift, x1, mt2;
    vector<Table> proj;          // S(k)^2 of each projectile at x1
    XgTable xg;
};

const double K1MIN = 1e-3;
double K1MAX = 30;

double sq(double x) { return x*x; }

// x[0..5]: r, r', Delta in polar coordinates (as color_singlet/); x[6], x[7]: k1 (log |k1|, angle)
int integrand_kt(const int *ndim, const double x[], const int *ncomp, double f[], void *p)
{
    ktparameters *kp = (ktparameters*) p;
    parameters *par = &kp->target;
    for (int i = 0; i < *ncomp; i++) f[i] = 0;
    const double MAXR = 20, MAXD = par->maxdelta, L1 = log(K1MAX/K1MIN);
    double r = MAXR*x[0], rp = MAXR*x[2], dl = MAXD*x[4];
    double rx = r*cos(2*M_PI*x[1]), ry = r*sin(2*M_PI*x[1]);
    double rpx = rp*cos(2*M_PI*x[3]), rpy = rp*sin(2*M_PI*x[3]);
    double Deltax = dl*cos(2*M_PI*x[5]), Deltay = dl*sin(2*M_PI*x[5]);
    double k1 = K1MIN*exp(x[6]*L1), t1 = 2*M_PI*x[7];
    double k1x = k1*cos(t1), k1y = k1*sin(t1);
    double jacobian = r*rp*dl*MAXR*MAXR*MAXD*pow(2*M_PI, 3) * k1*k1*L1*2*M_PI;

    // K = p - k1 and the unit vector e along it
    double Kx = par->pt - k1x, Ky = -k1y, K = sqrt(Kx*Kx + Ky*Ky);
    double ex = 1, ey = 0;
    if (K > 1e-12) { ex = Kx/K; ey = Ky/K; }

    double m = par->mc, mu = sqrt(m*m + k1*k1/4);
    double state = (k1*k1 + 4*m*m) / (6*m) * besselK(0, mu*r) * besselK(0, mu*rp);
    if (state == 0) return 0;
    double Dr = Sdip(r, par), Drp = Sdip(rp, par);

    // finite difference over shifts pi/K of Delta along e (as color_singlet/integrand.cpp, there along x)
    int n = par->nshift;
    while (n > 0 && (K <= 0 || ((n + 1)/2) * M_PI / K > kp->maxshift)) n--;
    double h = (n > 0) ? M_PI / K : 0;
    double sum = 0, binom = 1;
    for (int j = 0; j <= n; j++)
    {
        int k = j - n/2;
        double Dx = Deltax + k*h*ex, Dy = Deltay + k*h*ey;
        double D1 = Sdip(0.5*sqrt(sq(rx + rpx - 2*Dx) + sq(ry + rpy - 2*Dy)), par);
        double D2 = Sdip(0.5*sqrt(sq(rx + rpx + 2*Dx) + sq(ry + rpy + 2*Dy)), par);
        double D3 = Sdip(0.5*sqrt(sq(rx - rpx - 2*Dx) + sq(ry - rpy - 2*Dy)), par);
        double D4 = Sdip(0.5*sqrt(sq(rx - rpx + 2*Dx) + sq(ry - rpy + 2*Dy)), par);
        double Q;
        if (par->quadrupole == 1) Q = QuadrupoleLargeNc(Dr, Drp, D1, D2, D3, D4);
        else if (par->quadrupole == 2) Q = QuadrupoleApprox(Dr, Drp, D1, D2, D3, D4);
        else Q = QuadrupoleFull(Dr, Drp, D1, D2, D3, D4);
        if (!(std::isnan(Q) or std::isinf(Q)))
            sum += ((k % 2) ? -binom : binom) * (Q - Dr*Drp);
        binom = binom * (n - j) / (j + 1);
    }
    sum /= pow(2., n);

    double common = cos(K * (Deltax*ex + Deltay*ey)) * sum * state * jacobian;
    for (int i = 0; i < *ncomp; i++)
        f[i] = common * UGD(kp->proj[i], k1, kp->x1, kp->mt2, false, &kp->xg);
    return 0;
}

int main(int argc, char* argv[])
{
    if (argc < 3 || argc % 2 == 0) { cerr << "Usage: " << argv[0] << " pt calls -target file -proj file1,file2,... [-option value ...], see singlet_kt.cpp" << endl; return 1; }
    string target = "./BK_dipole/proton/mve.dat", projs = "./BK_dipole/proton/mve.dat";
    double sqrts = 8160, y = 3.25, mc = 1.5, maxshift = 5.0, maxdelta = 30;
    int quadrupole = 1, nshift = 14;
    bool sext = true;
    for (int i = 3; i + 1 < argc; i += 2)
    {
        string opt = argv[i], val = argv[i + 1];
        if (opt == "-target") target = val;
        else if (opt == "-proj") projs = val;
        else if (opt == "-sqrts") sqrts = StrToReal(val);
        else if (opt == "-y") y = StrToReal(val);
        else if (opt == "-mc") mc = StrToReal(val);
        else if (opt == "-quadrupole" and val == "full") quadrupole = 0;
        else if (opt == "-quadrupole" and val == "largeNc") quadrupole = 1;
        else if (opt == "-quadrupole" and val == "approx") quadrupole = 2;
        else if (opt == "-nshift") nshift = StrToInt(val);
        else if (opt == "-maxshift") maxshift = StrToReal(val);
        else if (opt == "-sext") sext = (StrToInt(val) != 0);
        else if (opt == "-maxdelta") maxdelta = StrToReal(val);
        else if (opt == "-k1max") K1MAX = StrToReal(val);
        else { cerr << "Unknown option " << opt << " " << val << endl; return 1; }
    }
    gsl_set_error_handler_off();

    double pt = StrToReal(argv[1]);
    double calls = StrToReal(argv[2]);
    double mt = sqrt(pt*pt + 3.097*3.097);              // J/psi transverse mass

    ktparameters kp;
    kp.maxshift = maxshift;
    kp.x1 = mt / sqrts * exp(y);
    kp.mt2 = mt*mt;
    ReadXg(kp.xg, "./data/xg_MSHT20lo_grid.dat");
    for (string file : SplitComma(projs))
    {
        Table t;
        BuildTable(t, file, 2, EvolutionRapidity(kp.x1), EvolutionRapidity(kp.x1));
        kp.proj.push_back(t);
    }

    // target: as color_singlet/main.cpp
    AmplitudeLib dipole(target);
    dipole.SetOutOfRangeErrors(false);
    parameters &par = kp.target;
    par.dipole = &dipole;
    par.xbj = mt / sqrts * exp(-y);
    par.mc = mc;
    par.kappa = 1;
    par.pt = pt;
    par.quadrupole = quadrupole;
    par.nshift = nshift;
    par.maxdelta = maxdelta;
    par.sext = sext;
    dipole.InitializeInterpolation(par.xbj);
    if (sext)       // continue S(r) beyond r_match as exp(-L0 (r/r_match)^alpha)
    {
        double r = 0.5;
        while (r < 100 && dipole.S(r, par.xbj) > 1e-4) r *= 1.001;
        par.r_match = r;
        par.L0 = -log(dipole.S(r, par.xbj));
        par.alpha = log(par.L0 / -log(dipole.S(r / 1.1, par.xbj))) / log(1.1);
    }

    RunVegas(8, integrand_kt, &kp, kp.proj.size(), calls, pt);
    return 0;
}
