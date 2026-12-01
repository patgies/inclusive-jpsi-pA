// Color-octet J/psi in k_T factorization, Eqs. (3.34)-(3.35) of arXiv:1309.7337 (large Nc):
//   int d^2k1 f(x1, k1) int d^2k Gamma_8(k1, k)/k1^2 S(k) S(p - k1 - k)
// without the prefactor alpha_s / (4 (2pi)^3 (Nc^2-1)) and the LDME, as color_octet/. For k1 -> 0 it is
// x g(x1) int d^2k Gamma(k) S(k) S(p - k) of color_octet/. f = UGD per unit area of the projectile (kt.hpp).
// Usage: ./jpsi_octet_kt pt -target file -proj file1,file2,... [-sqrts GeV] [-y Y] [-kappa k] [-mc GeV] [-calls n] [-k1max GeV]
//   kappa: 1 = 3S1, 2 = 3P0, 3 = 3P1, 4 = 3P2, 5 = 3PJ, 6 = 1S0, 7 = 1P1 (as color_octet/)
// ./jpsi_octet_kt test: Gamma_8/k1^2 at fixed kinematics, for check_hard_parts.py
// Output: pt  result_1 rel_error_1  result_2 rel_error_2 ...  (one pair per projectile)
#include "kt.hpp"
#include "tools.hpp"
#include <cmath>
#include <iostream>
#include <gsl/gsl_errno.h>
using namespace std;

struct parameters
{
    double mc, pt, x1, mt2;
    int kappa;
    Table target;                // S(k) of the target at x2
    vector<Table> proj;          // S(k)^2 of each projectile at x1
    XgTable xg;
};

double SQR(double x) { return x*x; }

// Gamma_8/k1^2, Eqs. (B18a-g) of arXiv:1309.7337, p along x, l = k - (p - k1)/2
double Gamma8(int kappa, double m, double p, double k1x, double k1y, double kx, double ky)
{
    double qx = p - k1x, qy = -k1y;                      // p - k1
    double lx = kx - qx/2, ly = ky - qy/2;
    double k12 = SQR(k1x) + SQR(k1y), l2 = SQR(lx) + SQR(ly), m2 = m*m, m3 = m*m2;
    double X = l2 + k12/4 + m2;
    double kl = k1x*lx + k1y*ly, pl = qx*lx + qy*ly;     // k1.l and (p - k1).l
    double kh2 = kl*kl / k12;                            // (k1.l)^2 / k1^2
    double Ah = SQR(k1x*ly - k1y*lx) / k12;              // (k1^2 l^2 - (k1.l)^2) / k1^2
    double B = k12*pl + 4*m2*kl;

    if (kappa == 1)   // 3S1
        return 2*(SQR(qx) + SQR(qy) + 4*m2) / (3*m3*(p*p + 4*m2)) - 4*(SQR(qx) + SQR(qy) + k1x*p + 4*m2) / (3*m*X*(p*p + 4*m2))
             + (k12 + 4*m2) / (6*m*X*X);
    if (kappa == 2)   // 3P0
        return 2*kh2 / (3*m3*X*X) + 2*kl*B / (3*m3*X*X*X*k12) + B*B / (6*m3*X*X*X*X*k12);
    if (kappa == 3)   // 3P1
        return 4*Ah / (3*m3) * (1/(X*X) - 2*m2/(X*X*X))
             + (k12*l2 + pl*((p - 3*k1x)*lx - 3*k1y*ly) + 4*m2*l2 - 4*m2*kh2) / (3*m*X*X*X*X);
    if (kappa == 4)   // 3P2
        return 4*kh2 / (15*m3*X*X) + 4*kl*(k12*pl - 2*m2*kl) / (15*m3*X*X*X*k12)
             + (k12*(pl*pl + 3*m2*l2) + m2*(pl*((3*p - k1x)*lx - k1y*ly) + 12*m2*l2) + 4*m2*m2*kh2) / (15*m3*X*X*X*X);
    if (kappa == 5)   // 3PJ: 9 Gamma(3PJ) = Gamma(3P0) + 3 Gamma(3P1) + 5 Gamma(3P2)
        return (4*l2 - 2*kh2) / (9*m3*X*X) + (2*kl*pl - 8*m2*Ah) / (9*m3*X*X*X)
             + (k12 + 4*m2)*(pl*pl + 4*m2*l2) / (18*m3*X*X*X*X);
    if (kappa == 6)   // 1S0
        return 2*Ah / (m*X*X);
    if (kappa == 7)   // 1P1
        return (SQR(k1x*p) - k12*p*p) / (6*m3*X*X*k12) + 2*pl*(p*lx - kl*k1x*p/k12) / (3*m3*X*X*X)
             - 2*Ah*(pl*pl + 4*m2*l2) / (3*m3*X*X*X*X);
    return 0;
}

const double K1MIN = 1e-3, KMIN = 1e-3, KMAX = 150;
double K1MAX = 100;

// x[0], x[1]: k1 (log |k1|, angle); x[2], x[3]: k (log |k|, angle).
// S(k) S(K - k), K = p - k1, has peaks at k = 0 and k = K. To sample both:
//   int d^2k I(k) = int d^2k [I(k) + I(K - k)] w(k),  w = g(k) / (g(k) + g(K - k)),  g(k) = 1/(k^2 + 1)^2
int integrand(const int *ndim, const double x[], const int *ncomp, double f[], void *p)
{
    parameters *par = (parameters*) p;
    double L1 = log(K1MAX/K1MIN), L = log(KMAX/KMIN);
    double k1 = K1MIN*exp(x[0]*L1), t1 = 2*M_PI*x[1];
    double k = KMIN*exp(x[2]*L), t = 2*M_PI*x[3];
    double k1x = k1*cos(t1), k1y = k1*sin(t1), kx = k*cos(t), ky = k*sin(t);
    double rx = par->pt - k1x - kx, ry = -k1y - ky;      // K - k
    double r = sqrt(rx*rx + ry*ry);

    double w = 1/SQR(k*k + 1) / (1/SQR(k*k + 1) + 1/SQR(r*r + 1));
    double SS = FT(par->target, k, 0) * FT(par->target, r, 0);
    double G = Gamma8(par->kappa, par->mc, par->pt, k1x, k1y, kx, ky) + Gamma8(par->kappa, par->mc, par->pt, k1x, k1y, rx, ry);
    double jacobian = (k1*k1*L1*2*M_PI) * (k*k*L*2*M_PI);

    for (int i = 0; i < *ncomp; i++)
        f[i] = G * SS * w * jacobian * UGD(par->proj[i], k1, par->x1, par->mt2, false, &par->xg);
    return 0;
}

int main(int argc, char* argv[])
{
    if (argc < 2 || argc % 2 == 1) { cerr << "Usage: " << argv[0] << " pt -target file -proj file1,file2,... [-option value ...], see octet_kt.cpp" << endl; return 1; }
    if (string(argv[1]) == "test")
    {
        cout.precision(12);
        for (int k = 1; k <= 7; k++) cout << Gamma8(k, 1.5, 2.3, 0.8, -0.45, 1.1, 0.6) << " ";
        cout << endl;
        return 0;
    }

    string target = "./BK_dipole/proton/mve.dat", projs = "./BK_dipole/proton/mve.dat";
    double sqrts = 8160, y = 3.25, mc = 1.5, calls = 1e6;
    int kappa = 1;
    for (int i = 2; i + 1 < argc; i += 2)
    {
        string opt = argv[i], val = argv[i + 1];
        if (opt == "-target") target = val;
        else if (opt == "-proj") projs = val;
        else if (opt == "-sqrts") sqrts = StrToReal(val);
        else if (opt == "-y") y = StrToReal(val);
        else if (opt == "-kappa") kappa = StrToInt(val);
        else if (opt == "-mc") mc = StrToReal(val);
        else if (opt == "-calls") calls = StrToReal(val);
        else if (opt == "-k1max") K1MAX = StrToReal(val);
        else { cerr << "Unknown option " << opt << " " << val << endl; return 1; }
    }
    gsl_set_error_handler_off();

    double pt = StrToReal(argv[1]);
    double mt = sqrt(pt*pt + 3.097*3.097);               // J/psi transverse mass
    double x2 = mt / sqrts * exp(-y);

    parameters par;
    par.mc = mc;
    par.pt = pt;
    par.kappa = kappa;
    par.x1 = mt / sqrts * exp(y);
    par.mt2 = mt*mt;
    ReadXg(par.xg, "./data/xg_MSHT20lo_grid.dat");
    BuildTable(par.target, target, 1, EvolutionRapidity(x2), EvolutionRapidity(x2));
    for (string file : SplitComma(projs))
    {
        Table t;
        BuildTable(t, file, 2, EvolutionRapidity(par.x1), EvolutionRapidity(par.x1));
        par.proj.push_back(t);
    }

    RunVegas(4, integrand, &par, par.proj.size(), calls, pt);
    return 0;
}
