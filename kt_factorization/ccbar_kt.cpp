// Open c cbar pairs in k_T factorization, Fujii & Watanabe arXiv:1308.1258 Eqs. (1)-(4) (all colours and spins, large Nc):
//   Xi = tr[(qslash + m) (T_qq + T_g) (pslash - m) gamma0 (T_qq + T_g)^dagger gamma0]        (Eq. (2))
// with T_qq, T_g of Eqs. (2.9) of arXiv:1309.7337. The Dirac traces are done numerically with 4x4 matrices.
// Same normalization as open_charm/, with  x g(x1) Xi_coll  ->  int d^2k1 f(x1, k1) Xi(k1) / (k1^2 z(1-z))
// (f = UGD per unit area of the projectile, kt.hpp), so that k1 -> 0 gives open_charm/.
// For x1 > 0.01: Eq. (12) of arXiv:1308.1258.
// Output: dsigma/d^2b dY d^2P [GeV^-2] per unit area of the projectile; for a proton multiply by sigma0/2.
// Usage: ./ccbar_kt P1,P2,... -target file -proj file1,file2,... [-sqrts GeV] [-y Y] [-mc GeV] [-calls n] [-mmax GeV] [-k1max GeV]
// ./ccbar_kt test: Xi at fixed kinematics, for check_hard_parts.py
// Output: one line per P:  P  result_1 rel_error_1  result_2 rel_error_2 ...  (one pair per projectile)
#include "kt.hpp"
#include "tools.hpp"
#include <array>
#include <cmath>
#include <complex>
#include <iostream>
#include <gsl/gsl_errno.h>
using namespace std;

struct parameters
{
    double sqrts, y, mc, pt, mmax;
    Table target;                // S(k) of the target vs Y
    vector<Table> proj;          // S(k)^2 of each projectile vs Y
};

double SQR(double x) { return x*x; }

// 4x4 complex matrices (row major) and the Dirac matrices
typedef complex<double> cd;
typedef array<cd, 16> Mat;

Mat operator*(const Mat &a, const Mat &b)
{
    Mat c{};
    for (int i = 0; i < 4; i++) for (int k = 0; k < 4; k++)
        if (a[4*i + k] != 0.)                    // the gamma matrices are mostly zeros
            for (int j = 0; j < 4; j++) c[4*i + j] += a[4*i + k] * b[4*k + j];
    return c;
}
Mat operator+(const Mat &a, const Mat &b) { Mat c; for (int i = 0; i < 16; i++) c[i] = a[i] + b[i]; return c; }
Mat operator*(cd s, const Mat &a) { Mat c; for (int i = 0; i < 16; i++) c[i] = s * a[i]; return c; }
Mat Dagger(const Mat &a) { Mat c; for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) c[4*i + j] = conj(a[4*j + i]); return c; }
cd Trace(const Mat &a) { return a[0] + a[5] + a[10] + a[15]; }

// Dirac representation: gamma^0 = diag(1, 1, -1, -1), gamma^i = [[0, sigma_i], [-sigma_i, 0]], gamma^+- = (gamma^0 +- gamma^3)/sqrt(2)
Mat G0, G1, G2, GP, GM, ONE;
void InitGamma()
{
    Mat g3{};
    cd I(0, 1);
    G0 = {}; G1 = {}; G2 = {}; ONE = {};
    G0[0] = G0[5] = 1; G0[10] = G0[15] = -1;
    G1[3] = 1; G1[6] = 1; G1[9] = -1; G1[12] = -1;
    G2[3] = -I; G2[6] = I; G2[9] = I; G2[12] = -I;
    g3[2] = 1; g3[7] = -1; g3[8] = -1; g3[13] = 1;
    ONE[0] = ONE[5] = ONE[10] = ONE[15] = 1;
    GP = (1/sqrt(2.)) * (G0 + g3);
    GM = (1/sqrt(2.)) * (G0 + cd(-1) * g3);
}

// Light-cone vector (a+, a-, ax, ay), a.b = a+ b- + a- b+ - a_T.b_T
struct LC { double plus, minus, x, y; };
Mat Slash(LC a) { return cd(a.minus) * GP + cd(a.plus) * GM + cd(-a.x) * G1 + cd(-a.y) * G2; }
LC OnShell(double plus, double x, double y, double m) { return {plus, (x*x + y*y + m*m)/(2*plus), x, y}; }

// Xi of Eq. (2): quark Q, antiquark Qb, gluon k1 from the projectile, k to the quark from the target
double Xi(double m, LC Q, LC Qb, double k1x, double k1y, double kx, double ky)
{
    // T_qq: the gluon splits before the target; a, b = quark momenta (only + and transverse parts enter)
    LC a = {Q.plus, 0, Q.x - kx, Q.y - ky};
    LC b = {Q.plus, 0, a.x - k1x, a.y - k1y};
    double den = 2*Qb.plus*(a.x*a.x + a.y*a.y + m*m) + 2*Q.plus*(b.x*b.x + b.y*b.y + m*m);
    Mat Tqq = cd(1/den) * (GP * (Slash(a) + cd(m)*ONE) * GM * (Slash(b) + cd(m)*ONE) * GP);

    // T_g: the gluon scatters and then splits; Lipatov vertex C_L over p^2
    LC p = {Q.plus + Qb.plus, Q.minus + Qb.minus, Q.x + Qb.x, Q.y + Qb.y};
    double p2 = 2*p.plus*p.minus - p.x*p.x - p.y*p.y, k12 = k1x*k1x + k1y*k1y;
    LC CL = {p.plus - k12/p.minus, ((p.x - k1x)*(p.x - k1x) + (p.y - k1y)*(p.y - k1y))/p.plus - p.minus,
             p.x - 2*k1x, p.y - 2*k1y};
    Mat T = Tqq + cd(1/p2) * Slash(CL);

    return Trace((Slash(Q) + cd(m)*ONE) * T * (Slash(Qb) + cd(-m)*ONE) * G0 * Dagger(T) * G0).real();
}

const double KAPMAX = 40, KMAX = 60, K1MIN = 1e-3;
double K1MAX = 100;

// x[0], x[1]: kappa (box); x[2]: z; x[3], x[4]: k to the antiquark (box); x[5], x[6]: k1 (log |k1|, angle).
// Quark z P + kappa, antiquark (1-z) P - kappa, P = (pt, 0).
int integrand(const int *ndim, const double x[], const int *ncomp, double f[], void *p)
{
    parameters *par = (parameters*) p;
    for (int i = 0; i < *ncomp; i++) f[i] = 0;
    double m = par->mc, P = par->pt;
    double kapx = KAPMAX*(2*x[0] - 1), kapy = KAPMAX*(2*x[1] - 1), z = x[2];
    double kx = KMAX*(2*x[3] - 1), ky = KMAX*(2*x[4] - 1);
    double k1 = K1MIN*exp(x[5]*log(K1MAX/K1MIN)), t1 = 2*M_PI*x[6];
    double k1x = k1*cos(t1), k1y = k1*sin(t1);
    double jacobian = SQR(2*KAPMAX) * SQR(2*KMAX) * k1*k1*log(K1MAX/K1MIN) * 2*M_PI;
    if (z <= 0 or z >= 1) return 0;

    double M2 = (kapx*kapx + kapy*kapy + m*m) / (z*(1 - z));          // pair invariant mass^2
    if (par->mmax > 0 and M2 > SQR(par->mmax)) return 0;
    double mt2 = M2 + P*P, mt = sqrt(mt2);
    double x1 = mt / par->sqrts * exp(par->y), x2 = mt / par->sqrts * exp(-par->y);
    if (x1 >= 1) return 0;

    LC Q = OnShell(z, z*P + kapx, kapy, m), Qb = OnShell(1 - z, (1 - z)*P - kapx, -kapy, m);   // P+ = 1
    double kqx = P - k1x - kx, kqy = -k1y - ky;                          // target momentum to the quark
    double Y2 = EvolutionRapidity(x2);
    double SS = FT(par->target, sqrt(kx*kx + ky*ky), Y2) * FT(par->target, sqrt(kqx*kqx + kqy*kqy), Y2);
    if (SS == 0) return 0;
    double H = Xi(m, Q, Qb, k1x, k1y, kqx, kqy) / (k1*k1 * z*(1 - z));

    // alpha_s Nc^2 / (32 pi^2 (Nc^2-1) (2pi)^2), and 1/(2pi)^2 from d^2k, as open_charm/
    double pref = ALPHAS*NC*NC / (32.*M_PI*M_PI*(NC*NC - 1.)*SQR(2.*M_PI)) / SQR(2.*M_PI);
    for (int i = 0; i < *ncomp; i++)
        f[i] = pref * H * SS * jacobian * UGD(par->proj[i], k1, x1, mt2, true, nullptr);
    return 0;
}

int main(int argc, char* argv[])
{
    if (argc < 2 || argc % 2 == 1) { cerr << "Usage: " << argv[0] << " P1,P2,... -target file -proj file1,file2,... [-option value ...], see ccbar_kt.cpp" << endl; return 1; }
    InitGamma();
    if (string(argv[1]) == "test")
    {
        double m = 1.5, z = 0.3, P = 2.1, kapx = 0.7, kapy = -0.4;
        LC Q = OnShell(z, z*P + kapx, kapy, m), Qb = OnShell(1 - z, (1 - z)*P - kapx, -kapy, m);
        cout.precision(12);
        cout << Xi(m, Q, Qb, 0.9, 0.35, 1.3, -0.6) << endl;
        return 0;
    }

    string target = "./BK_dipole/proton/mve.dat", projs = "./BK_dipole/proton/mve.dat";
    double sqrts = 8160, y = 3.25, mc = 1.5, mmax = 0, calls = 1e7;
    for (int i = 2; i + 1 < argc; i += 2)
    {
        string opt = argv[i], val = argv[i + 1];
        if (opt == "-target") target = val;
        else if (opt == "-proj") projs = val;
        else if (opt == "-sqrts") sqrts = StrToReal(val);
        else if (opt == "-y") y = StrToReal(val);
        else if (opt == "-mc") mc = StrToReal(val);
        else if (opt == "-calls") calls = StrToReal(val);
        else if (opt == "-mmax") mmax = StrToReal(val);
        else if (opt == "-k1max") K1MAX = StrToReal(val);
        else { cerr << "Unknown option " << opt << " " << val << endl; return 1; }
    }
    gsl_set_error_handler_off();

    parameters par;
    par.sqrts = sqrts;
    par.y = y;
    par.mc = mc;
    par.mmax = mmax;
    // tables down to the smallest x: the lightest pair (M = 2 mc, P = 0)
    BuildTable(par.target, target, 1, 0, EvolutionRapidity(2*mc / sqrts * exp(-y)));
    for (string file : SplitComma(projs))
    {
        Table t;
        BuildTable(t, file, 2, 0, EvolutionRapidity(2*mc / sqrts * exp(y)));
        par.proj.push_back(t);
    }

    for (string s : SplitComma(argv[1]))
    {
        par.pt = StrToReal(s);
        RunVegas(7, integrand, &par, par.proj.size(), calls, par.pt);
    }
    return 0;
}
