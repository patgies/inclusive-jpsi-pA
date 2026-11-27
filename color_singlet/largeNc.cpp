#include "def.hpp"
#include <cmath>

// Large-Nc approximation of the Gaussian quadrupole (selected with -quadrupole largeNc).
// Same arguments as QuadrupoleFull: Dr=S(r), Drp=S(r'), D1..D4=S(l1..l4).
//
//   Q = Dr Drp + ln(D1 D2/D3 D4) / ln(Dr Drp/D3 D4) * (D3 D4 - Dr Drp)
//
// Agrees with QuadrupoleFull in the limits D1 D2 = D3 D4 (Q = Dr Drp) and
// D1 D2 = Dr Drp (Q = D3 D4). The integrand uses Q - Dr Drp, which is the
// expression of the earlier stand-alone large-Nc code.

double QuadrupoleLargeNc(double Dr, double Drp, double D1, double D2, double D3, double D4)
{
    double fm = std::log( Dr*Drp / (D3*D4));
    double fl = std::log( D1*D2 / (D3*D4));

    return Dr*Drp + (fl/fm) * (D3*D4 - Dr*Drp);
}
