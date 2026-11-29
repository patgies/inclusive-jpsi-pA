// C interface to the gluon ratio of EPS09 (eps09_cxx by T. Ullrich), for Python ctypes in lindblad/Rg.py.
// Build (in the folder with eps09_cxx/ and EPS09LOR_208):
//   g++ -O2 -shared -fPIC -I eps09_cxx eps09_cxx/eps09.cxx <repo>/lindblad/eps09_rg.cxx -o libeps09.so
#include "eps09.h"

extern "C" double eps09_rg(int order, int pset, int A, double x, double Q)
{
    double ruv, rdv, ru, rd, rs, rc, rb, rg;
    eps09(order, pset, A, x, Q, ruv, rdv, ru, rd, rs, rc, rb, rg);
    return rg;
}
