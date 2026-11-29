#!/usr/bin/env python3
# Nuclear modification of the gluon of the dilute Pb in forward Pb+Pb, R_g(x1, mu^2) = g_Pb/g_p from EPPS21 NLO
# (per nucleon, ratio to its baseline CT18ANLO). With the dilute Pb described by x g_p R_g and the dense Pb by the CGC,
#   R_PbPb(s; y, pT) = R_g(x1, mu^2) * R(A T_B(b - s); y, pT),   x1 = sqrt(m^2 + pT^2)/sqrt(s) exp(+y),
# where R(A T) is the local p+Pb suppression of lindblad/R_TA.py at the same sqrt(s) and y.
# Scale: mu = m (central), m/2 and 2m. Below mu ~ 2 GeV the ratio is poorly constrained (the NLO gluon is small near
# Q0 = 1.3 GeV), so the m/2 edge is a generous variation. Error: Hessian over the 106 EPPS21 members (90% CL),
# members 49-106 are the CT18A baseline errors and are divided by the matching CT18ANLO member.
# Cross-check: EPS09 LO (as in Ducloue, Lappi, Mantysaari, arXiv:1605.05680), 30 error sets (90% CL), Q >= 1.3 GeV
# (frozen below). It is a ratio already, so no proton PDF is needed.
# Needs: pip install parton, and EPPS21nlo_CT18Anlo_Pb208 and CT18ANLO unpacked in ~/lhapdf; for EPS09,
# ~/lhapdf/EPS09 with EPS09LOR_208 and libeps09.so built as described in lindblad/eps09_rg.cxx.
# Usage (from the repository root): python3 lindblad/Rg.py 5020 [y1 y2 ...]   (default y = 1.5 2 2.25 2.75 3.25 4 4.5)

import sys, os, ctypes
import numpy as np
from parton import mkPDF

SQRTS = int(sys.argv[1])
YS = [float(y) for y in sys.argv[2:]] or [1.5, 2, 2.25, 2.75, 3.25, 4, 4.5]
M = 3.097
d = os.path.expanduser("~/lhapdf")
nuc = [mkPDF("EPPS21nlo_CT18Anlo_Pb208", k, pdfdir=d) for k in range(107)]
prot = [mkPDF("CT18ANLO", k, pdfdir=d) for k in range(59)]

# EPS09 reads its grid from the working directory on the first call and keeps it
eps09 = ctypes.CDLL(os.path.join(d, "EPS09", "libeps09.so")).eps09_rg
eps09.restype, eps09.argtypes = ctypes.c_double, [ctypes.c_int] * 3 + [ctypes.c_double] * 2
cwd = os.getcwd(); os.chdir(os.path.join(d, "EPS09")); eps09(1, 1, 208, 0.01, 2.0); os.chdir(cwd)


def Rg(k, x, mu2):
    """R_g for EPPS21 member k (member 48 + j uses CT18ANLO member j)."""
    return nuc[k].xfxQ2(21, x, mu2) / prot[k - 48 if k > 48 else 0].xfxQ2(21, x, mu2)


def Rg09(k, x, mu2):
    """EPS09 LO R_g for set k = 0 (central), 1..30 (errors)."""
    return eps09(1, k + 1, 208, x, np.sqrt(mu2))


def hessian(R, nerr, x, mu2):
    """Central R_g and its asymmetric Hessian errors (up, down) from the error pairs (1,2), (3,4), ..."""
    R0 = R(0, x, mu2)
    up = dn = 0
    for k in range(1, nerr, 2):
        a, b = R(k, x, mu2) - R0, R(k + 1, x, mu2) - R0
        up += max(a, b, 0) ** 2
        dn += max(-a, -b, 0) ** 2
    return R0, np.sqrt(up), np.sqrt(dn)


assert 0.7 < Rg(0, 0.005, M**2) < 0.8, "EPPS21 R_g(x=0.005, mu=m) should be about 0.75"
os.makedirs("lindblad/results", exist_ok=True)
for y in YS:
    out = f"lindblad/results/Rg_{SQRTS}_y{y:g}.dat"
    with open(out, "w") as f:
        f.write(f"# Pb gluon ratio R_g(x1, mu^2), EPPS21nlo_CT18Anlo_Pb208 / CT18ANLO and EPS09 LO, sqrt(s) = {SQRTS} GeV, y = {y:g},"
                " x1 = sqrt(m^2 + pT^2)/sqrt(s) exp(y)\n")
        f.write("# EPPS21: R_g(mu=m/2) R_g(mu=m) err_up err_down (90% CL, at mu=m) R_g(mu=2m); then the same for EPS09 LO\n")
        f.write("# pt  x1  EPPS21: m/2  m  up  down  2m  EPS09LO: m/2  m  up  down  2m\n")
        for pt in np.arange(0, 10.01, 0.5):
            x = np.sqrt(M**2 + pt**2) / SQRTS * np.exp(y)
            cols = [pt, x]
            for R, nerr in ((Rg, 107), (Rg09, 31)):
                cols += [R(0, x, (M / 2)**2), *hessian(R, nerr, x, M**2), R(0, x, (2 * M)**2)]
            f.write(f"{pt:.1f} {x:.5f} " + " ".join(f"{c:.4f}" for c in cols[2:]) + "\n")
    print("Wrote", out)
