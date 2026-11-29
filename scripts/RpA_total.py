#!/usr/bin/env python3
# R_pA (minimum bias and centrality classes) summed over the channels, weighted with the LDMEs (Table I of arXiv:2409.01791).
# All channels have the same prefactor (alpha_s, gluon PDF, 2pi factors), so only the LDMEs matter.
# Usage: python3 scripts/RpA_total.py 3.25        (the rapidity)
# Writes results/RpA_total_8160_y<y>.dat

import sys
import numpy as np
from RpA import read, pA, pp, BMAX, CLASSES

SQRTS = 8160
MC = 1.5

def channels(y, sqrts=SQRTS):
    """channel: (results folder, LDME in GeV^3)"""
    return {
        "3S1[1]": (f"results/singlet_{sqrts}_y{y}_kappa1_largeNc", 1.16 / 6),
        "1S0[8]": (f"results/octet_{sqrts}_y{y}_kappa6", 0.089),
        "3PJ[8]": (f"results/octet_{sqrts}_y{y}_kappa5", 9 * 0.0056 * MC**2),   # Eq. (13): 9 <O(3P0)>
        "3S1[8]": (f"results/octet_{sqrts}_y{y}_kappa1", 0.0030),
    }


def combine(y, b1=0, b2=BMAX, sqrts=SQRTS):
    """For impact parameters b1 < b < b2 [fm]: pT, sum of pA, sum of A x pp (both weighted with the LDMEs),
    MC error of the pp sum, and R_pA and pp cross section of each channel."""
    R, part = {}, {}
    num = den = err2 = 0
    for name, (folder, ldme) in channels(y, sqrts).items():
        pt, Hp, err, b, HA = read(folder)
        a = pA(Hp, b, HA, b1, b2)
        p = pp(Hp, b1, b2)
        R[name] = a / p
        part[name] = ldme * p
        num = num + ldme * a
        den = den + ldme * p
        err2 = err2 + (ldme * p * err)**2
    return pt, num, den, np.sqrt(err2), R, part


if __name__ == "__main__":
    y = sys.argv[1]
    pt, num, den, dden, R, part = combine(y)
    Rtot = num / den
    dR = Rtot * dden / den       # MC error, dominated by the proton
    Rclass = {c: np.divide(*combine(y, b1, b2)[1:3]) for c, (b1, b2) in CLASSES.items() if c != "minbias"}

    out = f"results/RpA_total_{SQRTS}_y{y}.dat"
    with open(out, "w") as f:
        f.write("# pt  R_total  dR  " + "  ".join(f"R_{n}" for n in R)
                + "  " + "  ".join(f"fraction_{n}" for n in R) + "  " + "  ".join(f"R_total_{c}" for c in Rclass) + "\n")
        for j in range(len(pt)):
            f.write(f"{pt[j]:g} {Rtot[j]:.5f} {dR[j]:.5f} "
                    + " ".join(f"{R[n][j]:.5f}" for n in R) + " "
                    + " ".join(f"{part[n][j] / den[j]:.4f}" for n in R) + " "
                + " ".join(f"{Rclass[c][j]:.5f}" for c in Rclass) + "\n")
    print(open(out).read())
