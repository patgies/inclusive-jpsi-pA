#!/usr/bin/env python3
# R_pA for one channel, optical Glauber of Lappi & Mantysaari, PRD 88 (2013) 114020.
# Usage: python3 scripts/RpA.py results/<folder>
# The folder has proton.dat and Pb_<b>.dat (b in GeV^-1). Writes <folder>/RpA.dat.

import sys, glob, os
import numpy as np
from scipy.integrate import quad

A = 208
SIGMA0_HALF = 1.636      # proton area sigma0/2 = 16.36 mb, in fm^2
HBARC = 0.19733          # GeV fm

# Woods-Saxon thickness T_A(b), normalized to 1
RA = 1.12 * A**(1/3) - 0.86 * A**(-1/3)
d = 0.54
BMAX = RA + 20 * d

def TA_raw(b):
    return 2 * quad(lambda z: 1 / (1 + np.exp((np.hypot(b, z) - RA) / d)), 0, BMAX)[0]

NORM = quad(lambda b: 2 * np.pi * b * TA_raw(b), 0, BMAX)[0]

def TA(b):
    return TA_raw(b) / NORM

def TA_int(b1, b2):
    return quad(lambda b: 2 * np.pi * b * TA(b), b1, b2)[0]


def read(folder):
    """Returns pT, H_p, relative error of H_p, b [fm], H_A[b, pT]."""
    pt, Hp, err = np.loadtxt(f"{folder}/proton.dat", usecols=(0, 1, 2), unpack=True)
    files = glob.glob(f"{folder}/Pb_*.dat")
    b_of = lambda f: float(os.path.basename(f)[3:-4])
    files.sort(key=b_of)
    b = np.array([b_of(f) for f in files]) * HBARC
    HA = np.array([np.loadtxt(f, usecols=1) for f in files])
    return pt, Hp, err, b, HA


def pA(Hp, b, HA, b1, b2):
    """Integral of dsigma_pA/d^2b from b1 to b2. Beyond the last Pb file: binary scaling of the proton."""
    b0 = b[-1]
    result = 0
    if b1 < b0:
        grid = np.union1d(b[(b > b1) & (b < min(b2, b0))], [b1, min(b2, b0)])
        H = np.array([np.interp(grid, b, h) for h in HA.T])
        result = np.trapezoid(2 * np.pi * grid * H, grid, axis=1)
    if b2 > b0:
        result = result + A * SIGMA0_HALF * Hp * TA_int(max(b1, b0), b2)
    return result


# Centrality classes: b ranges in fm (fractions of the p+Pb inelastic cross section)
CLASSES = {"minbias": (0, BMAX), "0-20%": (0, 3.26), "20-40%": (3.26, 4.62),
           "40-60%": (4.62, 5.66), "60-80%": (5.66, 6.61)}


def pp(Hp, b1, b2):
    """A x proton cross section, with the same b weight as pA."""
    return A * SIGMA0_HALF * Hp * TA_int(b1, b2)


if __name__ == "__main__":
    folder = sys.argv[1]
    pt, Hp, err, b, HA = read(folder)

    R = {name: pA(Hp, b, HA, b1, b2) / pp(Hp, b1, b2) for name, (b1, b2) in CLASSES.items()}
    dR = R["minbias"] * err   # MC error, dominated by the proton

    out = f"{folder}/RpA.dat"
    with open(out, "w") as f:
        f.write("# pt  " + "  ".join(CLASSES) + "  dR_minbias\n")
        for j in range(len(pt)):
            f.write(f"{pt[j]:g} " + " ".join(f"{R[c][j]:.5f}" for c in CLASSES) + f" {dR[j]:.5f}\n")
    print(open(out).read())
