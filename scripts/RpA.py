#!/usr/bin/env python3
"""
R_pA from the b-dependent output of jpsi_octet / jpsi_singlet (optical Glauber, MVe).

Prescription of Lappi & Mantysaari, PRD 88 (2013) 114020, arXiv:1309.6963:
  dsigma_pp        = (sigma0/2) H_p(pT)
  dsigma_pA/d^2b   = H_A(pT, b)                       for b < b0 (last Pb file)
                   = A T_A(b) (sigma0/2) H_p(pT)      for b > b0 (R_pA = 1, binary scaling)
  R_pA[b1,b2]      = int_{b1}^{b2} d^2b dsigma_pA/d^2b / ( A (sigma0/2) H_p int_{b1}^{b2} d^2b T_A )
H is the program output; b in the file names is in GeV^-1. T_A is normalized to 1.
Woods-Saxon (App. A): d = 0.54 fm, R_A = (1.12 A^(1/3) - 0.86 A^(-1/3)) fm.

Usage: RpA.py RESULTDIR [-A 208] [-sigma0half_mb 16.36]
  RESULTDIR holds proton.dat and Pb_<b>.dat (columns: pt result rel_uncert ...).
Writes RESULTDIR/RpA.dat (min. bias + centrality classes) and prints the b0 continuity check.
"""
import sys, glob, os, argparse
import numpy as np
from scipy.integrate import quad

HBARC = 0.1973269804  # GeV fm
MB_TO_FM2 = 0.1

p = argparse.ArgumentParser()
p.add_argument("dir")
p.add_argument("-A", type=int, default=208)
p.add_argument("-sigma0half_mb", type=float, default=16.36)  # MVe fit
args = p.parse_args()
A = args.A
s0h = args.sigma0half_mb * MB_TO_FM2  # fm^2

# Woods-Saxon thickness function, normalized to 1 [fm^-2]
RA = 1.12 * A**(1/3) - 0.86 * A**(-1/3)
d = 0.54
def rho(r): return 1.0 / (1.0 + np.exp((r - RA) / d))
def TA_un(b): return 2 * quad(lambda z: rho(np.hypot(b, z)), 0, RA + 20 * d, limit=200)[0]
norm = quad(lambda b: 2 * np.pi * b * TA_un(b), 0, RA + 20 * d, limit=200)[0]
def TA(b): return TA_un(b) / norm
def TA_int(b1, b2): return quad(lambda b: 2 * np.pi * b * TA(b), b1, b2, limit=200)[0]
BMAX = RA + 20 * d

# Program output
def load(f):
    a = np.loadtxt(f, comments="#")
    return a[:, 0], a[:, 1], a[:, 2]
pt, Hp, relp = load(os.path.join(args.dir, "proton.dat"))
files = glob.glob(os.path.join(args.dir, "Pb_*.dat"))
bs_gev = np.array([float(os.path.basename(f)[3:-4]) for f in files])
order = np.argsort(bs_gev)
bs = bs_gev[order] * HBARC  # fm
HA = np.array([load(files[i])[1] for i in order])      # [nb, npt]
relA = np.array([load(files[i])[2] for i in order])
for i in order:
    assert np.allclose(load(files[i])[0], pt), "pT grids differ"
b0 = bs[-1]

# continuity at b0: H_A(b0) vs binary-scaled proton
cont = HA[-1] / (A * TA(b0) * s0h * Hp)

def bint(b1, b2):
    """int_{b1}^{b2} d^2b dsigma_pA/d^2b for every pT, piecewise-linear H_A in b below b0."""
    res = np.zeros_like(pt)
    lo, hi = b1, min(b2, b0)
    if hi > lo:
        grid = np.union1d(bs[(bs > lo) & (bs < hi)], [lo, hi])
        for j in range(len(pt)):
            h = np.interp(grid, bs, HA[:, j])
            res[j] += np.trapz(2 * np.pi * grid * h, grid)
    if b2 > b0:
        res += A * s0h * Hp * TA_int(max(b1, b0), b2)
    return res

def rpa(b1, b2):
    return bint(b1, b2) / (A * s0h * Hp * TA_int(b1, b2))

classes = [("minbias", 0.0, BMAX), ("0-20%", 0.0, 3.26), ("20-40%", 3.26, 4.62),
           ("40-60%", 4.62, 5.66), ("60-80%", 5.66, 6.61)]
R = {name: rpa(b1, b2) for name, b1, b2 in classes}
# MC uncertainty (relative, uncorrelated): dominated by the proton point; b points average out
dR = R["minbias"] * relp

print(f"# A={A}, R_A={RA:.3f} fm, d={d} fm, sigma0/2={args.sigma0half_mb} mb, b0={b0:.3f} fm")
print(f"# A T_A(b0) sigma0/2 = {A*TA(b0)*s0h:.3f}  (=1 where nuclear Qs0 = proton Qs0)")
print(f"# fraction of T_A at b > b0 (binary-scaled): {TA_int(b0, BMAX):.3f}")
print("# continuity H_A(b0)/[A T_A(b0) sigma0/2 H_p]: "
      + " ".join(f"{c:.3f}" for c in cont[[0, len(pt)//4, len(pt)//2, -1]])
      + f"  (pT={pt[0]},{pt[len(pt)//4]},{pt[len(pt)//2]},{pt[-1]})")

out = os.path.join(args.dir, "RpA.dat")
with open(out, "w") as f:
    f.write(f"# R_pA, optical Glauber (LM 2013): A={A}, sigma0/2={args.sigma0half_mb} mb, "
            f"WS R_A={RA:.3f} fm d={d} fm, b0={b0:.3f} fm\n")
    f.write("# pt  " + "  ".join(n for n, _, _ in classes) + "  d(minbias)\n")
    for j in range(len(pt)):
        f.write(f"{pt[j]:g} " + " ".join(f"{R[n][j]:.5f}" for n, _, _ in classes)
                + f" {dR[j]:.5f}\n")
print(f"# written {out}")
print(open(out).read())
