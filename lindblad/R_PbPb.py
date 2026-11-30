#!/usr/bin/env python3
# Cold-nuclear-matter suppression of prompt J/psi in forward Pb+Pb, as input for the Lindblad transport (arXiv:2605.19985,
# where N_AA^CNM = N_coll S^sh N_pp is applied locally in the transverse plane). At forward y the Pb moving towards
# +y (A) is dilute, probed at x1 = m_T e^{y}/sqrt(s) and described by its gluon PDF, x g_p R_g (lindblad/Rg.py); the
# other Pb (B) is dense, at x2 = m_T e^{-y}/sqrt(s), and described by the CGC (lindblad/R_TA.py). Locally
#   S(s) = R_g(x1, mu^2) * R(A T_B(b - s); y, pT),
# with R = 1 for A T_B < 0.61 fm^-2, so S = R_g at the edge of the dense Pb.
# Writes, for each rapidity and for the average over the y range (cross sections integrated over y):
#   lindblad/results/R_PbPb_<sqrts>_y<y>_local.dat : S vs b_B = |b - s| and A T_B, pT-integrated (0-10 GeV) with the
#       R_g variations, and at each pT (central)
#   lindblad/results/R_PbPb_<sqrts>_y<y>_B.dat     : R_AA^CNM(B) = int d^2s T_A T_B S / int d^2s T_A T_B vs the Pb+Pb
#       impact parameter B, with T_AB = A^2 int d^2s T_A(s) T_B(B - s) (normalized to A^2), N_coll = sigma_NN T_AB
# At y = 0 neither Pb is dilute: average of the two cases, S(s) = [S(A T_A(s+b/2)) + S(A T_B(s-b/2))]/2 (s from the midpoint between the two centres), with
# S(A T) from the _local table; R_AA^CNM(B) is unchanged, since T_A T_B is symmetric under A <-> B.
# R_g variations: EPPS21 at mu = m (central), its 90% CL error, mu = m/2 and 2m, and EPS09 LO at mu = m.
# Usage (from the repository root, after R_TA.py and Rg.py): python3 lindblad/R_PbPb.py 5020 [ymin ymax] [ccbar]
#   (default 2 4.5; 0 0 for mid-rapidity). ccbar: open c cbar pairs (results/ccbar_*), files R_PbPb_ccbar_*; R_g is taken
#   at the J/psi x1 (m_T with m = 3.097 GeV), an approximation since the pair mass varies (typically 3-4 GeV).

import sys, os
import numpy as np
sys.path.insert(0, "scripts"); sys.path.insert(0, "lindblad")
from RpA import TA, A, BMAX
from R_TA import rapidities, sums, pt_integral

species = "ccbar" if "ccbar" in sys.argv else "jpsi"
args = [a for a in sys.argv[1:] if a != "ccbar"]
sqrts = int(args[0])
ymin, ymax = (float(args[1]), float(args[2])) if len(args) > 2 else (2.0, 4.5)
ys = [y for y in rapidities(sqrts, species) if ymin <= float(y) <= ymax and os.path.exists(f"lindblad/results/Rg_{sqrts}_y{y}.dat")]
assert ys, f"no rapidities in [{ymin}, {ymax}] with both results/singlet_{sqrts}_y* and lindblad/results/Rg_{sqrts}_y*.dat"

VARIANTS = ["EPPS21", "nPDF_down", "nPDF_up", "mu=m/2", "mu=2m", "EPS09LO"]


def rg(y, pt):
    """R_g(pT) for each variant, interpolated from lindblad/results/Rg_<sqrts>_y<y>.dat."""
    c = np.loadtxt(f"lindblad/results/Rg_{sqrts}_y{y}.dat").T
    cols = [c[3], c[3] - c[5], c[3] + c[4], c[2], c[6], c[8]]
    return {v: np.interp(pt, c[0], col) for v, col in zip(VARIANTS, cols)}


# Cross sections [b, pT] of the dense Pb (num) and of binary-scaled p+p (den), and R_g, for each rapidity
data = {}
for y in ys:
    pt, b, ATB, num, den = sums(y, sqrts, species)
    data[y] = (num, den, rg(y, pt))

# Rapidity average: integrate num R_g and den over y (trapezoid)
if len(ys) > 1:
    yv = [float(y) for y in ys]
    num = np.trapezoid([data[y][0] for y in ys], yv, axis=0)
    den = np.trapezoid([data[y][1] for y in ys], yv, axis=0)
    numv = {v: np.trapezoid([data[y][0] * data[y][2][v] for y in ys], yv, axis=0) for v in VARIANTS}
    denv = {v: np.trapezoid([data[y][1] * data[y][2][v] for y in ys], yv, axis=0) for v in VARIANTS}
    ranges = {f"{ys[0]}-{ys[-1]}": (num, den, numv, denv)}
else:
    ranges = {}
for y in ys:
    num, den, R = data[y]
    ranges[y] = (num, den, {v: num * R[v] for v in VARIANTS}, {v: den * R[v] for v in VARIANTS})

# Thickness of Pb on a grid, for the B dependence
bt = np.linspace(0, BMAX, 400)
Tt = A * np.array([TA(x) for x in bt])                    # A T_A [fm^-2]
AT = lambda r: np.interp(r, bt, Tt, right=0.0)
g = np.linspace(-BMAX, BMAX, 241)
X, Y = np.meshgrid(g, g)
dA = (g[1] - g[0])**2
Bs = np.arange(0, 18.01, 0.5)                       # T_AB ~ 0 beyond 2 R_A + few d
os.makedirs("lindblad/results", exist_ok=True)

for name, (num, den, numv, denv) in ranges.items():
    tag = f"R_PbPb_{sqrts}_y{name}" if species == "jpsi" else f"R_PbPb_ccbar_{sqrts}_y{name}"
    title = f"Pb+Pb, sqrt(s_NN) = {sqrts} GeV, y = {name}" + (f" (rapidities {' '.join(ys)})" if "-" in name else "")
    if float(name.split("-")[0]) == 0 and "-" not in name:
        title += ("\n# y = 0: neither Pb is dilute; average of the two cases (A dilute, B dense) and (B dilute,"
                  " A dense):\n#   S(s) = [S(A T_A(s+b/2)) + S(A T_B(s-b/2))]/2 (s from the midpoint between the two centres) with S(A T) from the table below."
                  " R_AA^CNM(B) is the same as for one case (T_A T_B is symmetric under A <-> B)")
    # Local S, pT-integrated per variant; at the edge (A T_B < 0.61 fm^-2), S = R_g only
    Sint = {v: pt_integral(pt, numv[v]) / pt_integral(pt, den) for v in VARIANTS}
    edge = {v: (pt_integral(pt, denv[v]) / pt_integral(pt, den))[0] for v in VARIANTS}
    S = numv["EPPS21"] / den
    with open(f"lindblad/results/{tag}_local.dat", "w") as f:
        f.write(f"# {title}\n# Local CNM factor S = R_g(x1) R(A T_B) of "
                + ("prompt J/psi (all channels)" if species == "jpsi" else "open c cbar pairs (pT = pair P)") + ", dilute Pb with nPDF, "
                "dense Pb with CGC\n")
        f.write("# For A T_B < 0.61 fm^-2 (beyond the last row): S = R_g, pT-integrated: "
                + "  ".join(f"{v} {edge[v]:.4f}" for v in VARIANTS) + "\n")
        f.write("# b_B[fm]  A*T_B[fm^-2]  S_pT-integrated(0-10GeV): " + "  ".join(VARIANTS)
                + "   EPPS21 at pT = " + "  ".join(f"{p:g}" for p in pt) + "\n")
        for i in range(len(b)):
            f.write(f"{b[i]:.3f} {ATB[i]:.4f} " + " ".join(f"{Sint[v][i]:.4f}" for v in VARIANTS) + " "
                    + " ".join(f"{s:.4f}" for s in S[i]) + "\n")

    # B dependence: average of S over the overlap, weighted by T_A(s) T_B(B - s)
    i2 = np.argmin(np.abs(pt - 2))
    prof = {v: (lambda r, v=v: np.where(r <= b[-1], np.interp(r, b, Sint[v]), edge[v])) for v in VARIANTS}
    edge2 = (denv["EPPS21"][0, i2] / den[0, i2])
    prof["pT=2"] = lambda r: np.where(r <= b[-1], np.interp(r, b, S[:, i2]), edge2)
    with open(f"lindblad/results/{tag}_B.dat", "w") as f:
        f.write(f"# {title}\n# R_AA^CNM(B) = int d^2s T_A(s+B/2) T_B(s-B/2) S / int d^2s T_A T_B, S = local factor of "
                f"{tag}_local.dat\n")
        f.write("# B[fm]  T_AB[fm^-2](norm. A^2)  R_AA^CNM pT-integrated(0-10GeV): " + "  ".join(VARIANTS)
                + "  EPPS21_pT=" + f"{pt[i2]:g}\n")
        for B in Bs:
            w = AT(np.hypot(X, Y)) * AT(np.hypot(X - B, Y))
            rB = np.hypot(X - B, Y)
            TAB = w.sum() * dA
            vals = [(w * prof[v](rB)).sum() * dA / TAB for v in VARIANTS + ["pT=2"]]
            f.write(f"{B:.1f} {TAB:.3f} " + " ".join(f"{x:.4f}" for x in vals) + "\n")
    print("Wrote", f"lindblad/results/{tag}_local.dat", "and", f"{tag}_B.dat")
