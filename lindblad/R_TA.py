#!/usr/bin/env python3
# Local J/psi suppression in p+Pb as a function of the nuclear thickness, R(A T_A; y, pT), for the Lindblad
# transport (point-by-point in the transverse plane). All channels, weighted with the LDMEs (scripts/RpA_total.py).
#   R(b) = dsigma_pA/d^2b / (A T_A(b) sigma0/2 dsigma_p),  T_A normalized to 1, so A T_A is normalized to A.
# The CGC nucleus depends on b only through A T_A(b) (Eq. (9) of arXiv:2409.01791), so R is a function of A T_A.
# For A T_A < 1/(sigma0/2) = 0.61 fm^-2 the nuclear saturation scale would be below the proton one, and the model
# uses the binary-scaled proton: R = 1 there.
# Usage (from the repository root): python3 lindblad/R_TA.py 8160 [jpsi|ccbar]   (ccbar: results/ccbar_*, no LDMEs)
# Writes lindblad/results/R_TA_<sqrts>_y<y>.dat for each rapidity, and the average over 1.5 < y < 4 (LHCb).

import sys, os, glob
import numpy as np
sys.path.insert(0, "scripts")
from RpA import read, TA, A, SIGMA0_HALF
from RpA_total import channels

def rapidities(sqrts, species="jpsi"):
    """Rapidities with results at this energy, as strings, sorted."""
    pattern = f"results/singlet_{sqrts}_y*_kappa1_largeNc" if species == "jpsi" else f"results/ccbar_{sqrts}_y*"
    return sorted({f.split("_y")[1].split("_")[0] for f in glob.glob(pattern)}, key=float)


def sums(y, sqrts, species="jpsi"):
    """pT, b [fm], A T_A [fm^-2], and the LDME-weighted p+Pb and binary-scaled p+p cross sections [b, pT]."""
    num = den = 0
    chans = channels(y, sqrts).values() if species == "jpsi" else [(f"results/ccbar_{sqrts}_y{y}", 1.0)]
    for folder, ldme in chans:
        pt, Hp, err, b, HA = read(folder)
        ATA = A * np.array([TA(x) for x in b])
        num = num + ldme * HA
        den = den + ldme * np.outer(ATA * SIGMA0_HALF, Hp)
    return pt, b, ATA, num, den


def pt_integral(pt, M):
    """int dpT pT M over 0 < pT < max(pT), with pT M = 0 at pT = 0."""
    return np.trapezoid(np.c_[np.zeros(len(M)), M * pt], np.r_[0, pt], axis=1)


def write(name, pt, b, ATA, num, den, title, what="prompt J/psi (all channels)"):
    R, Rint = num / den, pt_integral(pt, num) / pt_integral(pt, den)
    with open(f"lindblad/results/{name}.dat", "w") as f:
        f.write(f"# {title}\n# Local suppression R(A T_A) of {what}; R = 1 for A T_A < 0.61 fm^-2\n")
        f.write("# b[fm]  A*T_A[fm^-2]  R_pT-integrated(0-10GeV)  " + "  ".join(f"R_pT={p:g}" for p in pt) + "\n")
        for i in range(len(b)):
            f.write(f"{b[i]:.3f} {ATA[i]:.4f} {Rint[i]:.4f} " + " ".join(f"{r:.4f}" for r in R[i]) + "\n")
    print("Wrote", f"lindblad/results/{name}.dat")


if __name__ == "__main__":
    sqrts = int(sys.argv[1])
    species = sys.argv[2] if len(sys.argv) > 2 else "jpsi"            # jpsi | ccbar
    tag, what = ("R_TA", "prompt J/psi (all channels)") if species == "jpsi" else \
                ("R_TA_ccbar", "open c cbar pairs (large Nc), pT = pair P")
    ys = rapidities(sqrts, species)
    os.makedirs("lindblad/results", exist_ok=True)
    all_sums = {}
    for y in ys:
        all_sums[y] = sums(y, sqrts, species)
        write(f"{tag}_{sqrts}_y{y}", *all_sums[y], f"p+Pb, sqrt(s) = {sqrts} GeV, y = {y}", what)

    # LHCb range 1.5 < y < 4: integrate the cross sections over y (trapezoid over the available rapidities)
    yl = [y for y in ys if 1.5 <= float(y) <= 4]
    if len(yl) > 1:
        yv = [float(y) for y in yl]
        pt, b, ATA = all_sums[yl[0]][:3]
        num = np.trapezoid([all_sums[y][3] for y in yl], yv, axis=0)
        den = np.trapezoid([all_sums[y][4] for y in yl], yv, axis=0)
        write(f"{tag}_{sqrts}_y1.5-4", pt, b, ATA, num, den,
              f"p+Pb, sqrt(s) = {sqrts} GeV, 1.5 < y < 4 (rapidities {' '.join(yl)})", what)
