#!/usr/bin/env python3
# Local suppression from the k_T runs (run_kt.sh), for the Lindblad transport. Both Pb are described by the CGC.
# Each run (one target) gives H[projectile](pT) per unit area of the projectile, for the projectiles proton, Pb_0, Pb_2, ...
# With A T normalized to A (fm^-2):
#   p+Pb:   R(A T_A) = H[target Pb_b][proton] / (A T_A sigma0/2 H[proton][proton])
#   Pb+Pb:  S(A T_A, A T_B) = H[target Pb_bB][projectile Pb_bA] / (A T_A sigma0/2  A T_B sigma0/2  H[proton][proton]),
#           then averaged over A <-> B (A dilute and B dense, or B dilute and A dense), as for the hybrid R_PbPb tables
# J/psi: channels weighted with the LDMEs (scripts/RpA_total.py); ccbar: one channel.
# Usage (from the repository root): python3 kt_factorization/R_kt.py SQRTS Y [jpsi|ccbar]
# Writes lindblad/results/kt_R_TA[_ccbar]_<sqrts>_y<y>.dat and kt_S_PbPb[_ccbar]_<sqrts>_y<y>.dat

import sys, os
import numpy as np
sys.path.insert(0, "scripts")
from RpA import TA, A, SIGMA0_HALF

HBARC = 0.19733
B_VALUES = range(0, 33, 2)          # b [GeV^-1] of the Pb files, as run_kt.sh
LDME = {"singlet": 1.16 / 6, "octet6": 0.089, "octet5": 9 * 0.0056 * 1.5**2, "octet1": 0.0030}


def read(folder):
    """pT and H[target, projectile, pT], target and projectile = proton, Pb_0, Pb_2, ..."""
    names = ["proton"] + [f"Pb_{b}" for b in B_VALUES]
    data = [np.loadtxt(f"{folder}/{name}.dat", ndmin=2) for name in names]
    pt = data[0][:, 0]
    H = np.array([d[:, 1::2].T for d in data])
    return pt, H


def tables(sqrts, y, species="jpsi"):
    """b [fm], A T [fm^-2], pT, H[target, projectile, pT] (summed over the J/psi channels)"""
    H = 0
    for ch, ldme in ({"ccbar": 1.0} if species == "ccbar" else LDME).items():
        pt, h = read(f"results/kt_{ch}_{sqrts}_y{y}")
        H = H + ldme * h
    b = np.array(B_VALUES) * HBARC
    AT = A * np.array([TA(x) for x in b])
    return b, AT, pt, H


def pt_integral(pt, M):
    """int dpT pT M over 0 < pT < max(pT), with pT M = 0 at pT = 0 (last axis of M)"""
    trapz = getattr(np, "trapezoid", None) or np.trapz        # numpy < 2
    zero = np.zeros(M.shape[:-1] + (1,))
    return trapz(np.concatenate([zero, M * pt], axis=-1), np.r_[0, pt], axis=-1)


def S_PbPb(AT, pt, H):
    """S[A, B, pT] and pT-integrated S[A, B], averaged over A <-> B"""
    num = H[1:, 1:].transpose(1, 0, 2)                       # [projectile A, target B, pT]
    den = np.einsum("a,b,p->abp", AT * SIGMA0_HALF, AT * SIGMA0_HALF, H[0, 0])
    S, Sint = num / den, pt_integral(pt, num) / pt_integral(pt, den)
    return (S + S.transpose(1, 0, 2)) / 2, (Sint + Sint.T) / 2


if __name__ == "__main__":
    sqrts, y = sys.argv[1], sys.argv[2]
    species = sys.argv[3] if len(sys.argv) > 3 else "jpsi"
    tag = "_ccbar" if species == "ccbar" else ""
    b, AT, pt, H = tables(sqrts, y, species)
    os.makedirs("lindblad/results", exist_ok=True)

    # p+Pb: proton projectile on the Pb targets
    num = H[1:, 0]
    den = np.outer(AT * SIGMA0_HALF, H[0, 0])
    R, Rint = num / den, pt_integral(pt, num) / pt_integral(pt, den)
    out = f"lindblad/results/kt_R_TA{tag}_{sqrts}_y{y}.dat"
    with open(out, "w") as f:
        f.write(f"# p+Pb {sqrts} GeV, y = {y}, k_T factorization (proton UGD), {species}\n")
        f.write("# b[fm]  A*T_A[fm^-2]  R_pT-integrated  " + "  ".join(f"R_pT={p:g}" for p in pt) + "\n")
        for i in range(len(b)):
            f.write(f"{b[i]:.3f} {AT[i]:.4f} {Rint[i]:.4f} " + " ".join(f"{r:.4f}" for r in R[i]) + "\n")
    print("Wrote", out)

    # Pb+Pb
    S, Sint = S_PbPb(AT, pt, H)
    i2 = np.argmin(abs(pt - 2))
    out = f"lindblad/results/kt_S_PbPb{tag}_{sqrts}_y{y}.dat"
    with open(out, "w") as f:
        f.write(f"# Pb+Pb {sqrts} GeV, y = {y}, k_T factorization, both Pb from the CGC (one as UGD, the other as dipoles), {species}\n")
        f.write("# S(A T_A, A T_B) = N_PbPb / (A T_A sigma0/2  A T_B sigma0/2  N_pp)\n")
        f.write("# y = 0: neither Pb is dilute; average of the two cases, S = [S(A T_A dilute, A T_B dense) + S(A T_B dilute, A T_A dense)]/2,\n")
        f.write("# as for the hybrid R_PbPb tables. The matrix is symmetric; R_AA^CNM(B) is the same with or without the average.\n")
        f.write(f"# A*T_A [fm^-2] (rows): {' '.join(f'{a:.4f}' for a in AT)}\n")
        f.write(f"# A*T_B [fm^-2] (columns): {' '.join(f'{a:.4f}' for a in AT)}\n")
        f.write(f"# block 1: pT-integrated (0-10 GeV); block 2: pT = {pt[i2]:g} GeV\n")
        for M in (Sint, S[:, :, i2]):
            for row in M:
                f.write(" ".join(f"{v:.4f}" for v in row) + "\n")
            f.write("\n")
    print("Wrote", out)
