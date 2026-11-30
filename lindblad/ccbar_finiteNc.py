#!/usr/bin/env python3
# Finite-Nc correction to the number of open c cbar pairs (pT-integrated), for R_cc of lindblad/R_TA.py ... ccbar.
# Summing |g -> c cbar|^2 over all colours (Fierz), with the pair integrated over its relative and total momentum
# (so r = r' and the amplitude and conjugate sit at the same point), the cross section per unit area is
#   sigma ~ int_0^1 dz int d^2r |psi(r,z)|^2 { [2 - 2 S(z r) S((1-z) r)]  -  (1/Nc^2) C(r) },
#   |psi|^2 = m^2 [(z^2 + (1-z)^2) K1(m r)^2 + K0(m r)^2],
# the first term being the large-Nc result of open_charm/ (Fujii-Watanabe), and C = 1 - S(r)^2 (from the quadrupole
# Q - 2 S(r) + 1 at the same point, without the coherent-diffractive delta(P) piece; with it, C = 2 (1 - S(r))).
# Dilute limit: (9/8)[sigma(zr) + sigma((1-z)r)] - (1/8) sigma(r) (Kopeliovich-Tarasov).
# F = 1 - C/(Nc^2 LN) for each target; R_cc(finite Nc) = R_cc(large Nc) * F_Pb(b) / F_p.
# The dipole is taken at x2 = M e^{-y}/sqrt(s) with a typical pair mass M (3.5 GeV; 5 GeV as a check).
# Usage (from the repository root): python3 lindblad/ccbar_finiteNc.py 5020
# Writes lindblad/results/ccbar_finiteNc_<sqrts>.dat

import sys, os
import numpy as np
from scipy.special import k0, k1
sys.path.insert(0, "scripts")
from RpA import A, SIGMA0_HALF, TA, HBARC

NC, MC = 3, 1.5
sqrts = int(sys.argv[1])
YS = [0, 1.5, 2, 2.25, 2.75, 3.25, 4, 4.5]
BS = [0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32]


def load_bk(path):
    """BK file: '###rmin', '###multiplier', '###npoints', then blocks '###Y' + npoints values of N = 1 - S."""
    lines = [l for l in open(path).read().split("\n") if l and not (l.startswith("#") and not l.startswith("###"))]
    rmin, mult, npts = float(lines[0][3:]), float(lines[1][3:]), int(lines[2][3:])
    Ys, blocks = [], []
    for l in lines[3:]:
        if l.startswith("###"):
            Ys.append(float(l[3:])); blocks.append([])
        else:
            blocks[-1].append(float(l))
    keep = [i for i, b in enumerate(blocks) if len(b) == npts]
    return np.log(rmin * mult ** np.arange(npts)), np.array(Ys)[keep], 1 - np.array([blocks[i] for i in keep])


def dipole(path, Y):
    """S(r) at evolution rapidity Y (linear in Y, linear in ln r), clipped to [0, 1]."""
    lr, Ys, S = load_bk(path)
    i = min(np.searchsorted(Ys, Y) - 1, len(Ys) - 2); i = max(i, 0)
    t = (Y - Ys[i]) / (Ys[i + 1] - Ys[i])
    s = (1 - t) * S[i] + t * S[i + 1]
    return lambda r: np.clip(np.interp(np.log(r), lr, s, left=1.0, right=0.0), 0, 1)


# Quadrature: z Gauss-Legendre, r on a log grid (|psi|^2 ~ exp(-2 m r))
zg, zw = np.polynomial.legendre.leggauss(48); zg, zw = (zg + 1) / 2, zw / 2
r = np.logspace(-4, np.log10(15), 1500)
Z, Rr = np.meshgrid(zg, r, indexing="ij")
PSI = MC**2 * ((Z**2 + (1 - Z)**2) * k1(MC * Rr)**2 + k0(MC * Rr)**2)


def sigmas(S):
    """Large-Nc term and the two versions of C, integrated with |psi|^2 (common factors dropped)."""
    Sr = S(r)
    LN = np.sum(zw * np.trapezoid(2 * np.pi * Rr * PSI * (2 - 2 * S(Z * Rr) * S((1 - Z) * Rr)), r, axis=1))
    C = np.sum(zw * np.trapezoid(2 * np.pi * Rr * PSI * (1 - Sr**2)[None, :], r, axis=1))
    Cd = np.sum(zw * np.trapezoid(2 * np.pi * Rr * PSI * (2 * (1 - Sr))[None, :], r, axis=1))
    return LN, C, Cd


rows = []
for y in YS:
    for M in (3.5, 5.0):
        Y = max(0.0, np.log(0.01 / (M / sqrts * np.exp(-y))))
        LNp, Cp, Cdp = sigmas(dipole("BK_dipole/proton/mve.dat", Y))
        Fp, Fdp = 1 - Cp / (NC**2 * LNp), 1 - Cdp / (NC**2 * LNp)
        for b in BS:
            LN, C, Cd = sigmas(dipole(f"BK_dipole/Pb/mve/glauber_mve_{b}", Y))
            F, Fd = 1 - C / (NC**2 * LN), 1 - Cd / (NC**2 * LN)
            ATA = A * TA(b * HBARC)
            R_LN = LN / (ATA * SIGMA0_HALF * LNp)            # large-Nc R from this formula (check)
            rows.append((y, M, b * HBARC, ATA, Fp, F, F / Fp, Fd / Fdp, R_LN))

os.makedirs("lindblad/results", exist_ok=True)
out = f"lindblad/results/ccbar_finiteNc_{sqrts}.dat"
with open(out, "w") as f:
    f.write(f"# Finite-Nc correction to the number of c cbar pairs, p+Pb {sqrts} GeV (lindblad/ccbar_finiteNc.py)\n"
            "# F = 1 - C/(Nc^2 LN); R_cc(finite Nc) = R_cc(large Nc) * F_Pb/F_p. M = typical pair mass for x2.\n"
            "# y  M[GeV]  b[fm]  A*T_A[fm^-2]  F_p  F_Pb  F_Pb/F_p  (F_Pb/F_p with coherent diffraction)  R_LN(this formula)\n")
    for row in rows:
        f.write(f"{row[0]:g} {row[1]:g} {row[2]:.3f} {row[3]:.4f} " + " ".join(f"{v:.5f}" for v in row[4:]) + "\n")
print("Wrote", out)
