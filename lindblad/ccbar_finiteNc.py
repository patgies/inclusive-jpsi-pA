#!/usr/bin/env python3
# Finite-Nc correction to the number of open c cbar pairs (pT-integrated).
# Summing over all colours and integrating over the pair momenta, the cross section per unit area is
#   sigma ~ int dz d^2r |psi(r,z)|^2 { 2 - 2 S(z r) S((1-z) r)  -  (1 - S(r)^2) / Nc^2 },
#   |psi|^2 = m^2 [(z^2 + (1-z)^2) K1(m r)^2 + K0(m r)^2].
# The first term is the large-Nc result of open_charm/. F = sigma(finite Nc) / sigma(large Nc) for each target,
# and R_cc(finite Nc) = R_cc(large Nc) F_Pb / F_p. S(r) at x2 = M e^{-y}/sqrt(s) with M = 3.5 GeV (typical pair mass).
# Usage (from the repository root): python3 lindblad/ccbar_finiteNc.py 5020

import sys
import numpy as np
from scipy.special import k0, k1
sys.path.insert(0, "scripts")
from RpA import A, TA, HBARC

NC, MC, M = 3, 1.5, 3.5
sqrts = int(sys.argv[1])


def dipole(file, Y):
    """S(r) from a BK file (blocks of N = 1 - S on a log r grid, one per Y), at the block closest to Y."""
    lines = [l for l in open(file) if l.strip() and not (l.startswith("#") and not l.startswith("###"))]
    rmin, mult, n = float(lines[0][3:]), float(lines[1][3:]), int(lines[2][3:])
    blocks = {}
    for l in lines[3:]:
        if l.startswith("###"): y = float(l[3:]); blocks[y] = []
        else: blocks[y].append(float(l))
    y = min((y for y in blocks if len(blocks[y]) == n), key=lambda y: abs(y - Y))
    lnr, S = np.log(rmin * mult ** np.arange(n)), 1 - np.array(blocks[y])
    return lambda r: np.clip(np.interp(np.log(r), lnr, S, left=1, right=0), 0, 1)


z, w = np.polynomial.legendre.leggauss(48)
z, w = (z + 1) / 2, w / 2
r = np.logspace(-4, np.log10(15), 1500)
Z, R = np.meshgrid(z, r, indexing="ij")
PSI = MC**2 * ((Z**2 + (1 - Z)**2) * k1(MC * R)**2 + k0(MC * R)**2)


def F(S):
    """sigma(finite Nc) / sigma(large Nc)."""
    integral = lambda f: np.sum(w * np.trapezoid(2 * np.pi * R * PSI * f, r, axis=1))
    largeNc = integral(2 - 2 * S(Z * R) * S((1 - Z) * R))
    return 1 - integral(1 - S(R)**2) / (NC**2 * largeNc)


with open(f"lindblad/results/ccbar_finiteNc_{sqrts}.dat", "w") as f:
    f.write(f"# Finite-Nc correction to the number of c cbar pairs, p+Pb {sqrts} GeV: R_cc(finite Nc) = R_cc(large Nc) * F_Pb/F_p\n")
    f.write("# y  b[fm]  A*T_A[fm^-2]  F_p  F_Pb  F_Pb/F_p\n")
    for y in [0, 1.5, 2, 2.25, 2.75, 3.25, 4, 4.5]:
        Y = max(0, np.log(0.01 * sqrts / M * np.exp(y)))          # evolution rapidity ln(x0/x2)
        Fp = F(dipole("BK_dipole/proton/mve.dat", Y))
        for b in range(0, 33, 2):
            FPb = F(dipole(f"BK_dipole/Pb/mve/glauber_mve_{b}", Y))
            f.write(f"{y:g} {b * HBARC:.3f} {A * TA(b * HBARC):.4f} {Fp:.5f} {FPb:.5f} {FPb / Fp:.5f}\n")
print(f"Wrote lindblad/results/ccbar_finiteNc_{sqrts}.dat")
