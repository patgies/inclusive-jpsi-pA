#!/usr/bin/env python3
# Plot the Pb+Pb CNM suppression from the tables written by R_PbPb.py (no recomputation).
#
#  (a) J/psi  R_AA^CNM vs the Pb+Pb impact parameter B, forward (2 < y < 4.5) and y = 0
#  (b) c cbar R_cc^CNM vs B, same
#  (c) J/psi and c cbar vs pT in head-on collisions (B = 0), EPPS21 central
#
# Bands: nPDF (EPPS21) error; dashed: scale mu = m/2 and 2m; dotted: EPS09 LO.
# Panel (c) averages the local S(s, pT) of *_local.dat over the overlap with weight T_A(s) T_B(s) at B = 0,
# as R_PbPb.py does for the pT-integrated value; beyond the last row (A T < 0.61 fm^-2) S = R_g (pT-integrated,
# from the header). The script checks that this reproduces the tabulated pT-integrated R_AA(B = 0).
#
# Usage (from the repository root): python3 lindblad/plot_R_PbPb.py [5020]   -> lindblad/figures/R_PbPb_5020.pdf

import sys, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S = sys.argv[1] if len(sys.argv) > 1 else "5020"
RES = "lindblad/results"
A = 208
# Woods-Saxon Pb, as in the optical Glauber of the CGC runs (arXiv:1309.6963, App. A)
RA, D = 1.12 * A**(1/3) - 0.86 * A**(-1/3), 0.54

CASES = [("2-4.5", r"$2 < y < 4.5$", "#1f5fa8"), ("0", r"$y = 0$", "#c0392b")]
CHANNELS = [("", r"prompt J/$\psi$"), ("ccbar_", r"$c\bar c$ pairs")]


def load_B(ch, y):
    return np.loadtxt(f"{RES}/R_PbPb_{ch}{S}_y{y}_B.dat", comments="#")


def load_local(ch, y):
    f = f"{RES}/R_PbPb_{ch}{S}_y{y}_local.dat"
    d = np.loadtxt(f, comments="#")
    head = open(f).read()
    edge = float(re.search(r"pT-integrated: EPPS21 ([0-9.]+)", head).group(1))
    pts = [float(x) for x in re.search(r"EPPS21 at pT = ([0-9. ]+)", head).group(1).split()]
    return d, edge, np.array(pts)


def TA(b):
    """Woods-Saxon thickness, normalized to 1 [fm^-2]."""
    z = np.linspace(0, RA + 15 * D, 1500)
    rho = 1 / (1 + np.exp((np.sqrt(b[:, None]**2 + z[None, :]**2) - RA) / D))
    return 2 * np.trapz(rho, z, axis=1)


bb = np.linspace(0, RA + 15 * D, 3000)
NORM = np.trapz(2 * np.pi * bb * TA(bb), bb)


def central_average(d, edge, col):
    """R_AA(B=0) = int d^2s T(s)^2 S(s) / int d^2s T(s)^2, S from column col of the local table."""
    s = np.linspace(0, RA + 15 * D, 3000)
    T = TA(s) / NORM
    w = 2 * np.pi * s * T**2
    Sloc = np.where(s <= d[-1, 0], np.interp(s, d[:, 0], d[:, col]), edge)
    return np.trapz(w * Sloc, s) / np.trapz(w, s)


fig, axes = plt.subplots(1, 3, figsize=(14, 4.6))

for ax, (ch, chlabel) in zip(axes[:2], CHANNELS):
    for y, ylab, color in CASES:
        d = load_B(ch, y)
        B = d[:, 0]
        ax.fill_between(B, d[:, 3], d[:, 4], color=color, alpha=0.2, lw=0)
        ax.plot(B, d[:, 2], color=color, lw=2, label=f"{ylab}, EPPS21")
        ax.plot(B, d[:, 5], color=color, lw=0.9, ls="--")
        ax.plot(B, d[:, 6], color=color, lw=0.9, ls="--")
        ax.plot(B, d[:, 7], color=color, lw=1.2, ls=":")
    ax.axhline(1, color="grey", lw=0.6)
    ax.set_xlim(0, 16)
    ax.set_ylim(0, 1.15)
    ax.set_xlabel(r"$B$ [fm]")
    ax.set_ylabel(r"$R_{AA}^{\rm CNM}$, $0 < p_T < 10$ GeV")
    ax.set_title(chlabel, fontsize=11)

# legend for line styles
axes[0].plot([], [], color="k", lw=0, label=" ")
axes[0].fill_between([], [], [], color="grey", alpha=0.3, lw=0, label="EPPS21 nPDF error")
axes[0].plot([], [], color="grey", ls="--", lw=0.9, label=r"$\mu = m/2,\ 2m$")
axes[0].plot([], [], color="grey", ls=":", lw=1.2, label="EPS09 LO")
axes[0].legend(fontsize=8.5, frameon=False, loc="lower right", ncol=2)

# (c) pT dependence at B = 0
ax = axes[2]
for ch, ls, chlab in [("", "-", r"J/$\psi$"), ("ccbar_", "--", r"$c\bar c$")]:
    for y, ylab, color in CASES:
        d, edge, pts = load_local(ch, y)
        Rint = central_average(d, edge, 2)
        Rtab = load_B(ch, y)[0, 2]
        check = abs(Rint / Rtab - 1)
        print(f"{chlab:>10s} y={y:6s}: B=0 pT-integrated, recomputed {Rint:.4f} vs table {Rtab:.4f} (rel. diff {check:.1e})")
        assert check < 0.01, "weighting does not reproduce R_PbPb.py"
        R = [central_average(d, edge, 8 + i) for i in range(len(pts))]
        ax.plot(pts, R, color=color, ls=ls, lw=2 if ls == "-" else 1.5, label=f"{chlab}, {ylab}")
ax.axhline(1, color="grey", lw=0.6)
ax.set_xlim(0, 10)
ax.set_ylim(0, 1.15)
ax.set_xlabel(r"$p_T$ [GeV]")
ax.set_ylabel(r"$R_{AA}^{\rm CNM}(B = 0)$, EPPS21")
ax.set_title(r"head-on ($B = 0$)", fontsize=11)
ax.legend(fontsize=8.5, frameon=False, loc="lower right")

for a, lab in zip(axes, "abc"):
    a.text(0.03, 0.95, f"({lab})", transform=a.transAxes, va="top", fontsize=11)

fig.suptitle(rf"Pb+Pb $\sqrt{{s_{{NN}}}} = {int(S)/1000:.2f}$ TeV: cold-nuclear-matter suppression, "
             r"CGC (dense Pb) $\times$ nPDF $R_g$ (dilute Pb)", fontsize=12)
fig.tight_layout()
out = f"lindblad/figures/R_PbPb_{S}.pdf"
fig.savefig(out)
fig.savefig(out.replace(".pdf", ".png"), dpi=130)
print("written", out)
