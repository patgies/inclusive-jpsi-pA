#!/usr/bin/env python3
# Pb+Pb at y = 0: k_T factorization (kt_factorization/R_kt.py) vs collinear (EPPS21 x CGC, R_PbPb.py).
#   (a), (b) R_AA^CNM(B = 0) vs pT, J/psi and c cbar
#   (c), (d) R_AA^CNM vs B, pT-integrated (0-10 GeV)
# R_AA^CNM(B) = int d^2s T_A(s + B/2) T_B(s - B/2) S / int d^2s T_A T_B, with the local S (A <-> B averaged in both):
#   k_T:       S(A T_A, A T_B), linear interpolation; below the last A T (0.60 fm^-2) the value at 0.60
#   collinear: [S(A T_A) + S(A T_B)]/2 from the _local tables; below the last A T, S = R_g (header of the table)
# Grey for B > 10 fm: there more than ~40% of the overlap has A T < 0.60 fm^-2, beyond the computed Pb dipoles.
# Usage (from the repository root): python3 lindblad/plot_kt_vs_hybrid_PbPb.py   -> lindblad/figures/kt_vs_hybrid_PbPb_5020_y0.pdf

import sys, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import RegularGridInterpolator
sys.path.insert(0, "scripts")
sys.path.insert(0, "kt_factorization")
from RpA import TA, A
from R_kt import tables, S_PbPb

# T_A(b) [fm^-2, normalized to 1] on a grid, and the transverse plane
bgrid = np.linspace(0, 20, 801)
Tgrid = np.array([TA(b) for b in bgrid])
xs = np.linspace(-16, 16, 321)
X, Y = np.meshgrid(xs, xs)


def R_AA(S, B):
    """overlap average of the local S(A T_A, A T_B) at impact parameter B"""
    TA_s = np.interp(np.hypot(X + B/2, Y), bgrid, Tgrid, right=0)
    TB_s = np.interp(np.hypot(X - B/2, Y), bgrid, Tgrid, right=0)
    w = TA_s * TB_s
    return (w * S(A * TA_s, A * TB_s)).sum() / w.sum()


def S_kt(AT, M):
    """S(a, b) from the k_T matrix M[A, B] (AT descending)"""
    f = RegularGridInterpolator((AT[::-1], AT[::-1]), M[::-1, ::-1])
    clip = lambda a: np.clip(a, AT[-1], AT[0])
    return lambda a, b: f(np.stack([clip(a), clip(b)], axis=-1))


def S_collinear(table, edge, col):
    """S(a, b) = [S(a) + S(b)]/2 from column col of the collinear _local table"""
    AT, S = table[::-1, 1], table[::-1, col]
    S1 = lambda a: np.where(a >= AT[0], np.interp(a, AT, S), edge)
    return lambda a, b: (S1(a) + S1(b)) / 2


KT, COL = "#c0392b", "#1f5fa8"
fig, axes = plt.subplots(2, 2, figsize=(10, 8))

for j, (species, tag, title) in enumerate([("jpsi", "", r"prompt J/$\psi$"), ("ccbar", "ccbar_", r"$c\bar c$ pairs")]):
    # k_T
    b, AT, pt, H = tables(5020, 0, species)
    S, Sint = S_PbPb(AT, pt, H)
    # collinear: local table (pT-integrated in column 3, pT values in the header from column 9) and R_AA(B) table
    name = f"lindblad/results/R_PbPb_{tag}5020_y0"
    loc, head = np.loadtxt(f"{name}_local.dat"), open(f"{name}_local.dat").read()
    edge = float(re.search(r"pT-integrated: EPPS21 ([0-9.]+)", head).group(1))
    pt_col = [float(x) for x in re.search(r"EPPS21 at pT = ([0-9. ]+)", head).group(1).split()]
    RB = np.loadtxt(f"{name}_B.dat")
    print(f"{species}: collinear R_AA(B = 0) recomputed {R_AA(S_collinear(loc, edge, 2), 0):.4f}, table {RB[0, 2]:.4f}")

    # (a), (b): B = 0 vs pT
    ax = axes[0, j]
    ax.plot(pt, [R_AA(S_kt(AT, S[:, :, i]), 0) for i in range(len(pt))], "o-", color=KT, ms=3.5, lw=2, label=r"$k_T$-factorization")
    ax.plot(pt_col, [R_AA(S_collinear(loc, edge, 8 + i), 0) for i in range(len(pt_col))], "s--", color=COL, ms=3.5, lw=2,
            label=r"collinear (EPPS21 $\times$ CGC)")
    ax.set_xlim(0, 10); ax.set_ylim(0, 1.15)
    ax.set_xlabel(r"$p_T$ [GeV]" if species == "jpsi" else r"pair $P_T$ [GeV]")
    ax.set_ylabel(r"$R_{AA}^{\rm CNM}(B = 0)$")
    ax.set_title(title, fontsize=11)

    # (c), (d): vs B, pT-integrated
    ax = axes[1, j]
    Bs = np.arange(0, 16.01, 1.0)
    ax.plot(Bs, [R_AA(S_kt(AT, Sint), B) for B in Bs], "o-", color=KT, ms=3.5, lw=2, label=r"$k_T$-factorization", zorder=3)
    ax.plot(RB[:, 0], RB[:, 2], "--", color=COL, lw=2, label=r"collinear (EPPS21 $\times$ CGC)")
    ax.fill_between(RB[:, 0], RB[:, 3], RB[:, 4], color=COL, alpha=0.2, lw=0, label="EPPS21 nPDF error")
    ax.axvspan(10, 16, color="0.85", alpha=0.6, lw=0, zorder=0)
    ax.text(13, 0.08, r"$A\,T < 0.6$ fm$^{-2}$", ha="center", fontsize=9, color="0.3")
    ax.set_xlim(0, 16); ax.set_ylim(0, 1.15)
    ax.set_xlabel(r"$B$ [fm]")
    ax.set_ylabel(r"$R_{AA}^{\rm CNM}$, $0 < p_T < 10$ GeV")

for ax, label in zip(axes.flat, "abcd"):
    ax.axhline(1, color="grey", lw=0.6)
    ax.text(0.03, 0.95, f"({label})", transform=ax.transAxes, va="top", fontsize=11)
axes[0, 0].legend(fontsize=9, frameon=False, loc="lower right")
axes[1, 0].legend(fontsize=9, frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.9))
fig.suptitle(r"Pb+Pb $\sqrt{s_{NN}} = 5.02$ TeV, $y = 0$: $k_T$-factorization vs collinear limit", fontsize=12)
fig.tight_layout()
out = "lindblad/figures/kt_vs_hybrid_PbPb_5020_y0.pdf"
fig.savefig(out)
fig.savefig(out.replace(".pdf", ".png"), dpi=130)
print("written", out)
