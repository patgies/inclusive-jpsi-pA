#!/usr/bin/env python3
# Check of the open-charm calculation (open_charm/, large Nc) against LHCb prompt D0 R_pPb at 5.02 and 8.16 TeV.
# Charm quark spectra from open_charm/run_cquark.sh (results/cquark_<sqrts>_y<y>/), minimum-bias R_pPb with the same
# Glauber as for J/psi (scripts/RpA.py), fragmentation c -> D0 with Kartvelishvili, alpha = 3.5 (as arXiv:1308.1258;
# the fragmentation fraction cancels in R). Rapidities y = 2.25 ... 3.75 stand for the LHCb bins of width 0.5.
# Band: m_c = 1.2 GeV if results/cquark_*_mc1.2 exist (oberon/run_cquark_oberon.sh with MC=1.2).
# Usage (from the repository root): python3 lindblad/D0_RpPb.py
# Writes lindblad/results/D0_RpPb_<sqrts>.dat and lindblad/figures/D0_RpPb.pdf

import sys, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, "scripts")
from RpA import read, pA, pp, BMAX

YS = [2.25, 2.75, 3.25, 3.75]
MC2 = 1.2                                  # charm mass variation (results/cquark_*_mc1.2, oberon/run_cquark_oberon.sh)
ALPHA = 3.5
PD = np.linspace(0.05, 10, 200)            # D0 transverse momentum grid [GeV]
Z = np.linspace(0.02, 1, 400)
DZ = (ALPHA + 1) * (ALPHA + 2) * Z**ALPHA * (1 - Z)


def fragment(q, sig):
    """dsigma_D/d^2p_D = int dz D(z)/z^2 dsigma_c/d^2q (q = p_D/z), on PD; log-log interpolation in q."""
    lq, ls = np.log(q), np.log(sig)
    slope = (ls[-1] - ls[-2]) / (lq[-1] - lq[-2])                  # power law above the last q
    def f(x):
        lx = np.log(x)
        return np.exp(np.where(lx > lq[-1], ls[-1] + slope * (lx - lq[-1]), np.interp(lx, lq, ls)))
    return np.array([np.trapezoid(DZ / Z**2 * f(p / Z), Z) for p in PD])


def spectra(sqrts, y, suffix=""):
    """D0 (and charm quark) minimum-bias p+Pb and binary-scaled p+p spectra dsigma/d^2p."""
    q, Hp, err, b, HA = read(f"results/cquark_{sqrts}_y{y:g}{suffix}")
    num, den = pA(Hp, b, HA, 0, BMAX), pp(Hp, 0, BMAX)
    return q, num, den, fragment(q, num), fragment(q, den)


def binned(num, den, lo, hi):
    """R in a p_D bin: int p dp num / int p dp den."""
    m = (PD >= lo) & (PD <= hi)
    return np.trapezoid(PD[m] * num[m], PD[m]) / np.trapezoid(PD[m] * den[m], PD[m])


def band(ax, edges, R1, R2, color):
    """Band between two step histograms (charm mass variation)."""
    x = np.repeat(edges, 2)[1:-1]
    ax.fill_between(x, np.repeat(np.minimum(R1, R2), 2), np.repeat(np.maximum(R1, R2), 2), color=color, alpha=0.2,
                    lw=0, label=f"$m_c = {MC2}$ GeV")


def data(name):
    f = f"data/{name}.dat"
    return np.loadtxt(f) if os.path.exists(f) else None


os.makedirs("lindblad/figures", exist_ok=True)
fig, axes = plt.subplots(2, 3, figsize=(13, 7.5))
ax_pt5, ax_y5 = axes[0, 0], axes[0, 1]
for sqrts in (5020, 8160):
    S = {y: spectra(sqrts, y) for y in YS}
    has2 = all(os.path.isdir(f"results/cquark_{sqrts}_y{y:g}_mc{MC2}") for y in YS)
    S2 = {y: spectra(sqrts, y, f"_mc{MC2}") for y in YS} if has2 else None
    with open(f"lindblad/results/D0_RpPb_{sqrts}.dat", "w") as f:
        f.write(f"# Minimum-bias R_pPb of D0 (Kartvelishvili alpha = {ALPHA}) and of charm quarks, p+Pb {sqrts} GeV, "
                "CGC large Nc (open_charm/)\n# pT[GeV]  " + "  ".join(f"R_D0(y={y:g})" for y in YS) + "  "
                + "  ".join(f"R_c(y={y:g})" for y in YS) + "\n")
        for i, p in enumerate(PD[::10]):
            j = 10 * i
            Rd = [S[y][3][j] / S[y][4][j] for y in YS]
            Rc = [np.interp(p, S[y][0], S[y][1] / S[y][2]) for y in YS]
            f.write(f"{p:.2f} " + " ".join(f"{r:.4f}" for r in Rd + Rc) + "\n")
    print("Wrote", f"lindblad/results/D0_RpPb_{sqrts}.dat")

    if sqrts == 5020:
        # vs pT, 2.5 < y* < 4 (pT < 6) and 2.5 < y* < 3.5 (pT > 6), as LHCb
        d = data("LHCb_D0_RpPb5020_pt_y2.5-4.0")
        lo, hi = np.arange(0, 10), np.arange(1, 11)
        Rpt = lambda S: [binned(sum(S[y][3] for y in yy), sum(S[y][4] for y in yy), a, c)
                         for a, c in zip(lo, hi) for yy in [[2.75, 3.25, 3.75] if c <= 6 else [2.75, 3.25]]]
        R = Rpt(S)
        if has2: band(ax_pt5, np.r_[lo, 10], np.array(R), np.array(Rpt(S2)), "#1f5fa8")
        ax_pt5.stairs(R, np.r_[lo, 10], color="#1f5fa8", lw=2, baseline=None, label="CGC, large $N_c$, $m_c = 1.5$ GeV")
        Rq = sum(S[y][1] for y in [2.75, 3.25, 3.75]) / sum(S[y][2] for y in [2.75, 3.25, 3.75])
        ax_pt5.plot(S[2.75][0], Rq, color="#1f5fa8", ls=":", lw=1.3, label="charm quark (no fragm.)")
        if d is not None:
            ax_pt5.errorbar((d[:, 0] + d[:, 1]) / 2, d[:, 2], xerr=(d[:, 1] - d[:, 0]) / 2, yerr=d[:, 3], fmt="o",
                            color="k", ms=4, label="LHCb")
        ax_pt5.set_title(r"5.02 TeV, $2.5<y^*<4$", fontsize=11)
        # vs y*, 0 < pT < 10
        d = data("LHCb_D0_RpPb5020_y")
        Ry = [binned(S[y][3], S[y][4], 0, 10) for y in YS]
        if has2: band(ax_y5, np.array([2, 2.5, 3, 3.5, 4]), np.array(Ry),
                      np.array([binned(S2[y][3], S2[y][4], 0, 10) for y in YS]), "#1f5fa8")
        ax_y5.stairs(Ry, [2, 2.5, 3, 3.5, 4], color="#1f5fa8", lw=2, baseline=None, label="CGC, large $N_c$, $m_c = 1.5$ GeV")
        if d is not None:
            ax_y5.errorbar((d[:, 0] + d[:, 1]) / 2, d[:, 2], xerr=(d[:, 1] - d[:, 0]) / 2, yerr=d[:, 3], fmt="o",
                           color="k", ms=4, label="LHCb")
        ax_y5.set_xlabel(r"$y^*$"); ax_y5.set_title(r"5.02 TeV, $0<p_T<10$ GeV", fontsize=11)
        ax_y5.set_xlim(1.8, 4.2)
    else:
        panels = [axes[0, 2], axes[1, 0], axes[1, 1], axes[1, 2]]
        for ax, y in zip(panels, YS):
            d = data(f"LHCb_D0_RpPb8160_pt_y{y - 0.25:.1f}-{y + 0.25:.1f}")
            R = [binned(S[y][3], S[y][4], a, a + 1) for a in range(10)]
            if has2: band(ax, np.arange(11), np.array(R),
                          np.array([binned(S2[y][3], S2[y][4], a, a + 1) for a in range(10)]), "#c0392b")
            ax.stairs(R, np.arange(11), color="#c0392b", lw=2, baseline=None, label="CGC, large $N_c$, $m_c = 1.5$ GeV")
            ax.plot(S[y][0], S[y][1] / S[y][2], color="#c0392b", ls=":", lw=1.3, label="charm quark (no fragm.)")
            if d is not None:
                ax.errorbar((d[:, 0] + d[:, 1]) / 2, d[:, 2], xerr=(d[:, 1] - d[:, 0]) / 2, yerr=d[:, 3], fmt="o",
                            color="k", ms=4, label="LHCb")
            ax.set_title(rf"8.16 TeV, ${y - 0.25:.1f}<y^*<{y + 0.25:.1f}$", fontsize=11)

for ax in axes.flat:
    ax.axhline(1, color="grey", lw=0.6)
    ax.set_ylim(0.2, 1.4)
    ax.set_ylabel(r"$R_{p\rm Pb}^{D^0}$")
    if ax is not ax_y5:
        ax.set_xlim(0, 10); ax.set_xlabel(r"$p_T$ [GeV]")
axes[0, 0].legend(fontsize=9, frameon=False, loc="upper left")
fig.suptitle(r"Prompt $D^0$ in p+Pb, minimum bias: CGC (Fujii–Watanabe, large $N_c$, MV, Glauber) vs LHCb", fontsize=12)
fig.tight_layout()
fig.savefig("lindblad/figures/D0_RpPb.pdf")
print("Wrote lindblad/figures/D0_RpPb.pdf")
