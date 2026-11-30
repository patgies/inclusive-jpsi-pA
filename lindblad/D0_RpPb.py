#!/usr/bin/env python3
# Open charm (open_charm/, large Nc) against LHCb prompt D0 R_pPb at 5.02 and 8.16 TeV.
# Charm quark spectra from open_charm/run_cquark.sh (results/cquark_<sqrts>_y<y>/), minimum bias with the Glauber of
# scripts/RpA.py, fragmentation c -> D0 with Kartvelishvili, alpha = 3.5 (arXiv:1308.1258). y = 2.25 ... 3.75 stand
# for the LHCb bins of width 0.5. Band: m_c = 1.2 GeV, if results/cquark_*_mc1.2 exist (oberon/run_cquark_oberon.sh).
# Usage (from the repository root): python3 lindblad/D0_RpPb.py      Writes lindblad/figures/D0_RpPb.pdf

import sys, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, "scripts")
from RpA import read, pA, pp, BMAX

YS = [2.25, 2.75, 3.25, 3.75]
PD = np.linspace(0.05, 10, 200)                              # D0 transverse momentum [GeV]
Z = np.linspace(0.02, 1, 400)
D = (3.5 + 1) * (3.5 + 2) * Z**3.5 * (1 - Z)                  # Kartvelishvili, alpha = 3.5


def fragment(q, sig):
    """dsigma_D/d^2p_D = int dz D(z)/z^2 dsigma_c/d^2q at q = p_D/z (log-log interpolation, power law above q_max)."""
    lq, ls = np.log(q), np.log(sig)
    slope = (ls[-1] - ls[-2]) / (lq[-1] - lq[-2])
    f = lambda x: np.exp(np.where(np.log(x) > lq[-1], ls[-1] + slope * (np.log(x) - lq[-1]), np.interp(np.log(x), lq, ls)))
    return np.array([np.trapezoid(D / Z**2 * f(p / Z), Z) for p in PD])


def spectra(folder):
    """Minimum-bias D0 spectra in p+Pb and binary-scaled p+p, on PD."""
    q, Hp, err, b, HA = read(folder)
    return fragment(q, pA(Hp, b, HA, 0, BMAX)), fragment(q, pp(Hp, 0, BMAX))


def R(S, ys, lo, hi):
    """R_pPb summed over the rapidities ys and averaged over lo < pT < hi (weighted with the cross sections)."""
    m = (PD >= lo) & (PD <= hi)
    num = np.trapezoid(PD[m] * sum(S[y][0] for y in ys)[m], PD[m])
    den = np.trapezoid(PD[m] * sum(S[y][1] for y in ys)[m], PD[m])
    return num / den


# Panels: (sqrts, title, LHCb file, bin edges, (rapidities, pT range) per bin)
PT = np.arange(11)
PANELS = [(5020, r"5.02 TeV, $2.5<y^*<4$", "LHCb_D0_RpPb5020_pt_y2.5-4.0", PT,
           [([2.75, 3.25, 3.75] if a < 6 else [2.75, 3.25], a, a + 1) for a in range(10)]),   # as LHCb
          (5020, r"5.02 TeV, $0<p_T<10$ GeV", "LHCb_D0_RpPb5020_y", [2, 2.5, 3, 3.5, 4], [([y], 0, 10) for y in YS])]
PANELS += [(8160, rf"8.16 TeV, ${y - 0.25:.1f}<y^*<{y + 0.25:.1f}$", f"LHCb_D0_RpPb8160_pt_y{y - 0.25:.1f}-{y + 0.25:.1f}",
            PT, [([y], a, a + 1) for a in range(10)]) for y in YS]

S = {(s, m): {y: spectra(f"results/cquark_{s}_y{y:g}{m}") for y in YS} for s in (5020, 8160) for m in ("", "_mc1.2")
     if all(os.path.isdir(f"results/cquark_{s}_y{y:g}{m}") for y in YS)}

fig, axes = plt.subplots(2, 3, figsize=(13, 7.5))
for ax, (s, title, datafile, edges, bins) in zip(axes.flat, PANELS):
    color = "#1f5fa8" if s == 5020 else "#c0392b"
    Rc = [R(S[(s, "")], ys, lo, hi) for ys, lo, hi in bins]
    ax.stairs(Rc, edges, color=color, lw=2, baseline=None, label=r"CGC, large $N_c$, $m_c = 1.5$ GeV")
    if (s, "_mc1.2") in S:
        R2 = [R(S[(s, "_mc1.2")], ys, lo, hi) for ys, lo, hi in bins]
        ax.fill_between(np.repeat(edges, 2)[1:-1], np.repeat(np.minimum(Rc, R2), 2), np.repeat(np.maximum(Rc, R2), 2),
                        color=color, alpha=0.2, lw=0, label=r"$m_c = 1.2$ GeV")
    if os.path.exists(f"data/{datafile}.dat"):
        d = np.loadtxt(f"data/{datafile}.dat")
        ax.errorbar((d[:, 0] + d[:, 1]) / 2, d[:, 2], xerr=(d[:, 1] - d[:, 0]) / 2, yerr=d[:, 3], fmt="o", color="k",
                    ms=4, label="LHCb")
    ax.axhline(1, color="grey", lw=0.6)
    ax.set_xlim(edges[0] - 0.2 * (edges is not PT), edges[-1] + 0.2 * (edges is not PT))
    ax.set_ylim(0.2, 1.4)
    ax.set_xlabel(r"$p_T$ [GeV]" if edges is PT else r"$y^*$")
    ax.set_ylabel(r"$R_{p\rm Pb}^{D^0}$")
    ax.set_title(title, fontsize=11)
axes[0, 0].legend(fontsize=9, frameon=False, loc="upper left")
fig.suptitle(r"Prompt $D^0$ in p+Pb, minimum bias: CGC (Fujii–Watanabe, large $N_c$, MV, Glauber) vs LHCb", fontsize=12)
fig.tight_layout()
os.makedirs("lindblad/figures", exist_ok=True)
fig.savefig("lindblad/figures/D0_RpPb.pdf")
print("Wrote lindblad/figures/D0_RpPb.pdf")
