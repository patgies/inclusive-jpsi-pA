#!/usr/bin/env python3
# Figs. 5, 6 and 7 of arXiv:2409.01791 (minimum-bias R_pPb) from the results in results/.
# Usage: python3 scripts/plot_RpA.py       Writes figures/fig5_RpA_channels.pdf, fig6_RpA_pt.pdf, fig7_RpA_y.pdf
# Data: data/LHCb_RpPb_*.dat and data/ALICE_RpPb_*.dat (columns: min max R dR), plotted if present.

import os
import numpy as np
import matplotlib.pyplot as plt
from RpA_total import combine

Y = ["1.15", "1.5", "2.25", "2.75", "2.8", "3.25", "4"]
TITLE = r"$R_{pPb}\ \ (\sqrt{s} = 8.16$ TeV)"
DASHDOTDOT = (0, (6, 2, 1, 2, 1, 2))
res = {y: combine(y) for y in Y}     # pt, num, den, dden, R, part


def data(ax, name, label, marker):
    f = f"data/{name}.dat"
    if os.path.exists(f):
        lo, hi, R, dR = np.loadtxt(f, unpack=True)
        ax.errorbar((lo + hi) / 2, R, xerr=(hi - lo) / 2, yerr=dR, fmt=marker, color="k",
                    mfc="none" if marker == "^" else "k", ms=5, lw=0.8, capsize=0, label=label)


# Fig. 5: each channel at y = 1.15, 2.8, 4
STYLE5 = {"3S1[1]": (r"$^3S_1^{[1]}$", ":"), "3S1[8]": (r"$^3S_1^{[8]}$", (0, (4, 2, 1, 2))),
          "1S0[8]": (r"$^1S_0^{[8]}$", "--"), "3PJ[8]": (r"$^3P_J^{[8]}$", "-")}
fig, axes = plt.subplots(3, 1, figsize=(4.5, 8), sharex=True)
for ax, y in zip(axes, ["1.15", "2.8", "4"]):
    pt, R = res[y][0], res[y][4]
    for name, (label, ls) in STYLE5.items():
        ax.plot(pt, R[name], "k", ls=ls, lw=1.2, label=label)
    ax.axhline(1, color="0.7", lw=0.8, zorder=0)
    ax.text(0.95, 0.07, f"$y = {y}$", transform=ax.transAxes, ha="right")
    ax.set_ylim(0.3, 1.2)
axes[0].set_title(TITLE, loc="left")
axes[-1].set_xlim(0, 8)
axes[-1].set_xlabel(r"$p_\perp$ [GeV]")
fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=4, frameon=False)
fig.tight_layout(rect=(0, 0.05, 1, 1))
fig.savefig("figures/fig5_RpA_channels.pdf")

# Fig. 6: total vs pT at four rapidities and integrated over 1.5 < y < 4
fig, ax = plt.subplots(figsize=(5, 3.8))
for y, ls in [("1.5", DASHDOTDOT), ("2.25", "--"), ("3.25", "-."), ("4", ":")]:
    pt, num, den = res[y][:3]
    ax.plot(pt, num / den, "k", ls=ls, lw=1.2, label=f"$y = {y}$")
ys = [y for y in Y if float(y) >= 1.5]
yv = np.array([float(y) for y in ys])
num = np.trapezoid([res[y][1] for y in ys], yv, axis=0)
den = np.trapezoid([res[y][2] for y in ys], yv, axis=0)
ax.plot(res["4"][0], num / den, color="#2a78d6", lw=1.5, label=r"$1.5 < y < 4$")
data(ax, "ALICE_RpPb_pt", r"ALICE  $2.03 < y < 3.53$", "^")
data(ax, "LHCb_RpPb_pt", r"LHCb  $1.5 < y < 4$", "o")
ax.axhline(1, color="0.7", lw=0.8, zorder=0)
ax.set_xlim(0, 8)
ax.set_ylim(0.2, 1.2)
ax.set_xlabel(r"$p_\perp$ [GeV]")
ax.set_title(TITLE, loc="left")
ax.legend(ncol=2, fontsize=8, frameon=False, loc="lower right")
fig.tight_layout()
fig.savefig("figures/fig6_RpA_pt.pdf")

# Fig. 7: integrated over 0 < pT < 10 GeV, vs y
Rint = []
for y in Y:
    pt, num, den = res[y][:3]
    p = np.r_[0, pt]                     # p dsigma/dp vanishes at p = 0
    Rint.append(np.trapezoid(np.r_[0, pt * num], p) / np.trapezoid(np.r_[0, pt * den], p))
fig, ax = plt.subplots(figsize=(5, 3.8))
ax.plot(yv, [r for y, r in zip(Y, Rint) if float(y) >= 1.5], "o-", color="#2a78d6", ms=4, lw=1.2, label="CGC")
data(ax, "ALICE_RpPb_y", "ALICE", "^")
data(ax, "LHCb_RpPb_y", "LHCb", "o")
ax.set_xlim(1.3, 4.1)
ax.set_ylim(0.5, 0.82)
ax.set_xlabel("$y$")
ax.set_title(TITLE, loc="left")
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig("figures/fig7_RpA_y.pdf")

print("p_T-integrated R_pPb:", " ".join(f"y={y}: {r:.3f}" for y, r in zip(Y, Rint)))
print("Wrote figures/fig5_RpA_channels.pdf, fig6_RpA_pt.pdf, fig7_RpA_y.pdf")
