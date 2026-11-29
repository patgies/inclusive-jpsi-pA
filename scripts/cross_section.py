#!/usr/bin/env python3
# Cross sections dsigma/dpT dy at y = 3.25: p+p at 13 TeV (Fig. 3) and minimum-bias p+Pb at 8.16 TeV (Fig. 4)
# of arXiv:2409.01791, Eqs. (3)-(4):
#   dsigma/dpT dy = 2 pi pT * alpha_s / (4 (2pi)^3 (Nc^2-1)) * x g(x, mu^2) * sum_kappa LDME_kappa * int d^2b H_kappa(pT, b)
# with int d^2b H = pi R_p^2 H for p+p, and the Glauber b integral of RpA.py for p+Pb.
# x g from data/xg_MSHT20lo_<sqrts>_y3.25.dat (scripts/xg_table.py): central mu^2 = m^2, band mu = mc/2 (frozen at 1 GeV) ... 2 mc,
# grey line mu^2 = m^4 as used for the published Figs. 3-4.
# Usage: python3 scripts/cross_section.py      Writes results/{pp_13000,pPb_8160}_y3.25.dat and figures/fig{3,4}_*.pdf

import os
import numpy as np
import matplotlib.pyplot as plt
from RpA import read, pA, BMAX, SIGMA0_HALF
from RpA_total import channels

Y = "3.25"
ALPHAS = 0.24
NC = 3
FM2_TO_NB = 1e7                 # 1 fm^2 = 10 mb
PREF = ALPHAS / (4 * (2 * np.pi)**3 * (NC**2 - 1)) * FM2_TO_NB


def cross_section(sqrts, target):
    """pT, dsigma/dpT dy per channel (mu^2 = m^2), total for each column of the x g table [nb/GeV]."""
    ptg, *XG = np.loadtxt(f"data/xg_MSHT20lo_{sqrts}_y{Y}.dat", unpack=True)   # mc/2, m2, 2mc, published
    bint = {}
    for name, (folder, ldme) in channels(Y, sqrts).items():
        if target == "Pb":
            pt, Hp, err, b, HA = read(folder)
            bint[name] = ldme * pA(Hp, b, HA, 0, BMAX)          # Glauber b integral [fm^2]
        else:
            pt, Hp = np.loadtxt(f"{folder}/proton.dat", usecols=(0, 1), unpack=True)
            bint[name] = ldme * SIGMA0_HALF * Hp                # pi R_p^2 = 16.36 mb = 1.636 fm^2
    sig = lambda xg: {n: 2 * np.pi * pt * PREF * np.interp(pt, ptg, xg) * v for n, v in bint.items()}
    return pt, sig(XG[1]), [sum(sig(xg).values()) for xg in XG]


def figure(sqrts, target, data, title, out):
    missing = [f for f, _ in channels(Y, sqrts).values() if not os.path.isdir(f)]
    if missing:
        print("Skipping", out, "- missing", " ".join(missing))
        return
    pt, sigma, (t_low, total, t_high, published) = cross_section(sqrts, target)
    low, high = np.minimum.reduce([t_low, total, t_high]), np.maximum.reduce([t_low, total, t_high])

    with open(f"results/{out}.dat", "w") as f:
        f.write("# pt  total  total_low  total_high  " + "  ".join(sigma) + "  total_published   [nb/GeV]\n")
        for j in range(len(pt)):
            f.write(f"{pt[j]:g} {total[j]:.4g} {low[j]:.4g} {high[j]:.4g} "
                    + " ".join(f"{sigma[n][j]:.4g}" for n in sigma) + f" {published[j]:.4g}\n")

    STYLE = {"1S0[8]": (r"$^1S_0^{[8]}$", "-."), "3PJ[8]": (r"$^3P_J^{[8]}$", (0, (6, 2, 1, 2, 1, 2))),
             "3S1[1]": (r"$^3S_1^{[1]}$", "--"), "3S1[8]": (r"$^3S_1^{[8]}$", ":")}
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.fill_between(pt, low, high, color="#2a78d6", alpha=0.25, lw=0)
    ax.plot(pt, total, color="#2a78d6", lw=1.8, label="Total")
    for name, (label, ls) in STYLE.items():
        ax.plot(pt, sigma[name], "k", ls=ls, lw=1.1, label=label)
    ax.plot(pt, published, color="0.6", lw=1.2, label=r"Total as published ($\mu^2 = m_{J/\psi}^4$)")
    for file, label, marker in data:
        lo, hi, d, dd = np.loadtxt(file, unpack=True)
        ax.errorbar((lo + hi) / 2, d, xerr=(hi - lo) / 2, yerr=dd, fmt=marker, color="k", ms=4, lw=0.8,
                    mfc="none" if marker == "^" else "k", label=label)
    ax.set_yscale("log")
    ax.set_ylim(top=30 * high.max())               # room for the legend
    ax.set_xlim(0, 10)
    ax.set_xlabel(r"$p_\perp$ [GeV]")
    ax.set_ylabel(r"$d\sigma/dp_T dy$ [nb/GeV]")
    ax.set_title(title, fontsize=10)
    ax.text(0.03, 0.97, "$\\mu = m_{J/\\psi} = 3.097$ GeV\nband $\\mu = m_c/2 \\ldots 2m_c$\n$m_c = 1.5$ GeV", ha="left", va="top",
            transform=ax.transAxes, fontsize=7)
    ax.legend(frameon=False, fontsize=7, loc="upper right", ncol=2)
    fig.tight_layout()
    name = f"figures/fig{3 if target == 'p' else 4}_{out}.pdf"
    fig.savefig(name)
    print("Wrote", name, "and", f"results/{out}.dat")


figure(13000, "p", [("data/LHCb_pp13_y3.0-3.5.dat", r"LHCb  $3 < y < 3.5$", "o")],
       r"p+p $\to J/\psi + X$  ($\sqrt{s} = 13$ TeV, $y = 3.25$)", "pp_13000_y3.25")
figure(8160, "Pb", [("data/ALICE_pPb8160_y2.03-3.53.dat", r"ALICE  $2.03 < y < 3.53$", "^"),
                    ("data/LHCb_pPb8160_y3.0-3.5.dat", r"LHCb  $3 < y < 3.5$", "o")],
       r"p+Pb $\to J/\psi + X$  ($\sqrt{s} = 8.16$ TeV, $y = 3.25$)", "pPb_8160_y3.25")
