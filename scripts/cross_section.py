#!/usr/bin/env python3
# Cross sections dsigma/dpT dy at y = 3.25, Figs. 2-4 of arXiv:2409.01791: p+p 13 TeV and minimum-bias p+Pb 8.16 TeV.
#   dsigma/dpT dy = 2 pi pT alpha_s / (4 (2pi)^3 (Nc^2-1)) x g(x, mu^2) sum_kappa LDME int d^2b H_kappa(pT, b)
# x g from data/xg_MSHT20lo_*.dat: mu = m_Jpsi (central), band mu = mc/2 ... 2 mc, grey mu^2 = m^4 (as published).
# Usage: python3 scripts/cross_section.py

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


def figure2():
    """Fig. 2: singlet 3S1[1] in p+p at 13 TeV with the three quadrupoles (mu^2 = m^2)."""
    QUADS = [("full", r"Finite $N_c$", "k", "--"), ("largeNc", r"Large $N_c$", "#2a78d6", "-"),
             ("approx", "Approximation", "k", ":")]
    folders = [f"results/singlet_13000_y{Y}_kappa1_{q}" for q, *_ in QUADS]
    missing = [f for f in folders if not os.path.isdir(f)]
    if missing:
        print("Skipping fig2 - missing", " ".join(missing))
        return
    ptg, *XG = np.loadtxt(f"data/xg_MSHT20lo_13000_y{Y}.dat", unpack=True)
    ldme = channels(Y, 13000)["3S1[1]"][1]
    fig, ax = plt.subplots(figsize=(5, 4))
    with open(f"results/singlet_pp_13000_y{Y}_quadrupoles.dat", "w") as f:
        f.write("# pt  " + "  ".join(q for q, *_ in QUADS) + "   dsigma/dpT dy [nb/GeV], 3S1[1], mu^2 = m^2\n")
        cols = []
        for folder, (q, label, color, ls) in zip(folders, QUADS):
            pt, H = np.loadtxt(f"{folder}/proton.dat", usecols=(0, 1), unpack=True)
            sig = 2 * np.pi * pt * PREF * np.interp(pt, ptg, XG[1]) * ldme * SIGMA0_HALF * H
            ax.plot(pt, sig, color=color, ls=ls, lw=1.5, label=label)
            cols.append(sig)
        for j in range(len(pt)):
            f.write(f"{pt[j]:g} " + " ".join(f"{c[j]:.4g}" for c in cols) + "\n")
    ax.set_yscale("log")
    ax.set_xlim(0, 10)
    ax.set_xlabel(r"$p_\perp$ [GeV]")
    ax.set_ylabel(r"$d\sigma/dp_T dy$ [nb/GeV]")
    ax.set_title(r"p+p $\to J/\psi(^3S_1^{[1]}) + X$  ($\sqrt{s} = 13$ TeV, $y = 3.25$)", fontsize=10)
    ax.text(0.03, 0.03, r"$\mu = m_{J/\psi} = 3.097$ GeV", transform=ax.transAxes, fontsize=7)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(f"figures/fig2_singlet_quadrupoles_13000_y{Y}.pdf")
    print(f"Wrote figures/fig2_singlet_quadrupoles_13000_y{Y}.pdf")


figure2()
figure(13000, "p", [("data/LHCb_pp13_y3.0-3.5.dat", r"LHCb  $3 < y < 3.5$", "o")],
       r"p+p $\to J/\psi + X$  ($\sqrt{s} = 13$ TeV, $y = 3.25$)", "pp_13000_y3.25")
figure(8160, "Pb", [("data/ALICE_pPb8160_y2.03-3.53.dat", r"ALICE  $2.03 < y < 3.53$", "^"),
                    ("data/LHCb_pPb8160_y3.0-3.5.dat", r"LHCb  $3 < y < 3.5$", "o")],
       r"p+Pb $\to J/\psi + X$  ($\sqrt{s} = 8.16$ TeV, $y = 3.25$)", "pPb_8160_y3.25")
