#!/usr/bin/env python3
# Transverse-plane geometry used in the tables: impact parameter B between the two Pb centres, position s of the
# production point measured from the midpoint, and the local distances b_A = |s + B/2|, b_B = |s - B/2| to each centre,
# at which the thicknesses A T_A(b_A), A T_B(b_B) of the tables are evaluated.
# Usage (from the repository root): python3 lindblad/plot_geometry.py   -> lindblad/figures/geometry.pdf
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

R = 6.62                                   # Pb radius [fm] (Woods-Saxon R_A)
B = 7.0                                    # example impact parameter [fm]
cA, cB = np.array([-B/2, 0]), np.array([B/2, 0])
s = np.array([0.9, 2.6])                   # example production point

fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.2), gridspec_kw={"width_ratios": [1, 1.45]})

def arrow(ax, p, q, color, label, off=(0, 0), **kw):
    ax.annotate("", xy=q, xytext=p, arrowprops=dict(arrowstyle="->", color=color, lw=1.8, shrinkA=0, shrinkB=0))
    m = (np.array(p) + np.array(q)) / 2 + np.array(off)
    ax.text(*m, label, color=color, ha="center", va="center", fontsize=12, **kw)

# (a) p+Pb
ax = axes[0]
ax.add_patch(Circle((0, 0), R, fc="#1f5fa8", alpha=0.15, ec="#1f5fa8", lw=1.5))
pp = np.array([3.2, 2.4])
ax.add_patch(Circle(pp, 0.9, fc="#c0392b", alpha=0.35, ec="#c0392b", lw=1.2))
ax.plot(0, 0, "k+", ms=10)
arrow(ax, (0, 0), pp, "k", r"$b$", off=(-0.5, 0.5))
ax.text(0, -R - 0.9, "Pb (dense, CGC)", ha="center", fontsize=11, color="#1f5fa8")
ax.text(pp[0] + 1.1, pp[1] + 0.9, "p", fontsize=12, color="#c0392b")
ax.set_title(r"p+Pb: local $R(A\,T_A(b))$", fontsize=12)
ax.text(-R, R + 0.3, "(a)", fontsize=12)

# (b) Pb+Pb
ax = axes[1]
ax.add_patch(Circle(cA, R, fc="#c0392b", alpha=0.13, ec="#c0392b", lw=1.5))
ax.add_patch(Circle(cB, R, fc="#1f5fa8", alpha=0.13, ec="#1f5fa8", lw=1.5))
for c in (cA, cB, (0, 0)):
    ax.plot(*c, "k+", ms=10)
ax.plot(*s, "ko", ms=6)
ax.text(s[0] + 0.3, s[1] + 0.35, r"production point", fontsize=10)
arrow(ax, cA, cB, "0.25", r"$B$", off=(-1.75, -0.55))
arrow(ax, (0, 0), s, "k", r"$\mathbf{s}$", off=(0.45, -0.1), fontweight="bold")
arrow(ax, cA, s, "#c0392b", r"$b_A = |\mathbf{s} + \mathbf{B}/2|$", off=(-1.6, 0.6))
arrow(ax, cB, s, "#1f5fa8", r"$b_B = |\mathbf{s} - \mathbf{B}/2|$", off=(1.9, 0.5))
ax.text(cA[0], -R - 0.9, "Pb A", ha="center", fontsize=11, color="#c0392b")
ax.text(cB[0], -R - 0.9, "Pb B", ha="center", fontsize=11, color="#1f5fa8")
ax.text(0, -0.75, "midpoint", ha="center", fontsize=9, color="0.3")
ax.set_title(r"Pb+Pb: local $S(A\,T_A(b_A),\,A\,T_B(b_B))$", fontsize=12)
ax.text(cA[0] - R, R + 0.3, "(b)", fontsize=12)

for ax in axes:
    ax.set_aspect("equal")
    ax.axis("off")
axes[0].set_xlim(-R - 0.5, R + 0.5); axes[0].set_ylim(-R - 1.5, R + 2)
axes[1].set_xlim(cA[0] - R - 0.5, cB[0] + R + 0.5); axes[1].set_ylim(-R - 1.5, R + 2)

fig.text(0.5, 0.02,
         r"Transverse plane. $B$: impact parameter between the two centres; $\mathbf{s}$: production point from the midpoint; "
         r"$b_A$, $b_B$: distance to each centre." "\n"
         r"$R_{AA}^{\rm CNM}(B) = \int d^2s\; T_A(b_A)\,T_B(b_B)\,S \,/ \int d^2s\; T_A(b_A)\,T_B(b_B)$",
         ha="center", fontsize=10.5)
fig.tight_layout(rect=(0, 0.08, 1, 1))
out = "lindblad/figures/geometry.pdf"
fig.savefig(out)
fig.savefig(out.replace(".pdf", ".png"), dpi=130)
print("written", out)
