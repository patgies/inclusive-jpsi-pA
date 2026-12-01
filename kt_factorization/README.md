# k_T factorization

Same dilute–dense CGC as `color_singlet/`, `color_octet/` and `open_charm/`, but the gluon from the dilute side keeps its transverse momentum $k_1$. It comes from an unintegrated gluon distribution (UGD) made from the BK dipole. The dilute side can be a proton or a Pb nucleus at a given $b$, so Pb+Pb at mid-rapidity can be computed with both nuclei from the CGC, without nPDF.

| Program | Process | Formula |
|---|---|---|
| `jpsi_octet_kt` | J/ψ color octet ($\kappa$ as in `color_octet/`) | [arXiv:1309.7337](https://arxiv.org/abs/1309.7337), Eqs. (3.34)–(3.35) and (B18) |
| `jpsi_singlet_kt` | J/ψ color singlet $^3S_1^{[1]}$ | arXiv:1309.7337, Eqs. (3.25)–(3.26), (B2a), (B5a), (B7) |
| `ccbar_kt` | open $c\bar c$ pairs (all colors and spins, large $N_c$) | [arXiv:1308.1258](https://arxiv.org/abs/1308.1258), Eqs. (1)–(4), (12) |

## Files

| File | Contents |
|---|---|
| `kt.hpp`, `kt.cpp` | Fourier tables of the dipole, UGD, $xg$ table, Cuba Vegas call |
| `octet_kt.cpp`, `singlet_kt.cpp`, `ccbar_kt.cpp` | hard parts, integrands and main programs |
| `run_kt.sh` | runs one channel for all targets |
| `R_kt.py` | p+Pb $R(AT_A)$ and Pb+Pb $S(AT_A, AT_B)$ tables for the Lindblad transport |
| `check_hard_parts.py` | checks of the hard parts (see Notes) |

## Run

```bash
cmake -S . -B build && cmake --build build -j
bash kt_factorization/run_kt.sh octet6 5020 0        # also octet1, octet5, singlet, ccbar
python3 kt_factorization/R_kt.py 5020 0              # J/psi (needs singlet, octet1, octet5, octet6)
python3 kt_factorization/R_kt.py 5020 0 ccbar
python3 lindblad/plot_kt_vs_hybrid_PbPb.py           # comparison with the collinear (EPPS21 x CGC) Pb+Pb
```

Each run takes one target (proton or Pb at $b$) and all projectiles at once (proton and the 17 Pb impact parameters), as components of one Cuba Vegas integral. The results go to `results/kt_<channel>_<sqrts>_y<y>/`, and `R_kt.py` writes to `lindblad/results/`:
- `kt_R_TA*`: $R(AT_A)$ for p+Pb.
- `kt_S_PbPb*`: $S(AT_A, AT_B)$ for Pb+Pb. In each calculation one Pb is dilute and the other dense, which is not symmetric; the table is the average of the two cases, as for the collinear Pb+Pb tables.

Time on 12 cores at $y = 0$: octet about 20 min for the three channels, $c\bar c$ about 1 h, singlet about 5 h.

## Notes

- UGD per unit area of the projectile (`kt.hpp`), $\phi$ of arXiv:1309.7337 Eq. (3.16) divided by $4\pi^4$ and by the area:
  $$f(x,k) = \frac{N_c k^2}{16\pi^4\alpha_s}\int d^2r\, e^{i\mathbf k\cdot\mathbf r}\, S(r)^2, \qquad \int d^2k\, f \approx \frac{xg}{\text{area}}$$
  For the proton, $\sigma_0/2 \int d^2k\, f$ is within a factor of about 1.5 of MSHT20 LO $xg$. $\alpha_s$ in $f$ cancels in all ratios.
- The outputs are normalized as the collinear codes, with $xg(x_1) \times$ (collinear hard part) replaced by $\int d^2k_1\, f(x_1,k_1)\,$(hard part)$/k_1^2$. For $k_1 \to 0$ they are exactly `color_octet/`, `color_singlet/` and `open_charm/`.
- For $x_1 > 0.01$ the dipole is frozen and $f$ is multiplied by $xg(x)/xg(0.01)$ for J/ψ (as arXiv:1408.4075, Eqs. (9)–(10), but with MSHT20 at $Q^2 = m_T^2$), or by $((1-x)/(1-x_0))^4 (x_0/x)^{0.15}$ for $c\bar c$ (arXiv:1308.1258, Eq. (12)). At $y = 0$ this never happens for $p_T < 10$ GeV.
- $c\bar c$: the Dirac traces of Eq. (2) of arXiv:1308.1258 are computed numerically with 4×4 matrices. No cut on the pair mass (`-mmax 0`).
- Singlet: quadrupole, large-$r$ continuation of $S(r)$ and high-$p_T$ finite difference as in `color_singlet/`, with the finite difference along $\mathbf p - \mathbf k_1$.
- `python3 kt_factorization/check_hard_parts.py` builds the amplitude of arXiv:1309.7337, Eqs. (2.8)–(2.10), with Dirac matrices and checks (B18), (B2a), the collinear limits (B19) and `open_charm/`, boost invariance, and the C++ hard parts. Everything agrees to $10^{-6}$ or better.
- With `-k1max 0.05` the Pb($b = 0$)/p ratio at $p_T = 2$ GeV, $y = 0$, 5.02 TeV is 3.108 (octet $^1S_0$; collinear 3.109) and 5.096 (singlet; collinear 5.090).
- Not done: singlet P-waves (not needed for J/ψ) and single charm quarks (D⁰).
