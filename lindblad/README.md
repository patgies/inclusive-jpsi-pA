# CGC input for the Lindblad J/ψ transport

Branch `lindblad`: CGC suppression of prompt J/ψ for the Lindblad (open quantum system) transport, in place of nPDF shadowing.

## Local suppression R(A T_A)

The transport works point by point in the transverse plane, so the suppression is given as a function of the local nuclear thickness:

$$R(A T_A; y, p_T) = \frac{d\sigma_{pA}/d^2b}{A\,T_A(b)\,\sigma_0/2\;d\sigma_{p}},$$

with $T_A$ normalized to 1, so that $A\,T_A$ (in fm⁻²) is normalized to $A$. All channels are included, weighted with the LDMEs.

- In the CGC setup of arXiv:2409.01791 the nucleus depends on $b$ only through $A\,T_A(b)$, so $R$ is a function of the local thickness.
- For $A\,T_A < 1/(\sigma_0/2) = 0.61$ fm⁻² (the edge of the nucleus) the nuclear saturation scale would be below the proton one, and the model uses the binary-scaled proton: $R = 1$.
- Integrating $R$ over the nucleus gives back the minimum-bias $R_{pA}$ of `results/RpA_total_*.dat`.

```bash
python3 lindblad/R_TA.py 8160      # from the repository root
```

writes `lindblad/results/R_TA_<sqrts>_y<y>.dat` for each rapidity in `results/`, and the average over the LHCb range, `R_TA_<sqrts>_y1.5-4.dat`. Columns: $b$ [fm], $A\,T_A$ [fm⁻²], $R$ integrated over $0 < p_T < 10$ GeV, and $R$ at each $p_T$.

## Forward Pb+Pb: dilute Pb with EPPS21

At forward rapidity one Pb is probed at large $x_1 = m_T e^{y}/\sqrt s$ and is described by its gluon PDF, the other at small $x_2$ by the CGC. The gluon of the dilute Pb is $x g_p\,R_g$, and $x g_p$ cancels in the ratio to binary-scaled p+p:

$$R_{PbPb}(\mathbf s; y, p_T) = R_g(x_1,\mu^2)\; R\big(A\,T_B(\mathbf b-\mathbf s); y, p_T\big),$$

with $R(A T)$ the local p+Pb suppression above at the same $\sqrt s$ and $y$. As in Ducloué, Lappi, Mäntysaari (arXiv:1605.05680, backward p+Pb with EPS09 LO), the nucleus enters only through the nPDF on the dilute side.

```bash
python3 lindblad/Rg.py 5020        # needs EPPS21nlo_CT18Anlo_Pb208, CT18ANLO and EPS09 in ~/lhapdf (see Rg.py)
```

writes `lindblad/results/Rg_<sqrts>_y<y>.dat`: $R_g$ from EPPS21 NLO (= EPPS21/CT18ANLO, central) and EPS09 LO (cross-check, the choice of arXiv:1605.05680) at $\mu = m/2,\ m,\ 2m$, each with its Hessian error (90% CL) at $\mu = m$. Below $\mu \approx 2$ GeV the ratio is poorly constrained (at $x_1 = 0.005$, EPPS21: 0.42, 0.74, 0.84 at $\mu = m/2, m, 2m$; EPS09 LO: 0.65, 0.82, 0.89). EPPS21 gives $R_g$ averaged over the nucleus (no $\mathbf s$ dependence).

### Combination: local factor and centrality dependence

The Lindblad treatment of arXiv:2605.19985 applies the cold-nuclear-matter factor locally, $N^{AA}_{\rm CNM} = N_{\rm coll} S^{\rm sh} N^{pp}$. Here $S = R_g(x_1)\,R(A\,T_B)$ plays the role of $S^{\rm sh}$.

```bash
python3 lindblad/R_PbPb.py 5020            # after R_TA.py 5020 and Rg.py 5020; y range 2-4.5 by default
```

writes, for each rapidity and for the y-integrated range:
- `R_PbPb_<sqrts>_y<y>_local.dat`: $S$ vs $b_B = |\mathbf b-\mathbf s|$ and $A\,T_B$. The pT-integrated value comes with the variations (EPPS21 central, its 90% CL error, $\mu = m/2$ and $2m$, EPS09 LO), and the central value at each pT. At the edge of the dense Pb ($A\,T_B < 0.61$ fm⁻²), $S = R_g$, which is given in the header.
- `R_PbPb_<sqrts>_y<y>_B.dat`: $R^{\rm CNM}_{AA}(B) = \int d^2s\,T_A T_B\,S / \int d^2s\,T_A T_B$ vs the Pb+Pb impact parameter $B$, with $T_{AB}$ normalized to $A^2$ ($N_{\rm coll} = \sigma_{NN} T_{AB}$). Also given at pT = 2 GeV.

**Mid-rapidity** (`python3 lindblad/R_PbPb.py 5020 0 0`, needs a y = 0 run and `Rg.py 5020 0`): neither Pb is dilute, so the two assignments (A dilute, B dense) and (B dilute, A dense) are averaged, $S(\mathbf s) = \tfrac12[S(A\,T_A(\mathbf s)) + S(A\,T_B(\mathbf b-\mathbf s))]$. Because $T_A T_B$ is symmetric under $A \leftrightarrow B$, $R^{\rm CNM}_{AA}(B)$ is the same as for one assignment. This is an ansatz: at $x \approx 6\cdot10^{-4}$ shadowing ($R_g$) and saturation describe the same physics (double counting; $R_g = 1$ as a variation), and saturation of both nuclei together (dense–dense) is not included.

The dilute Pb enters only through $R_g$, which is averaged over the nucleus. In peripheral collisions $R^{\rm CNM}_{AA} \to R_g$, not 1.

## Open c c̄ pairs (regeneration)

The recombination term of the transport needs the number of c c̄ pairs, $N_{c\bar c} = N_{\rm coll}\,\sigma_{c\bar c}/\sigma_{pp}$, with $\sigma_{c\bar c}$ from data. What the CGC gives is its cold-nuclear-matter modification, $R_{c\bar c}(A\,T_A)$, defined as for J/ψ.

`open_charm/` (`build/bin/ccbar_open`) computes $d\sigma_{c\bar c}/d^2b\,dY\,d^2P$ for a pair of rapidity $Y$ and transverse momentum $P$. It uses Fujii & Watanabe (arXiv:1304.2221 Eq. (14), arXiv:1308.1258 Eq. (3)) at large $N_c$ (dipoles only; summing over all colours, the quadrupole is a $1/N_c^2$ correction), with the proton as $x_1 g(x_1, M_\perp^2)$ (MSHT20 LO, `data/xg_MSHT20lo_grid.dat` from `open_charm/xg_grid.py`). It integrates over the relative momentum and the longitudinal fraction (all invariant masses; 98% of the pairs have $M < 20$ GeV). No LDMEs.

- Check: p+p at 5.02 TeV, $Y = 0$: $d\sigma_{c\bar c}/dY = 0.54$ mb (LO; data 1.17 mb), cancels in $R$.
- 8.16 TeV, $Y = 3.25$, centre of Pb: $R_{c\bar c} = 0.34, 0.52, 0.73$ at $P = 1, 2, 4$ GeV (J/ψ: 0.27, 0.43, 0.71).

Finite $N_c$ (`python3 lindblad/ccbar_finiteNc.py 5020`): for the pT-integrated number of pairs the colour sum gives the large-$N_c$ term minus $\frac{1}{N_c^2}[1 - S(r)^2]$ (Kopeliovich–Tarasov in the dilute limit). It lowers the absolute cross section by 13% but changes $R_{c\bar c}$ by only +0.5% to +1.3% (centre of Pb), independent of $y$ and of the pair mass used for $x_2$. Not applied to the tables.

```bash
sbatch --exclude=compute-1-14 oberon/run_ccbar_oberon.sh     # results/ccbar_<sqrts>_y<y>/, about 15 s per point
python3 lindblad/R_TA.py 5020 ccbar                          # lindblad/results/R_TA_ccbar_<sqrts>_y<y>.dat
```

## Status

| system | energy | rapidity | status |
|---|---|---|---|
| p+Pb J/ψ | 8.16 TeV | 1.15–4, 1.5 < y < 4 | done: `R_TA_8160_*` |
| p+Pb J/ψ | 5.02 TeV | 0–4.5, 1.5 < y < 4 | done: `R_TA_5020_*` |
| p+Pb c c̄ | 5.02 TeV | 0–4.5, 1.5 < y < 4 | done (large $N_c$): `R_TA_ccbar_5020_*` |
| Pb+Pb J/ψ, c c̄ | 5.02 TeV | 2 < y < 4.5 (LHCb) | done: `R_PbPb_5020_y2-4.5_*`, `R_PbPb_ccbar_5020_y2-4.5_*` |
| Pb+Pb J/ψ, c c̄ | 5.02 TeV | y = 0 | done (average of the two assignments, to discuss): `R_PbPb[_ccbar]_5020_y0_*` |
| c c̄ | | | finite $N_c$: +1% on $R$ (done); LHCb D⁰: theory/data ≈ 1.11 (5 TeV), 1.2 (8.16 TeV); $m_c$ band running |

For c c̄ in Pb+Pb, $R_g$ is taken at the J/ψ $x_1$ ($m_T$ with $m = 3.097$ GeV); the pair mass varies, typically 3–4 GeV.
