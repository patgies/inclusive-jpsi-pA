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

## Status

| system | energy | rapidity | status |
|---|---|---|---|
| p+Pb | 8.16 TeV | 1.15–4, and 1.5 < y < 4 | done |
| p+Pb | 5.02 TeV | 1.5 < y < 4 | to run on Oberon |
| Pb+Pb | 5.02 TeV | 2 < y < 4.5 | $R_g$ and `R_PbPb.py` done (tested on 8.16 TeV); needs $R(A T)$ at 5.02 TeV, incl. y = 4.5 (running) |
| Pb+Pb | 5.02 TeV | y = 0 | average of the two dilute–dense assignments in `R_PbPb.py`; needs a y = 0 run; to discuss with Lappi/Mäntysaari |
| c c̄ pairs | | | to discuss: needs open-charm production (e.g. CEM) |
