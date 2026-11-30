# CGC input for the Lindblad J/ψ transport

Cold-nuclear-matter suppression from the CGC (arXiv:2409.01791) instead of nPDF shadowing, for the Lindblad transport of arXiv:2605.19985, where it enters point by point in the transverse plane: $N^{AA}_{\rm CNM}(\mathbf s) = N_{\rm coll}(\mathbf s)\,S(\mathbf s)\,N^{pp}$.

## p+Pb: R(A T_A)

In the CGC the Pb depends on $b$ only through $A\,T_A(b)$, so the suppression is a function of the local thickness:

$$R(A T_A) = \frac{d\sigma_{pA}/d^2b}{A\,T_A\,\sigma_0/2\;d\sigma_p}$$

with $T_A$ normalized to 1 (so $A\,T_A$ in fm⁻²). J/ψ: all channels with the LDMEs. $R = 1$ at the edge ($A\,T_A < 0.61$ fm⁻²), where the model uses the binary-scaled proton. Integrated over the nucleus it gives the minimum-bias $R_{pA}$.

## Pb+Pb

**Forward** (2 < y < 4.5): one Pb is dilute (large $x_1$, gluon PDF with the nuclear modification $R_g$), the other is dense (small $x_2$, CGC). The gluon cancels in the ratio to p+p:

$$S(\mathbf s) = R_g(x_1)\;R\big(A\,T_B(\mathbf b-\mathbf s)\big)$$

$R_g$ from EPPS21 NLO (ratio to CT18ANLO), EPS09 LO as a check (as in arXiv:1605.05680), at $\mu = m/2,\,m,\,2m$. In peripheral collisions $S \to R_g$, not 1.

**Mid-rapidity** (y = 0): neither Pb is dilute, so I average the two cases (A dilute, B dense) and (B dilute, A dense). The average over the overlap, $R_{AA}(B)$, does not change. To discuss: at $x \approx 6\cdot10^{-4}$ shadowing and saturation may be double counted.

## c c̄ pairs (regeneration)

The transport takes $N_{c\bar c} = N_{\rm coll}\,\sigma_{c\bar c}/\sigma_{pp}$ from data; we give its suppression $R_{c\bar c}$, defined as for J/ψ. `open_charm/` computes open c c̄ pairs (all masses and colours) with Fujii & Watanabe (arXiv:1304.2221, 1308.1258) at large $N_c$. No LDMEs.

- Finite $N_c$ (`ccbar_finiteNc.py`): −13% on the cross section, but only +1% on $R_{c\bar c}$. Not applied.
- Check with LHCb D⁰ (`D0_RpPb.py`): good at low pT and vs y at 5 TeV, but less suppression than the data: theory/data ≈ 1.1 at 5 TeV and 1.2 at 8.16 TeV, not explained by $m_c$ (1.2–1.5 GeV changes $R$ by ±0.02), finite $N_c$ or the frozen large-$x_2$ region (<1%).
- In Pb+Pb, $R_g$ for c c̄ is taken at the J/ψ $x_1$.

## Run (from the repository root)

```bash
python3 lindblad/R_TA.py 5020              # J/psi p+Pb      -> R_TA_5020_y*.dat
python3 lindblad/R_TA.py 5020 ccbar        # c cbar p+Pb     -> R_TA_ccbar_5020_y*.dat
python3 lindblad/Rg.py 5020                # R_g (needs EPPS21, CT18ANLO and EPS09 in ~/lhapdf)
python3 lindblad/R_PbPb.py 5020            # forward Pb+Pb   -> R_PbPb_5020_y*_local.dat and _B.dat
python3 lindblad/R_PbPb.py 5020 0 0        # y = 0
python3 lindblad/R_PbPb.py 5020 ccbar      # same for c cbar (also with 0 0)
python3 lindblad/ccbar_finiteNc.py 5020    # finite-Nc correction for c cbar
python3 lindblad/D0_RpPb.py                # D0 vs LHCb      -> lindblad/figures/D0_RpPb.pdf
python3 lindblad/plot_R_PbPb.py 5020       # Pb+Pb plot      -> lindblad/figures/R_PbPb_5020.pdf (from the tables above)
```

Output files (in `lindblad/results/`):
- `R_TA_*`: $b$, $A\,T_A$, $R$ integrated over $0 < p_T < 10$ GeV, $R$ at each $p_T$.
- `R_PbPb_*_local.dat`: $S$ vs $b_B$ and $A\,T_B$, with the variations ($R_g$ error, scale, EPS09).
- `R_PbPb_*_B.dat`: $R_{AA}(B)$ vs the Pb+Pb impact parameter, with $T_{AB}$ normalized to $A^2$ ($N_{\rm coll} = \sigma_{NN} T_{AB}$).

The CGC runs (J/ψ singlet and octet, c c̄ pairs with `build/bin/ccbar_open`, charm quarks for D⁰) are done on Oberon; the scripts read them from `results/`.

## Status

| | energy | rapidity | |
|---|---|---|---|
| p+Pb J/ψ | 8.16, 5.02 TeV | 0–4.5 | done |
| p+Pb c c̄ | 5.02 TeV | 0–4.5 | done |
| Pb+Pb J/ψ, c c̄ | 5.02 TeV | 2–4.5 and 0 | done (y = 0 to discuss) |
| D⁰ check | 5.02, 8.16 TeV | 2–4 | done, with $m_c = 1.2$–1.5 GeV |
