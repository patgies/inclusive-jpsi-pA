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

## Status

| system | energy | rapidity | status |
|---|---|---|---|
| p+Pb | 8.16 TeV | 1.15–4, and 1.5 < y < 4 | done |
| p+Pb | 5.02 TeV | 1.5 < y < 4 | to run on Oberon |
| Pb+Pb | 5.02 TeV | \|y\| < 0.5 and 2 < y < 4.5 | to discuss: dense–dense, x > 0.01 on the backward side (EPPS21?) |
| c c̄ pairs | | | to discuss: needs open-charm production (e.g. CEM) |
