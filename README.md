# Inclusive J/psi in pp and pA

Cross section for inclusive J/psi production in proton-proton and proton-lead collisions.

Based on P. Gimeno-Estivill, T. Lappi, H. Mäntysaari, [Phys. Rev. D 110 (2024) 094035](https://inspirehep.net/literature/2824777).

## Folders

| Folder | Contents |
|---|---|
| `color_singlet/` | Color-singlet channel |
| `color_octet/` | Color-octet channel |
| `lib/` | Dipole amplitude code shared by both channels |
| `BK_dipole/` | Dipole amplitudes for the proton and for Pb, Au (one file per impact parameter) |
| `cuba/` | Cuba integration library |
| `scripts/` | R_pA and plot scripts |
| `results/` | Output |
| `figures/` | Plots (Figs. 5–7 of the paper) |
| `data/` | LHCb and ALICE data for the plots |

## Build

```bash
cmake -S . -B build
cmake --build build -j
```

## Run

Edit the parameters at the top of the script, then run it:

```bash
./run_singlet.sh
./run_octet.sh
```

The results are written to `results/`. To compute R_pA:

```bash
python3 scripts/RpA.py results/<folder>      # one channel
python3 scripts/RpA_total.py 3.25             # all channels at y = 3.25, weighted with the LDMEs
python3 scripts/plot_RpA.py                   # Figs. 5-7 of the paper, in figures/
```

## Notes

- States (`KAPPA`), with the hard matrix elements of [arXiv:1309.7337](https://arxiv.org/abs/1309.7337), App. B:
  - Singlet: 1 = $^3S_1$, 2 = $^3P_0$, 3 = $^3P_1$, 4 = $^3P_2$, 5 = $^1S_0$.
  - Octet: 1 = $^3S_1$, 2 = $^3P_0$, 3 = $^3P_1$, 4 = $^3P_2$, 5 = $^3P_J$, 6 = $^1S_0$, 7 = $^1P_1$, with $9\,\Gamma(^3P_J) = \Gamma(^3P_0) + 3\,\Gamma(^3P_1) + 5\,\Gamma(^3P_2)$.
- Use about $10^7$ calls, and $10^8$ for $p_T \geq 7$ GeV.
- High $p_T$ (singlet, `NSHIFT`, default 6): since $\cos(p_T(\Delta_x + h)) = -\cos(p_T \Delta_x)$ for $h = \pi/p_T$, the integrand $F(\Delta)$ can be replaced by its $n$-th finite difference $\frac{1}{2^n}\sum_k (-1)^k \binom{n}{k} F(\Delta_x + kh)$ without changing the integral. The oscillations then cancel inside each sample, which makes the error about 200 times smaller at $p_T = 8$ GeV.
- At large dipole size $r$ the BK data lose precision, so the singlet continues $S(r)$ smoothly there (`SEXT=1`, default).
- Use the Vegas integrator (default). Suave uses a lot of memory (about 370 MB per $10^6$ calls).
