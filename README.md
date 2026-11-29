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
| `figures/` | Plots (Figs. 2–7 of the paper) |
| `data/` | LHCb and ALICE data, MSHT20 LO gluon tables |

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
python3 scripts/RpA_total.py 3.25             # all channels at y = 3.25 (LDME-weighted), min. bias and centrality classes
python3 scripts/plot_RpA.py                   # Figs. 5-7 of the paper, in figures/
python3 scripts/cross_section.py              # cross sections, Figs. 2-3 (p+p 13 TeV) and 4 (p+Pb 8.16 TeV)
```

The gluon tables `data/xg_MSHT20lo_<sqrts>_y3.25.dat` are made with `python3 scripts/xg_table.py <sqrts> 3.25`, which needs `pip install parton` and the LHAPDF set `MSHT20lo_as130` in `~/lhapdf`.

## Notes

- States (`KAPPA`), with the hard matrix elements of [arXiv:1309.7337](https://arxiv.org/abs/1309.7337), App. B:
  - Singlet: 1 = $^3S_1$, 2 = $^3P_0$, 3 = $^3P_1$, 4 = $^3P_2$, 5 = $^1S_0$.
  - Octet: 1 = $^3S_1$, 2 = $^3P_0$, 3 = $^3P_1$, 4 = $^3P_2$, 5 = $^3P_J$, 6 = $^1S_0$, 7 = $^1P_1$, with $9\,\Gamma(^3P_J) = \Gamma(^3P_0) + 3\,\Gamma(^3P_1) + 5\,\Gamma(^3P_2)$.
- Calls: singlet $10^7$, $10^8$ from $p_T = 4.5$ GeV and $10^9$ from $p_T = 7$ GeV (errors below about 6% up to $p_T = 10$ GeV); octet $10^4$ VEGAS calls per iteration (errors below 0.3%).
- High $p_T$ (singlet, `NSHIFT=14` in the run scripts; program default 6): since $\cos(p_T(\Delta_x + \pi/p_T)) = -\cos(p_T \Delta_x)$, the integrand can be replaced by its finite difference over shifts $\pi/p_T$, so the oscillations cancel inside each sample.
- At large dipole size $r$ the BK data lose precision, so the singlet continues $S(r)$ smoothly there (`SEXT=1`, default).
- Quadrupole (singlet, `QUADRUPOLE`): `largeNc` (paper), `full` (finite $N_c$) or `approx`, the approximation of [arXiv:1408.4075](https://arxiv.org/abs/1408.4075), Eq. (5), compared in Fig. 2.
- Use the Vegas integrator (default). Suave uses a lot of memory (about 370 MB per $10^6$ calls).
