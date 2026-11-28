# Inclusive J/psi in pp and pA

This code provides the cross section for inclusive J/psi production in proton-proton and proton-lead collisions. 

Based on P.Gimeno-Estivill, T.Lappi, H.Mäntysaari, [Phys.Rev.D 110 (2024) 9, 094035](https://inspirehep.net/literature/2824777) 

***

## Layout

| Directory | Contents |
|---|---|
| `lib/` | Dipole amplitude library shared by both channels (BK data files, interpolation, S(r), Fourier transform S_k) |
| `color_singlet/` | Color-singlet channel: quadrupole (finite Nc in `integrand.cpp`, large Nc in `largeNc.cpp`), state functions, Cuba Vegas (default) or Suave integration |
| `color_octet/` | Color-octet channel: dipoles in momentum space, GSL VEGAS integration |
| `BK_dipole/` | BK dipole amplitudes: `proton/`, and `Pb/`, `Au/` (optical Glauber, one file per impact parameter) |
| `cuba/` | Prebuilt Cuba library (built without `-fPIE`, so `jpsi_singlet` is linked with `-no-pie`) |
| `scripts/` | Analysis scripts (R_pA) |
| `results/` | Output of the runs |

## Build

```bash
cmake -S . -B build
cmake --build build -j
```

This produces `build/bin/jpsi_singlet` and `build/bin/jpsi_octet`.

## Run

Edit the parameters at the top of the run script and launch it:

```bash
./run_singlet.sh   # color singlet: loop over pT, Cuba uses NCORES cores
./run_octet.sh     # color octet: NJOBS pT points in parallel, one core each
```

Parameters: dipole data file, sqrt(s), rapidity, kappa, charm mass, number of calls, list of pT values (and for the singlet, quadrupole and integrator). The output goes to `results/singlet_<sqrts>_y<y>/` or `results/octet_<sqrts>_y<y>/`, with the parameters written in the first line of the file.

### Options

Singlet options: `-data -sqrts -y -kappa -mc -quadrupole full|largeNc -integrator vegas|suave -nshift n`, with kappa 1=3S1, 2=3P0, 3=3P1, 4=3P2, 5=1S0. The number of Cuba worker cores is set with the environment variable `CUBACORES` (`NCORES` in `run_singlet.sh`).

**High pT:** the integrand contains cos(pT Δx), which oscillates strongly at large pT, so plain Monte Carlo is dominated by cancellations (absolute error independent of pT; noise above pT ≈ 4 GeV). `-nshift n` (default 6) uses the exact identity that shifting Δx by π/pT flips the sign of the cosine, and replaces F = Q − S(r)S(r') by its n-th finite difference with binomial weights, so the cancellation happens inside each sample. The identity holds only if F ≈ 0 beyond the Δ range minus the largest shift, so the shifts are centred on Δ and limited to `-maxshift` (default 5 GeV⁻¹): n is lowered automatically at small pT (n = 0 at pT = 0.5, 2 at pT = 1, 6 from pT = 2). Tested against `-nshift 0` at pT = 0.5, 1, 2, 3 GeV (agree within errors); at pT = 8 GeV and 1e7 calls the error is about 200× smaller. Each shift costs four extra dipole evaluations (`-nshift 6` takes about 50% longer than `-nshift 0`). Use about 1e8 calls or more for pT ≳ 8 GeV.

**Large-r dipole:** the BK files store N = 1 − S, so S(r) loses precision at large r (proton: S flattens near 10⁻⁶ above r ≈ 20 GeV⁻¹ and is exactly 0 from r ≈ 26; Pb: 0 from r ≈ 14). This matters for the P-wave and 1S0 states, because Q − S(r)S(r') has a tail ∝ (r·r')/Δ² at large Δ that a hard cut in S truncates, making the result depend on the Δ range (it averages to zero for 3S1). With `-sext 1` (default), S(r) is continued beyond the point where S = 10⁻⁴ as exp[−L₀ (r/r_m)^α], matching value and slope; the fitted values are printed on stderr. With it, results are independent of `-maxdelta` (Δ range, default 30 GeV⁻¹) within errors for 20, 30 and 50, and `-nshift 0` and `-nshift 6` agree. `-sext 0 -maxdelta 20` reproduces the previous behaviour.

**Memory:** use Vegas (the default). Suave keeps every sample point in memory, about 370 MB per 1e6 calls, so memory use grows with the number of calls. Vegas memory is constant (a few MB) at any number of calls; tested at pT = 2 GeV, Vegas and Suave agree within errors.

Octet options: `-data -sqrts -y -kappa -mc -calls`. S_k is tabulated once per run; `-skpoints -skkmax -checksk -skzerotail -ftprec` control and test the table.
