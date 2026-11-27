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

Singlet options: `-data -sqrts -y -kappa -mc -quadrupole full|largeNc -integrator vegas|suave`, with kappa 1=3S1, 2=3P0, 3=3P1, 4=3P2, 5=1S0. The number of Cuba worker cores is set with the environment variable `CUBACORES` (`NCORES` in `run_singlet.sh`).

**Memory:** use Vegas (the default). Suave keeps every sample point in memory, about 370 MB per 1e6 calls, so memory use grows with the number of calls. Vegas memory is constant (a few MB) at any number of calls; tested at pT = 2 GeV, Vegas and Suave agree within errors.

Octet options: `-data -sqrts -y -kappa -mc -calls`. S_k is tabulated once per run; `-skpoints -skkmax -checksk -skzerotail -ftprec` control and test the table.
