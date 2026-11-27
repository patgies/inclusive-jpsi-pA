# Inclusive J/psi in pp and pA

This code provides the cross section for inclusive J/psi production in proton-proton and proton-lead collisions. 

Based on P.Gimeno-Estivill, T.Lappi, H.Mäntysaari, [Phys.Rev.D 110 (2024) 9, 094035](https://inspirehep.net/literature/2824777) 

***

## Layout

| Directory | Contents |
|---|---|
| `common/` | Dipole amplitude library shared by both channels (BK data files, interpolation, S(r), Fourier transform S_k) |
| `color_singlet/` | Color-singlet channel: quadrupole (finite Nc in `integrand.cpp`, large Nc in `largeNc.cpp`), state functions, Cuba Suave integration |
| `color_octet/` | Color-octet channel: dipoles in momentum space, GSL VEGAS integration |
| `BK_dipole/` | BK dipole amplitudes: `proton/`, and `Pb/`, `Au/` (optical Glauber, one file per impact parameter) |
| `cuba/` | Prebuilt Cuba library |

## Build

```bash
cmake -S . -B build
cmake --build build -j
```

This produces `build/bin/jpsi_singlet` and `build/bin/jpsi_octet`.

## Run

Run from the repository root (the default data path is `./BK_dipole/proton/mve.dat`). Each call computes one pT point and prints one line.

```bash
# Color singlet: pt, number of calls, options
./build/bin/jpsi_singlet 2 1e6 -kappa 1 -sqrts 8160 -y 3.25
./build/bin/jpsi_singlet 2 1e6 -quadrupole largeNc

# Color octet: pt, options
./build/bin/jpsi_octet 2 -kappa 6 -sqrts 8160 -y 2.25
./build/bin/jpsi_octet 2 -data BK_dipole/Pb/mve/glauber_mve_0
```

Singlet options: `-data -sqrts -y -kappa -mc -quadrupole full|largeNc`, with kappa 1=3S1, 2=3P0, 3=3P1, 4=3P2, 5=1S0.

Octet options: `-data -sqrts -y -kappa -mc -calls`. S_k is tabulated once per run; `-skpoints -skkmax -checksk -skzerotail -ftprec` control and test the table.
