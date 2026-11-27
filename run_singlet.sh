#!/bin/bash
# Color-singlet J/psi: edit the parameters below, then run  ./run_singlet.sh

# ---------------- Parameters ----------------
DATA=BK_dipole/proton/mve.dat   # BK dipole amplitude file
SQRTS=8160                      # sqrt(s) [GeV]
Y=3.25                          # rapidity
KAPPA=1                         # state: 1=3S1, 2=3P0, 3=3P1, 4=3P2, 5=1S0
MC=1.5                          # charm mass [GeV]
QUADRUPOLE=full                 # full | largeNc
INTEGRATOR=vegas                # vegas | suave (suave uses ~370 MB per 1e6 calls)
CALLS=1e7                       # integrand evaluations per pT point
PT="1 2 3 4 5 6 8 10"           # pT values [GeV]

NCORES=4                        # CPU cores used by Cuba
OUTPUT=results/singlet_${SQRTS}_y${Y}/kappa${KAPPA}_${QUADRUPOLE}.dat
# --------------------------------------------

cd "$(dirname "$0")"
mkdir -p "$(dirname "$OUTPUT")"

echo "# pt  result  error   (jpsi_singlet, data=$DATA, sqrts=$SQRTS, y=$Y, kappa=$KAPPA, mc=$MC, quadrupole=$QUADRUPOLE, $INTEGRATOR, calls=$CALLS)" > "$OUTPUT"

for pt in $PT; do
    CUBACORES=$NCORES ./build/bin/jpsi_singlet $pt $CALLS \
        -data $DATA -sqrts $SQRTS -y $Y -kappa $KAPPA -mc $MC \
        -quadrupole $QUADRUPOLE -integrator $INTEGRATOR | tee -a "$OUTPUT"
done

echo "Saved to $OUTPUT"
