#!/bin/bash
# Color-octet J/psi: edit the parameters below, then run  ./run_octet.sh

# ---------------- Parameters ----------------
DATA=BK_dipole/proton/mve.dat   # BK dipole amplitude file
SQRTS=8160                      # sqrt(s) [GeV]
Y=2.25                          # rapidity
KAPPA=6                         # state 1..7 (see color_octet/dipoles.cpp)
MC=1.5                          # charm mass [GeV]
CALLS=1e4                       # VEGAS calls per iteration
PT="0.5 1 1.5 2 3 4 5 6 8 10"   # pT values [GeV]

NJOBS=4                         # pT points run in parallel (each uses one core)
OUTPUT=results/octet_${SQRTS}_y${Y}/kappa${KAPPA}_$(basename ${DATA%.dat}).dat
# --------------------------------------------

cd "$(dirname "$0")"
mkdir -p "$(dirname "$OUTPUT")"

export DATA SQRTS Y KAPPA MC CALLS
run_pt () {
    ./build/bin/jpsi_octet $1 -data $DATA -sqrts $SQRTS -y $Y -kappa $KAPPA -mc $MC -calls $CALLS \
        | awk '{print $1, $2, $5, $7}'   # pt  result  rel_uncert  chi2/dof
}
export -f run_pt

echo "# pt  result  rel_uncert  chi2/dof   (jpsi_octet, data=$DATA, sqrts=$SQRTS, y=$Y, kappa=$KAPPA, mc=$MC, calls=$CALLS)" > "$OUTPUT"

echo $PT | tr ' ' '\n' | xargs -P $NJOBS -I{} bash -c 'run_pt {}' | tee /dev/stderr | sort -g >> "$OUTPUT"

echo "Saved to $OUTPUT"
