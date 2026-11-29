#!/bin/bash
# Color-singlet J/psi: edit the parameters below, then run  ./run_singlet.sh
# Output: one file per target (proton.dat, Pb_<b>.dat), ready for scripts/RpA.py

# ---------------- Parameters ----------------
SQRTS=8160                      # sqrt(s) [GeV]
Y=3.25                          # rapidity
KAPPA=1                         # state: 1=3S1, 2=3P0, 3=3P1, 4=3P2, 5=1S0
MC=1.5                          # charm mass [GeV]
QUADRUPOLE=largeNc              # largeNc (paper) | full | approx
INTEGRATOR=vegas                # vegas | suave (suave uses ~370 MB per 1e6 calls)
CALLS=1e7                       # integrand evaluations for pT < PT_MID
CALLS_MID=1e8                   # for PT_MID <= pT < PT_HIGH
CALLS_HIGH=1e9                  # for pT >= PT_HIGH
PT_MID=4.5
PT_HIGH=7
NSHIFT=14                       # cos(pT Delta) cancellation order (lowered automatically at small pT); 0 = plain integrand
SEXT=1                          # 1 = continue S(r) smoothly at large r (needed for kappa 2-5)
MAXDELTA=30                     # upper limit of |Delta| [GeV^-1]
PT="1 2 3 4 5 6 8 10"           # pT values [GeV]

PROTON=BK_dipole/proton/mve.dat # proton dipole; leave empty to skip
NUCLEUS=Pb                      # nucleus name used in the output files
NUCLEUS_DIR=BK_dipole/Pb/mve    # folder with one file per impact parameter
NUCLEUS_FILE=glauber_mve_       # file name before <b> (glauber_mv1_ for the mv1 folder)
B_VALUES="0 2 4 6 8 10 12 14 16 18 20 22 24 26 28 30 32"   # b [GeV^-1]; leave empty to skip

NCORES=4                        # CPU cores used by Cuba
OUTPUT_DIR=results/singlet_${SQRTS}_y${Y}_kappa${KAPPA}_${QUADRUPOLE}
# --------------------------------------------

cd "$(dirname "$0")"
mkdir -p "$OUTPUT_DIR"

run_target () {
    NAME=$1; DATA=$2
    OUT=$OUTPUT_DIR/$NAME.dat
    echo "# pt  result  rel_uncert   (jpsi_singlet, data=$DATA, sqrts=$SQRTS, y=$Y, kappa=$KAPPA, mc=$MC, quadrupole=$QUADRUPOLE, $INTEGRATOR, nshift=$NSHIFT, sext=$SEXT, maxdelta=$MAXDELTA, calls=$CALLS/$CALLS_MID/$CALLS_HIGH from pT=$PT_MID/$PT_HIGH)" > "$OUT"
    echo "== $NAME ($DATA)"
    for pt in $PT; do
        c=$CALLS
        awk "BEGIN{exit !($pt >= $PT_MID)}" && c=$CALLS_MID
        awk "BEGIN{exit !($pt >= $PT_HIGH)}" && c=$CALLS_HIGH
        CUBACORES=$NCORES ./build/bin/jpsi_singlet $pt $c \
            -data $DATA -sqrts $SQRTS -y $Y -kappa $KAPPA -mc $MC \
            -quadrupole $QUADRUPOLE -integrator $INTEGRATOR -nshift $NSHIFT -sext $SEXT -maxdelta $MAXDELTA \
            | awk '{print $1, $2, ($2 != 0 ? $3/$2 : 0)}' | tee -a "$OUT"
    done
}

[ -n "$PROTON" ] && run_target proton "$PROTON"
for b in $B_VALUES; do
    run_target ${NUCLEUS}_$b "$NUCLEUS_DIR/$NUCLEUS_FILE$b"
done

echo "Saved to $OUTPUT_DIR/   (R_pA: python3 scripts/RpA.py $OUTPUT_DIR)"
