#!/bin/bash
# k_T-factorized runs: every target (proton and Pb at each b) with all projectiles at once (proton and Pb at each b).
# Usage (from the repository root): bash kt_factorization/run_kt.sh CHANNEL SQRTS Y [NCORES]
#   CHANNEL: singlet (3S1[1]) | octet1 | octet5 | octet6 (3S1[8], 3PJ[8], 1S0[8]) | ccbar
# Output: results/kt_<CHANNEL>_<SQRTS>_y<Y>/<target>.dat, columns: pT, then (result, rel. error) for each projectile in
# the order of the header line "# projectiles: proton Pb_0 Pb_2 ...". All results are per unit area of the projectile.
CHANNEL=$1; SQRTS=$2; Y=$3; export CUBACORES=${4:-12}
[ -z "$Y" ] && { sed -n 2,6p "$0"; exit 1; }

PT_JPSI="0.5 1 1.5 2 3 4 5 6 8 10"
PT_CCBAR="0.25,0.5,0.75,1,1.5,2,2.5,3,4,5,6,8,10"
B_VALUES="0 2 4 6 8 10 12 14 16 18 20 22 24 26 28 30 32"     # b [GeV^-1]
PROTON=BK_dipole/proton/mve.dat
NUC=BK_dipole/Pb/mve/glauber_mve_

PROJ=$PROTON; NAMES="proton"
for b in $B_VALUES; do PROJ=$PROJ,$NUC$b; NAMES="$NAMES Pb_$b"; done
OUT=results/kt_${CHANNEL}_${SQRTS}_y${Y}
mkdir -p $OUT

run () {   # name datafile
    f=$OUT/$1.dat
    echo "# kt_factorization ($CHANNEL), target=$2, sqrts=$SQRTS, y=$Y" > $f
    echo "# projectiles: $NAMES" >> $f
    echo "== $1"
    case $CHANNEL in
    singlet)
        for pt in $PT_JPSI; do
            c=1e7; awk "BEGIN{exit !($pt >= 4.5)}" && c=1e8; awk "BEGIN{exit !($pt >= 7)}" && c=3e8
            ./build/bin/jpsi_singlet_kt $pt $c -target $2 -proj $PROJ -sqrts $SQRTS -y $Y 2>/dev/null | tee -a $f
        done ;;
    octet*)
        for pt in $PT_JPSI; do
            ./build/bin/jpsi_octet_kt $pt -target $2 -proj $PROJ -sqrts $SQRTS -y $Y -kappa ${CHANNEL#octet} -calls 1e6 | tee -a $f
        done ;;
    ccbar)
        ./build/bin/ccbar_kt $PT_CCBAR -target $2 -proj $PROJ -sqrts $SQRTS -y $Y -calls 1e7 | tee -a $f ;;
    *) echo "Unknown channel $CHANNEL"; exit 1 ;;
    esac
}

run proton $PROTON
for b in $B_VALUES; do run Pb_$b $NUC$b; done
echo "Saved to $OUT/"
