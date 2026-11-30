#!/bin/bash
# Single charm quark spectra for the D0 R_pPb check (lindblad/D0_RpPb.py), proton and all Pb b values.
# Usage (from the repository root): bash open_charm/run_cquark.sh [ncores]     (about 30 min on 8 cores)
# Output: results/cquark_<sqrts>_y<y>/<target>.dat  (columns: q result rel_uncert chi2/dof)
NP=${1:-8}
SQRTS_VALUES="5020 8160"
Y_VALUES="2.25 2.75 3.25 3.75"                 # centres of the LHCb bins 2 < y* < 4
Q="0.25,0.5,0.75,1,1.5,2,2.5,3,3.5,4,5,6,7,8,10,12,15,20"
B_VALUES="0 2 4 6 8 10 12 14 16 18 20 22 24 26 28 30 32"

run () {   # sqrts y name datafile
    mkdir -p results/cquark_$1_y$2
    { echo "# q  result  rel_uncert  chi2/dof   (ccbar_open -single 1, data=$4, sqrts=$1, y=$2, calls=1e6)"
      ./build/bin/ccbar_open $Q -data $4 -sqrts $1 -y $2 -single 1 -calls 1e6 2>/dev/null; } > results/cquark_$1_y$2/$3.dat
}
export -f run; export Q
for s in $SQRTS_VALUES; do for y in $Y_VALUES; do
    echo "$s $y proton BK_dipole/proton/mve.dat"
    for b in $B_VALUES; do echo "$s $y Pb_$b BK_dipole/Pb/mve/glauber_mve_$b"; done
done; done | xargs -P $NP -L 1 bash -c 'run "$@"' _
echo done
