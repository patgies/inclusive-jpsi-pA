#!/bin/bash -l
#SBATCH -J jpsi_singlet
#SBATCH -n 1
#SBATCH -c 20
#SBATCH -t 0-04:00:00
#SBATCH -o oberon/logs/%x_%A_%a.out
#
# Color-singlet J/psi on Oberon: one array task per (rapidity, target), each task loops over pT.
# Submit from the repository root (build/bin/jpsi_singlet must exist, see oberon/README.md):
#     mkdir -p oberon/logs
#     sbatch --array=0-$(( $(bash oberon/run_singlet_oberon.sh --ntasks) - 1 )) oberon/run_singlet_oberon.sh
# Output: the same files as run_singlet.sh, results/singlet_<sqrts>_y<y>_kappa<k>_<quadrupole>/<target>.dat

# ---------------- Parameters ----------------
SQRTS=8160                      # sqrt(s) [GeV]
Y_VALUES="1.15 1.5 2.25 2.75 2.8 3.25 4"   # rapidities (Figs. 5-7 of arXiv:2409.01791)
KAPPA=1                         # 1 = 3S1[1]
MC=1.5                          # charm mass [GeV]
QUADRUPOLE=largeNc              # full | largeNc (the paper uses largeNc)
NSHIFT=6                        # cos(pT Delta) cancellation order
SEXT=1                          # smooth large-r continuation of S(r)
MAXDELTA=30                     # upper limit of |Delta| [GeV^-1]
PT="0.5 1 1.5 2 2.5 3 3.5 4 4.5 5 5.5 6 7 8 9 10"   # pT values [GeV]
CALLS=1e7                       # calls for pT < PT_HIGH
CALLS_HIGH=1e8                  # calls for pT >= PT_HIGH (error ~4% at pT = 8)
PT_HIGH=7

PROTON=BK_dipole/proton/mve.dat # proton dipole; leave empty to skip
NUCLEUS=Pb
NUCLEUS_DIR=BK_dipole/Pb/mve
NUCLEUS_FILE=glauber_mve_
B_VALUES="0 2 4 6 8 10 12 14 16 18 20 22 24 26 28 30 32"   # b [GeV^-1]; leave empty to skip
# --------------------------------------------

# List of targets "name file"
TARGETS=()
[ -n "$PROTON" ] && TARGETS+=("proton $PROTON")
for b in $B_VALUES; do TARGETS+=("${NUCLEUS}_$b $NUCLEUS_DIR/$NUCLEUS_FILE$b"); done
YS=($Y_VALUES)
NTASKS=$(( ${#YS[@]} * ${#TARGETS[@]} ))

if [ "$1" == "--ntasks" ]; then echo $NTASKS; exit 0; fi

set -e
cd "${SLURM_SUBMIT_DIR:-.}"
module load GCCcore/13.3.0 2>/dev/null || true   # same toolchain as the build on the login node

ID=${SLURM_ARRAY_TASK_ID:?submit with sbatch --array=0-$((NTASKS-1))}
Y=${YS[$(( ID / ${#TARGETS[@]} ))]}
read NAME DATA <<< "${TARGETS[$(( ID % ${#TARGETS[@]} ))]}"

OUTPUT_DIR=results/singlet_${SQRTS}_y${Y}_kappa${KAPPA}_${QUADRUPOLE}
mkdir -p "$OUTPUT_DIR"
OUT=$OUTPUT_DIR/$NAME.dat
echo "# pt  result  rel_uncert   (jpsi_singlet, data=$DATA, sqrts=$SQRTS, y=$Y, kappa=$KAPPA, mc=$MC, quadrupole=$QUADRUPOLE, vegas, nshift=$NSHIFT, sext=$SEXT, maxdelta=$MAXDELTA, calls=$CALLS/$CALLS_HIGH from pT=$PT_HIGH)" > "$OUT"

echo "Task $ID: y=$Y target=$NAME on $(hostname), $SLURM_CPUS_PER_TASK cores, $(date)"
for pt in $PT; do
    c=$CALLS; awk "BEGIN{exit !($pt >= $PT_HIGH)}" && c=$CALLS_HIGH
    CUBACORES=${SLURM_CPUS_PER_TASK:-4} ./build/bin/jpsi_singlet $pt $c \
        -data $DATA -sqrts $SQRTS -y $Y -kappa $KAPPA -mc $MC \
        -quadrupole $QUADRUPOLE -integrator vegas -nshift $NSHIFT -sext $SEXT -maxdelta $MAXDELTA \
        | awk '{print $1, $2, ($2 != 0 ? $3/$2 : 0)}' | tee -a "$OUT"
done
echo "Finished $(date)"
