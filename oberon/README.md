# Running on Oberon

```bash
ssh oberon                      # or: ssh -J pagimeno@cfe.it.jyu.fi pagimeno@oberon.it.jyu.fi
git clone git@github.com:patgies/inclusive-jpsi-pA.git && cd inclusive-jpsi-pA
module load GCCcore/13.3.0      # cmake and GSL must also be available (module avail cmake gsl)
cmake -S . -B build && cmake --build build -j
```

Color singlet: edit the parameters at the top of `oberon/run_singlet_oberon.sh`, then

```bash
mkdir -p oberon/logs
sbatch --array=0-$(( $(bash oberon/run_singlet_oberon.sh --ntasks) - 1 )) oberon/run_singlet_oberon.sh
squeue -u $USER
```

Each array task computes one target (proton or one Pb impact parameter) at one rapidity, for all pT values, with 20 cores. The default parameters give 7 rapidities × 18 targets = 126 tasks. For p+p at 13 TeV (Figs. 2 and 3 of the paper), set `SQRTS=13000`, `Y_VALUES="3.25"`, `B_VALUES=""` and submit again (1 task).

Copy the results back and compute R_pA:

```bash
rsync -avz oberon:inclusive-jpsi-pA/results/ results/
python3 scripts/RpA.py results/singlet_8160_y3.25_kappa1_largeNc
```
