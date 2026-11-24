#!/bin/bash
#SBATCH -J fecl2_eg
#SBATCH -p hamsi
#SBATCH -A nparan
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=12:00:00
#SBATCH --output=fecl2_eg_%j.out
# FeCl2 v1c: collinear eg-type (C3-broken, nosym) state, 6-atom cell: interlayer energy at U = 4, 3, 5, 6 + checks at U = 4.
# Hard cap: 12 h x 56 cores = 672 core-hours. Re-submitting continues: finished runs (converged or not) are skipped.
export OMP_NUM_THREADS=1
if [ -z "$LOCALTEST" ]; then
module purge
module load comp/oneapi/2023
module load lib/hdf5/1.14.3-oneapi-2023.0
module load apps/espresso/7.2-oneapi-2023.0
fi
cd ${SLURM_SUBMIT_DIR:-.}
MPIRUN=${MPIRUN:-mpirun}; NK=${NK:-8}
python3 fecl2_eg.py gen || { echo "### GEN HATASI"; exit 1; }
run () {
  if [ -f $1.out ] && grep -q "JOB DONE\|convergence NOT achieved" $1.out; then echo "skip $1"; return 0; fi
  local t0=$(date +%s); echo "run  $1  $(date +%H:%M:%S)"
  $MPIRUN pw.x -nk $NK -in $1.in > $1.out 2>&1
  echo "$1 $(( $(date +%s) - t0 )) $(grep -c 'iteration #' $1.out)" >> timing.log
  rm -rf tmp_$1
}
for st in ${STAGES:-main e90 k12 fill}; do
  echo "### stage $st $(date +%H:%M:%S)"
  for n in $(python3 fecl2_eg.py list $st); do ( cd EG && run $n ); done
  python3 fecl2_eg.py sum > fecl2_eg_ozet.txt 2>&1
done
cat fecl2_eg_ozet.txt
echo "### EG TAMAM $(date)"
