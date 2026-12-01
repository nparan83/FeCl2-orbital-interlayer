#!/bin/bash
#SBATCH -J fecl2_dec
#SBATCH -p hamsi
#SBATCH -A nparan
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=03:00:00
#SBATCH --output=fecl2_dec_%j.out
export OMP_NUM_THREADS=1
module purge; module load comp/oneapi/2023 lib/hdf5/1.14.3-oneapi-2023.0 apps/espresso/7.2-oneapi-2023.0
cd $SLURM_SUBMIT_DIR; R=$PWD
for n in $(python3 s2_dec.py); do
  cd $R/S2/DEC; t0=$(date +%s)
  grep -q "JOB DONE" $n.out 2>/dev/null || mpirun pw.x -nk 8 -in $n.in > $n.out 2>&1
  echo "$n $(( $(date +%s)-t0 )) s" >> $R/timing_dec.log
  grep -q "convergence has been achieved" $n.out && find tmp_$n \( -name '*.wfc*' -o -name 'wfc*.dat' -o -name 'wfc*.hdf5' \) -delete
done
cd $R; python3 s2_dec_sum.py
