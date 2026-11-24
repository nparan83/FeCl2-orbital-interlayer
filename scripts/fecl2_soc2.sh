#!/bin/bash
#SBATCH -J fecl2_soc2
#SBATCH -p hamsi
#SBATCH -A nparan
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=03:00:00
#SBATCH --output=fecl2_soc2_%j.out
# FeCl2 SOC diagnostic (U = 4): rerun S0/soc_afm_z and S0/soc_fm_z (unchanged inputs) keeping wavefunctions,
# projwfc.x (j, m_j PDOS) -> fecl2_lz.py: L_z per Fe and its sign relative to S_z.
# Cleanup: wavefunctions only, after projwfc JOB DONE; on any failure tmp_ is kept. Resubmit = continue.
export OMP_NUM_THREADS=1
module purge
module load comp/oneapi/2023
module load lib/hdf5/1.14.3-oneapi-2023.0
module load apps/espresso/7.2-oneapi-2023.0
cd ${SLURM_SUBMIT_DIR:-.}/SOC2 || exit 1
for n in soc_afm_z soc_fm_z; do
  grep -qs "JOB DONE" $n.out || mpirun pw.x -nk 8 -in $n.in > $n.out 2>&1
  grep -q "convergence has been achieved" $n.out || { echo "### $n YAKINSAMADI (tmp korundu)"; continue; }
  printf "&projwfc\n  prefix = '%s'\n  outdir = './tmp_%s'\n  filpdos = 'pj_%s'\n  degauss = 0.002\n  DeltaE = 0.01\n/\n" $n $n $n > pj_$n.in
  grep -qs "JOB DONE" pj_$n.out || mpirun projwfc.x -in pj_$n.in > pj_$n.out 2>&1
  if grep -q "JOB DONE" pj_$n.out; then
    python3 ../fecl2_lz.py $n.out pj_$n > lz_$n.txt; cat lz_$n.txt
    rm -f tmp_$n/$n.wfc* tmp_$n/$n.save/wfc*.dat tmp_$n/$n.save/wfc*.hdf5; echo "temizlik: $n wfc silindi"
  else echo "### projwfc $n BASARISIZ (tmp korundu)"; fi
done
echo "### SOC2 TAMAM $(date)"
