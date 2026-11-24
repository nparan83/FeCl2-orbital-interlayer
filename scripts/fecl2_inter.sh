#!/bin/bash
#SBATCH -J fecl2_inter
#SBATCH -p hamsi
#SBATCH -A nparan
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=16:00:00
#SBATCH --array=1-4
#SBATCH --output=fecl2_inter_%A_%a.out
# Interlayer energy at U = 4, 3, 5, 6 eV: 4 layer-uniform configs (C3 kept at every Fe), collinear and SOC (spins || c).
export OMP_NUM_THREADS=1
if [ -z "$LOCALTEST" ]; then
module purge
module load comp/oneapi/2023
module load lib/hdf5/1.14.3-oneapi-2023.0
module load apps/espresso/7.2-oneapi-2023.0
fi
cd ${SLURM_SUBMIT_DIR:-.}
. ./fecl2_run.sh
grep -q "### S0 KONTROL OK" S0_ozet.txt 2>/dev/null || { echo "### S0 KONTROL OK YOK"; exit 1; }
ULIST=(4.0 3.0 5.0 6.0)
U=${ULIST[$((${SLURM_ARRAY_TASK_ID:-1}-1))]}
[ -d U$U ] || python3 fecl2_gen.py inter $U U$U
cd U$U; for f in c111_ud c111_uu c112_uuud c112_uudd; do run_one $f; done
for f in c111_ud c111_uu c112_uuud c112_uudd; do run_one soc_$f; done
echo "### INTER U=$U TAMAM $(date)"
